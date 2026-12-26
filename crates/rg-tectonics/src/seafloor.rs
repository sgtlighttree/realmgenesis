//! Mid-ocean ridges and the grain they leave on the sea floor (ROADMAP R3b, see
//! `docs/design/open-ocean-seafloor.md`).
//!
//! The plate fit (`fit.rs`) says *where* two plates part. Here each stretch of that border gets a
//! pole of its own, and the crust moves away from it along circles around the pole. In that frame a
//! place is `along` (which circle) and `across` (how far round it). The spreading axis is a
//! staircase: straight segments, each at one `across`, joined by transform faults. Everything else
//! follows. Crust on the two sides of a step differs in age and so in depth, all the way out to the
//! coast: a fracture zone.

use rg_geo::DetMath;
use crate::Params;
use crate::grid::Grid;
use crate::crust::Crust;
use crate::plates::{Kind, PlateModel};
use crate::rng::Rng;
use crate::util::*;
use glam::{DVec2, DVec3};
use rg_geo::CubeField;
use rg_noise::salt;
use std::f64::consts::PI;

const STREAM_SEAFLOOR: u32 = 60;
/// Mean length of the segments between transform faults, m (first-order segments: tens to
/// hundreds of km, Macdonald et al. 1988).
const SEGMENT_M: f64 = 270_000.0;
/// How far segments stray from the border the plate fit drew, m (standard deviation).
const WANDER_M: f64 = 120_000.0;
/// Spreading ridge per area of ocean, km per km2: 62,000 km (Bird 2003) on 361 million km2.
const RIDGE_PER_KM2: f64 = 62_000.0 / 361.0e6;
/// A longer transform fault is split into several (the equatorial Atlantic's staircase), m.
const LONG_STEP_M: f64 = 260_000.0;
/// Slow ridges are cut again about every 50 km (Tucholke & Lin 1994), by steps under 30 km.
const SMALL_SEGMENT_M: f64 = 55_000.0;
/// A stretch whose width is more than this share of its length bends too much for one pole.
const BENT: f64 = 0.16;

/// One segment of a spreading axis: from `from` to the next one's `from`, at `across`. Radians.
#[derive(Clone, Copy, Debug)]
struct Segment {
    from: f64,
    across: f64,
    /// Length of the transform fault at `from`, m (0 for a small step or the stretch's end).
    step_m: f64,
}

/// A stretch of ridge with one pole.
#[derive(Clone, Debug)]
struct Stretch {
    /// Its middle, the pole, and the direction it spreads in at the middle: a right-handed frame.
    mid: DVec3,
    pole: DVec3,
    side: DVec3,
    segments: Vec<Segment>,
    /// Full spreading rate, mm/yr.
    rate: f64,
    id: u32,
}

impl Stretch {
    /// (along, across) of a place, radians.
    fn place(&self, d: DVec3) -> (f64, f64) {
        (d.dot(self.pole).clamp(-1.0, 1.0).asin_det(), d.dot(self.side).atan2_det(d.dot(self.mid)))
    }

    /// The same, but wavering by some km: nothing on a real sea floor is ruled with a pen.
    fn place_wavy(&self, d: DVec3, p: &Params) -> (f64, f64) {
        let (along, across) = self.place(d);
        let s_wave = salt(p.seed, STREAM_SEAFLOOR + 5);
        let by = |s: u32, wave: f64| 30_000.0 / p.radius_m * fbm(d, s, p.radius_m / wave, 2, 0.5);
        (along + by(s_wave, 330_000.0), across + by(s_wave.wrapping_add(1), 190_000.0))
    }

    fn segment(&self, along: f64) -> usize {
        self.segments.partition_point(|s| s.from <= along).max(1) - 1
    }
}

/// All ridges of a world. A finer preset takes Normal's.
#[derive(Clone, Debug, Default)]
pub struct Ridges {
    stretches: Vec<Stretch>,
    /// Points along the borders, each with its stretch.
    points: Vec<(DVec3, u32)>,
    /// Pairs of plates (smaller id first) that move together, so nothing spreads between them.
    quiet: Vec<(u16, u16)>,
}

/// Per node, what the ridges say about it.
pub struct Floor {
    /// Distance travelled from the axis over the spreading rate, Myr; needs calibration.
    pub raw_age: Vec<f64>,
    /// The stretches that made it and their shares, largest first. Two stretches spread in
    /// different directions, so where they meet one fades into the other.
    from: Vec<[(u16, f32); BLEND]>,
}

/// At most this many stretches share a place.
const BLEND: usize = 3;
const NOBODY: u16 = u16::MAX;

/// The long and the short direction of points around their middle, and the spread along each, rad.
fn shape(points: &[(DVec3, f64)]) -> (DVec3, DVec3, DVec3, f64, f64) {
    let mid = points.iter().map(|p| p.0).sum::<DVec3>().normalize_or(DVec3::Z);
    let x = mid.any_orthonormal_vector();
    let y = mid.cross(x);
    let (mut xx, mut xy, mut yy) = (0.0, 0.0, 0.0);
    for (d, _) in points {
        let v = DVec2::new(d.dot(x), d.dot(y));
        (xx, xy, yy) = (xx + v.x * v.x, xy + v.x * v.y, yy + v.y * v.y);
    }
    let turn = 0.5 * (2.0 * xy).atan2_det(xx - yy);
    let long = x * turn.cos_det() + y * turn.sin_det();
    let short = long.cross(mid); // so that (mid, short, long) is right-handed
    let n = points.len() as f64;
    let half = (0.25 * (xx - yy) * (xx - yy) + xy * xy).sqrt();
    let sum = 0.5 * (xx + yy);
    (mid, long, short, ((sum + half) / n).sqrt(), ((sum - half).max(0.0) / n).sqrt())
}

/// The plate fit puts a ridge around every landmass, about twice as much as Earth has. So small
/// plates ride along with the neighbour they share the longest ridge with (Madagascar with
/// Africa), smallest first, until the length is right. `pair`: per node, the plates of its ridge.
fn quiet_pairs(grid: &Grid, p: &Params, crust: &Crust, pm: &PlateModel, pair: &[(u16, u16)]) -> Vec<(u16, u16)> {
    let count = pm.plates.len();
    let mut area = vec![0.0f64; count];
    let mut ocean = 0.0;
    for a in 0..grid.n {
        area[pm.plate_of[a] as usize] += grid.weight[a] as f64;
        ocean += if crust.cont[a] { 0.0 } else { grid.weight[a] as f64 };
    }
    let km = p.radius_m / 1000.0;
    let wanted = RIDGE_PER_KM2 * ocean * 4.0 * PI * km * km;
    // Ridge length between two groups of plates, km. A border has nodes on both sides, and
    // zigzags along the grid (0.7: measured against `lengths_km`).
    let mut ridge = vec![0.0f64; count * count];
    let each = 0.5 * 0.7 * grid.spacing_rad() * km;
    for &(a, b) in pair.iter().filter(|q| q.0 != u16::MAX) {
        ridge[a as usize * count + b as usize] += each;
        ridge[b as usize * count + a as usize] += each;
    }
    let mut group: Vec<usize> = (0..count).collect();
    let mut total = ridge.iter().sum::<f64>() / 2.0;
    while total > wanted {
        let length = |g: usize| ridge[g * count..(g + 1) * count].iter().sum::<f64>();
        let small = (0..count).filter(|&g| group[g] == g && length(g) > 0.0).min_by(|&a, &b| area[a].total_cmp(&area[b]));
        let Some(g) = small else { break };
        let with = (0..count).max_by(|&a, &b| ridge[g * count + a].total_cmp(&ridge[g * count + b]).then(b.cmp(&a))).unwrap();
        let lost = ridge[g * count + with];
        // Stop on whichever side of the wanted length is nearer.
        if total - wanted < wanted - (total - lost) {
            break;
        }
        total -= lost;
        for o in 0..count {
            for (from, to) in [(g * count + o, with * count + o), (o * count + g, o * count + with)] {
                ridge[to] += std::mem::take(&mut ridge[from]);
            }
        }
        ridge[with * count + with] = 0.0;
        area[with] += area[g];
        group.iter_mut().filter(|x| **x == g).for_each(|x| *x = with);
    }
    let mut quiet = Vec::new();
    for a in 0..count {
        quiet.extend((a + 1..count).filter(|&b| group[a] == group[b]).map(|b| (a as u16, b as u16)));
    }
    quiet
}

impl Ridges {
    pub fn new(grid: &Grid, p: &Params, crust: &Crust, pm: &PlateModel) -> Self {
        // Border nodes per pair of plates, then per connected piece.
        let mut pair = vec![(u16::MAX, u16::MAX); grid.n];
        let mut rate = vec![0.0f64; grid.n];
        for b in pm.bnodes.iter().filter(|b| b.kind == Kind::Ridge) {
            let a = b.node as usize;
            let own = pm.plate_of[a];
            if let Some(&o) = grid.neighbors(a).iter().find(|&&o| pm.plate_of[o as usize] != own) {
                let other = pm.plate_of[o as usize];
                pair[a] = (own.min(other), own.max(other));
                rate[a] = b.speed_mm_yr as f64;
            }
        }
        let mut out = Self { quiet: quiet_pairs(grid, p, crust, pm, &pair), ..Self::default() };
        for q in pair.iter_mut().filter(|q| out.quiet.contains(q)) {
            *q = (u16::MAX, u16::MAX);
        }
        let mut seen = vec![false; grid.n];
        for start in 0..grid.n {
            if pair[start].0 == u16::MAX || seen[start] {
                continue;
            }
            let mut piece = vec![start];
            seen[start] = true;
            let mut at = 0;
            while at < piece.len() {
                for &b in grid.neighbors(piece[at]) {
                    let b = b as usize;
                    if pair[b] == pair[start] && !seen[b] {
                        seen[b] = true;
                        piece.push(b);
                    }
                }
                at += 1;
            }
            let points = piece.iter().map(|&a| (grid.dir[a], rate[a])).collect();
            out.split(p, points);
        }
        out
    }

    /// Halve a piece until each part is straight enough for one pole.
    fn split(&mut self, p: &Params, points: Vec<(DVec3, f64)>) {
        let (_, long, _, length, width) = shape(&points);
        let length_m = length * 12f64.sqrt() * p.radius_m;
        if points.len() > 8 && ((width > BENT * length && length_m > 700_000.0) || length_m > 7_000_000.0) {
            let (a, b): (Vec<_>, Vec<_>) = points.into_iter().partition(|(d, _)| d.dot(long) < 0.0);
            if !a.is_empty() && !b.is_empty() {
                self.split(p, a);
                self.split(p, b);
                return;
            }
            debug_assert!(false, "a middle has points on both sides");
            return;
        }
        self.add(p, &points);
    }

    /// Cut a straight stretch into segments.
    fn add(&mut self, p: &Params, points: &[(DVec3, f64)]) {
        let (mid, pole, side, ..) = shape(points);
        let id = self.stretches.len() as u32;
        let rate = points.iter().map(|p| p.1).sum::<f64>() / points.len() as f64;
        let mut s = Stretch { mid, pole, side, segments: Vec::new(), rate, id };
        let mut at: Vec<(f64, f64)> = points.iter().map(|(d, _)| s.place(*d)).collect();
        at.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (lo, hi) = (at[0].0, at[at.len() - 1].0);
        let mean = |from: f64, to: f64| {
            let (i, j) = (at.partition_point(|a| a.0 < from), at.partition_point(|a| a.0 <= to));
            if i < j {
                at[i..j].iter().map(|a| a.1).sum::<f64>() / (j - i) as f64
            } else {
                at[i.min(at.len() - 1)].1
            }
        };
        // The dice hang on the place, so they don't depend on how many stretches came before.
        let key = (mid * 64.0).round().as_i64vec3();
        let mut rng = Rng::new(p.seed ^ ((key.x * 73_856_093) ^ (key.y * 19_349_663) ^ (key.z * 83_492_791)) as u64, STREAM_SEAFLOOR as u64);
        // Cuts, then halve the pieces on either side of a step that's too long.
        let mut cuts = vec![lo];
        loop {
            let next = cuts[cuts.len() - 1] + SEGMENT_M / p.radius_m * (0.55 * rng.gauss()).exp_det().clamp(0.35, 2.4);
            if next > hi - 0.4 * SEGMENT_M / p.radius_m {
                break;
            }
            cuts.push(next);
        }
        for _ in 0..3 {
            let mut finer = Vec::with_capacity(cuts.len() * 2);
            for (i, &from) in cuts.iter().enumerate() {
                let to = cuts.get(i + 1).copied().unwrap_or(hi);
                let half = from + (to - from) * rng.range(0.35, 0.65);
                finer.push(from);
                if (mean(from, half) - mean(half, to)).abs() * p.radius_m * 2.0 > LONG_STEP_M && (to - from) * p.radius_m > 110_000.0 {
                    finer.push(half);
                }
            }
            cuts = finer;
        }
        for (i, &from) in cuts.iter().enumerate() {
            let to = cuts.get(i + 1).copied().unwrap_or(hi);
            let across = mean(from, to) + WANDER_M / p.radius_m * rng.gauss();
            let step_m = s.segments.last().map_or(0.0, |l| (l.across - across).abs() * p.radius_m);
            s.segments.push(Segment { from, across, step_m });
        }
        self.points.extend(points.iter().map(|(d, _)| (*d, id)));
        self.stretches.push(s);
    }

    /// Mark the borders where nothing spreads: they only slide.
    pub fn hush(&self, grid: &Grid, pm: &mut PlateModel) {
        for b in pm.bnodes.iter_mut().filter(|b| b.kind == Kind::Ridge) {
            let a = b.node as usize;
            let own = pm.plate_of[a];
            let other = grid.neighbors(a).iter().map(|&o| pm.plate_of[o as usize]).find(|&o| o != own).unwrap_or(own);
            if self.quiet.contains(&(own.min(other), own.max(other))) {
                b.kind = Kind::Transform;
                pm.boundary[a] = crate::boundary_class::TRANSFORM;
            }
        }
    }

    /// Length of all spreading segments and of all transform faults between them, km.
    pub fn lengths_km(&self, radius_m: f64) -> (f64, f64) {
        let mut sum = (0.0, 0.0);
        for (i, s) in self.stretches.iter().enumerate() {
            let along = |d: &DVec3| s.place(*d).0;
            let own = self.points.iter().filter(|p| p.1 == i as u32).map(|p| along(&p.0));
            let (lo, hi) = own.fold((f64::MAX, f64::MIN), |(l, h), x| (l.min(x), h.max(x)));
            sum.0 += (hi - lo) * radius_m / 1000.0;
            sum.1 += s.segments.iter().map(|g| g.step_m).sum::<f64>() / 1000.0;
        }
        sum
    }

    /// Age of the sea floor before calibration, and which stretches made it.
    pub fn floor(&self, grid: &Grid, p: &Params) -> Floor {
        let r = p.radius_m;
        if self.stretches.is_empty() {
            // Oceans too small for a ridge: old floor here, younger there, in no pattern. (One age
            // for all would be ranked by node number, which draws the grid's faces.)
            let s_age = salt(p.seed, STREAM_SEAFLOOR + 5);
            let raw_age = par_map(grid.n, |a| 90.0 + 60.0 * fbm(grid.dir[a], s_age, 2.5, 4, 0.5));
            return Floor { raw_age, from: vec![[(NOBODY, 0.0); BLEND]; grid.n] };
        }
        // How far each stretch is, on a coarse grid: only the shares come from it.
        let coarse = Grid::new(128);
        let far: Vec<Vec<f32>> = par_map_heavy(self.stretches.len(), |i| {
            let own: Vec<u32> = self.points.iter().filter(|q| q.1 == i as u32).map(|q| coarse.nearest_node(q.0) as u32).collect();
            let near = coarse.nearest_source(&own, PI as f32);
            coarse.sample_node.iter().map(|&node| near.dist_rad[node as usize] * r as f32).collect()
        });
        let far: Vec<CubeField<f32>> = far
            .into_iter()
            .map(|data| {
                let mut field = CubeField::new(128);
                field.data = data;
                field
            })
            .collect();
        let s_seam = salt(p.seed, STREAM_SEAFLOOR + 3);
        let each: Vec<([(u16, f32); BLEND], f64)> = par_map(grid.n, |a| {
            let d = grid.dir[a];
            let wide = far.iter().map(|field| grid.lookup(field, a)).fold(f32::MAX, f32::min) as f64;
            let soft = 0.10 * wide + 30_000.0;
            // The largest shares, one more than are used.
            let mut most = [(NOBODY, 0f32); BLEND + 1];
            for (i, field) in far.iter().enumerate() {
                let x = grid.lookup(field, a) as f64;
                if x > 1.8 * wide + 4.0 * soft {
                    continue;
                }
                // The line between two of them wanders, the more so far from the ridges.
                let wander = 0.35 * fbm(d + DVec3::splat(3.0 * i as f64), s_seam, 7.0, 4, 0.6);
                let mut x = (i as u16, (-(x + wander * wide - wide) / soft).exp_det() as f32);
                for slot in most.iter_mut() {
                    if x.1 > slot.1 {
                        std::mem::swap(slot, &mut x);
                    }
                }
            }
            // Less what the first one left out would have: a stretch joins and leaves at zero.
            let least = most[BLEND].1.max(0.03 * most[0].1);
            let mut from: [(u16, f32); BLEND] = std::array::from_fn(|k| (most[k].0, (most[k].1 - least).max(0.0)));
            if from[0].1 <= 0.0 {
                from[0].1 = 1.0; // more than three alike
            }
            let sum: f32 = from.iter().map(|f| f.1).sum();
            from.iter_mut().for_each(|f| f.1 /= sum);
            let mut age = 0.0;
            for &(i, w) in from.iter().filter(|f| f.1 > 0.0) {
                let s = &self.stretches[i as usize];
                let (along, across) = s.place_wavy(d, p);
                let gone = (across - s.segments[s.segment(along)].across).abs() * r;
                // Past the end of a ridge its line goes on, but the ridge doesn't.
                let gone = gone.max(grid.lookup(&far[i as usize], a) as f64 - 450_000.0);
                age += w as f64 * gone / 1000.0 / (0.5 * s.rate).clamp(14.0, 55.0);
            }
            (from, age / from.iter().map(|f| f.1 as f64).sum::<f64>())
        });
        Floor { raw_age: each.iter().map(|e| e.1).collect(), from: each.into_iter().map(|e| e.0).collect() }
    }

    /// Relief the spreading left at node `a`, m: hills along the ridge, grooves along the
    /// flow lines, troughs along the fracture zones and the axis' own valley or crest. Anything
    /// too narrow for the grid is left out or widened and lowered to match.
    pub fn grain(&self, grid: &Grid, p: &Params, floor: &Floor, a: usize, age: f64, sediment: f64) -> f64 {
        let from = floor.from[a];
        let Some(first) = self.stretches.get(from[0].0 as usize) else { return 0.0 };
        let d = grid.dir[a];
        let way = |s: &Stretch| s.pole.cross(d).normalize_or_zero(); // it spread this way here
        let (mut sum, mut squares, mut askew) = (0.0, 0.0, 0.0);
        for &(i, w) in from.iter().filter(|f| f.1 > 0.0) {
            let (s, w) = (&self.stretches[i as usize], w as f64);
            sum += w * self.grain_of(s, grid, p, d, age, sediment);
            squares += w * w;
            askew += w * (1.0 - way(s).dot(way(first)).powi_det(2));
        }
        // Where the directions disagree, and on old floor, there is less grain and more plain
        // roughness of about the same height.
        let striped = (1.0 - 2.5 * askew).max(0.0) * (0.45 + 0.55 * (-age / 60.0).exp_det());
        let cell = grid.spacing_rad() * p.radius_m;
        let s_plain = salt(p.seed, STREAM_SEAFLOOR + 4);
        let plain: f64 = [(140_000.0, 1.0), (62_000.0, 0.9), (29_000.0, 0.7)]
            .iter()
            .map(|&(wave, h)| h * smoothstep(1.6 * cell, 3.0 * cell, wave) * fbm(d, s_plain, p.radius_m / wave, 1, 0.5))
            .sum();
        let rough = p.roughness as f64 * bare(sediment) * roughness_m(first.rate);
        striped * sum / squares.sqrt() + (1.0 - striped * striped).sqrt() * rough * 1.5 * plain
    }

    fn grain_of(&self, s: &Stretch, grid: &Grid, p: &Params, d: DVec3, age: f64, sediment: f64) -> f64 {
        let r = p.radius_m;
        let cell = grid.spacing_rad() * r;
        let (along, across) = s.place_wavy(d, p);
        let k = s.segment(along);
        let x = (across - s.segments[k].across) * r; // from the axis, m
        let y = along * r;
        // A bump of this width and height, as the grid can show it.
        let bump = |x: f64, width: f64| {
            let w = width.max(0.9 * cell);
            width / w * bell(x, w)
        };
        let slow = 1.0 - smoothstep(35.0, 85.0, s.rate);

        // Axis: a deep valley on slow ridges, a crest on fast ones.
        let axis = slow * (-650.0 * bump(x, 12_000.0) + 300.0 * bump(x.abs() - 27_000.0, 13_000.0)) + (1.0 - slow) * 350.0 * bump(x, 9_000.0);

        // Transform faults and the fracture zones they turn into: a trough with a raised lip.
        let mut zones = 0.0;
        let patchy = (0.75 + 2.2 * fbm(d, salt(p.seed, STREAM_SEAFLOOR + 6), r / 420_000.0, 2, 0.5)).clamp(0.15, 1.5);
        for (near, seg) in [(k, s.segments[k]), (k + 1, *s.segments.get(k + 1).unwrap_or(&s.segments[k]))] {
            if seg.step_m == 0.0 || (near == k + 1 && near >= s.segments.len()) {
                continue;
            }
            let from = y - seg.from * r;
            let strong = patchy * (seg.step_m / 90_000.0).min(1.0) * (0.35 + 0.65 * (-age / 35.0).exp_det());
            let lip = if (seg.from * 1.0e6) as i64 % 2 == 0 { 1.0 } else { -1.0 };
            zones += strong * (-430.0 * bump(from, 14_000.0) + 330.0 * bump(from - lip * 30_000.0, 15_000.0));
        }

        // Hills and grooves. Coordinates run along and across the flow lines.
        let salt = salt(p.seed, STREAM_SEAFLOOR + 1);
        let side = 1000.0 * s.id as f64 + if x > 0.0 { 500.0 } else { 0.0 };
        let layer = |ly: f64, lx: f64, shift: f64| {
            // Noise needs about 2.5 cells per wave.
            let seen = smoothstep(1.6 * cell, 3.0 * cell, ly.min(lx));
            if seen == 0.0 { 0.0 } else { seen * fbm(DVec3::new(y / ly, x / lx, side + shift), salt, 1.0, 1, 0.5) }
        };
        let hills = layer(260_000.0, 75_000.0, 1.3) + 0.8 * layer(140_000.0, 38_000.0, 2.7) + 0.6 * layer(80_000.0, 21_000.0, 4.1);
        let grooves = 1.3 * layer(120_000.0, 1_100_000.0, 5.9) + 1.9 * layer(SMALL_SEGMENT_M, 700_000.0, 7.3) + 1.2 * layer(31_000.0, 420_000.0, 8.7);
        p.roughness as f64 * bare(sediment) * (roughness_m(s.rate) * (0.75 * hills + grooves) + zones) + axis
    }
}

/// Slow ridges make rougher floor, with the inverse square root of the rate (Malinverno 1991).
fn roughness_m(rate: f64) -> f64 {
    290.0 * (33.0 / rate.clamp(12.0, 120.0)).sqrt()
}

/// How much of the floor's relief sticks out of this much sediment.
fn bare(sediment: f64) -> f64 {
    1.0 / (1.0 + (sediment / 900.0).powi_det(2))
}

/// Seamounts taller than 1 km, away from hotspot tracks (8,458 found by Kim & Wessel 2011).
const SEAMOUNTS: usize = 7_000;

/// Adds bumps to a height field.
struct Stamps<'a> {
    grid: &'a Grid,
    radius_m: f64,
    field: Vec<f32>,
    /// The last bump that visited each node.
    seen: Vec<u32>,
    count: u32,
}

impl Stamps<'_> {
    /// A volcano: height, m, and the distance over which it falls to 1/e, m. One too narrow for
    /// the grid is spread over what the grid can show, at the same volume.
    fn add(&mut self, at: DVec3, height: f64, width: f64) {
        self.count += 1;
        let w = width.max(0.9 * self.grid.spacing_rad() * self.radius_m);
        let height = height * (width / w).powi_det(2);
        let start = self.grid.nearest_node(at) as u32;
        self.seen[start as usize] = self.count;
        let mut found = vec![start];
        while let Some(a) = found.pop() {
            let a = a as usize;
            self.field[a] += (height * bell((self.grid.dir[a] - at).length() * self.radius_m, w)) as f32;
            for &b in self.grid.neighbors(a) {
                let near = (self.grid.dir[b as usize] - at).length() * self.radius_m < 2.6 * w;
                if near && std::mem::replace(&mut self.seen[b as usize], self.count) != self.count {
                    found.push(b);
                }
            }
        }
    }
}

fn deep_sea(crust: &Crust, a: usize) -> bool {
    !crust.cont[a] && crust.edge_m[a] < -300_000.0
}

/// Where hot plumes rise under the deep sea, and the dice for what they build. Finer presets take
/// Normal's: near a coast "deep sea" differs a little from grid to grid.
pub fn hotspots(grid: &Grid, p: &Params, crust: &Crust) -> Vec<(DVec3, u64)> {
    // Random places, not node indices, so they don't move with resolution (s03).
    let mut rng = Rng::new(p.seed, 50);
    let mut out = Vec::new();
    for _ in 0..4 + p.plate_count / 3 {
        let mut place = rng.unit_vec();
        for _ in 0..30 {
            if deep_sea(crust, grid.nearest_node(place)) {
                break;
            }
            place = rng.unit_vec();
        }
        let dice = rng.next_u64();
        if deep_sea(crust, grid.nearest_node(place)) {
            out.push((place, dice));
        }
    }
    out
}

/// Volcanoes on the sea floor, m: hotspot tracks, and seamounts scattered in clusters.
/// `floor_m` is the height of the bare sea floor (negative).
pub fn volcanoes(grid: &Grid, p: &Params, crust: &Crust, pm: &PlateModel, floor_m: &[f32]) -> Vec<f32> {
    let mut stamps = Stamps { grid, radius_m: p.radius_m, field: vec![0.0; grid.n], seen: vec![0; grid.n], count: 0 };
    let deep = |a: usize| deep_sea(crust, a);
    for &(hotspot, dice) in &pm.hotspots {
        let mut rng = Rng::new(dice, 51);
        let start = grid.nearest_node(hotspot);
        // The plate slides over the hotspot, so the track runs back along the plate's motion;
        // once in its life the motion changed (the bend of the Hawaii-Emperor chain).
        let plate = &pm.plates[pm.plate_of[start] as usize];
        let speed = (plate.omega.abs() * p.radius_m / 1.0e6).clamp(0.02, 0.09); // m/yr at most
        let (life, bend_at) = (rng.range(25.0, 85.0), rng.range(20.0, 60.0));
        let old_pole = (plate.euler_pole + 0.9 * rng.unit_vec()).normalize();
        let power = rng.range(0.55, 1.15);
        let (mut at, mut age) = (hotspot, 0.0);
        while age < life {
            let left = 1.0 - age / life;
            let crossways = at.cross(plate.euler_pole).normalize_or_zero();
            let place = (at + (crossways * rng.gauss() + at.cross(crossways) * rng.gauss()) * 28_000.0 / p.radius_m).normalize();
            let height = 5300.0 * power * left.powf_det(0.5) * (0.45 * rng.gauss() - 0.25).exp_det().min(1.25);
            stamps.add(place, height, height * 9.5);
            let step = rng.range(0.5, 1.9); // Myr
            // The hot mantle lifts a broad swell under the young end (Hawaii: 1 km).
            stamps.add(at, 170.0 * step * power * left.powi_det(2), 330_000.0);
            let pole = if age < bend_at { plate.euler_pole * plate.omega.signum() } else { old_pole * plate.omega.signum() };
            at = (at + pole.cross(at) * step * speed * 1.0e6 / p.radius_m).normalize();
            age += step;
        }
    }
    // The rest: in clusters (the west Pacific), and hardly any on young or buried floor.
    let mut rng = Rng::new(p.seed, 52);
    let cluster = salt(p.seed, STREAM_SEAFLOOR + 2);
    for _ in 0..SEAMOUNTS * 3 {
        let (at, dice) = (rng.unit_vec(), rng.f64());
        let height = 900.0 - 650.0 * (1.0 - rng.f64()).ln_det();
        let chance = smoothstep(-0.15, 0.4, fbm(at, cluster, 3.5, 3, 0.5));
        let a = grid.nearest_node(at);
        if deep(a) && dice < chance {
            let height = height.min(0.75 * -(floor_m[a] as f64));
            stamps.add(at, height, height * 7.5);
        }
    }
    stamps.field
}
