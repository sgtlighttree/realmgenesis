//! River courses: the curves rivers are drawn along, and those curves as lines on the terrain
//! (`docs/design/river-lines.md`).
//!
//! Two drawings share the curves, so one can replace the other while zooming without anything
//! moving: the distance field for the far view (`layers::bake_rivers`) and the lines for the
//! near view ([`river_lines`], drawn by `rg_render::rivers`).

use rg_geo::{DetMath, Window};
use crate::World;
use crate::layers::{RIVER_FIELD_BIAS, RIVER_FIELD_SPAN};
use glam::DVec3;
use rg_erosion::RiverSegment;
use rg_terrain::{TerrainSampler, TILE_CELLS};
use std::collections::HashMap;
use std::f64::consts::PI;

/// Straight pieces each reach (node to node) is drawn with.
pub const STEPS: usize = 8;

/// A direction rounded to about 6 m on the ground, so equal nodes compare equal.
fn key(d: DVec3) -> (i64, i64, i64) {
    ((d.x * 1e6).round() as i64, (d.y * 1e6).round() as i64, (d.z * 1e6).round() as i64)
}

/// A value in −1..1 from a node's position (the same in every bake and resolution).
fn wander(d: DVec3, salt: u64) -> f64 {
    let (x, y, z) = key(d);
    let mut v = (x as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (y as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F) ^ (z as u64).wrapping_mul(0x1656_67B1_9E37_79F9) ^ salt;
    v ^= v >> 31;
    v = v.wrapping_mul(0xD6E8_FEB8_6659_FD93);
    v ^= v >> 32;
    (v >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
}

/// Size bonus in px of a 2048-wide image, from the drainage area: 0 at the threshold,
/// 0.5 from a hundred times that.
fn width_of(area_km2: f64) -> f64 {
    (0.25 * (area_km2 / 2.0e4).max(1.0).log10_det()).min(0.5)
}

/// A size bonus (see `width_of`) in texels of a river field `field_width` texels wide. It must
/// stay inside the field's bias.
pub fn bonus_texels(bonus: f64, field_width: u32) -> f64 {
    (bonus * (field_width as f64 / 2048.0)).min(RIVER_FIELD_BIAS - 0.1)
}

/// The size bonus of a river with this much land above it, in the same texels.
pub fn bonus_of(area_km2: f64, field_width: u32) -> f64 {
    bonus_texels(width_of(area_km2), field_width)
}

/// How the river segments connect, and which of them are drawn.
pub struct Courses<'a> {
    rivers: &'a [RiverSegment],
    /// The segment each one flows into.
    next: Vec<Option<usize>>,
    /// The biggest segment flowing into each one.
    donor: Vec<Option<usize>>,
    /// Stubs (a headwater that joins a bigger river within two hops) aren't drawn.
    hidden: Vec<bool>,
    /// Drawn as a straight line: across the edge of a close-up, whose own river starts or ends where
    /// the straight line between the nodes cuts the edge.
    straight: Vec<bool>,
    /// Where each segment is drawn from and to, see [`relaxed`].
    ends: Vec<[DVec3; 2]>,
}

/// How far from its cell a river is drawn at most, in planet radii: 18 km on the Earth. Borders must
/// still find it.
const ASIDE_MOST: f64 = 18.0 / 6371.0;

/// Water on a grid runs in eight directions: long straight pieces, corners and stairs. The nodes move
/// aside to where the river takes them evenly, then all of them a little with a slow noise, so that
/// even a straight piece bends. Rivers side by side move alike and don't meet.
///
/// `fixed`: segments whose ends stay. `up` and `down`: the neighbours along the main stem.
fn relaxed(rivers: &[RiverSegment], down: &[Option<usize>], up: &[Option<usize>], fixed: &[bool]) -> Vec<[DVec3; 2]> {
    /// How far a node may go, in lengths of its reach, and how much less for each one nearer to a
    /// mouth or a spring: there it has to meet a place.
    ///
    /// Measured on seed 50: with 1.8, 0.1 % of the large rivers' bends are corners of over 60° instead of
    /// 9.5 %, and 2 reaches cross another instead of 28.
    const FAR: f64 = 1.8;
    const NEARER: f64 = 0.5;
    const ROUNDS: usize = 24;
    /// Bends of the noise, in lengths of a reach: how long and how far aside.
    const LONG: f64 = 5.0;
    const ASIDE: f64 = 0.8;
    let n = rivers.len();
    let length = |i: usize| rivers[i].from.distance(rivers[i].to);
    // All reaches are about as long as a cell: one size for the noise, or it would tear rivers apart.
    let usual = rivers.iter().map(|s| s.from.distance(s.to)).sum::<f64>() / n.max(1) as f64;
    // Reaches to the mouth, and to the farthest spring that is its main stem's.
    let mut to_mouth = vec![0u32; n];
    let mut to_spring = vec![0u32; n];
    for i in (0..n).filter(|&i| down[i].is_none()) {
        // Upstream from every mouth, side rivers later from where they join.
        let mut at = Some(i);
        let mut hops = 1;
        while let Some(k) = at {
            to_mouth[k] = hops;
            hops += 1;
            at = up[k];
        }
    }
    for i in (0..n).filter(|&i| up[i].is_none()) {
        let mut at = Some(i);
        let mut hops = 0;
        while let Some(k) = at {
            to_spring[k] = to_spring[k].max(hops);
            hops += 1;
            at = down[k].filter(|&d| up[d] == Some(k));
        }
        // A side river: it is as far from a mouth as the river it joins.
        let mut run = vec![i];
        while let Some(d) = down[run[run.len() - 1]] {
            if to_mouth[run[run.len() - 1]] > 0 {
                break;
            }
            run.push(d);
        }
        let last = run[run.len() - 1];
        for (hops, &k) in run.iter().rev().enumerate().skip(1) {
            if to_mouth[k] == 0 {
                to_mouth[k] = to_mouth[last] + hops as u32;
            }
        }
    }
    let mut stays = vec![false; n];
    for i in (0..n).filter(|&i| fixed[i]) {
        stays[i] = true;
        if let Some(d) = down[i] {
            stays[d] = true;
        }
    }
    let most: Vec<f64> = (0..n).map(|i| if stays[i] { 0.0 } else { (NEARER * to_mouth[i].min(to_spring[i]) as f64).min(FAR) * length(i).min(ASIDE_MOST / FAR) }).collect();
    let moved = |i: usize, to: DVec3| {
        let by = to - rivers[i].from;
        (rivers[i].from + by * (most[i] / by.length().max(1e-12)).min(1.0)).normalize()
    };
    let mut at: Vec<DVec3> = rivers.iter().map(|s| s.from).collect();
    let end = |i: usize, at: &[DVec3]| down[i].map_or(rivers[i].to, |d| at[d]);
    for _ in 0..ROUNDS {
        at = (0..n).map(|i| up[i].map_or(at[i], |u| moved(i, 0.5 * at[i] + 0.25 * (at[u] + end(i, &at))))).collect();
    }
    let slow = |d: DVec3, salt: u32| rg_noise::gradient3(d / (LONG * usual), salt) + 0.5 * rg_noise::gradient3(d / (0.45 * LONG * usual), salt + 7);
    let bent = |i: usize| moved(i, at[i] + DVec3::new(slow(at[i], 0x51D0), slow(at[i], 0x51D1), slow(at[i], 0x51D2)) * (ASIDE * most[i].min(usual)));
    let at: Vec<DVec3> = (0..n).map(bent).collect();
    (0..n).map(|i| [at[i], end(i, &at)]).collect()
}

impl<'a> Courses<'a> {
    pub fn new(rivers: &'a [RiverSegment], windows: &[Window]) -> Self {
        let by_from: HashMap<_, usize> = rivers.iter().enumerate().map(|(i, s)| (key(s.from), i)).collect();
        let next: Vec<Option<usize>> = rivers.iter().map(|s| by_from.get(&key(s.to)).copied()).collect();
        // Per segment: how many drawn segments flow into it, and the biggest of them.
        let mut inflow = vec![0u32; rivers.len()];
        let mut donor: Vec<Option<usize>> = vec![None; rivers.len()];
        for (i, s) in rivers.iter().enumerate() {
            if let Some(j) = next[i] {
                inflow[j] += 1;
                if donor[j].is_none_or(|d| rivers[d].area_km2 < s.area_km2) {
                    donor[j] = Some(i);
                }
            }
        }
        // Stubs: from a source, at most two hops before joining another river.
        let mut hidden = vec![false; rivers.len()];
        for i in (0..rivers.len()).filter(|&i| inflow[i] == 0) {
            let mut run = vec![i];
            let mut k = i;
            let mut joins = false;
            while let Some(j) = next[k] {
                if inflow[j] > 1 {
                    joins = true;
                    break;
                }
                run.push(j);
                k = j;
                if run.len() > 2 {
                    break;
                }
            }
            if joins && run.len() <= 2 {
                for k in run {
                    hidden[k] = true;
                }
            }
        }
        let inside = |w: &Window, d: DVec3| w.place(d).is_some_and(|at| w.contains(at));
        let straight: Vec<bool> = rivers.iter().map(|s| windows.iter().any(|w| inside(w, s.from) != inside(w, s.to))).collect();
        let ends = relaxed(rivers, &next, &donor, &straight);
        Self { rivers, next, donor, hidden, straight, ends }
    }

    /// The segments that are drawn, in order.
    pub fn drawn(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.rivers.len()).filter(|&i| !self.hidden[i])
    }

    /// The biggest segment flowing into `i`, drawn or not.
    pub fn donor(&self, i: usize) -> Option<usize> {
        self.donor[i]
    }

    /// The segment `i` flows into.
    pub fn next(&self, i: usize) -> Option<usize> {
        self.next[i]
    }

    /// The biggest drawn segment flowing into `i`.
    pub fn drawn_donor(&self, i: usize) -> Option<usize> {
        self.donor[i].filter(|&d| !self.hidden[d])
    }

    /// The river from the first point of `line` down to its last one, which are the towns there.
    /// `None` if no drawn river goes that way.
    fn follow(&self, line: &[DVec3], radius_km: f64) -> Option<Vec<DVec3>> {
        /// How far the drawn river may be from a town at it, and from the line. A cell of Normal is
        /// 31 km wide.
        const BESIDE_KM: f64 = 25.0;
        const ASTRAY_KM: f64 = 50.0;
        const ARM: f32 = 0.25;
        let (first, last) = (line[0], line[line.len() - 1]);
        let far = |p: DVec3, q: DVec3| p.distance(q) * radius_km;
        // Of the rivers beside the town the largest, from the point nearest to the town on. That may
        // be on an arm of it, if the arm isn't much smaller.
        let mut beside: Vec<usize> = self.drawn().filter(|&i| far(self.ends[i][0], first) < BESIDE_KM).collect();
        let area = |i: usize| self.rivers[i].area_km2;
        let largest = beside.iter().copied().max_by(|&i, &j| area(i).total_cmp(&area(j)).then(j.cmp(&i)))?;
        beside.retain(|&i| area(i) >= ARM * area(largest));
        beside.sort_by(|&i, &j| far(self.ends[i][0], first).total_cmp(&far(self.ends[j][0], first)));
        let leads_there = |i: usize| std::iter::successors(Some(i), |&k| self.next[k]).take_while(|&k| area(k) <= area(largest)).any(|k| k == largest);
        let start = beside.into_iter().find(|&i| leads_there(i))?;
        let mut way: Vec<DVec3> = Vec::new();
        let mut at = Some(start);
        // The nearest it has come to the other town, and where.
        let mut best = (BESIDE_KM, None);
        while let Some(i) = at {
            let here = self.ends[i][0];
            if line.iter().all(|&p| far(p, here) > ASTRAY_KM) {
                break;
            }
            let reach = self.reach(i);
            for k in 0..STEPS {
                way.push(reach.at(k as f64 / STEPS as f64));
                let off = far(way[way.len() - 1], last);
                if off < best.0 {
                    best = (off, Some(way.len()));
                }
            }
            at = self.next[i];
        }
        way.truncate(best.1?);
        // From the point nearest to the first town on.
        let near = |k: &usize| far(way[*k], first);
        let from = (0..way.len()).min_by(|p, q| near(p).total_cmp(&near(q)))?;
        let mut out = vec![first];
        out.extend(&way[from..]);
        out.push(last);
        Some(out)
    }

    /// The curve of segment `i`.
    pub fn reach(&self, i: usize) -> Reach {
        let s = &self.rivers[i];
        let [p1, p2] = self.ends[i];
        let chord = p2 - p1;
        let w1 = width_of(s.area_km2 as f64);
        Reach {
            // Neighbours along the main stem give the spline its direction at each end.
            p0: self.drawn_donor(i).map_or(p1 - (p2 - p1), |d| self.ends[d][0]),
            p1,
            p2,
            p3: self.next[i].map_or(p2 + (p2 - p1), |j| self.ends[j][1]),
            straight: self.straight[i],
            side: p1.cross(chord).normalize_or_zero() * chord.length(),
            wander: (wander(s.from, 1), wander(s.from, 2)),
            w1,
            w2: self.next[i].map_or(w1, |j| width_of(self.rivers[j].area_km2 as f64)),
        }
    }
}

/// One reach (node to node) as a curve: a Catmull-Rom spline through the nodes, plus a small
/// sideways wander keyed to the node's position.
pub struct Reach {
    p0: DVec3,
    p1: DVec3,
    p2: DVec3,
    p3: DVec3,
    side: DVec3,
    wander: (f64, f64),
    w1: f64,
    w2: f64,
    straight: bool,
}

impl Reach {
    /// The point at `t` (0 = upstream node, 1 = downstream node), a unit direction.
    pub fn at(&self, t: f64) -> DVec3 {
        let (p0, p1, p2, p3) = (self.p0, self.p1, self.p2, self.p3);
        if self.straight {
            return (p1 + (p2 - p1) * t).normalize();
        }
        let (t2, t3) = (t * t, t * t * t);
        let c = 0.5 * ((2.0 * p1) + (p2 - p0) * t + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * t2 + (3.0 * p1 - p0 - 3.0 * p2 + p3) * t3);
        // Sideways wander, zero (and flat) at both nodes so reaches join smoothly.
        let (sp, s2p) = ((PI * t).sin_det(), (2.0 * PI * t).sin_det());
        (c + self.side * (0.14 * self.wander.0 * sp * sp + 0.09 * self.wander.1 * s2p * sp)).normalize()
    }

    /// Size bonus at `t`, in px of a 2048-wide image (see [`bonus_texels`]).
    pub fn bonus(&self, t: f64) -> f64 {
        self.w1 + (self.w2 - self.w1) * t
    }
}

/// One point of a river line.
#[derive(Clone, Copy, Debug)]
pub struct LinePoint {
    /// Unit direction from the planet's centre.
    pub dir: DVec3,
    /// Height of the terrain mesh there, metres above sea level (≥ 0).
    pub height_m: f64,
    /// Half-width added to the thinnest line, in river-field texels.
    pub bonus: f64,
}

/// The boats' ways along the rivers as they are drawn, one for each of `routes.sea` that is on a river
/// and can be followed. The stored line only passes the same towns: it was laid on Normal's ground
/// and rounds the bends its own way.
pub fn boat_lines(world: &World) -> Vec<Option<Vec<DVec3>>> {
    let (Some(a), Some(hy)) = (&world.alive, &world.hydrology) else { return Vec::new() };
    let courses = Courses::new(&hy.rivers, &crate::close_up::windows(world));
    let km = world.params.tectonics.radius_m / 1000.0;
    let finer: Vec<_> = world.close_ups.iter().map(|c| c.waterways()).collect();
    // In a close-up it is the close-up's own river.
    let way = |line: &[DVec3]| Some(finer.iter().fold(courses.follow(line, km)?, |way, w| w.refine(way)));
    a.routes.sea.iter().map(|s| if s.river { way(&s.line) } else { None }).collect()
}

/// Every drawn river as lines on the terrain, about one per reach. The first and last point of
/// each line are **guides**: they only say which way the neighbouring reach runs, so the
/// renderer can line up the joints. Lines end at the coast.
///
/// `tile_level` is the finest terrain tile level the app draws, `field_width` the width of the
/// river field the lines take over from, `windows` where the world's close-ups are.
pub fn river_lines(rivers: &[RiverSegment], windows: &[Window], surface: &TerrainSampler, tile_level: u8, field_width: u32) -> Vec<Vec<LinePoint>> {
    let courses = Courses::new(rivers, windows);
    let mut lines = Vec::new();
    for i in courses.drawn() {
        let reach = courses.reach(i);
        let point = |dir: DVec3, t: f64| LinePoint {
            dir,
            height_m: mesh_height(surface, tile_level, dir),
            bonus: bonus_texels(reach.bonus(t), field_width),
        };
        let step = 1.0 / STEPS as f64;
        for (t0, t1) in land_spans(&reach, surface) {
            // The guides: the neighbouring reach's nearest point, or this curve carried on.
            let before = match courses.drawn_donor(i) {
                Some(d) if t0 == 0.0 => courses.reach(d).at(1.0 - step),
                _ => reach.at(t0 - step),
            };
            let after = match courses.next[i] {
                Some(j) if t1 == 1.0 => courses.reach(j).at(step),
                _ => reach.at(t1 + step),
            };
            let mut line = vec![point(before, t0), point(reach.at(t0), t0)];
            for k in 1..STEPS {
                let t = k as f64 * step;
                if t > t0 && t < t1 {
                    line.push(point(reach.at(t), t));
                }
            }
            line.push(point(reach.at(t1), t1));
            line.push(point(after, t1));
            lines.push(line);
        }
    }
    lines
}

/// The parts of a reach that are on land, as ranges of `t`. The last hop of a river ends at a
/// node in the sea, up to a cell offshore, and its line must stop at the shore.
pub(crate) fn land_spans(reach: &Reach, surface: &TerrainSampler) -> Vec<(f64, f64)> {
    let is_land = |t: f64| surface.macro_height(reach.at(t)) > 0.0;
    // Where the shore is between two points, one on land and one at sea.
    let shore = |mut land: f64, mut sea: f64| {
        for _ in 0..12 {
            let mid = 0.5 * (land + sea);
            if is_land(mid) { land = mid } else { sea = mid }
        }
        land
    };
    let mut spans = Vec::new();
    let mut start = is_land(0.0).then_some(0.0);
    for k in 1..=STEPS {
        let (a, b) = ((k - 1) as f64 / STEPS as f64, k as f64 / STEPS as f64);
        match (start, is_land(b)) {
            (Some(s), false) => {
                let end = shore(a, b);
                if end > s {
                    spans.push((s, end));
                }
                start = None;
            }
            (None, true) => start = Some(shore(b, a)),
            _ => {}
        }
    }
    if let Some(s) = start {
        spans.push((s, 1.0));
    }
    spans
}

/// Height of the **terrain mesh** at `dir`, for tiles of the given level, metres (≥ 0: the
/// shader draws the sea at sea level). The mesh is flat triangles between its vertices, so it
/// bridges valley floors: a line at the true valley height would sink under it.
pub fn mesh_height(surface: &TerrainSampler, tile_level: u8, dir: DVec3) -> f64 {
    let n = (TILE_CELLS as u64) << tile_level; // cells along a cube-face edge
    let (face, u, v) = rg_geo::CubeFace::from_dir(dir);
    let (x, y) = ((u + 1.0) * 0.5 * n as f64, (v + 1.0) * 0.5 * n as f64);
    let (i, j) = ((x.floor().max(0.0) as u64).min(n - 1), (y.floor().max(0.0) as u64).min(n - 1));
    let (fx, fy) = (x - i as f64, y - j as f64);
    let corner = |di: u64, dj: u64| {
        let along = |k: u64| k as f64 / n as f64 * 2.0 - 1.0;
        surface.macro_height(face.uv_to_dir(along(i + di), along(j + dj))).max(0.0)
    };
    let (a, d) = (corner(0, 0), corner(1, 1));
    // The two triangles of a cell share the a–d diagonal (`rg_terrain::tile_indices`).
    if fx >= fy {
        let b = corner(1, 0);
        a + (b - a) * fx + (d - b) * fy
    } else {
        let c = corner(0, 1);
        a + (c - a) * fy + (d - c) * fx
    }
}

/// How far the field reaches from a centre line, texels.
pub(crate) const FIELD_REACH: f64 = RIVER_FIELD_SPAN - RIVER_FIELD_BIAS;

#[cfg(test)]
mod tests {
    use super::*;
    use rg_geo::{CubeFace, CubeField};
    use rg_terrain::TileGenerator;
    use std::sync::Arc;

    fn at(lat: f64, lon: f64) -> DVec3 {
        crate::layers::dir(lat.to_radians(), lon.to_radians())
    }

    /// Land east of 0° longitude, sea west of it.
    fn surface() -> TerrainSampler {
        let f = CubeField::from_fn(64, |d| (d.y * 3000.0 + 400.0 * (d.z * 40.0).sin_det() * d.y) as f32);
        TerrainSampler::new(Arc::new(f), 6_371_000.0)
    }

    /// A river of ten hops flowing west along 10° N, ending in the sea at 1.5° W.
    fn river() -> Vec<RiverSegment> {
        let node = |k: usize| at(10.0 + 0.2 * (k as f64 * 1.7).sin_det(), 8.5 - k as f64);
        (0..10).map(|k| RiverSegment { from: node(k), to: node(k + 1), area_km2: 2.5e4 * (k + 1) as f32 }).collect()
    }

    #[test]
    fn mesh_height_matches_the_tiles() {
        let s = surface();
        let level = 3;
        let tile = TileGenerator { sampler: s.clone(), planet_level: level }.generate(rg_geo::TileId { face: CubeFace::PosY, level, x: 2, y: 5 });
        let n = TILE_CELLS as usize + 1;
        let vertex = |k: usize| (DVec3::from(tile.positions[k].map(f64::from)) + tile.center, tile.heights[k].max(0.0) as f64);
        for (i, j) in [(0, 0), (10, 3), (40, 63), (63, 20)] {
            // On a vertex, on the diagonal, and in the middle of the lower triangle.
            let [a, b, d] = [j * n + i, j * n + i + 1, (j + 1) * n + i + 1].map(vertex);
            for w in [[1.0, 0.0, 0.0], [0.5, 0.0, 0.5], [0.4, 0.3, 0.3]] {
                let dir = (a.0 * w[0] + b.0 * w[1] + d.0 * w[2]).normalize();
                let h = a.1 * w[0] + b.1 * w[1] + d.1 * w[2];
                assert!((mesh_height(&s, level, dir) - h).abs() < 1.0, "{} vs {h}", mesh_height(&s, level, dir));
            }
        }
    }

    #[test]
    fn lines_stop_at_the_shore_and_join_up() {
        let s = surface();
        let rivers = river();
        let lines = river_lines(&rivers, &[], &s, 3, 8192);
        // The hops that start on land have a line, and the last of them reaches the sea. The coast
        // bends, so it is somewhere near 0°.
        let on_land = rivers.iter().take_while(|r| s.land_share(r.from) > 0.0).count();
        assert!((7..=9).contains(&on_land) && rivers[on_land..].iter().all(|r| s.land_share(r.from) < 0.0));
        assert_eq!(lines.len(), on_land);
        for l in &lines {
            for p in &l[1..l.len() - 1] {
                assert!(s.macro_height(p.dir) > 0.0, "a drawn point is at sea");
            }
        }
        let last = lines.last().unwrap();
        let (mouth, beyond) = (last[last.len() - 2].dir, last[last.len() - 1].dir);
        // 0.05° further on it is sea.
        let further = (mouth + (beyond - mouth).normalize() * 0.05f64.to_radians()).normalize();
        assert!(s.land_share(mouth) > 0.0 && s.land_share(further) < 0.0, "the line ends at the shore");
        // At a joint both lines see the same three points, so their corners coincide.
        for w in lines.windows(2) {
            let (a, b) = (&w[0], &w[1]);
            let e = a.len();
            assert!((a[e - 3].dir - b[0].dir).length() < 1e-12);
            assert!((a[e - 2].dir - b[1].dir).length() < 1e-12);
            // (The shore cuts the last line short, so its next point is nearer.)
            if b.len() == STEPS + 3 {
                assert!((a[e - 1].dir - b[2].dir).length() < 1e-12);
            }
        }
    }

    #[test]
    fn lines_run_along_the_field() {
        // Every line point lies on the centre line of the distance field.
        let (w, h) = (8192u32, 4096u32);
        let rivers = river();
        let field = crate::layers::bake_rivers(w, h, &rivers, &[]);
        for l in river_lines(&rivers, &[], &surface(), 3, w) {
            for p in &l[1..l.len() - 1] {
                let x = (p.dir.y.atan2_det(p.dir.x) + PI) / (2.0 * PI) * w as f64;
                let y = (PI / 2.0 - p.dir.z.asin_det()) / PI * h as f64;
                let v = field[(y as u32 * w + x as u32) as usize] as f64 / 255.0 * RIVER_FIELD_SPAN - RIVER_FIELD_BIAS;
                // Up to half a texel's diagonal from the texel centre, plus the 8-bit rounding.
                assert!(v + p.bonus < 0.75, "{} texels off the centre line", v + p.bonus);
            }
        }
    }

    #[test]
    fn a_boat_follows_the_bends_of_its_river() {
        // A river down to the south with a bend, and a line that cuts it.
        let at = |x: f64, y: f64| crate::layers::dir(y / 100.0, x / 100.0);
        let nodes = [(0.0, 3.0), (0.0, 2.5), (0.4, 2.2), (0.5, 1.7), (0.1, 1.4), (0.0, 1.0), (0.0, 0.5)].map(|(x, y)| at(x, y));
        let rivers: Vec<RiverSegment> = nodes.windows(2).map(|n| RiverSegment { from: n[0], to: n[1], area_km2: 3e5 }).collect();
        let courses = Courses::new(&rivers, &[]);
        let line = [at(0.05, 2.52), at(0.2, 1.8), at(-0.05, 1.0)];
        let way = courses.follow(&line, 6371.0).unwrap();
        assert_eq!((way[0], way[way.len() - 1]), (line[0], line[2]));
        let to_river = |d: DVec3| courses.drawn().flat_map(|i| (0..=STEPS).map(move |k| (i, k))).map(|(i, k)| courses.reach(i).at(k as f64 / STEPS as f64).distance(d)).fold(f64::INFINITY, f64::min);
        assert!(way[1..way.len() - 1].iter().all(|&d| to_river(d) < 1e-9));
        assert!(way.iter().any(|d| d.distance(courses.ends[3][0]) < 1e-9), "it goes round the bend");
        assert!(way.windows(2).all(|p| p[1].z < p[0].z + 2e-3), "and never back up");
        // With nodes close together it still starts at the town, not at the lowest node beside it.
        let many: Vec<DVec3> = (0..=40).map(|k| at(0.0, 3.0 - 0.05 * k as f64)).collect();
        let rivers: Vec<RiverSegment> = many.windows(2).enumerate().map(|(k, n)| RiverSegment { from: n[0], to: n[1], area_km2: 3e5 + k as f32 }).collect();
        let way = Courses::new(&rivers, &[]).follow(&[at(0.01, 2.8), at(0.01, 1.5)], 6371.0).unwrap();
        assert!(way[0].distance(way[1]) * 6371.0 < 5.0, "{} km", way[0].distance(way[1]) * 6371.0);
        // Nobody follows a river that goes elsewhere.
        assert!(courses.follow(&[at(0.0, 2.5), at(3.0, 2.5)], 6371.0).is_none());
    }
}
