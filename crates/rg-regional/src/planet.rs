//! The committed planet as a window sees it: its displayed surface, its river tree, and the
//! rock and uplift under it.

use rg_geo::DetMath;
use crate::ice::IceAge;
use rg_geo::Window;
use glam::DVec3;
use rg_erosion::glacial::{ice_flux, ice_share, IceShape, Snowfall};
use rg_erosion::refine_aged::{AgedLand, BAND_K, BAND_M, BAND_UPLIFT, PATCH_K};
use rg_erosion::transient::{corners, hilltop_yr, plain_fall, river_law, Walk};
use rg_erosion::{lithology, ErosionParams};
use rg_geo::{CubeFace, CubeField};
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{fbm, smoothstep};
use rg_terrain::TerrainSampler;
use std::collections::BTreeMap;
use std::sync::Arc;

/// What a bake reads. The first four fields are committed with the world.
#[derive(Clone)]
pub struct PlanetInput<'a> {
    pub radius_m: f64,
    /// Committed heights, m (what the globe shows; land above 0).
    pub height_m: &'a CubeField<f32>,
    pub drainage_km2: &'a CubeField<f32>,
    pub flow_dir: &'a CubeField<[f32; 3]>,
    pub lake_depth_m: &'a CubeField<f32>,
    /// Above 0 in the cells the globe shows as lake (`rg_terrain::lake_share` has the shores).
    pub lakes: CubeField<f32>,
    /// Runoff relative to the land mean, as erosion used it.
    pub runoff: Option<&'a CubeField<f32>>,
    /// How the crust moved, from the planet's Normal stage.
    pub history: &'a AgedLand,
    pub erosion: &'a ErosionParams,
    /// Glaciers in the valleys; None = rivers only.
    pub ice: Option<IceAge<'a>>,
    /// The fjords the globe shows, as lines. A window has them at the same places.
    pub fjords: Vec<Vec<FjordBed>>,
}

/// One point along a fjord.
#[derive(Clone, Copy, Debug)]
pub struct FjordBed {
    pub dir: DVec3,
    /// Half the width of the water and its depth in the middle, m.
    pub half_m: f64,
    pub depth_m: f64,
}

/// Height above the snow line where all rain stays as ice, m, and how much faster ice melts below
/// it than it gathers above.
pub const FULL_ICE_M: f64 = 500.0;
pub const MELT_RATIO: f64 = 1.5;

/// The input, prepared once for any number of windows.
pub struct Planet<'a> {
    pub input: PlanetInput<'a>,
    pub surface: TerrainSampler,
    /// The grid of the committed rivers.
    pub rivers: Grid,
    /// The grid of the history, and ln(rock erodibility / K) on it.
    coarse: Grid,
    ln_rock: Vec<f64>,
    /// The history knows nothing of the sea. There it goes on as on the nearest land: the node to
    /// read, and whether that is land itself or right beside it.
    land_of: Vec<(u32, bool)>,
}

/// For every node the nearest land node, found ring by ring from the coasts out, and whether it is at
/// most one step away. All of a planet without land reads itself, from far.
fn nearest_land(grid: &Grid, ocean: &[bool]) -> Vec<(u32, bool)> {
    let mut of: Vec<Option<u32>> = (0..ocean.len()).map(|a| (!ocean[a]).then_some(a as u32)).collect();
    let mut close: Vec<bool> = ocean.iter().map(|o| !o).collect();
    let mut bare: Vec<usize> = (0..ocean.len()).filter(|&a| ocean[a]).collect();
    let mut ring = 0;
    loop {
        let far = |a: usize, b: u32| grid.dir[a].distance_squared(grid.dir[b as usize]);
        let nearest = |&a: &usize| {
            let around = grid.neighbors(a).iter().filter_map(|&b| of[b as usize]);
            around.min_by(|&b, &c| far(a, b).total_cmp(&far(a, c)).then(b.cmp(&c))).map(|b| (a, b))
        };
        let found: Vec<(usize, u32)> = bare.iter().filter_map(nearest).collect();
        if found.is_empty() {
            break;
        }
        for (a, b) in found {
            (of[a], close[a]) = (Some(b), ring == 0);
        }
        bare.retain(|&a| of[a].is_none());
        ring += 1;
    }
    of.iter().zip(close).enumerate().map(|(a, (b, close))| (b.unwrap_or(a as u32), close)).collect()
}

/// A committed river link that crosses the window's edge.
#[derive(Clone, Copy, Debug)]
pub struct Crossing {
    /// The edge node of the window where it crosses.
    pub at: usize,
    pub drainage_m2: f64,
    /// The committed node the river comes from.
    pub from: usize,
    /// Leaving: the committed node the river flows to next. Entering: None.
    pub to: Option<usize>,
}

impl<'a> Planet<'a> {
    pub fn new(input: PlanetInput<'a>) -> Self {
        assert_eq!(input.drainage_km2.res, input.flow_dir.res, "drainage and flow directions belong to one river grid");
        let p = input.erosion;
        let coarse = Grid::new(input.history.res);
        let rock = lithology(&coarse, input.radius_m, &ErosionParams { k: 1.0, ..p.clone() });
        Self {
            surface: TerrainSampler::new(Arc::new(input.height_m.clone()), input.radius_m),
            rivers: Grid::new(input.flow_dir.res),
            ln_rock: rock.iter().map(|k| k.ln_det()).collect(),
            land_of: nearest_land(&coarse, &input.history.ocean),
            coarse,
            input,
        }
    }

    /// Size of a cell of the committed heights, m.
    pub fn cell_m(&self) -> f64 {
        std::f64::consts::FRAC_PI_2 * self.input.radius_m / self.input.height_m.res as f64
    }

    /// Runoff relative to the land mean, limited as in `refine_aged`.
    pub fn runoff(&self, dir: DVec3) -> f64 {
        self.input.runoff.map_or(1.0, |r| r.sample(dir).clamp(0.02, 6.0) as f64)
    }

    /// The four history nodes around `dir`, each on land or the nearest to it, and their shares; and how
    /// much of a coast or land this is: 1 there, 0 on an island far out, too small for the history's grid.
    ///
    /// Sea nodes were left out here once. The rest then changed from one cell to the next all at
    /// once, which showed as straight creases along coasts.
    fn around(&self, dir: DVec3) -> ([usize; 4], [f64; 4], f64) {
        let (at, [x, y]) = corners(&self.coarse, dir);
        let (x, y) = (x as f64, y as f64);
        let w = [(1.0 - x) * (1.0 - y), x * (1.0 - y), (1.0 - x) * y, x * y];
        let near = (0..4).map(|k| if self.land_of[at[k] as usize].1 { w[k] } else { 0.0 }).sum();
        (at.map(|a| self.land_of[a as usize].0 as usize), w, near)
    }

    /// `out_there`: the value on an island far out.
    fn read(&self, dir: DVec3, out_there: f64, f: impl Fn(usize) -> f64) -> f64 {
        let (at, w, near) = self.around(dir);
        near * (0..4).map(|k| w[k] * f(at[k])).sum::<f64>() + (1.0 - near) * out_there
    }

    /// Hard (+) and soft (−) rock bands along mountain belts, −1..1. The same bands as
    /// `refine_aged` draws at the fine presets.
    /// `[strength, place]` in young mountain belts, then in old ones (`History::grain`).
    pub fn grain(&self, dir: DVec3) -> [f64; 4] {
        let (at, w, near) = self.around(dir);
        // The places go on out to sea, only the strengths end.
        std::array::from_fn(|k| (0..4).map(|q| w[q] * self.input.history.grain[at[q]][k] as f64).sum::<f64>() * if k % 2 == 0 { near } else { 1.0 })
    }

    pub fn band(&self, dir: DVec3) -> f64 {
        let r = self.input.radius_m;
        let g = self.grain(dir);
        let one = |place: f64, k: u32| {
            let s = salt(self.input.erosion.seed, 74).wrapping_add(k);
            let wander = 90_000.0 * fbm(dir, s.wrapping_add(50), r / 260_000.0, 3, 0.55);
            let q = dir * (r / 160_000.0) + DVec3::splat((place + wander) / BAND_M / 3f64.sqrt());
            let strong = smoothstep(-0.25, 0.25, fbm(dir, s.wrapping_add(60), r / 350_000.0, 2, 0.5));
            (1.8 * fbm(q, s, 1.0, 3, 0.5)).clamp(-1.0, 1.0) * (0.35 + 0.65 * strong)
        };
        smoothstep(0.05, 0.5, g[0]) * one(g[1], 0) + smoothstep(0.1, 0.7, g[2]) * one(g[3], 7)
    }

    /// Erodibility, with patches of harder and softer rock down to `finest_m`, and the river
    /// exponent m that goes with it.
    pub fn erodibility(&self, dir: DVec3, band: f64, finest_m: f64) -> (f64, f64) {
        let soft = self.read(dir, 1.0, |a| self.input.history.softness[a] as f64);
        let patch = roughness(dir, self.input.radius_m, 80_000.0, finest_m, salt(self.input.erosion.seed, 75));
        // Rock varies over hundreds of km: between two sea nodes the plain average will do.
        let (at, [x, y]) = corners(&self.coarse, dir);
        let l = at.map(|a| self.ln_rock[a as usize]);
        let (x, y) = (x as f64, y as f64);
        let ln_rock = (l[0] * (1.0 - x) + l[1] * x) * (1.0 - y) + (l[2] * (1.0 - x) + l[3] * x) * y;
        let ages = &self.input.erosion.ages;
        let (k, m) = river_law(ages.k * soft * (ln_rock + PATCH_K * patch - BAND_K * band).exp_det(), soft, ages);
        (k * self.ice_speed(dir), m)
    }

    /// How many times faster than rivers alone glaciers made erosion here (part of the above).
    pub fn ice_speed(&self, dir: DVec3) -> f64 {
        self.read(dir, 1.0, |a| self.input.history.ice_speed[a] as f64)
    }

    /// Uplift in each epoch, m/yr. `ground_m`: the committed height, for islands of their own.
    pub fn uplift(&self, dir: DVec3, band: f64, ground_m: f64, out: &mut [f64]) {
        let h = self.input.history;
        let epochs = h.edges_yr.len() - 1;
        let (at, w, near) = self.around(dir);
        out.fill(0.0);
        for q in 0..4 {
            for (o, &u) in out.iter_mut().zip(&h.uplift[at[q] * epochs..]) {
                *o += w[q] * u as f64;
            }
        }
        let fold = 1.0 + BAND_UPLIFT * band;
        for (o, e) in out.iter_mut().zip(h.edges_yr.windows(2)) {
            // As in `history`, an island far out rose over the last 20 Myr.
            let island = if e[1] <= 20.0e6 { ground_m.max(0.0) / 20.0e6 } else { 0.0 };
            *o = near * *o * if *o > 0.0 { fold } else { 1.0 } + (1.0 - near) * island;
        }
    }

    pub fn start_m(&self, dir: DVec3) -> f64 {
        self.read(dir, 0.0, |a| self.input.history.start_m[a] as f64)
    }

    /// How late the sea's rivers reached this ground, years.
    pub fn late_yr(&self, dir: DVec3) -> f64 {
        self.read(dir, 0.0, |a| self.input.history.late_yr[a] as f64)
    }

    // --- The committed rivers -------------------------------------------------------------

    fn river<T: Copy>(&self, f: &CubeField<T>, a: usize) -> T {
        f.data[self.rivers.node_sample[a] as usize]
    }

    pub fn drainage_m2(&self, a: usize) -> f64 {
        self.river(self.input.drainage_km2, a) as f64 * 1.0e6
    }

    /// Committed height at a river node, m.
    pub fn height(&self, a: usize) -> f64 {
        self.surface.macro_h.sample(self.rivers.dir[a]) as f64
    }

    pub fn is_sea(&self, a: usize) -> bool {
        self.height(a) <= 0.0
    }

    pub fn lake_depth(&self, a: usize) -> f64 {
        self.river(self.input.lake_depth_m, a) as f64
    }

    /// The node this river node flows to; None at sea and where water ends (closed lakes).
    pub fn receiver(&self, a: usize) -> Option<usize> {
        let flow = glam::Vec3::from(self.river(self.input.flow_dir, a)).as_dvec3();
        if self.is_sea(a) || flow.length_squared() < 0.25 {
            return None;
        }
        // The committed direction points exactly at one neighbour.
        let here = self.rivers.dir[a];
        let towards = |b: u32| {
            let d = self.rivers.dir[b as usize] - here;
            (d - here * d.dot(here)).normalize_or_zero().dot(flow)
        };
        self.rivers.neighbors(a).iter().copied().max_by(|&b, &c| towards(b).total_cmp(&towards(c))).map(|b| b as usize)
    }

    /// Ice that a committed river's glacier brings to `to` in an average ice age, m²
    /// (`glacial::ice_flux`). `a`: the last river node before.
    pub fn ice_m2(&self, a: usize, to: DVec3, age: &IceAge) -> f64 {
        let mut nodes = vec![a];
        let mut receiver = vec![0u32];
        let mut k = 0;
        while k < nodes.len() {
            for &b in self.rivers.neighbors(nodes[k]) {
                if self.receiver(b as usize) == Some(nodes[k]) {
                    nodes.push(b as usize);
                    receiver.push(k as u32);
                }
            }
            k += 1;
        }
        let r = self.input.radius_m;
        let dir = |k: usize| self.rivers.dir[nodes[k]];
        let share: Vec<f64> = nodes.iter().map(|&b| ice_share(self.height(b), age.snow_line_m.sample(self.rivers.dir[b]) as f64, FULL_ICE_M)).collect();
        if share.iter().all(|&s| s <= 0.0) {
            return 0.0;
        }
        ice_flux(
            &Snowfall {
                receiver: &receiver,
                order: &(0..nodes.len() as u32).collect::<Vec<_>>(),
                length_m: &(0..nodes.len()).map(|k| (dir(k) - if k == 0 { to } else { dir(receiver[k] as usize) }).length() * r).collect::<Vec<_>>(),
                cell_m2: &nodes.iter().map(|&b| self.rivers.weight[b] as f64 * 4.0 * std::f64::consts::PI * r * r).collect::<Vec<_>>(),
                rain: &(0..nodes.len()).map(|k| self.runoff(dir(k))).collect::<Vec<_>>(),
                share: &share,
                melt_ratio: MELT_RATIO,
            },
            &IceShape::default(),
        )[0]
    }

    /// River nodes inside the window or within `margin_m` of it, in node order.
    pub fn nodes_near(&self, w: &Window, margin_m: f64) -> Vec<usize> {
        // Only cells of the faces that can touch the window's circle are visited.
        let reach = ((w.size_m * std::f64::consts::FRAC_1_SQRT_2 + margin_m) / w.radius_m).min(1.5);
        let res = self.rivers.res;
        let probe = CubeField::<u8> { res, data: Vec::new() };
        let margin = margin_m / w.cell_m();
        let last = (w.n - 1) as f64 + margin;
        let mut found = Vec::new();
        for face in CubeFace::ALL {
            for j in 0..=res {
                for i in 0..=res {
                    let a = self.rivers.sample_node[probe.index(face, i, j)] as usize;
                    let d = self.rivers.dir[a];
                    if (d - w.centre).length() > reach {
                        continue;
                    }
                    if w.place(d).is_some_and(|(x, y)| x >= -margin && y >= -margin && x <= last && y <= last) {
                        found.push(a);
                    }
                }
            }
        }
        found.sort_unstable();
        found.dedup(); // nodes on cube edges belong to two faces
        found
    }

    /// Where rivers enter and leave the window. One that only cuts a corner outside, and comes back
    /// within a cell or so, stays inside with its water: a mouth there would swallow the river it
    /// comes back with, which can be a hundred times bigger.
    pub fn crossings(&self, w: &Window, near: &[usize]) -> Vec<Crossing> {
        let mut all = self.links_over_the_edge(w, near);
        let place = |c: &Crossing| w.dir((c.at % w.n) as f64, (c.at / w.n) as f64);
        for k in (0..all.len()).rev() {
            let (out, mut next) = (all[k], all[k].to);
            for _ in 0..2 {
                let Some(b) = next else { break };
                let back = all.iter().position(|c| c.to.is_none() && c.from == b && (place(c) - place(&out)).length() * w.radius_m < 1.5 * self.cell_m());
                if let Some(e) = back {
                    all[e].drainage_m2 = (all[e].drainage_m2 - out.drainage_m2).max(0.0);
                    all.remove(k);
                    break;
                }
                next = self.receiver(b);
            }
        }
        all
    }

    /// Every committed river link that enters or leaves the window, in node order.
    pub(crate) fn links_over_the_edge(&self, w: &Window, near: &[usize]) -> Vec<Crossing> {
        let mut out = Vec::new();
        for &a in near {
            let Some(b) = self.receiver(a) else { continue };
            let (Some(p), Some(q)) = (w.place(self.rivers.dir[a]), w.place(self.rivers.dir[b])) else { continue };
            // Both ends outside: at most a corner is cut, which is left out.
            if w.contains(p) == w.contains(q) {
                continue;
            }
            let (inside, outside, entering) = if w.contains(q) { (q, p, true) } else { (p, q, false) };
            // The share of the way out at which the link meets the edge.
            let last = (w.n - 1) as f64;
            let meets = |a: f64, b: f64| if b < 0.0 { a / (a - b) } else if b > last { (last - a) / (b - a) } else { 1.0 };
            let t = meets(inside.0, outside.0).min(meets(inside.1, outside.1));
            let at = |a: f64, b: f64| (a + (b - a) * t).round().clamp(0.0, last) as usize;
            let at = at(inside.1, outside.1) * w.n + at(inside.0, outside.0);
            out.push(Crossing { at, drainage_m2: self.drainage_m2(a), from: a, to: (!entering).then_some(b) });
        }
        out
    }

    /// The river bed at places where rivers leave a window, m.
    ///
    /// The committed heights are averages over cells, so the bed lies lower. How much lower comes from
    /// the exact solution along the committed links from here to the sea, scaled so that the
    /// *average* height there is the committed one.
    pub fn mouths(&self, w: &Window, crossings: &[Crossing]) -> Vec<f64> {
        let a = &self.input.erosion.ages;
        let edges = &self.input.history.edges_yr;
        let epochs = edges.len() - 1;
        // Local numbers: one per committed node on the way to the sea, then one per mouth.
        let mut number: BTreeMap<usize, usize> = BTreeMap::new();
        for c in crossings {
            let mut at = c.to;
            while let Some(b) = at {
                if number.contains_key(&b) {
                    break;
                }
                number.insert(b, number.len());
                at = self.receiver(b);
            }
        }
        let mut nodes = vec![0; number.len()];
        for (&b, &k) in &number {
            nodes[k] = b;
        }
        let count = nodes.len() + crossings.len();
        let dir = |k: usize| if k < nodes.len() { self.rivers.dir[nodes[k]] } else { let at = crossings[k - nodes.len()].at; w.dir((at % w.n) as f64, (at / w.n) as f64) };
        let mut receiver: Vec<u32> = (0..count as u32).collect();
        let mut area = vec![0.0; count];
        for (k, &b) in nodes.iter().enumerate() {
            area[k] = self.drainage_m2(b);
            if let Some(r) = self.receiver(b) {
                receiver[k] = number[&r] as u32;
            }
        }
        for (c, k) in crossings.iter().zip(nodes.len()..) {
            area[k] = c.drainage_m2;
            receiver[k] = number[&c.to.expect("only rivers that leave have mouths")] as u32;
        }
        let base: Vec<bool> = (0..count).map(|k| receiver[k] as usize == k).collect();
        // Water level at the end of the river: a closed lake's, or the sea at 0.
        let end_m: Vec<f64> = (0..count).map(|k| if k < nodes.len() && !self.is_sea(nodes[k]) { self.height(nodes[k]) + self.lake_depth(nodes[k]) } else { 0.0 }).collect();

        let cell_area = self.cell_m() * self.cell_m();
        let band: Vec<f64> = (0..count).map(|k| self.band(dir(k))).collect();
        let (k_rock, m): (Vec<f64>, Vec<f64>) = (0..count).map(|k| self.erodibility(dir(k), band[k], 2.0 * self.cell_m())).unzip();
        let inside: Vec<f64> = (0..count).map(|k| hilltop_yr(cell_area, cell_area * self.runoff(dir(k)), k_rock[k], m[k], a.stream_head_km2)).collect();
        let start: Vec<f64> = (0..count).map(|k| if base[k] { end_m[k] } else { self.start_m(dir(k)) }).collect();
        let length: Vec<f64> = (0..count).map(|k| ((dir(k) - dir(receiver[k] as usize)).length() * w.radius_m).max(1.0)).collect();
        // Downstream first: walk down from each node, then settle the ones passed on the way back.
        let mut order: Vec<usize> = Vec::with_capacity(count);
        let mut seen = base.clone();
        for k in 0..count {
            let (mut path, mut at) = (Vec::new(), k);
            while !seen[at] {
                seen[at] = true;
                path.push(at);
                at = receiver[at] as usize;
            }
            order.extend(path.iter().rev());
        }
        let (mut link, mut reached, mut plain) = (vec![0.0; count], vec![0.0f64; count], end_m.clone());
        for &k in &order {
            let r = receiver[k] as usize;
            let q = area[k].max(cell_area * 0.02);
            reached[k] = (reached[r] + length[k] / (k_rock[k] * q.powf_det(m[k]))).max(self.late_yr(dir(k)));
            link[k] = reached[k] - reached[r];
            plain[k] = plain[r] + plain_fall(a.plain_slope, q) * length[k];
        }

        let uplift = |k: usize, out: &mut [f64]| self.uplift(dir(k), band[k], self.surface.macro_height(dir(k)), out);
        let floor = |k: usize, out: &mut Vec<f64>| {
            if end_m[k] > 0.0 {
                out.resize(epochs + 1, end_m[k]);
            }
        };
        let (bed, mean, _) = Walk { receiver: &receiver, base: &base, floor: &floor, link_yr: &link, inside_yr: &inside, edges_yr: edges, uplift: &uplift, start_m: &start }.heights(false);
        (nodes.len()..count)
            .map(|k| {
                let committed = self.surface.macro_height(dir(k)).max(1.0);
                let share = (committed / mean[k].max(plain[k]).max(1.0)).clamp(0.2, 3.0);
                (share * bed[k]).max(plain[k]).min(committed)
            })
            .collect()
    }
}

/// Position-keyed noise, about −1..1, from `longest_m` down to `finest_m`, each octave half as
/// strong as the one before (the pattern of `rg_erosion`'s private `roughness_at`).
pub fn roughness(dir: DVec3, radius_m: f64, longest_m: f64, finest_m: f64, salt: u32) -> f64 {
    let (mut sum, mut norm, mut wave, mut amp, mut octave) = (0.0, 0.0, longest_m, 1.0, 0u32);
    while wave >= finest_m && octave < 12 {
        sum += amp * rg_noise::gradient3(dir * (radius_m / wave), salt.wrapping_add(octave));
        norm += amp;
        wave *= 0.5;
        amp *= 0.5;
        octave += 1;
    }
    if norm == 0.0 { 0.0 } else { (2.0 * sum / norm).clamp(-1.0, 1.0) }
}
