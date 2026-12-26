//! Refinement: detail a fine grid from a coarser, already-eroded **canonical** world
//! (s04, `docs/design/canonical-refine.md`; Matt: "Ultra basically upscales Normal").
//!
//! Erosion on its own is resolution-dependent: every cell is a channel, tiny hollows held
//! as lakes multiply on finer grids, and the global height calibration spreads both to
//! every region. So the large-scale shape comes from one canonical solve (Normal), and a
//! finer world only adds what Normal can't hold:
//!
//! 1. Start: `h = up(H_canon) + s·D` on land, where `up` is the smooth (Catmull-Rom)
//!    upsampling the display uses, `D = T_fine − up(T_canon)` is the sub-cell tectonic
//!    detail, and `s` is the canonical height factor (so `D` is in committed metres).
//!    Ocean nodes keep the fine tectonic sea floor.
//! 2. Lakes: canonical lake levels are upsampled and held as base levels. The lake model
//!    doesn't run here (on a fine grid it multiplies tiny lakes). Every other pit is filled.
//! 3. Incision: a few implicit stream-power steps with **no uplift**. Then everything added
//!    to the upsampled canonical surface (detail + incision) is made **zero-mean at the
//!    canonical cell scale**: its average over each canonical cell (smoothly upsampled) is
//!    subtracted. Without uplift, a few Myr of stream power also lowers everything by
//!    hundreds of metres (s04: world median 272 → 12 m), and `D` alone doesn't average to
//!    zero over a cell; the correction keeps only sub-cell relief, so the canonical shape
//!    can't move. There is no
//!    recalibration. With n = 1 and U = 0 the incision is linear in height, so running on
//!    calibrated (committed) heights equals running in solver units and scaling.
//!
//! 4. **Imported land** goes back to the map's own heights at the fine resolution: exactly at
//!    freedom 0, within its tolerance otherwise, as in the canonical solve. Its carved copy only
//!    guides the rivers. (Carving with no uplift grinds 10 km cells flat: a real map of the
//!    Philippines at Ultra kept 32% of its relief under 40 km, s10.)
//!
//! Deterministic like the solver (no hash maps, no clock; threads only change speed).

use rg_geo::DetMath;
use crate::solver::{implicit_step_based, lithology, GUIDED_TOLERANCE, GUIDED_TOLERANCE_MIN_M, priority_flood_fill_to, Column, ErosionParams, Network, RiverSegment};
use rg_geo::CubeField;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;

/// The canonical world a refinement starts from (all at the canonical resolution, except
/// `fine_t`).
pub struct RefineInput<'a> {
    /// Eroded, calibrated canonical heights (committed metres).
    pub canon_h: &'a CubeField<f32>,
    /// Canonical tectonic heights, before erosion.
    pub canon_t: &'a CubeField<f32>,
    /// Canonical standing-water depth, m.
    pub canon_lake_m: &'a CubeField<f32>,
    /// 1 where the canonical lake is closed (terminal), else 0.
    pub canon_closed: &'a CubeField<u8>,
    /// Fine tectonic heights: their resolution is the output resolution.
    pub fine_t: &'a CubeField<f32>,
    /// The canonical solved → committed height factor (1 if none).
    pub height_scale: f64,
    /// Heightmap pin weight on the fine grid (s07): pinned land's detail is already in
    /// metres, so its scale is 1 instead of `height_scale`.
    pub fine_pin: Option<&'a CubeField<f32>>,
    /// Imported land's erosion freedom (0 = exact) and guided tolerance on the fine grid.
    pub fine_freedom: Option<&'a CubeField<f32>>,
    pub fine_tolerance: Option<&'a CubeField<f32>>,
    /// Lowest imported ground within each cell (`condition::valley_bed`).
    pub fine_valley: Option<&'a CubeField<f32>>,
    /// 1 where the map has a lake of its own.
    pub map_lake: Option<&'a CubeField<u8>>,
    /// The next node down the map's own rivers (`condition::follow_map`).
    pub map_downstream: Option<&'a CubeField<u32>>,
    /// Relative runoff (1 = land mean), any resolution, as the canonical solve used it.
    pub runoff: Option<&'a CubeField<f32>>,
}

/// The refined fields, all at the fine resolution.
pub struct Refined {
    pub height_m: CubeField<f32>,
    pub drainage_km2: CubeField<f32>,
    pub flow_dir: CubeField<[f32; 3]>,
    pub lake_depth_m: CubeField<f32>,
    pub rivers: Vec<RiverSegment>,
    /// With imported land: the surface its rivers were carved on (see [`follow_course`]).
    pub course_m: Option<CubeField<f32>>,
    /// As in [`crate::ErosionResult::bed_m`].
    pub bed_m: Option<Vec<f32>>,
}

/// Below this canonical water depth (m) a node doesn't count as lake (interpolation fringe).
const LAKE_MIN_DEPTH_M: f64 = 0.5;

/// Lakes smaller than this (km²) are not drawn (`rg-pipeline` layers: one- to three-cell
/// solver lakes read as speckle, Matt s02) and are refined as **playas**: the bed is raised
/// flat to the water level, which keeps the basin closed without leaving a square pit.
pub const MIN_VISIBLE_LAKE_KM2: f64 = 3_900.0;

pub fn refine(inp: &RefineInput, radius_m: f64, p: &ErosionParams) -> Refined {
    let res = inp.fine_t.res;
    let grid = Grid::new(res);
    let n = grid.n;
    let area_m2: Vec<f64> = grid.weight.iter().map(|w| *w as f64 * 4.0 * std::f64::consts::PI * radius_m * radius_m).collect();
    let s = inp.height_scale;

    // 1. Start surface.
    let t_fine: Vec<f64> = (0..n).map(|i| inp.fine_t.data[grid.node_sample[i] as usize] as f64).collect();
    let ocean: Vec<bool> = t_fine.iter().map(|&t| t <= 0.0).collect();
    let canon_up: Vec<f64> = par_map(n, |i| inp.canon_h.sample_smooth(grid.dir[i]));
    let mut h: Vec<f64> = par_map(n, |i| {
        if ocean[i] {
            return t_fine[i];
        }
        let detail = t_fine[i] - inp.canon_t.sample_smooth(grid.dir[i]);
        let pin = inp.fine_pin.map_or(0.0, |f| f.data[grid.node_sample[i] as usize].clamp(0.0, 1.0) as f64);
        (canon_up[i] + (s + (1.0 - s) * pin) * detail).max(1.0)
    });

    // 2. Canonical lakes: each keeps its flat water level and floods the fine terrain below
    //    it, inside the lake's canonical cells, so shores follow the fine relief (s04:
    //    an upsampled depth field drew square lakes).
    let cg = Grid::new(inp.canon_h.res);
    let canon_level: Vec<f64> = (0..cg.n)
        .map(|c| {
            let k = cg.node_sample[c] as usize;
            let depth = inp.canon_lake_m.data[k] as f64;
            if depth > LAKE_MIN_DEPTH_M { inp.canon_h.data[k] as f64 + depth } else { f64::NAN }
        })
        .collect();
    // Only inside the lake's own canonical cells: spreading into neighbouring cells grew
    // lakes past their canonical size (s04: shown at Ultra, hidden at Normal).
    let near_lake = |c: usize| canon_level[c].is_finite();
    let canon_of: Vec<u32> = par_map(n, |i| cg.nearest_node(grid.dir[i]) as u32);
    let mut level = vec![f64::NAN; n];
    let mut closed = vec![false; n];
    let mut queue: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
    for i in 0..n {
        let c = canon_of[i] as usize;
        if !ocean[i] && h[i] < canon_level[c] {
            level[i] = canon_level[c];
            closed[i] = inp.canon_closed.data[cg.node_sample[c] as usize] == 1;
            queue.push_back(i);
        }
    }
    while let Some(i) = queue.pop_front() {
        for &j in grid.neighbors(i) {
            let j = j as usize;
            if ocean[j] || level[j].is_finite() || h[j] >= level[i] || !near_lake(canon_of[j] as usize) {
                continue;
            }
            level[j] = level[i];
            closed[j] = closed[i];
            queue.push_back(j);
        }
    }
    // Canonical lake sizes: lakes below MIN_VISIBLE_LAKE_KM2 become playas.
    let small_cell: Vec<bool> = {
        let mut comp_small = vec![false; cg.n];
        let mut seen = vec![false; cg.n];
        let cell_km2 = |c: usize| cg.weight[c] as f64 * 4.0 * std::f64::consts::PI * (radius_m * 1e-3).powi_det(2);
        for start in 0..cg.n {
            if seen[start] || !canon_level[start].is_finite() {
                continue;
            }
            seen[start] = true;
            let (mut members, mut stack, mut km2) = (vec![start], vec![start], 0.0);
            while let Some(c) = stack.pop() {
                km2 += cell_km2(c);
                for &o in cg.neighbors(c) {
                    let o = o as usize;
                    if !seen[o] && canon_level[o].is_finite() {
                        seen[o] = true;
                        members.push(o);
                        stack.push(o);
                    }
                }
            }
            if km2 < MIN_VISIBLE_LAKE_KM2 {
                for c in members {
                    comp_small[c] = true;
                }
            }
        }
        comp_small
    };
    // A playa stands only as high as it can without touching the edge of its canonical
    // cells, so its shore follows the fine terrain. (Raised to the canonical level it was
    // cut off along the cell edge: 31 km square stamps on dry plateaus at Ultra, s10.)
    let small_lake: Vec<bool> = (0..n).map(|i| !ocean[i] && small_cell[canon_of[i] as usize]).collect();
    let pool = contained_pools(&grid, &h, &small_lake);
    let mut flooded = vec![false; n];
    // Per canonical cell: the lowest node, and whether any of it is under a pool.
    let mut lowest = vec![usize::MAX; cg.n];
    let mut has_pool = vec![false; cg.n];
    for i in 0..n {
        let c = canon_of[i] as usize;
        if small_lake[i] {
            level[i] = pool[i].min(canon_level[c]);
            closed[i] = inp.canon_closed.data[cg.node_sample[c] as usize] == 1;
            has_pool[c] |= level[i] > h[i];
            if lowest[c] == usize::MAX || h[i] < h[lowest[c]] {
                lowest[c] = i;
            }
        }
        flooded[i] = level[i] > h[i];
    }
    // A closed basin must keep its outlet even where the fine terrain has no hollow for a
    // pool: its lowest point takes the water, or the basin would spill into its neighbours.
    for c in (0..cg.n).filter(|&c| !has_pool[c] && lowest[c] != usize::MAX) {
        let i = lowest[c];
        if closed[i] {
            level[i] = h[i];
            flooded[i] = true;
        }
    }
    for i in (0..n).filter(|&i| flooded[i] && small_lake[i]) {
        h[i] = level[i];
    }
    let lake: Vec<bool> = (0..n).map(|i| flooded[i] && !small_lake[i]).collect();
    // Closed lakes are outlets (their water ends there); open ones pass flow on.
    let sink: Vec<bool> = (0..n).map(|i| ocean[i] || (flooded[i] && closed[i])).collect();
    let base: Vec<bool> = (0..n).map(|i| ocean[i] || flooded[i]).collect();
    let mut base_h: Vec<f64> = (0..n).map(|i| if flooded[i] { level[i] } else { 0.0 }).collect();

    let k = lithology(&grid, radius_m, p);
    let wet: Vec<f64> = match inp.runoff {
        Some(r) => (0..n).map(|i| area_m2[i] * r.sample(grid.dir[i]).clamp(0.02, 6.0) as f64).collect(),
        None => area_m2.clone(),
    };
    let mut net = Network::new(n);
    net.rho8_seed = p.rho8.then_some(p.seed);
    // Heightmap land: the same steering as the canonical world's rivers (s10). Before, finer
    // presets routed plainly here and replaced the canonical rivers with lattice-straight ones.
    net.steer = inp.fine_pin.map(|f| {
        let pin: Vec<f64> = (0..n).map(|i| f.data[grid.node_sample[i] as usize].clamp(0.0, 1.0) as f64).collect();
        crate::condition::steering(&grid, radius_m, &pin, p.seed)
    });
    let uplift = vec![0.0; n];
    let mut length = vec![0.0f64; n];

    // The routing surface: lakes at their level, every other pit filled to its spill.
    let routed = |h: &[f64], level: &[f64], base_h: &[f64]| -> Vec<f64> {
        let mut f: Vec<f64> = (0..n).map(|i| if flooded[i] { level[i] } else { h[i] }).collect();
        priority_flood_fill_to(&grid, &mut f, &sink, Some(base_h));
        f
    };

    // 3. Incision without uplift.
    let steps = p.refine_steps.max(1);
    let dt = p.refine_myr.max(0.0) * 1.0e6 / steps as f64;
    if dt > 0.0 {
        for _ in 0..steps {
            let f = routed(&h, &level, &base_h);
            // Filled pits are sediment: the rock rises to the routing surface (not lakes).
            for i in (0..n).filter(|&i| !base[i]) {
                h[i] = f[i];
            }
            net.route(&grid, &f, &sink);
            net.build_stack();
            net.accumulate(&wet, &sink);
            for (i, l) in length.iter_mut().enumerate() {
                *l = (grid.dir[i] - grid.dir[net.receiver[i] as usize]).length() * radius_m;
            }
            let col = Column {
                receiver: &net.receiver,
                stack: &net.stack,
                drainage_m2: &net.area,
                length_m: &length,
                uplift_m_yr: &uplift,
                base: &base,
                cell_area_m2: &area_m2,
            };
            implicit_step_based(&col, &mut h, |i| k[i], p.m, dt, &base_h);
        }
    }

    // Keep only the sub-cell part of everything added to the canonical surface (tectonic
    // detail and incision): subtract its canonical-cell average. `D` alone doesn't average
    // to zero over a cell (s04 test: 919 m rms at 64 → 128 without this).
    {
        let (mut sum, mut wsum) = (vec![0.0f64; cg.n], vec![0.0f64; cg.n]);
        for i in (0..n).filter(|&i| !base[i]) {
            let c = canon_of[i] as usize;
            sum[c] += (h[i] - canon_up[i]) * area_m2[i];
            wsum[c] += area_m2[i];
        }
        let mut mean = CubeField::<f32>::new(inp.canon_h.res);
        for (k, v) in mean.data.iter_mut().enumerate() {
            let c = cg.sample_node[k] as usize;
            *v = if wsum[c] > 0.0 { (sum[c] / wsum[c]) as f32 } else { 0.0 };
        }
        // Playas move with the land around them (left behind, each stood in a small hollow).
        let moves = |i: usize| !base[i] || (flooded[i] && small_lake[i]);
        let lift: Vec<f64> = par_map(n, |i| if moves(i) { mean.sample_smooth(grid.dir[i]) } else { 0.0 });
        for i in (0..n).filter(|&i| moves(i)) {
            h[i] = (h[i] - lift[i]).max(1.0);
            if base[i] {
                level[i] = h[i];
                base_h[i] = h[i];
            }
        }
    }

    // Imported land: back to the map, keeping the carved copy for the rivers.
    let pin: Option<Vec<f64>> = inp.fine_pin.map(|f| (0..n).map(|i| if ocean[i] { 0.0 } else { f.data[grid.node_sample[i] as usize].clamp(0.0, 1.0) as f64 }).collect());
    let mut follow = None; // where rivers may take the carved copy's course
    let course = pin.as_ref().map(|_| routed(&h, &level, &base_h));
    if let Some(pin) = &pin {
        let at = |f: Option<&CubeField<f32>>, i: usize, or: f64| f.map_or(or, |f| f.data[grid.node_sample[i] as usize].clamp(0.0, 1.0) as f64);
        for i in (0..n).filter(|&i| pin[i] > 0.0) {
            let most = (at(inp.fine_tolerance, i, GUIDED_TOLERANCE) * t_fine[i]).max(GUIDED_TOLERANCE_MIN_M);
            let drawn = t_fine[i] + (h[i] - t_fine[i]).clamp(-most, most) * at(inp.fine_freedom, i, 0.0);
            h[i] = (h[i] + (drawn - h[i]) * pin[i]).max(1.0);
        }
    }

    // Final surface: drained everywhere except under lakes (the bed stays the bed) and on
    // imported land, whose pits are the map's.
    let bed = match &pin {
        Some(pin) => {
            let valley: Option<Vec<f64>> = inp.fine_valley.map(|f| (0..n).map(|i| f.data[grid.node_sample[i] as usize] as f64).collect());
            let smooth = crate::condition::smooth_part(&h, valley.as_deref(), pin);
            net.steer = Some(crate::condition::steering(&grid, radius_m, &smooth, p.seed));
            follow = Some(smooth);
            crate::condition::valley_bed(&grid, &h, valley.as_deref(), &ocean, pin)
        }
        None => h.clone(),
    };
    let f = routed(&bed, &level, &base_h);
    for i in (0..n).filter(|&i| !base[i]) {
        h[i] += (f[i] - h[i]) * (1.0 - pin.as_ref().map_or(0.0, |p| p[i]));
    }
    net.route(&grid, &f, &sink);
    if let (Some(follow), Some(course)) = (&follow, &course) {
        follow_course(&grid, &mut net, course, &f, &sink, follow);
    }
    net.build_stack();
    if let Some(pin) = &pin {
        crate::condition::follow_map(&grid, &mut net, inp.map_downstream, pin, &ocean, &sink);
    }
    net.accumulate(&wet, &sink);

    let mut depth: Vec<f64> = (0..n).map(|i| if lake[i] { (level[i] - h[i]).max(0.0) } else { 0.0 }).collect();
    crate::condition::add_map_lakes(&grid, inp.map_lake, None, &ocean, &mut h, &mut depth);
    let mut out = Refined::new(&grid, &h, &depth, &ocean, &net, p);
    out.course_m = course.map(|c| {
        let mut field = CubeField::<f32>::new(res);
        for (v, &i) in field.data.iter_mut().zip(&grid.sample_node) {
            *v = c[i as usize] as f32;
        }
        field
    });
    out
}

/// Rivers on a smooth drawn slope run side by side and never meet: carving is what lets one
/// capture its neighbours. So on imported land (`pin` >= 0.5) a river takes the course it has on
/// the carved copy, wherever that is downhill on the real surface `f` too. `net` must be routed
/// on `f`; build its stack afterwards.
pub(crate) fn follow_course(grid: &Grid, net: &mut Network, course: &[f64], f: &[f64], sink: &[bool], pin: &[f64]) {
    let mut on_copy = Network::new(grid.n);
    on_copy.rho8_seed = net.rho8_seed;
    on_copy.steer = net.steer.clone();
    on_copy.route(grid, course, sink);
    for i in (0..grid.n).filter(|&i| pin[i] >= 0.5 && !sink[i]) {
        let r = on_copy.receiver[i] as usize;
        // Every receiver is lower on `f`, so the network stays a tree.
        if r != i && (f[r] < f[i] || sink[r]) {
            net.receiver[i] = r as u32;
        }
    }
}

impl Refined {
    /// The committed fields from node values: land heights, lake depth, and the river network.
    pub(crate) fn new(grid: &Grid, h: &[f64], depth: &[f64], ocean: &[bool], net: &Network, p: &ErosionParams) -> Self {
        let (n, res) = (grid.n, grid.res);
        let to_field = |vals: &dyn Fn(usize) -> f32| -> CubeField<f32> {
            let mut out = CubeField::<f32>::new(res);
            for (k, v) in out.data.iter_mut().enumerate() {
                *v = vals(grid.sample_node[k] as usize);
            }
            out
        };
        let height_m = to_field(&|i| h[i] as f32);
        let drainage_km2 = to_field(&|i| if ocean[i] { 0.0 } else { (net.area[i] * 1.0e-6) as f32 });
        let lake_depth_m = to_field(&|i| depth[i] as f32);
        let mut flow_dir = CubeField::<[f32; 3]>::new(res);
        for (kk, v) in flow_dir.data.iter_mut().enumerate() {
            let i = grid.sample_node[kk] as usize;
            let r = net.receiver[i] as usize;
            if !ocean[i] && r != i {
                let d = grid.dir[r] - grid.dir[i];
                *v = (d - grid.dir[i] * d.dot(grid.dir[i])).normalize_or_zero().as_vec3().to_array();
            }
        }
        let min_area = p.river_min_area_km2 * 1.0e6;
        let rivers = (0..n)
            .filter(|&i| !ocean[i] && net.area[i] >= min_area)
            .map(|i| RiverSegment { from: grid.dir[i], to: grid.dir[net.receiver[i] as usize], area_km2: (net.area[i] * 1.0e-6) as f32 })
            .collect();
        Refined { height_m, drainage_km2, flow_dir, lake_depth_m, rivers, course_m: None, bed_m: None }
    }
}

/// The water surface of every hollow inside `region` that can fill without the water
/// reaching the region's edge (elsewhere: the ground, `h`).
fn contained_pools(grid: &Grid, h: &[f64], region: &[bool]) -> Vec<f64> {
    let outside: Vec<bool> = region.iter().map(|&r| !r).collect();
    let mut water = h.to_vec();
    if region.contains(&true) {
        crate::solver::priority_flood_fill_eps(grid, &mut water, &outside, Some(h), 0.0);
    }
    water
}

#[cfg(test)]
mod tests {
    use super::*;

    /// s10: a pool never touches the edge of its region, so no shore runs along a cell edge.
    #[test]
    fn pools_stay_inside_their_region() {
        let grid = Grid::new(32);
        let axis = grid.dir[grid.n / 3];
        // A square-ish region over a bowl that is off its centre and open on one side.
        let region: Vec<bool> = (0..grid.n).map(|i| (grid.dir[i] - axis).abs().max_element() < 0.3).collect();
        let bowl = (axis + axis.any_orthonormal_vector() * 0.12).normalize();
        let h: Vec<f64> = (0..grid.n).map(|i| 500.0 + 4000.0 * (grid.dir[i] - bowl).length_squared()).collect();
        let water = contained_pools(&grid, &h, &region);
        let wet = |i: usize| water[i] > h[i];
        assert!((0..grid.n).any(wet), "the bowl holds a pool");
        for i in (0..grid.n).filter(|&i| wet(i)) {
            assert!(region[i]);
            for &j in grid.neighbors(i) {
                let j = j as usize;
                assert!(region[j] || h[j] >= water[i], "water at {i} would run out over the region's edge");
            }
        }
    }
}
