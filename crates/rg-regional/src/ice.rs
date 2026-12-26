//! Glaciers of the ice ages in a window (`docs/design/peaks-and-glacial.md` §5): they widen and
//! deepen the valleys that rivers made, down to below the sea.
//!
//! The last million years run twice from the finished ground, with ice and without. Only the
//! difference counts, so ground that no glacier ever changed stays exactly as rivers left it.

use crate::planet::{Planet, FULL_ICE_M, MELT_RATIO};
use rg_geo::Window;
use rg_erosion::glacial::{cut_at, ice_flux, ice_share, pace, widen, CutLaw, IceShape, Snowfall, Valleys};
use rg_erosion::Network;
use rg_geo::{CubeField, DetMath};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{par_map, smoothstep};

/// The climate of the ice ages, for a bake.
#[derive(Clone, Copy)]
pub struct IceAge<'a> {
    /// The snow line of an average ice age, m.
    pub snow_line_m: &'a CubeField<f32>,
    /// Whether the sea may fill what the ice dug: not on a coast that is meant to stay as drawn.
    pub fjords: bool,
}

/// How long the ice works, years. The Sognefjord took about a million (Nesje 2024).
const STEPS: u32 = 40;
const STEP_YR: f64 = 25_000.0;
/// The glaciers are found again after so many steps.
const NEW_ICE: u32 = 10;
/// Cells at the side of a glacier are a little slower than its middle (`glacial::widen`).
const OWN_SHARE: f64 = 0.25;

/// The formula for thickness makes glaciers as big as river basins too thick, m.
const THICKEST_M: f64 = 1500.0;

/// The window's rivers and ground, as the solve left them.
pub struct Ground<'a> {
    /// Cells a side.
    pub side: usize,
    pub grid: &'a Grid,
    pub net: &'a Network,
    pub height_m: &'a [f64],
    /// Heights that stay: lakes, the sea, the ends of rivers.
    pub given: &'a [bool],
    pub sea: &'a [bool],
    /// Where a river leaves the window; so does its glacier, as thick as it is there.
    pub leaves: &'a [bool],
    /// How fast rivers cut per slope, m/yr, and how fast the rock rises, m/yr.
    pub river_m_yr: &'a [f64],
    pub uplift_m_yr: &'a [f64],
    /// Rain relative to the land mean, and ice that comes in across the edge, m².
    pub rain: &'a [f64],
    pub ice_in_m2: &'a [f64],
}

/// How deep the ice stood in its valleys, m. None if there never was any.
///
/// Ground that wore down under ice is the ice's own surface: the same law, only faster. The rock lies
/// deeper by the thickness of the ice, which fades to nothing at the divides.
pub fn thickness(planet: &Planet, w: &Window, g: &Ground, age: &IceAge) -> Option<Vec<f64>> {
    let n = g.grid.n;
    let line: Vec<f64> = par_map(n, |i| age.snow_line_m.sample(g.grid.dir[i]) as f64);
    if !(0..n).any(|i| !g.sea[i] && g.height_m[i] > line[i]) && g.ice_in_m2.iter().all(|&f| f <= 0.0) {
        return None;
    }
    let radius = planet.input.radius_m;
    let ev = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let (wide, deep) = (ev("RG_ICEW", 2.2), ev("RG_ICED", 0.8));
    let shape = IceShape::default();
    let apart = |a: usize, b: usize| (g.grid.dir[a] - g.grid.dir[b]).length() * radius;
    let receiver = &g.net.receiver;
    let length: Vec<f64> = par_map(n, |i| apart(i, receiver[i] as usize).max(1.0));
    let mut share: Vec<f64> = (0..n).map(|i| if g.sea[i] { 0.0 } else { ice_share(g.height_m[i], line[i], FULL_ICE_M) }).collect();
    let cell_m2 = w.cell_m() * w.cell_m();
    let mut area = vec![cell_m2; n];
    for i in (0..n).filter(|&i| g.ice_in_m2[i] > 0.0) {
        let all = g.ice_in_m2[i] + cell_m2 * g.rain[i] * share[i].max(0.0);
        (area[i], share[i]) = (all / g.rain[i], 1.0);
    }
    let ice = ice_flux(&Snowfall { receiver, order: &g.net.stack, length_m: &length, cell_m2: &area, rain: g.rain, share: &share, melt_ratio: MELT_RATIO }, &shape);
    // Across the whole trough, whichever way the ground there drains: only then is the trough smooth.
    let mut thick = vec![0.0f64; n];
    let side = g.side;
    for c in (0..n).filter(|&c| ice[c] > 1.0e6 && !g.sea[c]) {
        let (reach, most) = (wide * shape.width_m(ice[c]) / 2.0, deep * shape.thickness_m(ice[c]).min(THICKEST_M));
        // Smaller glaciers than the cells can show leave no mark.
        let most = most * smoothstep(2.0, 4.0, reach / w.cell_m());
        // Ice fills a valley, it doesn't stand above it.
        let most = most.min(ev("RG_ICEV", 0.7) * crate::floors::walls_m(side, g.height_m, c, reach / w.cell_m()));
        let r = (reach / w.cell_m()) as i64;
        let (x, y) = ((c % side) as i64, (c / side) as i64);
        for v in (y - r).max(0)..=(y + r).min(side as i64 - 1) {
            for u in (x - r).max(0)..=(x + r).min(side as i64 - 1) {
                let i = v as usize * side + u as usize;
                let out = apart(c, i) / reach;
                // Its surface is level across, so ground that stands higher has less ice, or none.
                let under = (1.0 - out * out).max(0.0);
                let t = most * under * under.sqrt();
                thick[i] = thick[i].max(t);
            }
        }
    }
    (0..n).filter(|&i| g.given[i] && !g.leaves[i]).for_each(|i| thick[i] = 0.0);
    Some(thick)
}

/// How much lower the ground is because of glaciers, m. None if there never were any.
pub fn carve(planet: &Planet, w: &Window, g: &Ground, age: &IceAge) -> Option<Vec<f64>> {
    let n = g.grid.n;
    let line: Vec<f64> = par_map(n, |i| age.snow_line_m.sample(g.grid.dir[i]) as f64);
    let snows = (0..n).any(|i| !g.sea[i] && g.height_m[i] > line[i]);
    if !snows && g.ice_in_m2.iter().all(|&f| f <= 0.0) {
        return None;
    }
    let radius = planet.input.radius_m;
    let (shape, law) = (IceShape::default(), CutLaw::default());
    let apart = |a: usize, b: usize| (g.grid.dir[a] - g.grid.dir[b]).length() * radius;
    let receiver = &g.net.receiver;
    let length: Vec<f64> = par_map(n, |i| apart(i, receiver[i] as usize).max(1.0));
    // Whose water comes here, one after the other: those of `i` from `first[i]` to `first[i + 1]`.
    let sends = |i: usize| receiver[i] as usize != i;
    let mut first = vec![0u32; n + 1];
    (0..n).filter(|&i| sends(i)).for_each(|i| first[receiver[i] as usize + 1] += 1);
    (0..n).for_each(|i| first[i + 1] += first[i]);
    let (mut next, mut list) = (first.clone(), vec![0u32; first[n] as usize]);
    for i in (0..n).filter(|&i| sends(i)) {
        let at = &mut next[receiver[i] as usize];
        list[*at as usize] = i as u32;
        *at += 1;
    }
    let donors = |i: usize| &list[first[i] as usize..first[i + 1] as usize];
    // `cut` knows one exponent; the window's rock has its own at each place.
    let water: Vec<f64> = g.net.area.iter().map(|a| a.max(1.0)).collect();
    let k: Vec<f64> = par_map(n, |i| if g.given[i] { 0.0 } else { g.river_m_yr[i] / water[i].powf_det(law.m) });
    let uplift: Vec<f64> = (0..n).map(|i| if g.given[i] { 0.0 } else { g.uplift_m_yr[i] }).collect();
    let valleys = Valleys { receiver, order: &g.net.stack, length_m: &length, water_m2: &water, k: &k, uplift: &uplift, sea: g.sea, sea_m: 0.0 };
    let cell_m2 = w.cell_m() * w.cell_m();

    let dry = vec![0.0; n];
    // The run without ice needs nothing from the other one, so both go at once.
    let (iced, plain) = std::thread::scope(|threads| {
        let plain = threads.spawn(|| {
            let (mut ground, pace) = (g.height_m.to_vec(), pace(&valleys, &dry, &law, STEP_YR));
            (0..STEPS).for_each(|_| cut_at(&valleys, &mut ground, &pace, &dry, &law, STEP_YR));
            ground
        });
        let (mut ground, mut thick) = (g.height_m.to_vec(), vec![0.0; n]);
        for _ in 0..STEPS / NEW_ICE {
            let mut area = vec![cell_m2; n];
            // Snow falls on the ice, not on the valley floor under it.
            let mut share: Vec<f64> = (0..n).map(|i| if g.sea[i] { 0.0 } else { ice_share(ground[i] + thick[i], line[i], FULL_ICE_M) }).collect();
            for i in (0..n).filter(|&i| g.ice_in_m2[i] > 0.0) {
                let all = g.ice_in_m2[i] + cell_m2 * g.rain[i] * share[i].max(0.0);
                (area[i], share[i]) = (all / g.rain[i], 1.0);
            }
            let ice = ice_flux(&Snowfall { receiver, order: &g.net.stack, length_m: &length, cell_m2: &area, rain: g.rain, share: &share, melt_ratio: MELT_RATIO }, &shape);
            let troughs = widen(&water, &ice, &shape, OWN_SHARE, donors, apart);
            thick = (0..n).map(|i| if g.given[i] && !g.leaves[i] { 0.0 } else { troughs.thickness_m[i].min(THICKEST_M) }).collect();
            let pace = pace(&valleys, &troughs.flux_m2, &law, STEP_YR);
            (0..NEW_ICE).for_each(|_| cut_at(&valleys, &mut ground, &pace, &thick, &law, STEP_YR));
        }
        (ground, plain.join().expect("no panic in the run without ice"))
    });
    Some((0..n).map(|i| (plain[i] - iced[i]).max(0.0)).collect())
}

/// Hollows that ice dug, by the river tree: where each cell's water has to climb to get out.
pub struct Hollows {
    /// The cell that holds the water back; the cell itself outside of hollows.
    pub sill: Vec<u32>,
    /// Depth below the sill, m, after rivers have filled in what they could. 0 = full.
    pub deep_m: Vec<f64>,
}

/// A lake needs at least so many cells and so much depth; smaller hollows are full of gravel.
const LEAST_CELLS: usize = 8;
const LEAST_LAKE_M: f64 = 10.0;
/// Rivers have filled the hollows since the ice left, years.
const FILLING_YR: f64 = 15_000.0;
/// Share of what rises that arrives in them. The Alps rise about 1 mm/yr and their rivers carry
/// 0.03-0.36 (Hinderer 2001). It was 0.6 on average since the ice left, but most of that first rubble
/// lies in side valleys and fans smaller than the cells here. With all of it no lake is left.
const ARRIVES: f64 = 0.15;

/// `ends_m`: the water level where rivers end and at lakes that were there before (`given`).
/// `floods`: whether such an end may flood the hollows behind it; the others are filled up.
/// `gravel_m3_yr`: what rises above each cell, for its river to carry.
pub fn hollows(net: &Network, bed_m: &[f64], given: &[bool], ends_m: &[f64], floods: &dyn Fn(usize) -> bool, cell_m2: f64, gravel_m3_yr: &[f64]) -> Hollows {
    let n = bed_m.len();
    let (mut sill, mut deep_m): (Vec<u32>, Vec<f64>) = ((0..n as u32).collect(), vec![0.0; n]);
    let mut cells: Vec<Vec<u32>> = vec![Vec::new(); n];
    for &i in &net.stack {
        let i = i as usize;
        let s = sill[net.receiver[i] as usize] as usize;
        let level = if given[s] { ends_m[s] } else { bed_m[s] };
        if given[i] || bed_m[i] >= level {
            continue;
        }
        sill[i] = s as u32;
        if !given[s] || floods(s) {
            deep_m[i] = level - bed_m[i];
            cells[s].push(i as u32);
        }
    }
    // Gravel settles flat, from the deepest place up. The highest lake catches it first.
    let mut kept = vec![0.0; n]; // by lakes further up, m³/yr
    for &s in net.stack.iter().rev() {
        let s = s as usize;
        if !cells[s].is_empty() {
            let mut deep: Vec<f64> = cells[s].iter().map(|&i| deep_m[i as usize]).collect();
            deep.sort_unstable_by(|a, b| b.total_cmp(a));
            // Everything the hollow's rivers bring: what leaves at the sill, or, where many rivers
            // end in the sea, what each of them carries.
            let brought = if given[s] {
                cells[s].iter().map(|&i| i as usize).filter(|&i| net.receiver[i] as usize == s).map(|i| gravel_m3_yr[i] - kept[i]).sum()
            } else {
                gravel_m3_yr[s] - kept[s]
            };
            let mut left = brought.max(0.0) * ARRIVES * FILLING_YR / cell_m2;
            let mut floor = deep[0];
            for (k, _) in deep.iter().enumerate() {
                let next = deep.get(k + 1).copied().unwrap_or(0.0);
                let takes = (k + 1) as f64 * (floor - next);
                if takes >= left {
                    floor -= left / (k + 1) as f64;
                    left = 0.0;
                    break;
                }
                (left, floor) = (left - takes, next);
            }
            if deep.len() < LEAST_CELLS || floor < LEAST_LAKE_M {
                floor = 0.0;
            }
            for &i in &cells[s] {
                deep_m[i as usize] = deep_m[i as usize].min(floor);
            }
            if !given[s] {
                kept[s] = gravel_m3_yr[s] - left * cell_m2 / (ARRIVES * FILLING_YR);
            }
        }
        if given[s] {
            kept[s] = gravel_m3_yr[s]; // a lake that was there before lets nothing through
        }
        let r = net.receiver[s] as usize;
        if r != s {
            kept[r] += kept[s];
        }
    }
    Hollows { sill, deep_m }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A river from cell 40 down to the sea at cell 0, level at 100 m except for a hollow 100 m deep
    /// and 20 cells long.
    #[test]
    fn rivers_fill_hollows_from_the_bottom() {
        let n = 41;
        let mut net = Network::new(n);
        net.receiver = (0..n as u32).map(|i| i.saturating_sub(1)).collect();
        net.build_stack();
        let mut bed = vec![100.0; n];
        bed[0] = -50.0;
        (10..30).for_each(|i| bed[i] = 0.0);
        bed[15] = -20.0;
        let given: Vec<bool> = (0..n).map(|i| i == 0).collect();
        let rises = |m3: f64| vec![m3 / (ARRIVES * FILLING_YR); n];
        let filled = |m3: f64| hollows(&net, &bed, &given, &vec![0.0; n], &|_| true, 1.0e4, &rises(m3));
        let none = filled(0.0);
        assert_eq!((none.sill[20], none.deep_m[20], none.deep_m[15]), (9, 100.0, 120.0));
        assert_eq!((none.sill[9], none.sill[30]), (9, 30));
        // 20 m in the deepest cell, then 50 m in all twenty.
        let half = filled(1.0e4 * (20.0 + 20.0 * 50.0));
        assert!((10..30).all(|i| (half.deep_m[i] - 50.0).abs() < 1e-9), "{:?}", half.deep_m);
        let gravel = 1.0e4 * 2100.0;
        assert!(filled(gravel).deep_m.iter().all(|&d| d == 0.0), "full");

        // An old lake at cell 35 lets no gravel through to a hollow below it; one that may not grow
        // has the hollow behind it filled up to its level.
        let mut low = bed.clone();
        (10..30).for_each(|i| low[i] = 60.0);
        let (mut lake, mut ends) = (given.clone(), vec![0.0; n]);
        (lake[35], ends[35]) = (true, 100.0);
        let below = hollows(&net, &low, &lake, &ends, &|_| true, 1.0e4, &rises(gravel));
        assert_eq!(below.deep_m[20], 40.0);
        (low[36], low[37]) = (50.0, 120.0);
        let h = hollows(&net, &low, &lake, &ends, &|_| false, 1.0e4, &rises(0.0));
        assert_eq!((h.sill[36], h.deep_m[36], h.sill[37]), (35, 0.0, 37));
    }
}
