//! Fjords: troughs that ice-age glaciers dug below the sea (`docs/design/peaks-and-glacial.md`,
//! section 6).
//!
//! A fjord is 1-5 km wide and no planet preset has cells that small, so, like rivers, fjords are
//! lines: the last stretch of a glacier's valley, as far inland as the valley floor can lie below
//! the sea. The heights of the world don't change.

use crate::glacial::{ice_flux, ice_share, IceShape, Snowfall};
use glam::DVec3;
use rg_tectonics::grid::Grid;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct FjordParams {
    pub enabled: bool,
    /// How much colder than today the coldest ice age was, °C (Earth: about 6). Colder: more
    /// fjords, and nearer to the equator.
    pub colder_c: f64,
    /// Also on worlds with a drawn or imported coast, which are meant to be as drawn.
    pub on_drawn_coasts: bool,
}

impl Default for FjordParams {
    fn default() -> Self {
        Self { enabled: true, colder_c: 6.0, on_drawn_coasts: false }
    }
}

/// One stretch of a fjord, along the river that runs there today.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FjordReach {
    /// Inland end and the end towards the sea, unit directions.
    pub from: DVec3,
    pub to: DVec3,
    /// Width of the water at both ends, m, and its depth.
    pub width_m: [f32; 2],
    pub depth_m: [f32; 2],
}

/// The land, per node of `grid`.
pub struct FjordInput<'a> {
    pub grid: &'a Grid,
    pub radius_m: f64,
    /// The node each node's river flows to (itself: sea, and where rivers end inland).
    pub receiver: &'a [u32],
    pub ocean: &'a [bool],
    /// Lakes lie above the sea: no fjord goes through one.
    pub lake: &'a [bool],
    /// Height of the cell, and of the river bed in it, m.
    pub height_m: &'a [f32],
    pub bed_m: &'a [f32],
    /// Snow line in the coldest ice age, m.
    pub snow_line_m: &'a [f32],
    /// And today: where it's lower than the ground, the valleys are still full of ice.
    pub snow_line_now_m: &'a [f32],
    /// Yearly rain, relative to the mean of all land.
    pub rain: &'a [f32],
}

/// Glaciers smaller than this make no fjord, m² of snowfield (`glacial::ice_flux`).
const LEAST_ICE_M2: f64 = 4.0e7;
/// Height above the snow line where all rain stays as ice, m.
const FULL_ICE_M: f64 = 500.0;
/// Ice floats off the ground where it is thinner than the water is deep times this.
const FLOATS: f64 = 0.89;
/// The formula for thickness makes glaciers as big as river basins too thick.
const THICKEST_M: f64 = 1500.0;
const WIDEST_M: f64 = 6000.0;
/// The Sognefjord is 205 km long, Greenland's longest 350.
const LONGEST_M: f64 = 250_000.0;
const SHORTEST_M: f64 = 8_000.0;
/// Fjords lie between mountains: something this high above the water within this distance.
const WALLS_M: f64 = 400.0;
const WALLS_WITHIN_M: f64 = 50_000.0;
/// Where the snow line stood higher than this at the coast, a glacier that comes down to the sea
/// is one of our too high mountains and not an ice age.
const COLD_COAST_M: f32 = 1500.0;

pub fn find(i: &FjordInput) -> Vec<FjordReach> {
    let (grid, n) = (i.grid, i.grid.n);
    let sphere = 4.0 * std::f64::consts::PI * i.radius_m * i.radius_m;
    let apart = |a: usize, b: usize| (grid.dir[a] - grid.dir[b]).length() * i.radius_m;
    let next = |a: usize| i.receiver[a] as usize;

    // Outlets first, every node after the one it flows to.
    let mut donors: Vec<Vec<u32>> = vec![Vec::new(); n];
    for a in (0..n).filter(|&a| next(a) != a) {
        donors[next(a)].push(a as u32);
    }
    let mut order: Vec<u32> = (0..n as u32).filter(|&a| next(a as usize) == a as usize).collect();
    let mut k = 0;
    while k < order.len() {
        order.extend(&donors[order[k] as usize]);
        k += 1;
    }

    let shape = IceShape::default();
    let ice = ice_flux(
        &Snowfall {
            receiver: i.receiver,
            order: &order,
            length_m: &(0..n).map(|a| apart(a, next(a))).collect::<Vec<_>>(),
            cell_m2: &grid.weight.iter().map(|&w| w as f64 * sphere).collect::<Vec<_>>(),
            rain: &i.rain.iter().map(|&r| r as f64).collect::<Vec<_>>(),
            share: &(0..n).map(|a| if i.ocean[a] { 0.0 } else { ice_share(i.height_m[a] as f64, i.snow_line_m[a] as f64, FULL_ICE_M) }).collect::<Vec<_>>(),
            melt_ratio: 1.5,
        },
        &shape,
    );
    let width = |a: usize| shape.width_m(ice[a]).min(WIDEST_M) as f32;
    // Deepest water a glacier here can have left: ice cuts until it floats.
    let depth = |a: usize| (FLOATS * shape.thickness_m(ice[a]).min(THICKEST_M)) as f32;
    let has_walls = |a: usize| {
        let mut seen = vec![a];
        let mut k = 0;
        while k < seen.len() {
            for &b in grid.neighbors(seen[k]) {
                let b = b as usize;
                if apart(a, b) <= WALLS_WITHIN_M && !seen.contains(&b) {
                    seen.push(b);
                }
            }
            k += 1;
        }
        // A cell's hilltops stand about as far above its average as its river lies below.
        let hills = |b: usize| (2.0 * i.height_m[b] - i.bed_m[b]) as f64;
        seen.iter().any(|&b| !i.ocean[b] && hills(b) >= i.bed_m[a] as f64 + WALLS_M)
    };
    let is_fjord = |a: usize| !i.ocean[a] && !i.lake[a] && i.height_m[a] < i.snow_line_now_m[a] && ice[a] >= LEAST_ICE_M2 && i.bed_m[a] < depth(a) && has_walls(a);

    let mut out = Vec::new();
    for mouth in (0..n).filter(|&a| i.ocean[next(a)] && i.snow_line_m[a] < COLD_COAST_M && is_fjord(a)) {
        let first = out.len();
        let mut longest = 0f64;
        // Up the valley and its side valleys. The first stretch lies half in the sea.
        let mut todo = vec![(mouth, next(mouth), -0.5 * apart(mouth, next(mouth)))];
        while let Some((a, to, below)) = todo.pop() {
            let length = below + apart(a, to);
            if length > LONGEST_M {
                continue;
            }
            longest = longest.max(length);
            // The biggest glacier of a valley runs on into the wider water, side valleys keep their size.
            let main = donors[to].iter().all(|&d| ice[d as usize] <= ice[a]);
            let low = if to == next(mouth) || !main { a } else { to };
            out.push(FjordReach { from: grid.dir[a], to: grid.dir[to], width_m: [width(a), width(low)], depth_m: [depth(a), depth(low)] });
            todo.extend(donors[a].iter().map(|&d| d as usize).filter(|&d| is_fjord(d)).map(|d| (d, a, length)));
        }
        if longest < SHORTEST_M {
            out.truncate(first);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Half a planet of land that rises from the coast, `slope` m per m, with a valley for every
    /// river: its bed at half the height of the cell.
    fn fjords(slope: f64, snow_line: f32, now: f32) -> (Grid, Vec<bool>, Vec<FjordReach>) {
        let radius_m = 6_371_000.0;
        let grid = Grid::new(64);
        let height: Vec<f32> = (0..grid.n).map(|a| (grid.dir[a].x * radius_m * slope).min(2500.0) as f32).collect();
        let ocean: Vec<bool> = height.iter().map(|&h| h <= 0.0).collect();
        let receiver: Vec<u32> = (0..grid.n)
            .map(|a| if ocean[a] { a as u32 } else { *grid.neighbors(a).iter().min_by(|&&b, &&c| height[b as usize].total_cmp(&height[c as usize])).unwrap() })
            .collect();
        let bed: Vec<f32> = height.iter().map(|h| 0.5 * h).collect();
        let all = |v: f32| vec![v; grid.n];
        let found = find(&FjordInput { grid: &grid, radius_m, receiver: &receiver, ocean: &ocean, lake: &vec![false; grid.n], height_m: &height, bed_m: &bed, snow_line_m: &all(snow_line), snow_line_now_m: &all(now), rain: &all(1.0) });
        (grid, ocean, found)
    }

    #[test]
    fn steep_cold_coasts_have_fjords_and_others_do_not() {
        let (grid, ocean, cold) = fjords(4.0e-3, 100.0, 1500.0);
        assert!(!cold.is_empty());
        for r in &cold {
            assert!(!ocean[grid.nearest_node(r.from)], "the inland end is on land");
            let to = grid.nearest_node(r.to);
            assert!(ocean[to] || cold.iter().any(|b| b.from == r.to), "goes on to the sea");
            assert!(r.width_m[0] > 500.0 && r.width_m[1] as f64 <= WIDEST_M && r.depth_m[0] > 100.0);
        }
        assert!(fjords(4.0e-3, 1700.0, 2800.0).2.is_empty(), "a warm coast");
        assert!(fjords(1.0e-4, 5.0, 1400.0).2.is_empty(), "a flat coast");
        assert!(fjords(4.0e-3, -900.0, -100.0).2.is_empty(), "still full of ice");
    }
}
