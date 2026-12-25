//! Glaciers of the ice ages in a window (`docs/design/peaks-and-glacial.md` §5): they widen and
//! deepen the valleys that rivers made, down to below the sea.
//!
//! The last million years run twice from the finished ground, with ice and without. Only the
//! difference counts, so ground that no glacier ever changed stays exactly as rivers left it.

use crate::planet::{Planet, FULL_ICE_M, MELT_RATIO};
use crate::window::Window;
use rg_erosion::glacial::{cut, ice_flux, ice_share, widen, CutLaw, IceShape, Snowfall, Valleys};
use rg_erosion::Network;
use rg_geo::{CubeField, DetMath};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;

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
    let mut donors: Vec<Vec<u32>> = vec![Vec::new(); n];
    for i in (0..n).filter(|&i| receiver[i] as usize != i) {
        donors[receiver[i] as usize].push(i as u32);
    }
    // `cut` knows one exponent; the window's rock has its own at each place.
    let water: Vec<f64> = g.net.area.iter().map(|a| a.max(1.0)).collect();
    let k: Vec<f64> = par_map(n, |i| if g.given[i] { 0.0 } else { g.river_m_yr[i] / water[i].powf_det(law.m) });
    let uplift: Vec<f64> = (0..n).map(|i| if g.given[i] { 0.0 } else { g.uplift_m_yr[i] }).collect();
    let valleys = Valleys { receiver, order: &g.net.stack, length_m: &length, water_m2: &water, k: &k, uplift: &uplift, sea: g.sea, sea_m: 0.0 };
    let cell_m2 = w.cell_m() * w.cell_m();

    let (mut iced, mut plain) = (g.height_m.to_vec(), g.height_m.to_vec());
    let (mut flux, mut thick) = (vec![0.0; n], vec![0.0; n]);
    let none = vec![0.0; n];
    for step in 0..STEPS {
        if step % NEW_ICE == 0 {
            let mut area = vec![cell_m2; n];
            // Snow falls on the ice, not on the valley floor under it.
            let mut share: Vec<f64> = (0..n).map(|i| if g.sea[i] { 0.0 } else { ice_share(iced[i] + thick[i], line[i], FULL_ICE_M) }).collect();
            for i in (0..n).filter(|&i| g.ice_in_m2[i] > 0.0) {
                let all = g.ice_in_m2[i] + cell_m2 * g.rain[i] * share[i].max(0.0);
                (area[i], share[i]) = (all / g.rain[i], 1.0);
            }
            let ice = ice_flux(&Snowfall { receiver, order: &g.net.stack, length_m: &length, cell_m2: &area, rain: g.rain, share: &share, melt_ratio: MELT_RATIO }, &shape);
            flux = widen(&water, &ice, &shape, OWN_SHARE, |i| &donors[i], apart);
            thick = (0..n).map(|i| if g.given[i] && !g.leaves[i] { 0.0 } else { shape.thickness_m(flux[i]).min(THICKEST_M) }).collect();
        }
        cut(&valleys, &mut iced, &flux, &thick, &law, STEP_YR);
        cut(&valleys, &mut plain, &none, &none, &law, STEP_YR);
    }
    Some((0..n).map(|i| (plain[i] - iced[i]).max(0.0)).collect())
}

/// Hollows that ice dug, by the river tree: where each cell's water has to climb to get out.
pub struct Hollows {
    /// The cell that holds the water back; the cell itself outside of hollows.
    pub sill: Vec<u32>,
    /// Depth below the sill, m.
    pub deep_m: Vec<f64>,
}

/// Hollows shallower than this at their deepest are full of gravel by now, m.
const LEAST_LAKE_M: f64 = 20.0;

/// `ends_m`: the water level where rivers end and at lakes that were there before (`given`).
pub fn hollows(net: &Network, bed_m: &[f64], given: &[bool], ends_m: &[f64]) -> Hollows {
    let n = bed_m.len();
    let level = |i: usize| if given[i] { ends_m[i] } else { bed_m[i] };
    let (mut sill, mut deep_m): (Vec<u32>, Vec<f64>) = ((0..n as u32).collect(), vec![0.0; n]);
    let mut deepest = vec![0.0f64; n];
    for &i in &net.stack {
        let i = i as usize;
        let s = sill[net.receiver[i] as usize] as usize;
        if !given[i] && bed_m[i] < level(s) {
            (sill[i], deep_m[i]) = (s as u32, level(s) - bed_m[i]);
            deepest[s] = deepest[s].max(deep_m[i]);
        }
    }
    for i in 0..n {
        if deepest[sill[i] as usize] < LEAST_LAKE_M {
            deep_m[i] = 0.0;
        }
    }
    Hollows { sill, deep_m }
}
