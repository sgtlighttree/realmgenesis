//! The coast between the planet's cells.
//!
//! The planet knows land and sea per cell (10 km at Ultra), so its coast runs in steps. In a window
//! the line is drawn anew between the cells' centres: even along flat land, ragged where the land
//! rises steeply. The centres keep what they are, and so do towns and the ends of rivers.

use crate::bake::smooth;
use crate::planet::{roughness, Planet};
use crate::window::Window;
use rg_erosion::transient::corners;
use rg_geo::DetMath;
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{par_map, smoothstep};

/// How far the line may be from the planet's, in shares of the land-sea change across a cell: along
/// flat land and along mountains.
const EVEN: f64 = 0.2;
const RAGGED: f64 = 0.6;
/// Mean height of the land beside it at which a coast is fully ragged, m.
const HIGH_M: f64 = 200.0;
/// Around a cell's centre, up to about this share of a cell, land stays land and sea stays sea.
const CORE: f64 = 0.3;
/// How far that outline strays from a circle, or the smallest islands would be circles.
const BENT: f64 = 0.4;
/// Islands smaller than so many samples are left out.
const LEAST_ISLAND: usize = 12;

/// Move the coast in `surface` (the planet's heights at the window's samples).
/// `band_m`: near the window's edge the planet's own coast stays.
pub fn redraw(planet: &Planet, w: &Window, grid: &Grid, near: &[usize], band_m: f64, surface: &mut [f64]) {
    let n = surface.len();
    let was: Vec<bool> = surface.iter().map(|&h| h <= 0.0).collect();
    if was.iter().all(|&s| s) || !was.contains(&true) {
        return;
    }
    let reach = planet.cell_m() / w.cell_m();
    let wide = 0.45 * reach;
    let blur = |v: &dyn Fn(usize) -> f64| smooth(w.n, &(0..n).map(v).collect::<Vec<_>>(), wide);
    // Land and sea by the nearest centre. (The planet's shown coast bulges half a cell out to sea.)
    let nearest: Vec<bool> = par_map(n, |i| {
        let (at, [x, y]) = corners(&planet.rivers, grid.dir[i]);
        !planet.is_sea(at[(x >= 0.5) as usize + 2 * (y >= 0.5) as usize] as usize)
    });
    let land = blur(&|i| nearest[i] as u8 as f64);
    let all = blur(&|_| 1.0);
    let (ground, floor) = (blur(&|i| surface[i].max(0.0)), blur(&|i| surface[i].min(0.0)));

    let seed = planet.input.erosion.seed;
    // Pull towards what the nearest centre is: 1 land, -1 sea.
    let mut pull = vec![0.0f64; n];
    let core = CORE * reach;
    for &a in near {
        let Some((x, y)) = w.place(planet.rivers.dir[a]) else { continue };
        let most = core / (1.0 - BENT);
        let span = |c: f64| ((c - most).ceil().max(0.0) as usize, (c + most).floor().min((w.n - 1) as f64));
        let ((x0, x1), (y0, y1)) = (span(x), span(y));
        for j in (y0..w.n).take_while(|&j| j as f64 <= y1) {
            for i in (x0..w.n).take_while(|&i| i as f64 <= x1) {
                let k = j * w.n + i;
                let bent = 1.0 + BENT * roughness(grid.dir[k], w.radius_m, 0.4 * planet.cell_m(), 3.0 * w.cell_m(), salt(seed, 84));
                let far = (i as f64 - x).hypot_det(j as f64 - y) / core * bent;
                if far < 1.0 {
                    let one = 2.0 * (1.0 - far * far);
                    pull[k] = if planet.is_sea(a) { -one } else { one };
                }
            }
        }
    }

    let mut sea: Vec<bool> = par_map(n, |i| {
        let free = smoothstep(band_m, 2.0 * band_m, w.from_edge(i) as f64 * w.cell_m());
        if free <= 0.0 {
            return was[i];
        }
        let share = land[i] / all[i];
        let high = ground[i] / land[i].max(1e-6);
        let rough = roughness(grid.dir[i], w.radius_m, 1.5 * planet.cell_m(), 3.0 * w.cell_m(), salt(seed, 83));
        let own = share - 0.5 + (EVEN + (RAGGED - EVEN) * smoothstep(0.0, HIGH_M, high)) * rough + pull[i];
        own * free + if was[i] { -0.5 } else { 0.5 } * (1.0 - free) <= 0.0
    });
    // Sea that lost its way to the sea, and specks of land.
    for (piece, open) in pieces(grid, &sea, true, &was) {
        if !open {
            piece.iter().for_each(|&i| sea[i] = false);
        }
    }
    let dry: Vec<bool> = was.iter().map(|s| !s).collect();
    for (piece, _) in pieces(grid, &sea, false, &dry) {
        if piece.len() < LEAST_ISLAND && !piece.iter().any(|&i| pull[i] > 0.0) {
            piece.iter().for_each(|&i| sea[i] = true);
        }
    }
    for i in (0..n).filter(|&i| sea[i] != was[i]) {
        // The ground beside it goes on, shallow: the change happens near the line.
        let wet = (1.0 - land[i] / all[i]).clamp(0.0, 1.0);
        surface[i] = if sea[i] { (floor[i] / all[i]).min(-1.0) } else { (ground[i] / all[i] * (1.0 - wet)).max(1.0) };
    }
}

/// Connected pieces of the samples where `of` is `is`, and whether each holds a sample of `home`.
fn pieces(grid: &Grid, of: &[bool], is: bool, home: &[bool]) -> Vec<(Vec<usize>, bool)> {
    let mut seen = vec![false; of.len()];
    let mut out = Vec::new();
    for start in 0..of.len() {
        if of[start] != is || seen[start] {
            continue;
        }
        seen[start] = true;
        let (mut piece, mut k, mut at_home) = (vec![start], 0, false);
        while k < piece.len() {
            let i = piece[k];
            at_home |= home[i];
            for &j in grid.neighbors(i) {
                let j = j as usize;
                if of[j] == is && !seen[j] {
                    seen[j] = true;
                    piece.push(j);
                }
            }
            k += 1;
        }
        out.push((piece, at_home));
    }
    out
}
