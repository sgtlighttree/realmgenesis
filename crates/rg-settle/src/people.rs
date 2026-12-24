//! How many people the land feeds, and where the planet's population lives.

use rg_geo::DetMath;
use crate::habitat::Cell;
use crate::{tech, SettleParams};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{fbm, par_map};

/// How uneven settlement is for reasons other than the land (standard deviation of the log of
/// density). On Earth in 1300, equally good land held very different numbers of people,
/// because farming started at different times.
const HISTORY_SPREAD: f64 = 1.0;

/// People per km² of dry land in each cell, and the total. Every cell stays under its carrying
/// capacity (unless the asked-for population is more than the whole planet can feed), and the
/// best land fills first.
pub fn density(grid: &Grid, cells: &[Cell], capacity: &[f64], params: &SettleParams) -> (Vec<f64>, f64) {
    let land_km2 = |a: usize| cells[a].area_km2 * cells[a].land;
    let ceiling: f64 = (0..grid.n).map(|a| capacity[a] * land_km2(a)).sum();
    let total = params.population.filter(|p| p.is_finite()).unwrap_or(tech::DEFAULT_FILL * ceiling).max(0.0);
    if ceiling <= 0.0 {
        return (vec![0.0; grid.n], 0.0);
    }
    if total >= 0.999 * ceiling {
        return (capacity.iter().map(|c| c * total / ceiling).collect(), total);
    }

    // Which regions were settled early: broad smooth noise (features of ~3,000 km on Earth).
    let salt = (params.seed ^ (params.seed >> 32)) as u32 ^ 0x5E77_1E00;
    let noise = par_map(grid.n, |a| if capacity[a] > 0.0 { fbm(grid.dir[a], salt, 2.0, 3, 0.5) } else { 0.0 });
    let (mut n, mut sum, mut sq) = (0.0, 0.0, 0.0);
    for a in (0..grid.n).filter(|&a| capacity[a] > 0.0) {
        n += 1.0;
        sum += noise[a];
        sq += noise[a] * noise[a];
    }
    let mean: f64 = sum / n;
    let sd = (sq / n - mean * mean).max(1e-12).sqrt();
    let appeal: Vec<f64> = (0..grid.n)
        .map(|a| if capacity[a] > 0.0 { cells[a].habitability.powi_det(2) * (HISTORY_SPREAD * (noise[a] - mean) / sd).exp_det() } else { 0.0 })
        .collect();

    // density = capacity · (1 − e^(−x·appeal)); find the x that gives the total (bisection on
    // log x: the total only grows with x).
    let at = |x: f64, a: usize| capacity[a] * (1.0 - (-x * appeal[a]).exp_det());
    let sum_at = |x: f64| (0..grid.n).map(|a| at(x, a) * land_km2(a)).sum::<f64>();
    let (mut lo, mut hi) = (-30.0f64, 30.0f64);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if sum_at(mid.exp_det()) < total { lo = mid } else { hi = mid }
    }
    let x = (0.5 * (lo + hi)).exp_det();
    // What the bisection leaves over (tiny, or more if almost full) is shared out evenly.
    let fix = total / sum_at(x).max(1e-300);
    ((0..grid.n).map(|a| at(x, a) * fix).collect(), total)
}
