//! Where people live: habitability, carrying capacity, population density, and settlements
//! with their capitals and ports (items 1 and 3 of the "alive world" layer in ROADMAP.md).
//! Design, sources and measurements: `docs/design/settlements.md`.
//!
//! ```text
//! world fields ─> sites (rivers, coasts, harbours; fine grid)
//!              └> cells (land share, climate, habitability; society grid)
//!                   └> people (capacity, density) ─> places (spacing by travel time, sizes)
//! ```

mod by_hand;
mod habitat;
mod people;
mod place;
mod sites;
mod tech;
mod travel;
pub mod types;

pub use place::{MIN_POPULATION, MIN_SPACING_H, RANK_SIZE_SLOPE};
pub use habitat::Climate;
pub use by_hand::{HandTown, Settled, TOWN_REACH_KM, places};
pub use tech::{DEFAULT_FILL, MEDIEVAL_WORLD_DENSITY};
pub use types::*;

use rg_geo::CubeField;
use rg_tectonics::grid::Grid;

/// Populate a planet. Deterministic: the same input and parameters give the same result.
pub fn settle(input: &SettleInput, params: &SettleParams) -> Society {
    settle_by_hand(input, params, &[]).society
}

/// Populate a planet, and then change the towns the user changed.
pub fn settle_by_hand(input: &SettleInput, params: &SettleParams, edits: &[HandTown]) -> Settled {
    let grid = Grid::new(SOCIETY_RES);
    let mut sites = sites::find(input, &grid);
    let cells = habitat::cells(input, &grid, &sites.discharge);
    sites.koppen = cells.iter().map(|c| c.koppen).collect();
    let best = params.tech.best_land_per_km2();
    let capacity: Vec<f64> = cells.iter().map(|c| best * c.habitability).collect();
    let (density, total) = people::density(&grid, &cells, &capacity, params);
    let travel = travel::Travel::new(&grid, &cells, input.radius_m);
    let settlements = place::settlements(&grid, &cells, &sites, &travel, &density, total, params);

    // The people in the listed settlements come out of the countryside, everywhere alike.
    let urban: f64 = settlements.iter().map(|s| s.population as f64).sum();
    let rural = if total > 0.0 { (1.0 - urban / total).max(0.0) } else { 0.0 };
    let field = |f: &dyn Fn(usize) -> f64| CubeField { res: SOCIETY_RES, data: grid.sample_node.iter().map(|&a| f(a as usize) as f32).collect() };
    let society = Society {
        habitability: field(&|a| cells[a].habitability),
        capacity_per_km2: field(&|a| capacity[a]),
        rural_per_km2: field(&|a| density[a] * rural),
        land_km2: field(&|a| cells[a].area_km2 * cells[a].land),
        settlements,
        total_population: total,
    };
    by_hand::apply(input, &grid, &sites, society, edits)
}

#[cfg(test)]
mod tests;
