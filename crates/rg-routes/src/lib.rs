//! Roads and sea routes: which towns are joined, along which line, and how long it takes
//! (stage 5 of the living world). Design and sources: `docs/design/alive-world-roads-and-provinces.md`.
//!
//! ```text
//! terrain, rivers, climate ─> land (what a step costs) ─> roads ─> network (lines, bridges, passes)
//! sea, wind, ice ──────────> sea (what a step costs) ──────────────┴> sea routes, ferries, river boats
//! ```

mod boats;
mod hand;
mod land;
mod lines;
mod network;
mod roads;
mod sea;
pub mod travel;
pub mod types;

pub use types::*;

use rg_tectonics::grid::Grid;

/// Cells per cube-face edge of the grid that roads are searched on: 20 km cells on an
/// Earth-sized planet. Towns stand about 100 km apart, so the 39 km cells of the society grid
/// would give a road between neighbours only two or three steps.
pub const ROAD_RES: u32 = 512;
/// The same for ships. The open sea has nothing to go round, so 39 km cells do.
pub const SEA_RES: u32 = 256;

/// Lay all roads and sea routes. Deterministic: the same input gives the same result, in any
/// order of the towns.
pub fn routes(input: &RoutesInput) -> Routes {
    let mut towns: Vec<TownAt> = input.towns.to_vec();
    towns.sort_by_key(|t| (std::cmp::Reverse(t.population), t.id)); // largest first
    let grid = Grid::new(ROAD_RES);
    let land = land::Land::new(input, &grid, &towns);
    let mut laid = roads::lay(&land, input, &towns);
    hand::apply(&land, input.edits, &towns, &mut laid);
    let mut routes = network::network(&land, &laid, &towns);
    let grid = Grid::new(SEA_RES);
    let sea = sea::Sea::new(input, &grid);
    sea::add_routes(&sea, &towns, &mut routes);
    boats::add_routes(input, &grid, &towns, &mut routes);
    routes.round();
    routes
}

#[cfg(test)]
mod tests;
