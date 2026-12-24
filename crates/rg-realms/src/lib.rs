//! Cultures, states and borders (items 4 and 5 of the "alive world" layer in ROADMAP.md).
//! Design, sources and measurements: `docs/design/cultures-and-states.md`.
//!
//! ```text
//! terrain + people ─> ground (what a step costs, where rivers and crests stand in the way)
//!                       └> cultures (hearths, families, spread) ─> states (seats, spread)
//! hand edits ───────────────────┴──────────────────────────────────┘      └> border lines
//! ```

mod borders;
mod cultures;
mod edits;
mod flood;
mod ground;
mod relax;
mod states;
pub mod types;

pub use borders::{Border, BorderKind, Borders};
pub use edits::{Claim, Edits, Paint, Shape, To};
pub use types::*;

use rg_tectonics::grid::Grid;

/// Divide a planet among cultures and states. Deterministic: the same input, parameters and
/// edits give the same result.
pub fn realms(input: &RealmsInput, params: &RealmParams, edits: &Edits) -> Realms {
    let grid = Grid::new(input.people.res);
    let ground = ground::Ground::new(input, &grid, params.seed);
    let (cultures, culture_of) = cultures::cultures(&ground, params, edits);
    let (states, state_of) = states::states(&ground, input.towns, &cultures, &culture_of, params, edits);
    let land: Vec<bool> = ground.cells.iter().map(|c| c.is_land).collect();
    let field = |nodes: &[u16]| rg_geo::CubeField { res: grid.res, data: grid.sample_node.iter().map(|&a| nodes[a as usize]).collect() };
    let culture_shore = borders::with_coastal_water(&grid, &land, &culture_of);
    let state_shore = borders::with_coastal_water(&grid, &land, &state_of);
    let mut steps = [0usize; 2];
    for a in (0..grid.n).filter(|&a| land[a]) {
        for (_, step) in ground.around(a).filter(|s| land[s.0]) {
            steps[usize::from(step.is_natural_border())] += 1;
        }
    }
    Realms {
        natural_ground: steps[1] as f64 / (steps[0] + steps[1]).max(1) as f64,
        culture_borders: borders::trace(&grid, &land, &culture_shore, &ground),
        state_borders: borders::trace(&grid, &land, &state_shore, &ground),
        culture: field(&culture_shore),
        state: field(&state_shore),
        cultures,
        states,
    }
}

#[cfg(test)]
mod tests;
