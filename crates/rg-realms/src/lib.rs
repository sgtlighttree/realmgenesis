//! Cultures, states and borders (items 4 and 5 of the "alive world" layer in ROADMAP.md).
//! Design, sources and measurements: `docs/design/cultures-and-states.md`.
//!
//! ```text
//! terrain + people ─> ground (what a step costs, where rivers and crests stand in the way)
//!                       └> cultures (hearths, families, spread) ─> states (seats, spread) ─> provinces
//! hand edits ───────────────────┴──────────────────────────────────┴────────────────────────┘
//! each of the three ─> border lines
//! ```

mod borders;
mod cultures;
mod edits;
mod flood;
mod ground;
mod provinces;
mod relax;
mod states;
pub mod types;

pub use borders::{Border, BorderKind, Borders};
pub use edits::{painted, Claim, Edits, Paint, Shape, To};
pub use types::*;

use rg_tectonics::grid::Grid;

/// Divide a planet among cultures and states. Deterministic: the same input, parameters and
/// edits give the same result.
pub fn realms(input: &RealmsInput, params: &RealmParams, edits: &Edits) -> Realms {
    let grid = Grid::new(input.people.res);
    let ground = ground::Ground::new(input, &grid, params.seed);
    let (cultures, culture_of) = cultures::cultures(&ground, params, edits);
    let (states, state_of) = states::states(&ground, input.towns, &cultures, &culture_of, params, edits);
    let (provinces, province_of) = provinces::provinces(&ground, input.towns, &states, &state_of, &edits.province_paint);
    let land: Vec<bool> = ground.cells.iter().map(|c| c.is_land).collect();
    let field = |nodes: &[u16]| rg_geo::CubeField { res: grid.res, data: grid.sample_node.iter().map(|&a| nodes[a as usize]).collect() };
    let culture_shore = borders::with_coastal_water(&grid, &land, &culture_of);
    let state_shore = borders::with_coastal_water(&grid, &land, &state_of);
    let province_shore = borders::with_coastal_water(&grid, &land, &province_of);
    let mut steps = [0usize; 2];
    for a in (0..grid.n).filter(|&a| land[a]) {
        for (_, step) in ground.around(a).filter(|s| land[s.0]) {
            steps[usize::from(step.is_natural_border())] += 1;
        }
    }
    let state_lines = borders::trace(&grid, &land, &state_shore, &ground, None);
    Realms {
        natural_ground: steps[1] as f64 / (steps[0] + steps[1]).max(1) as f64,
        culture_borders: borders::trace(&grid, &land, &culture_shore, &ground, None).borders,
        province_borders: borders::trace(&grid, &land, &province_shore, &ground, Some(&state_lines)).borders,
        state_borders: state_lines.borders,
        culture: field(&culture_shore),
        state: field(&state_shore),
        province: field(&province_shore),
        cultures,
        states,
        provinces,
    }
}

/// Borders for any other division of the land, such as religions: `owner` with its strip of
/// coastal water, and the lines, which follow rivers and crests as those of states do.
/// `owner` has one value per sample of the realm grid; water counts for nothing.
pub fn outline(input: &RealmsInput, seed: u64, owner: &rg_geo::CubeField<u16>) -> (rg_geo::CubeField<u16>, Borders) {
    let grid = Grid::new(input.people.res);
    let ground = ground::Ground::new(input, &grid, seed);
    let land: Vec<bool> = ground.cells.iter().map(|c| c.is_land).collect();
    let of: Vec<u16> = (0..grid.n).map(|a| owner.data[grid.node_sample[a] as usize]).collect();
    let shore = borders::with_coastal_water(&grid, &land, &of);
    let borders = borders::trace(&grid, &land, &shore, &ground, None).borders;
    (rg_geo::CubeField { res: grid.res, data: grid.sample_node.iter().map(|&a| shore[a as usize]).collect() }, borders)
}

#[cfg(test)]
mod tests;
