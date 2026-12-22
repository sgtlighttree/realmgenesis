//! Where people live: habitability, carrying capacity, population density, and settlements
//! with their capitals and ports (items 1 and 3 of the "alive world" layer in ROADMAP.md).
//! Design, sources and measurements: `docs/design/settlements.md`.

pub mod types;

pub use types::*;

#[cfg(test)]
mod tests {
    use super::*;
    use rg_tectonics::grid::Grid;

    /// The id is a pure function of the place and leads back to its own cell, also on cube
    /// edges, where samples exist twice.
    #[test]
    fn ids_depend_only_on_the_place() {
        let grid = Grid::new(SOCIETY_RES);
        for node in (0..grid.n).step_by(37).chain(grid.n - 600..grid.n) {
            let id = SettlementId::at(&grid, grid.dir[node]);
            assert!(id.cell_centre().distance(grid.dir[node]) < 1e-9);
            assert_eq!(SettlementId::at(&grid, id.cell_centre()), id);
        }
    }
}
