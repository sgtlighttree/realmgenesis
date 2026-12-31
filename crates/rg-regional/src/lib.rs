//! Regional bakes ("Gaea mode", R4; `docs/design/regional-bakes.md`): a window of 150-600 km
//! solved on its own grid of 150-300 m cells, with its own rivers.
//!
//! The land wears down under its own rivers, step by step, until their valleys have settled
//! ([`evolve`]), with the rock the planet was made from (`rg_erosion::refine_aged::AgedLand`). The
//! committed planet decides everything larger than about one of its cells: heights, coasts, where
//! big rivers enter and leave and how much they carry.
//!
//! - [`window`]: the window's projection and its grid.
//! - [`planet`]: the committed planet as the window sees it: heights, river tree, rock, uplift.
//! - [`fabric`]: rock layers, faults and blocks finer than the planet knows them.
//! - [`bake`]: puts a window together.
//! - [`evolve`]: the solve.
//! - [`closer`]: a finer window inside one that is baked already.
//! - [`floors`]: the flat floors of larger valleys.
//! - [`ice`]: what the glaciers of the ice ages did to it.
//! - [`strata`]: flat-lying hard and soft layers, if the author wants them.
//! - [`shape`]: what the author wants more or less of.

pub mod bake;
pub mod closer;
pub mod evolve;
pub mod fabric;
pub mod floors;
pub mod ice;
pub mod planet;
pub mod shape;
pub mod strata;
pub mod window;

#[cfg(test)]
mod tests;

pub use bake::{bake, bake_with_first, Bake, BakeParams};
pub use closer::{closer, Coarse};
pub use ice::IceAge;
pub use planet::{FjordBed, Planet, PlanetInput};
pub use rg_geo::Window;
pub use shape::LandShape;
