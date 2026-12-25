//! Regional bakes ("Gaea mode", R4; `docs/design/regional-bakes.md`): a window of 150-600 km
//! solved on its own grid of 150-300 m cells, with its own rivers.
//!
//! The land comes from the same physics as the planet: the uplift history the planet was made
//! from (`rg_erosion::refine_aged::AgedLand`) and the exact solution of the stream-power law
//! (`rg_erosion::transient::Walk`). The committed planet decides everything larger than about
//! one of its cells: heights, coasts, where big rivers enter and leave and how much they carry.
//!
//! - [`window`]: the window's projection and its grid.
//! - [`planet`]: the committed planet as the window sees it: heights, river tree, rock, uplift.
//! - [`bake`]: the solve.
//! - [`coast`]: the coast between the planet's cells.
//! - [`ice`]: what the glaciers of the ice ages did to it.

pub mod bake;
pub mod coast;
pub mod ice;
pub mod planet;
pub mod window;

#[cfg(test)]
mod tests;

pub use bake::{bake, Bake, BakeParams};
pub use ice::IceAge;
pub use planet::{Planet, PlanetInput};
pub use window::Window;
