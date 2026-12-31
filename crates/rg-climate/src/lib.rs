//! `rg-climate`: monthly climate and Köppen-Geiger classes for an arbitrary planet.
//!
//! [`climate`] is the model ([`physics`]): heat, wind, ocean currents and water, a few times
//! around, fitted on Earth. About 1.6 s for 360x180 cells on four cores. The result does not
//! depend on the number of threads.

pub mod by_hand;
pub mod derived;
pub mod water;
pub mod circulation;
pub mod ebm;
pub mod geography;
pub mod grid;
pub mod insolation;
pub mod koppen;
pub mod synthetic;
pub mod physics;
pub mod storms;
pub mod sweep;
#[cfg(test)]
mod tests;
pub mod types;

pub use grid::LatLonGrid;
pub use koppen::Koppen;
pub use physics::climate;
pub use types::{ClimateFields, ClimateInput, Months, PlanetParams};
