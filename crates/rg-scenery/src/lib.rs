//! Towns, woods, fields and roads in 3D, from a few dozen low-poly models
//! (`docs/design/scenery.md`): which model stands where. Drawing them is `rg-render`'s part.
//!
//! Nothing here is stored: the same world gives the same scenery, piece by piece, on every computer.

pub mod frame;
pub mod kit;

pub use frame::Frame;

use bytemuck::{Pod, Zeroable};

/// A corner of a model. Models are flat-shaded, so faces don't share corners.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Pod, Zeroable)]
pub struct Corner {
    /// Metres: x east, y north, z up. The model stands on z = 0 around the origin.
    pub at: [f32; 3],
    pub normal: [f32; 3],
    /// sRGB. Alpha: how much of the piece's own tint is mixed in (0 none, 255 all).
    pub color: [u8; 4],
}

#[derive(Clone, Debug, PartialEq)]
pub struct Model {
    pub name: &'static str,
    /// Counter-clockwise seen from outside.
    pub corners: Vec<Corner>,
    pub indices: Vec<u32>,
}

/// A model put somewhere: one instance for the GPU.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Pod, Zeroable)]
pub struct Piece {
    /// Metres east and north of the middle of the [`Frame`].
    pub at: [f32; 2],
    /// The ground there, metres above sea level, without exaggeration.
    pub ground_m: f32,
    /// Turned counter-clockwise, radians.
    pub turn: f32,
    /// Times as large, in the model's own x, y and z.
    pub size: [f32; 3],
    /// Index into [`kit::models`].
    pub model: u32,
    /// sRGB; alpha isn't used.
    pub tint: [u8; 4],
}

/// Flat things on the ground (streets, squares, fields, piers): triangles that follow it.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Pod, Zeroable)]
pub struct Cover {
    pub at: [f32; 2],
    /// The ground there, and so far the surface lies above it (streets over fields), metres.
    pub ground_m: f32,
    pub above_m: f32,
    /// sRGB; alpha fades into the ground.
    pub color: [u8; 4],
}

/// What stands on one tile of the cube-sphere ([`LEVEL`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Scene {
    /// Sorted by model, so each model is one range.
    pub pieces: Vec<Piece>,
    /// Three for each triangle, counter-clockwise from above.
    pub covers: Vec<Cover>,
}

/// Scenery comes in tiles of this level of the cube-sphere: about 1.2 km on a planet like Earth.
pub const LEVEL: u8 = 13;

/// How much of it: near ones have every house and tree, far ones merged blocks and clumps.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Detail {
    Near,
    Far,
}
