//! Towns, woods, fields and roads in 3D, from a few dozen low-poly models
//! (`docs/design/scenery.md`): which model stands where. Drawing them is `rg-render`'s part.
//!
//! Nothing here is stored: the same world gives the same scenery, piece by piece, on every computer.

pub mod frame;
pub mod kit;
pub mod land;
pub mod town;
pub mod woods;

pub use frame::Frame;
pub use land::{Climate, Land};
pub use town::{Site, Style, Town};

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
    /// sRGB. Alpha: 255 without snow, 0 deep in it ([`Piece::with_snow`]).
    pub tint: [u8; 4],
}

/// The alpha of the covers where lamps shine at night: as good as 255, but the shader knows them by it.
pub const LAMPLIT: u8 = 254;

/// Snow as the picture from space shows it, sRGB.
pub const SNOW: [u8; 3] = [234, 238, 244];

/// A color under this share of snow (0 to 1).
pub fn snowed(color: [u8; 3], share: f32) -> [u8; 3] {
    std::array::from_fn(|k| (color[k] as f32 + (SNOW[k] as f32 - color[k] as f32) * share).round() as u8)
}

impl Piece {
    /// What a face of this color looks like with the snow on it; `up`: z of its normal. Roofs and the
    /// boughs of firs hold the snow, walls don't. `vs_piece` in `scenery.wgsl` does the same.
    pub fn with_snow(&self, color: [u8; 3], up: f32) -> [u8; 3] {
        let holds = ((up - 0.1) / 0.4).clamp(0.0, 1.0);
        snowed(color, (1.0 - self.tint[3] as f32 / 255.0) * holds * holds * (3.0 - 2.0 * holds))
    }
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

/// Limits for the pieces on a tile.
pub const MOST_NEAR: usize = 20_000;
pub const MOST_FAR: usize = 2_000;

/// Everything on one tile: towns with their fields, and the trees around them. `towns` may hold
/// more than touch the tile. It knows nothing of the planet but what `land` says.
pub fn scene(tile: rg_geo::TileId, radius_m: f64, detail: Detail, land: &dyn Land, towns: &[&Town]) -> Scene {
    let mut all = Scene::default();
    for town in towns {
        town.add_to(tile, detail, &mut all);
    }
    let most = if detail == Detail::Near { MOST_NEAR } else { MOST_FAR };
    let free = most.saturating_sub(all.pieces.len());
    let taken = |d| towns.iter().any(|t| t.keeps(d));
    all.pieces.extend(woods::trees(tile, radius_m, detail, land, &taken, free));
    all.covers.extend(woods::floor(tile, radius_m, land, &taken));
    all.pieces.truncate(most);
    all.pieces.sort_by_key(|p| p.model);
    all
}
