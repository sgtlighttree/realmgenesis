//! A town: worked out once as a whole from a plain description, then cut into tiles.
//!
//! It grows the way old towns did. The roads that arrive find their way to the market square over
//! the easiest ground; the town fills what is quick to reach from there; side streets branch off,
//! houses line the streets, tall and close in the middle, with gardens at the rim. Then walls with
//! a gate at each road, a harbor where there is water, and fields in strips all around.

mod build;
mod fields;
mod plan;
mod villages;

pub use plan::even;
pub use villages::{village, village_site, VILLAGE_LEVEL};

use crate::{Cover, Detail, Frame, Piece, Scene};
use glam::{DVec2, DVec3};
use rg_geo::{CubeFace, DetMath, TileId};

/// How people there build. The names are in world files.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub enum Style {
    /// Steep red and brown gables, a church with a spire.
    Gabled,
    /// Low tiled roofs on ochre walls.
    Hipped,
    /// Flat roofs of clay and plaster, a domed temple.
    Flat,
    /// Round huts with thatch.
    Huts,
    /// Longhouses and cottages of wood.
    Longhouses,
    /// A giant tree in the middle, towers like trees, steep roofs that open.
    TreeCity,
    /// Streets in a grid, rows of houses, towers of glass.
    Modern,
    /// White towers between gardens, one building like a city in the middle.
    Future,
}

impl Style {
    /// Cars and machines, no walls, no castle.
    pub fn is_new(self) -> bool {
        matches!(self, Style::Modern | Style::Future)
    }
}

/// [`Site::share`] where nobody has changed it.
pub fn usual_share(style: Style) -> f64 {
    if style == Style::TreeCity { 0.8 } else { 0.5 }
}

/// What the world knows about a town.
#[derive(Clone, Debug)]
pub struct Site {
    pub middle: DVec3,
    /// The planet's.
    pub radius_m: f64,
    pub seed: u64,
    /// At least 20 are assumed.
    pub people: u32,
    pub style: Style,
    /// How many live in giant trees (tree city) or how much is towers (modern, future), 0 to 1. The others
    /// have low houses.
    pub share: f64,
    /// Where roads leave, radians clockwise from north.
    pub roads: Vec<f64>,
    pub walls: bool,
    /// Gets a keep.
    pub capital: bool,
}

/// Something that stands, in the town's own metres.
#[derive(Clone, Debug)]
pub struct Stands {
    pub at: DVec2,
    pub ground: f64,
    pub turn: f64,
    pub size: [f32; 3],
    pub model: u32,
    pub tint: [u8; 4],
    pub near: bool,
    pub far: bool,
}

/// A triangle that lies on the ground.
#[derive(Clone, Debug)]
pub struct Lies {
    pub at: [DVec2; 3],
    pub ground: [f32; 3],
    pub above: f32,
    pub color: [[u8; 4]; 3],
    pub far: bool,
}

pub struct Town {
    pub frame: Frame,
    pub stands: Vec<Stands>,
    pub lies: Vec<Lies>,
    /// Nothing of it is further from the middle, metres.
    pub reach_m: f64,
    /// Middle of the town to its rim, on average.
    pub size_m: f64,
    kept: Kept,
    kept_n: i32,
    kept_cell: f64,
}

/// What others have to leave alone, and where they may come in.
struct Kept {
    /// Cells where no wild tree may stand.
    cells: Vec<bool>,
    /// The main streets, from the edge of the plan to the market or to an older street.
    ways: Vec<Vec<DVec2>>,
}

/// The tile of this level that holds a direction.
pub fn tile_at(d: DVec3, level: u8) -> TileId {
    let (face, u, v) = CubeFace::from_dir(d);
    let n = (1u64 << level) as f64;
    let cell = |t: f64| ((t + 1.0) * 0.5 * n).clamp(0.0, n - 1.0) as u32;
    TileId { face, level, x: cell(u), y: cell(v) }
}

impl Town {
    /// Whether the ground there belongs to the town: streets, houses or fields.
    pub fn keeps(&self, d: DVec3) -> bool {
        if d.dot(self.frame.up) < 0.9 {
            return false;
        }
        let q = self.frame.at(d) / self.kept_cell + 0.5 * self.kept_n as f64;
        let (x, y) = (q.x.floor() as i32, q.y.floor() as i32);
        x >= 0 && y >= 0 && x < self.kept_n && y < self.kept_n && self.kept.cells[(y * self.kept_n + x) as usize]
    }

    /// Its main streets in its own metres, each from the edge of the plan to the market or to another
    /// street. They fade out over the last 90 m before 0.95 of half the plan: there a road goes on.
    pub fn ways(&self) -> &[Vec<DVec2>] {
        &self.kept.ways
    }

    /// Everything of the town on this tile. A piece belongs to the tile its middle is on.
    pub fn add_to(&self, tile: TileId, detail: Detail, scene: &mut Scene) {
        let to = Frame::of_tile(tile, self.frame.radius_m);
        let (u0, v0, u1, v1) = tile.uv_bounds();
        let corner = tile.face.uv_to_dir(u0, v0).distance(tile.face.uv_to_dir(u1, v1)) * self.frame.radius_m;
        if to.up.distance(self.frame.up) * self.frame.radius_m > self.reach_m + corner {
            return;
        }
        // North isn't quite the same way in both frames.
        let turn = self.frame.east.dot(to.north).atan2_det(self.frame.east.dot(to.east));
        let near = detail == Detail::Near;
        for s in self.stands.iter().filter(|s| if near { s.near } else { s.far }) {
            let d = self.frame.dir(s.at);
            if tile_at(d, tile.level) == tile {
                scene.pieces.push(Piece {
                    at: to.at(d).as_vec2().to_array(),
                    ground_m: s.ground as f32,
                    turn: (s.turn + turn).rem_euclid(std::f64::consts::TAU) as f32,
                    size: s.size,
                    model: s.model,
                    tint: s.tint,
                });
            }
        }
        for l in self.lies.iter().filter(|l| near || l.far) {
            if tile_at(self.frame.dir((l.at[0] + l.at[1] + l.at[2]) / 3.0), tile.level) == tile {
                scene.covers.extend((0..3).map(|k| Cover {
                    at: to.at(self.frame.dir(l.at[k])).as_vec2().to_array(),
                    ground_m: l.ground[k],
                    above_m: l.above,
                    color: l.color[k],
                }));
            }
        }
    }

    /// The tiles it touches.
    pub fn tiles(&self, level: u8) -> Vec<TileId> {
        let step = 300.0;
        let n = (self.reach_m / step).ceil() as i32 + 1;
        let mut out: Vec<TileId> = (-n..=n)
            .flat_map(|y| (-n..=n).map(move |x| DVec2::new(x as f64, y as f64) * step))
            .map(|p| tile_at(self.frame.dir(p), level))
            .collect();
        out.sort();
        out.dedup();
        out
    }
}
