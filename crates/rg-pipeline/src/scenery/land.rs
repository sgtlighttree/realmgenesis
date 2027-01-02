//! The ground of one tile: its heights, its water, its climate, and the roads and rivers on it.

use super::lines::{Lines, Way};
use super::roads::Bridge;
use super::{Scenery, roads, tile_at};
use crate::World;
use crate::layers::{ClimateSample, snow_share};
use crate::looks::survey::{cover_of, step};
use glam::{DVec2, DVec3};
use rg_climate::Koppen;
use rg_geo::{DetMath, TileId};
use rg_noise::{Fbm, pcg3d, salt};
use rg_scenery::Frame;
use rg_scenery::land::{Climate as Trees, Land as Ground};
use rg_terrain::TerrainSampler;

/// Heights are read at so many points along a tile and one more (38 m apart on an Earth).
const CELLS: usize = 32;
/// The same for climate, farmland and where the woods begin.
const COARSE: usize = 16;

const STREAM_WOODS: u32 = 0x5CE_0000;
const STREAM_FARMS: u32 = 0x5CE_0100;

/// From the middle of a tile to its farthest corner.
pub(super) fn half_diagonal_m(tile: TileId, frame: &Frame) -> f64 {
    corners(tile, frame).into_iter().map(DVec2::length).fold(0.0, f64::max)
}

/// Counter-clockwise from above. The edges between them are straight lines on the frame.
pub(super) fn corners(tile: TileId, frame: &Frame) -> [DVec2; 4] {
    let (u0, v0, u1, v1) = tile.uv_bounds();
    [(u0, v0), (u1, v0), (u1, v1), (u0, v1)].map(|(u, v)| frame.at(tile.face.uv_to_dir(u, v)))
}

/// What is wet where: seas, lakes and arms of the sea. Rivers are lines ([`Lines`]).
pub struct Water<'a> {
    pub world: &'a World,
    pub sampler: &'a TerrainSampler,
}

impl Water<'_> {
    pub fn at(&self, dir: DVec3) -> bool {
        let shown = rg_geo::layered(self.world.close_ups.iter().map(|c| &c.window), dir);
        if let Some(c) = shown.map(|l| &self.world.close_ups[l.main()])
            && let Some((x, y)) = c.window.place(dir)
        {
            let near = |v: f64| (v.round().max(0.0) as usize).min(c.window.n - 1);
            let k = near(y) * c.window.n + near(x);
            return c.is_sea(k) || c.is_lake(k);
        }
        let lakes = self.world.hydrology.as_ref().map(|h| &h.lake_depth_m);
        self.sampler.land_share(dir) <= 0.0 || lakes.is_some_and(|l| rg_terrain::lake_share(l, dir) > 0.0)
    }
}

/// What grows at a place, each 0 to 1.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Climate {
    /// How much of the land is under trees of each kind.
    pub jungle: f32,
    pub conifer: f32,
    pub broadleaf: f32,
    /// Grassland with single trees, in hot countries.
    pub savanna: f32,
    /// How much of it is tilled.
    pub farmed: f32,
    /// How much snow covers the ground on the picture from space.
    pub snow: f32,
    /// Dry summers: pines, cypresses and bushes.
    pub dry_summer: f32,
    pub desert: f32,
}

impl Climate {
    pub fn trees(&self) -> f32 {
        self.jungle + self.conifer + self.broadleaf
    }

    /// The kinds of trees there as `rg-scenery` has them. Where several grow, `dice` (0 to 1) picks one.
    pub fn kind(&self, dice: f32) -> Trees {
        let all = self.trees();
        let dice = dice * all.max(self.savanna);
        if all <= 0.02 && self.savanna <= 0.02 {
            if self.desert > 0.5 { Trees::Desert } else { Trees::Bare }
        } else if self.savanna > all {
            Trees::Savanna
        } else if dice < self.jungle {
            Trees::Hot
        } else if dice < self.jungle + self.conifer {
            Trees::Cold
        } else if self.dry_summer > 0.5 {
            Trees::DrySummer
        } else {
            Trees::Mild
        }
    }

    fn mix(&self, o: &Self, t: f32) -> Self {
        let m = |a: f32, b: f32| a + (b - a) * t;
        Self {
            jungle: m(self.jungle, o.jungle),
            conifer: m(self.conifer, o.conifer),
            broadleaf: m(self.broadleaf, o.broadleaf),
            savanna: m(self.savanna, o.savanna),
            farmed: m(self.farmed, o.farmed),
            snow: m(self.snow, o.snow),
            dry_summer: m(self.dry_summer, o.dry_summer),
            desert: m(self.desert, o.desert),
        }
    }
}

/// People live from the land around them: with so many to the km² nearly all of it is tilled.
const ALL_TILLED_PER_KM2: f32 = 70.0;

impl Climate {
    /// `height_m`: of the ground there; `rise`: metres up for each metre along.
    pub fn at(world: &World, dir: DVec3, height_m: f32, rise: f32) -> Self {
        let (lat, lon) = (dir.z.clamp(-1.0, 1.0).asin_det(), dir.y.atan2_det(dir.x));
        let s = ClimateSample::at(world, lat, lon, height_m);
        let people = world.alive.as_ref().map_or(0.0, |a| a.society.rural_per_km2.sample(dir).max(0.0));
        // The woods as they would be without people: fields are cut out of them place by place.
        let c = cover_of(&s, lat, 0.0);
        let k = s.koppen(lat);
        let hot = s.t.iter().copied().fold(f32::MAX, f32::min);
        // Nothing holds on rock steeper than about 40 degrees.
        let holds = 1.0 - step(0.6, 0.95, rise);
        let hostile = matches!(k, Koppen::BWh | Koppen::BWk | Koppen::ET | Koppen::EF);
        let trees = if hostile { 0.0 } else { holds };
        Self {
            jungle: c.jungle * trees,
            conifer: c.conifer * trees,
            broadleaf: c.broadleaf * trees,
            savanna: if hostile { 0.0 } else { holds * step(12.0, 17.0, hot) * (1.0 - step(0.25, 0.6, c.jungle + c.broadleaf + c.conifer)) },
            farmed: if hostile { 0.0 } else { (people / ALL_TILLED_PER_KM2).min(0.9) * (1.0 - step(0.1, 0.25, rise)) },
            snow: snow_share(&s),
            dry_summer: matches!(k, Koppen::Csa | Koppen::Csb | Koppen::Csc) as u32 as f32,
            desert: c.desert,
        }
    }
}

/// One tile, ready to have things put on it.
pub struct Land<'a> {
    pub tile: TileId,
    pub frame: Frame,
    /// Counter-clockwise from above, metres on the frame.
    pub corners: [DVec2; 4],
    pub water: Water<'a>,
    pub seed: u64,
    /// Roads and rivers on the tile and close to it.
    pub roads: Vec<Way>,
    pub rivers: Vec<Way>,
    pub bridges: Vec<Bridge>,
    height: Vec<f32>,
    wet: Vec<bool>,
    climate: Vec<Climate>,
    /// 0 to 1, about even: woods stand where this is below their share, fields likewise.
    woods: Vec<f32>,
    farms: Vec<f32>,
}

/// The value at a place of a square of `n` cells a side; `u` and `v` from 0 to 1.
fn cell(n: usize, u: f64, v: f64) -> (usize, [f32; 2]) {
    let at = |c: f64| {
        let x = (c * n as f64).clamp(0.0, n as f64);
        let i = (x as usize).min(n - 1);
        (i, (x - i as f64) as f32)
    };
    let ((i, fx), (j, fy)) = (at(u), at(v));
    (j * (n + 1) + i, [fx, fy])
}

fn between(values: &[f32], n: usize, u: f64, v: f64) -> f32 {
    let (k, [fx, fy]) = cell(n, u, v);
    let m = |a: f32, b: f32, t: f32| a + (b - a) * t;
    m(m(values[k], values[k + 1], fx), m(values[k + n + 1], values[k + n + 2], fx), fy)
}

/// Noise whose largest waves are `long_m` metres, as a share from 0 to 1 that is about even.
fn share(dir: DVec3, radius_m: f64, long_m: f64, salt: u32) -> f32 {
    let n = Fbm { octaves: 4, frequency: radius_m / long_m, lacunarity: 2.1, gain: 0.55 }.sample(dir, salt);
    // About a bell curve 0.2 wide, turned into its share of what lies below.
    (0.5 + 0.5 * (n / 0.26).tanh_det()) as f32
}

impl<'a> Land<'a> {
    pub(super) fn new(known: &Scenery, world: &'a World, sampler: &'a TerrainSampler, tile: TileId) -> Self {
        let radius_m = known.radius_m;
        let frame = Frame::of_tile(tile, radius_m);
        let corners = corners(tile, &frame);
        let water = Water { world, sampler };
        let (u0, v0, u1, v1) = tile.uv_bounds();
        let grid = |n: usize| (0..(n + 1) * (n + 1)).map(move |k| tile.face.uv_to_dir(u0 + (u1 - u0) * (k % (n + 1)) as f64 / n as f64, v0 + (v1 - v0) * (k / (n + 1)) as f64 / n as f64));
        let wet: Vec<bool> = grid(CELLS).map(|d| water.at(d)).collect();
        let seed = world.params.tectonics.seed;
        let mut land = Self { tile, frame, corners, water, seed, roads: Vec::new(), rivers: Vec::new(), bridges: Vec::new(), height: Vec::new(), wet, climate: Vec::new(), woods: Vec::new(), farms: Vec::new() };
        if land.is_all_water() {
            return land;
        }
        land.height = grid(CELLS).map(|d| sampler.macro_height(d).max(0.0) as f32).collect();
        // Room for a bridge that begins on the next tile.
        let reach = half_diagonal_m(tile, &frame) + 400.0;
        let near = |lines: &Lines| lines.near(&frame, reach);
        land.roads = near(&known.roads);
        land.roads.extend(known.lanes_near(world, sampler, &frame, reach - 300.0));
        land.rivers = near(&known.rivers);
        land.bridges = roads::bridges(&land, &known.crossings);
        let cell_m = (corners[1] - corners[0]).length() / CELLS as f64;
        let coarse = grid(COARSE).enumerate().map(|(k, d)| {
            let (x, y) = (k % (COARSE + 1) * (CELLS / COARSE), k / (COARSE + 1) * (CELLS / COARSE));
            let h = |x: usize, y: usize| land.height[y.min(CELLS) * (CELLS + 1) + x.min(CELLS)];
            // One-sided at two edges of the tile, where the same place has another slope from next door:
            // too little to see.
            let (x0, y0) = (x.min(CELLS - 1), y.min(CELLS - 1));
            let rise = (h(x0 + 1, y0) - h(x0, y0)).hypot_det(h(x0, y0 + 1) - h(x0, y0)) / cell_m as f32;
            (Climate::at(world, d, h(x, y), rise), share(d, radius_m, 1400.0, salt(seed, STREAM_WOODS)), share(d, radius_m, 2600.0, salt(seed, STREAM_FARMS)))
        });
        let (mut climate, mut woods, mut farms) = (Vec::new(), Vec::new(), Vec::new());
        for (c, w, f) in coarse {
            climate.push(c);
            woods.push(w);
            farms.push(f);
        }
        (land.climate, land.woods, land.farms) = (climate, woods, farms);
        land
    }

    /// Nothing but sea or lake (seen from a few hundred points).
    pub fn is_all_water(&self) -> bool {
        self.wet.iter().all(|w| *w)
    }

    /// The direction of a place on the tile, `u` and `v` from 0 to 1 across it.
    pub fn dir(&self, u: f64, v: f64) -> DVec3 {
        let (u0, v0, u1, v1) = self.tile.uv_bounds();
        self.tile.face.uv_to_dir(u0 + (u1 - u0) * u, v0 + (v1 - v0) * v)
    }

    /// The other way, from metres on the frame. Outside the tile below 0 or above 1.
    pub fn uv(&self, at: DVec2) -> (f64, f64) {
        let (u0, v0, u1, v1) = self.tile.uv_bounds();
        let (n, eu, ev) = self.tile.face.frame();
        let d = self.frame.dir(at);
        let c = |e: DVec3| (d.dot(e) / d.dot(n)).atan_det() / std::f64::consts::FRAC_PI_4;
        ((c(eu) - u0) / (u1 - u0), (c(ev) - v0) / (v1 - v0))
    }

    /// Whether the tile has the middle of a thing that stands here.
    pub fn holds(&self, at: DVec2) -> bool {
        tile_at(self.frame.dir(at)) == self.tile
    }

    /// Height of the ground on the tile.
    pub fn ground(&self, (u, v): (f64, f64)) -> f32 {
        between(&self.height, CELLS, u, v)
    }

    /// Height of the ground anywhere near the tile; slower.
    pub fn ground_at(&self, at: DVec2) -> f32 {
        self.water.sampler.macro_height(self.frame.dir(at)).max(0.0) as f32
    }

    /// Sea or lake on the tile.
    pub fn is_wet(&self, (u, v): (f64, f64)) -> bool {
        let (k, _) = cell(CELLS, u, v);
        let wet = [k, k + 1, k + CELLS + 1, k + CELLS + 2].map(|k| self.wet[k]);
        wet != [false; 4] && (wet == [true; 4] || self.water.at(self.dir(u, v)))
    }

    /// How far it is to the nearest river bank, m; below 0 in the river.
    pub fn to_river(&self, at: DVec2) -> f64 {
        self.rivers.iter().map(|w| w.stretch.gap(at)).fold(f64::MAX, f64::min)
    }

    /// How far it is to the edge of the nearest road, m.
    pub fn to_road(&self, at: DVec2) -> f64 {
        self.roads.iter().map(|w| w.stretch.gap(at)).fold(f64::MAX, f64::min)
    }

    pub fn climate(&self, (u, v): (f64, f64)) -> Climate {
        let (k, [fx, fy]) = cell(COARSE, u, v);
        let c = &self.climate;
        c[k].mix(&c[k + 1], fx).mix(&c[k + COARSE + 1].mix(&c[k + COARSE + 2], fx), fy)
    }

    /// Between 0 and 1: woods stand where this is below their share of the land.
    pub fn woods(&self, (u, v): (f64, f64)) -> f32 {
        between(&self.woods, COARSE, u, v)
    }

    /// The same for fields.
    pub fn farms(&self, (u, v): (f64, f64)) -> f32 {
        between(&self.farms, COARSE, u, v)
    }

    fn uv_of(&self, d: DVec3) -> (f64, f64) {
        self.uv(self.frame.at(d))
    }
}

/// What `rg_scenery::scene` asks when it plants trees.
impl Ground for Land<'_> {
    fn height_m(&self, d: DVec3) -> f64 {
        self.ground(self.uv_of(d)) as f64
    }

    fn water(&self, d: DVec3) -> bool {
        const ROOM_M: f64 = 3.5;
        let at = self.frame.at(d);
        self.to_river(at) < ROOM_M || self.is_wet(self.uv(at))
    }

    /// Woods have edges: trees stand close inside and apart outside. Fields are cut out of them.
    fn woods(&self, d: DVec3) -> f32 {
        let uv = self.uv_of(d);
        let c = self.climate(uv);
        let farms = step(-0.03, 0.03, self.farms(uv) - c.farmed);
        let inside = step(-0.06, 0.06, c.trees() - self.woods(uv));
        (inside * farms).max(0.12 * c.savanna)
    }

    fn climate(&self, d: DVec3) -> Trees {
        let at = self.frame.at(d);
        let dice = pcg3d(at.x.to_bits() as u32, (at.y * 64.0) as i32 as u32, (at.x * 64.0) as i32 as u32).0;
        Land::climate(self, self.uv(at)).kind(dice as f32 / u32::MAX as f32)
    }
}
