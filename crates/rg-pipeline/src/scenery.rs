//! From a world to its scenery in 3D (`docs/design/scenery.md`): what the world knows about a town
//! and about a tile of 1.2 km, and the houses, trees, roads and bridges that follow from it.
//!
//! Nothing here is stored. [`Scenery::new`] once for a world, then [`Scenery::scene`] for each tile,
//! from any thread.

mod land;
mod lanes;
mod lines;
mod roads;
mod town;

#[cfg(test)]
mod tests;

pub use land::{Climate, Land, Water};
pub use lines::{Stretch, Way, WayKind};
pub use roads::Bridge;
pub use town::Built;

use crate::World;
use crate::alive::HandBuildings;
use crate::alive::rg_routes::Crossing;
use crate::river_lines::{Courses, STEPS, land_spans};
use glam::DVec3;
use lines::{Lines, rounded};
use rg_geo::TileId;
use rg_scenery::town::{Town, tile_at as tile_of};
use lanes::{Alone, Goal, Lane, Spot, Squares};
use rg_scenery::{Detail, LEVEL, Scene, snowed};
use rg_terrain::TerrainSampler;
use std::sync::OnceLock;

/// Where the roads, rivers and towns of a world are, by place.
pub struct Scenery {
    radius_m: f64,
    roads: Lines,
    rivers: Lines,
    /// Sorted by road.
    crossings: Vec<Crossing>,
    towns: Vec<Known>,
    /// Villages and their lanes, by the square of `VILLAGE_LEVEL`: where one stands, where its lane may
    /// lead, its houses, its lane. Each is worked out from those before it.
    spots: Squares<Option<Spot>>,
    goals: Squares<Vec<Goal>>,
    villages: Squares<Option<Town>>,
    lanes: Squares<Option<Result<Lane, Alone>>>,
    /// How people build where the user chose it.
    by_hand: Vec<HandBuildings>,
}

struct Known {
    /// Index into `society.settlements`.
    index: usize,
    dir: DVec3,
    /// Nothing of it is further from its middle, m.
    reach_m: f64,
    /// Worked out when somebody first looks at it.
    built: OnceLock<Built>,
}

/// The tile of [`LEVEL`] that a place is on. Every place is on exactly one.
pub fn tile_at(dir: DVec3) -> TileId {
    tile_of(dir, LEVEL)
}

impl Scenery {
    /// Everything as the app draws it: roads with their bends, rivers of the planet and of its
    /// close-ups. Make it again when the people, the land or the close-ups change.
    pub fn new(world: &World) -> Self {
        let radius_m = world.params.tectonics.radius_m;
        let mut roads = Lines::new(radius_m);
        let mut crossings = Vec::new();
        let mut towns = Vec::new();
        if let Some(a) = &world.alive {
            let mut routes = a.routes.clone();
            crate::alive::bend_roads(world.params.tectonics.seed, &mut routes);
            for r in &routes.roads {
                let kind = WayKind::of(r.class);
                roads.add(rounded(&r.line, radius_m).into_iter().map(|d| (d, 0.5 * kind.width_m())), kind);
            }
            crossings = routes.crossings;
            crossings.sort_by_key(|c| c.road);
            let known = |(index, t): (usize, &rg_settle::Settlement)| Known { index, dir: t.dir, reach_m: town::most_m(t.population), built: OnceLock::new() };
            towns = a.society.settlements.iter().enumerate().map(known).collect();
        }
        let mut rivers = Lines::new(radius_m);
        let windows = crate::close_up::windows(world);
        let bare = crate::terrain_sampler(world);
        if let Some(h) = &world.hydrology {
            let courses = Courses::new(&h.rivers, &windows);
            for i in courses.drawn() {
                let reach = courses.reach(i);
                // Inside a close-up its own rivers are drawn.
                if windows.iter().any(|w| [0.0, 1.0].iter().all(|&t| w.place(reach.at(t)).is_some_and(|at| w.contains(at)))) {
                    continue;
                }
                let half = 0.5 * crate::close_up::river_width_m(h.rivers[i].area_km2) as f64;
                for (t0, t1) in land_spans(&reach, &bare) {
                    rivers.add((0..=STEPS).map(|k| (reach.at(t0 + (t1 - t0) * k as f64 / STEPS as f64), half)), WayKind::River);
                }
            }
            let fjords = crate::close_up::without_own_fjords(world, crate::fjords::fjord_lines(h, &bare, 8));
            for (_, line) in &fjords {
                rivers.add(line[1..line.len() - 1].iter().map(|p| (p.dir, p.half_m)), WayKind::River);
            }
        }
        for (_, line) in crate::close_up::rivers(world) {
            // The first and last point only say which way it goes on.
            if line.len() >= 4 && line[1].kind != crate::close_up::Kind::Sand {
                rivers.add(line[1..line.len() - 1].iter().map(|p| (p.dir, 0.5 * p.width_m as f64)), WayKind::River);
            }
        }
        roads.sort();
        rivers.sort();
        let by_hand = world.alive.as_ref().map_or(Vec::new(), |a| world.params.alive.edits.buildings_now(world.params.tectonics.seed, &a.society, radius_m));
        Self { radius_m, roads, rivers, crossings, towns, spots: Squares::new(20_000), goals: Squares::new(20_000), villages: Squares::new(600), lanes: Squares::new(5_000), by_hand }
    }

    /// Points that it keeps of the roads and of the rivers.
    pub fn points(&self) -> [usize; 2] {
        [self.roads.count(), self.rivers.count()]
    }

    /// The towns (index into `society.settlements`) that reach into a tile, the largest first.
    pub fn towns_on(&self, tile: TileId) -> Vec<usize> {
        let frame = rg_scenery::Frame::of_tile(tile, self.radius_m);
        let half = land::half_diagonal_m(tile, &frame);
        let near = |t: &&Known| t.dir.distance(frame.up) * self.radius_m < t.reach_m + half;
        self.towns.iter().filter(near).map(|t| t.index).collect()
    }

    /// A town with its houses. Built once; a second thread that asks waits for it.
    pub fn town(&self, world: &World, sampler: &TerrainSampler, index: usize) -> &Built {
        self.towns[index].built.get_or_init(|| self.build(world, sampler, index))
    }

    /// What the world knows about a tile.
    pub fn land<'a>(&self, world: &'a World, sampler: &'a TerrainSampler, tile: TileId) -> Land<'a> {
        Land::new(self, world, sampler, tile)
    }

    /// What stands on a tile of [`LEVEL`]. `sampler`: the ground as it is shown
    /// (`close_up::display_sampler`).
    pub fn scene(&self, world: &World, sampler: &TerrainSampler, tile: TileId, detail: Detail) -> Scene {
        let land = self.land(world, sampler, tile);
        if land.is_all_water() {
            return Scene::default();
        }
        let towns: Vec<&Built> = self.towns_on(tile).into_iter().map(|k| self.town(world, sampler, k)).collect();
        let villages = self.villages_by(world, sampler, tile);
        let plans: Vec<&Town> = towns.iter().map(|t| &t.town).chain(villages.iter().filter_map(|v| (**v).as_ref())).collect();
        let mut scene = rg_scenery::scene(tile, self.radius_m, detail, &land, &plans);
        roads::lay(&land, &towns, detail, &mut scene);
        scene.pieces.sort_by_key(|p| p.model); // stable: within a model the order stays
        snow(&land, &mut scene);
        scene
    }
}

/// Snow on everything, as much as the ground has on the picture from space.
fn snow(land: &Land, scene: &mut Scene) {
    /// Streets lie higher than fields and yards (`Cover::above_m`). Feet and wheels keep them half clear.
    const STREETS_M: f32 = 0.13;
    let at = |at: [f32; 2]| land.climate(land.uv(glam::Vec2::from(at).as_dvec2())).snow;
    for p in &mut scene.pieces {
        p.tint[3] = 255 - (255.0 * at(p.at)).round() as u8;
    }
    for c in &mut scene.covers {
        let share = at(c.at) * if c.above_m > STREETS_M { 0.5 } else { 1.0 };
        let [r, g, b, a] = c.color;
        let [r, g, b] = snowed([r, g, b], share);
        c.color = [r, g, b, a];
    }
}
