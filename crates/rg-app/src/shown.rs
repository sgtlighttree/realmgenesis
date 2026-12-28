//! What the app draws of a world that depends on its close-ups. Working it out takes seconds, so
//! the thread that makes a close-up does that too, and the app only hands it to the GPU.

use crate::app::RIVER_FIELD_SIZE;
use crate::close_ups;
use crate::ui::people::Marks;
use glam::DVec3;
use rg_pipeline::alive::Alive;
use rg_pipeline::fjords::FjordPoint;
use rg_pipeline::{close_up, layers, World};
use rg_render::{CloseUpImage, RiverImage, RiverPoint};
use rg_terrain::{TerrainSampler, TileGenerator};

/// Each with the sea at its mouth.
type Fjords = Vec<(DVec3, Vec<FjordPoint>)>;

/// Both at once, where there are threads.
fn join<A: Send, B: Send>(a: impl FnOnce() -> A + Send, b: impl FnOnce() -> B + Send) -> (A, B) {
    if cfg!(target_arch = "wasm32") {
        return (a(), b());
    }
    let priority = rg_geo::Priority::here();
    std::thread::scope(|threads| {
        let a = threads.spawn(move || {
            priority.take_on();
            a()
        });
        let b = b();
        (a.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic)), b)
    })
}

pub struct Shown {
    /// The surface with the close-ups in place.
    pub terrain: TerrainSampler,
    pub images: Vec<CloseUpImage>,
    /// Rivers in the close-ups, and the planet's around them.
    pub close_rivers: Vec<Vec<RiverPoint>>,
    pub rivers: Vec<Vec<RiverPoint>>,
    /// The planet's rivers as they look from afar.
    pub river_field: Option<RiverImage>,
    pub fjords: Fjords,
    pub people: (Option<Alive>, Marks),
}

impl Shown {
    /// `planet_level`: the finest level of tiles outside close-ups.
    pub fn of(world: &World, planet_level: u8) -> Self {
        let terrain = close_up::display_sampler(world);
        let tiles = TileGenerator { sampler: terrain.clone(), planet_level };
        let own = || join(|| close_ups::images(world), || close_ups::river_lines(world, &tiles, RIVER_FIELD_SIZE.0));
        let planet = || join(|| planet_rivers(world, &terrain.bare(), planet_level), || river_field(world));
        let (((images, close_rivers), ((rivers, fjords), river_field)), people) = join(|| join(own, planet), || crate::ui::people::make_drawn(world, &terrain));
        Self { images, close_rivers, rivers, river_field, fjords, people, terrain }
    }
}

/// Rivers as lines for the near view (`docs/design/river-lines.md`), and fjords. They lie on the
/// finest terrain tiles, and are the planet's own: inside a close-up they aren't drawn.
fn planet_rivers(world: &World, terrain: &TerrainSampler, planet_level: u8) -> (Vec<Vec<RiverPoint>>, Fjords) {
    let Some(hy) = &world.hydrology else { return Default::default() };
    let point = |p: rg_pipeline::river_lines::LinePoint| RiverPoint { dir: p.dir, height_m: p.height_m as f32, bonus: p.bonus as f32, water: None, close: None };
    let lines = rg_pipeline::river_lines::river_lines(&hy.rivers, &close_up::windows(world), terrain, planet_level, RIVER_FIELD_SIZE.0);
    let fjords = rg_pipeline::fjords::fjord_lines(hy, terrain, planet_level);
    (lines.into_iter().map(|line| line.into_iter().map(point).collect()).collect(), close_up::without_own_fjords(world, fjords))
}

/// Their own picture of distances, finer than the layers (s08b).
pub fn river_field(world: &World) -> Option<RiverImage> {
    let (width, height) = RIVER_FIELD_SIZE;
    world.hydrology.as_ref().map(|hy| RiverImage { width, height, field: layers::bake_rivers(width, height, &hy.rivers, &close_up::windows(world)) })
}
