//! Close-ups in the app (`docs/design/close-ups.md`): making them on a thread, handing them to the
//! renderer, and how near the camera may get.

use crate::app::{now_s, RealmApp};
use crate::worldgen::{Job, Poll};
use glam::DVec3;
use rg_pipeline::close_up::{self, CloseUp, Preparation};
use rg_pipeline::alive::Alive;
use rg_pipeline::{Layer, Stage, World};
use rg_geo::Window;
use rg_pipeline::river_lines::mesh_height;
use rg_terrain::TileGenerator;
use rg_render::{CloseRiver, CloseUpImage, RiverPoint};
use std::collections::BTreeMap;
use std::sync::Arc;

/// A finished close-up, and what the next one of the same world can start from.
pub struct Made {
    prepared: Arc<Preparation>,
    close_up: CloseUp,
}

pub type CloseUpJob = Job<Made>;

impl CloseUpJob {
    fn make(world: Arc<World>, prepared: Option<Arc<Preparation>>, window: Window) -> Result<Self, String> {
        Self::spawn("close-up", now_s(), move |report| {
            let prepared = match prepared {
                Some(p) => p,
                None => Arc::new(close_up::prepare(&world, report)?),
            };
            let close_up = close_up::make(&world, &prepared, window, report)?;
            Some(Made { prepared, close_up })
        })
    }
}

#[derive(Default)]
pub struct CloseUps {
    pub job: Option<CloseUpJob>,
    /// Where that one goes.
    place: Option<Window>,
    /// Kept for the next one (about 70 MB). It fits only the world it was made from.
    prepared: Option<Arc<Preparation>>,
    /// `RG_CLOSE_UP`: made as soon as there is a world.
    pub at_start: Option<Window>,
    /// Pictures of the close-ups (by id) on the layers that take long to paint: Satellite, 0.2 s each.
    painted: BTreeMap<u32, Vec<u8>>,
}

impl CloseUps {
    /// The ground is another one now. Returns whether a close-up was in the making.
    pub fn new_world(&mut self) -> bool {
        self.prepared = None;
        self.job.take().is_some()
    }

    /// The climate or the ground has changed, and with it the colours.
    pub fn repaint(&mut self) {
        self.painted.clear();
    }

    /// Colours (RGBA) of a close-up of this world. `people`: as they are drawn.
    pub fn colours(&mut self, world: &World, c: &CloseUp, layer: Layer, people: Option<&Alive>) -> Vec<u8> {
        if layer != Layer::Satellite {
            return c.paint(world, layer, people);
        }
        self.painted.entry(c.id).or_insert_with(|| c.paint(world, layer, None)).clone()
    }

    pub fn making(&self) -> Option<&Window> {
        self.place.as_ref().filter(|_| self.job.is_some())
    }

    pub fn busy(&self) -> bool {
        self.job.is_some() || self.at_start.is_some()
    }
}

/// A window of the usual number of samples, km across, on a planet of this radius.
pub fn window(lat_deg: f64, lon_deg: f64, km: f64, radius_m: f64) -> Window {
    Window::new(lat_deg, lon_deg, km * 1000.0, close_up::SAMPLES, radius_m)
}

/// Why there can't be one more, if there can't.
pub fn why_not(app: &RealmApp, world: &World) -> Option<&'static str> {
    if cfg!(target_arch = "wasm32") {
        Some("Close-ups can only be made in the app for Mac, Windows and Linux.")
    } else if app.generating() {
        Some("The next world is on its way.")
    } else if app.close_ups.job.is_some() {
        Some("One close-up at a time.")
    } else if !close_up::can_have(world) {
        Some("This world can't have close-ups: it was made without rivers or in the quick way. World, Detail, More has both.")
    } else if world.close_ups.len() >= close_up::MOST {
        Some("This world has as many close-ups as it can hold. Remove one first.")
    } else {
        None
    }
}

/// Start making one.
pub fn start(app: &mut RealmApp, window: Window) {
    let Some(world) = &app.world else { return };
    let refused = why_not(app, world).or(close_up::overlaps(world, &window).then_some("Close-ups can't overlap."));
    if let Some(why) = refused {
        return app.log(why);
    }
    match CloseUpJob::make(Arc::clone(world), app.close_ups.prepared.clone(), window) {
        Ok(job) => (app.close_ups.job, app.close_ups.place) = (Some(job), Some(window)),
        Err(e) => app.log(format!("⚠ Couldn't start the close-up: {e}")),
    }
}

pub fn remove(app: &mut RealmApp, rs: &egui_wgpu::RenderState, id: u32) {
    app.finished_maps.forget_ground();
    let Some(world) = &mut app.world else { return };
    Arc::make_mut(world).close_ups.retain(|c| c.id != id);
    app.close_ups.painted.remove(&id); // the next one can get the same id
    app.after_close_ups_changed(rs);
}

/// What it is doing, and how much of that is done. The first close-up of a world needs the history of
/// its land first, which the pipeline reports in the words of making a world.
pub fn progress(job: &CloseUpJob) -> (&'static str, f32) {
    match job.latest {
        _ if job.cancelling() => ("stopping", 0.0),
        Some(p) if p.stage == Stage::CloseUp => ("carving the land", p.step as f32 / p.steps.max(1) as f32),
        _ => ("reading the land's history", 0.0),
    }
}

/// Take a finished one over.
pub fn poll(app: &mut RealmApp, rs: &egui_wgpu::RenderState, ctx: &egui::Context) {
    let Some(job) = &mut app.close_ups.job else { return };
    let (started, cancelled) = (job.started_s, job.cancelling());
    let mut why = String::new();
    let made = match job.poll().1 {
        Poll::Working => return ctx.request_repaint_after(std::time::Duration::from_millis(100)),
        Poll::Done(made) => Some(*made),
        Poll::Cancelled => None,
        Poll::Failed(text) => {
            why = text;
            None
        }
    };
    app.close_ups.job = None;
    let (Some(made), Some(world)) = (made, &mut app.world) else {
        return app.log(if cancelled { "Close-up stopped.".into() } else { format!("⚠ The close-up couldn't be made ({why}).") });
    };
    app.close_ups.prepared = Some(made.prepared);
    app.finished_maps.forget_ground();
    Arc::make_mut(world).close_ups.push(Arc::new(made.close_up));
    app.log(format!("Close-up ready in {:.0} s", now_s() - started));
    app.after_close_ups_changed(rs);
}

/// What the renderer needs besides the colours, which follow the layer.
pub fn images(world: &World) -> Vec<CloseUpImage> {
    world.close_ups.iter().map(|c| CloseUpImage { window: c.window, ground: c.relief() }).collect()
}

/// Their rivers, on the terrain as `tiles` draws it. Like the planet's (`river_lines::mesh_height`)
/// they'd sink under it in narrow valleys.
pub fn river_lines(world: &World, tiles: &TileGenerator, field_width: u32) -> Vec<Vec<RiverPoint>> {
    let point = |p: &close_up::RiverPoint, level: u8| RiverPoint {
        dir: p.dir,
        height_m: p.height_m.max(mesh_height(&tiles.sampler, level, p.dir) as f32),
        bonus: rg_pipeline::river_lines::bonus_of(p.area_km2 as f64, field_width) as f32,
        water: None,
        close: Some(CloseRiver { half_m: 0.5 * p.width_m, seen_m: p.seen_m }),
    };
    let of = |c: &CloseUp| {
        let level = tiles.patch_level(&c.window);
        c.rivers().iter().map(|line| line.iter().map(|p| point(p, level)).collect()).collect::<Vec<_>>()
    };
    world.close_ups.iter().flat_map(|c| of(c)).collect()
}

/// Metres between the finest samples at a place, for how near the camera may get. It rises evenly
/// with the distance from a close-up, so the view never jumps at its edge.
pub fn texel_m(world: &World, dir: DVec3, planet_m: f64) -> f64 {
    /// Texel per distance: at the usual 32 pixels a texel the camera may then be about as near as
    /// the close-up's edge is.
    const RISE: f64 = 1.0 / 40.0;
    world.close_ups.iter().map(|c| c.window.cell_m() + RISE * c.window.distance_m(dir)).fold(planet_m, f64::min)
}
