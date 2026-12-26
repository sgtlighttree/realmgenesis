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
    /// None: only the preparation was wanted.
    close_up: Option<CloseUp>,
}

pub type CloseUpJob = Job<Made>;

impl CloseUpJob {
    fn make(world: Arc<World>, prepared: Option<Arc<Preparation>>, window: Option<Window>) -> Result<Self, String> {
        Self::spawn("close-up", now_s(), move |report| {
            let prepared = match prepared {
                Some(p) => p,
                None => Arc::new(close_up::prepare(&world, report)?),
            };
            let close_up = match window {
                Some(w) => Some(close_up::make(&world, &prepared, w, report)?),
                None => None,
            };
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
    /// The job is one that nobody asked for (`detail.rs`), only to look at.
    pub passing: bool,
    pub detail: crate::detail::Detail,
}

impl CloseUps {
    /// The ground is another one now. Returns whether a close-up was in the making.
    pub fn new_world(&mut self) -> bool {
        self.prepared = None;
        self.detail.forget();
        self.job.take().is_some() && !self.passing
    }

    pub fn is_prepared(&self) -> bool {
        self.prepared.is_some()
    }

    /// Give up the job, if nobody asked for it. Its thread ends at its next step.
    pub fn drop_passing(&mut self) {
        if self.passing && let Some(job) = self.job.take() {
            job.cancel();
        }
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

    /// The place of the one that the user asked for.
    pub fn making(&self) -> Option<&Window> {
        self.place.as_ref().filter(|_| self.job.is_some() && !self.passing)
    }

    /// The place of the one that nobody asked for.
    pub fn passing_place(&self) -> Option<&Window> {
        self.place.as_ref().filter(|_| self.job.is_some() && self.passing)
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
    } else if app.close_ups.job.is_some() && !app.close_ups.passing {
        Some("One close-up at a time.")
    } else if !close_up::can_have(world) {
        Some("This world can't have close-ups: it was made without rivers or in the quick way. World, Detail, More has both.")
    } else if close_up::kept(world).count() >= close_up::MOST {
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
    app.close_ups.drop_passing();
    launch(app, Some(window), false);
}

/// `window`: None for the preparation alone. `passing`: nobody asked for it.
pub fn launch(app: &mut RealmApp, window: Option<Window>, passing: bool) {
    let Some(world) = &app.world else { return };
    match CloseUpJob::make(Arc::clone(world), app.close_ups.prepared.clone(), window) {
        Ok(job) => (app.close_ups.job, app.close_ups.place, app.close_ups.passing) = (Some(job), window, passing),
        Err(e) => app.log(format!("⚠ Couldn't start the close-up: {e}")),
    }
}

/// Put one into the world. Those that are only to look at make room: where it lies, and the oldest
/// when there are too many.
fn put_in(close_ups: &mut Vec<Arc<CloseUp>>, new: CloseUp) {
    /// So many stay for when the view comes back.
    const PASSING: usize = 3;
    close_ups.retain(|c| c.kept || !close_up::touch(&c.window, &new.window));
    let most = if new.kept { usize::MAX } else { PASSING - 1 };
    while close_ups.len() >= close_up::MOST || close_ups.iter().filter(|c| !c.kept).count() > most {
        let Some(oldest) = close_ups.iter().position(|c| !c.kept) else { break };
        close_ups.remove(oldest);
    }
    close_ups.push(Arc::new(new));
}

/// One that was only to look at now belongs to the world.
pub fn keep(app: &mut RealmApp, id: u32) {
    let Some(world) = &mut app.world else { return };
    if let Some(c) = Arc::make_mut(world).close_ups.iter_mut().find(|c| c.id == id) {
        Arc::make_mut(c).kept = true;
        app.finished_maps.forget_ground();
        app.log("The close-up is part of the world now. Save the world to keep it.");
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
    let (started, cancelled, passing) = (job.started_s, job.cancelling(), app.close_ups.passing);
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
    if passing && made.is_none() {
        app.close_ups.detail.decline();
        if cancelled {
            return;
        }
    }
    let (Some(made), Some(world)) = (made, &mut app.world) else {
        return app.log(if cancelled { "Close-up stopped.".into() } else { format!("⚠ The close-up couldn't be made ({why}).") });
    };
    app.close_ups.prepared = Some(made.prepared);
    let Some(new) = made.close_up else { return };
    let t0 = web_time::Instant::now();
    let id = new.id;
    put_in(&mut Arc::make_mut(world).close_ups, CloseUp { kept: !passing, ..new });
    let there: Vec<u32> = world.close_ups.iter().map(|c| c.id).collect();
    app.close_ups.painted.retain(|k, _| *k != id && there.contains(k));
    app.finished_maps.forget_ground();
    app.after_close_ups_changed(rs);
    app.close_ups.detail.arrived(id);
    app.log(format!("Close-up ready in {:.0} s, shown in {:.0} ms", now_s() - started, t0.elapsed().as_secs_f64() * 1000.0));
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
