//! The shape of the land that close-ups work out (`docs/design/terrain-controls.md`): the world
//! learns what the sliders say, and a small preview shows it before.

use crate::app::{now_s, RealmApp};
use crate::before::of_shown;
use crate::worldgen::{Job, Poll};
use glam::DVec3;
use rg_geo::Window;
use rg_pipeline::close_up::{self, CloseUp, Preparation};
use rg_pipeline::{terrain_controls, LandShape, World};
use std::sync::Arc;

/// The square that the preview shows, km, and its samples a side: as coarse as still looks like the
/// close-up, so that it takes a second or two.
pub const PREVIEW_KM: f64 = 100.0;
const PREVIEW_N: usize = 224;
/// The view may move so far, km, before the preview follows.
const FOLLOWS_KM: f64 = 25.0;

struct Made {
    prepared: Arc<Preparation>,
    rgba: Vec<u8>,
}

#[derive(Default)]
pub struct Preview {
    /// What is being made, and for which shape and place.
    job: Option<(Job<Made>, LandShape, DVec3)>,
    pub picture: Option<egui::TextureHandle>,
    /// What the picture shows, or what couldn't be shown.
    made: Option<(LandShape, DVec3)>,
    /// The panel asked for it in this frame.
    asked: bool,
}

impl Preview {
    pub fn busy(&self) -> bool {
        self.job.is_some()
    }

    /// The climate or the ground has changed.
    pub fn out_of_date(&mut self) {
        self.made = None;
    }
}

/// Whether a close-up was made with another shape than it would get now. The finest ones have the
/// shape of the one around them, and are out of date with it.
pub fn is_stale(world: &World, c: &CloseUp) -> bool {
    is_stale_among(&world.close_ups, world.params.shape, c)
}

pub fn is_stale_among(all: &[Arc<CloseUp>], now: LandShape, c: &CloseUp) -> bool {
    let holder = close_up::holder(all.iter().map(|c| &c.window), &c.window).map(|k| &all[k]);
    match holder {
        Some(h) if h.kept => c.shape != h.shape,
        Some(h) => c.shape != h.shape || h.shape != now,
        None => c.shape != now,
    }
}

/// The sliders say something that the shown world doesn't know yet.
pub fn waits(app: &RealmApp) -> bool {
    app.world.as_ref().is_some_and(|w| w.params.shape != of_shown(app).shape)
}

/// The world learns the shape at once.
pub fn take(app: &mut RealmApp) {
    let shape = of_shown(app).shape;
    if waits(app) {
        app.world_mut(|w| w.params.shape = shape);
        if let Some(world) = &app.world {
            app.close_ups.drop_covered(world);
        }
        app.close_ups.detail.look_again();
    }
}

/// Once a frame, after the panels: `still` = the hand has let go.
pub fn follow(app: &mut RealmApp, ctx: &egui::Context, still: bool) {
    poll(app, ctx);
    // Nobody looks at the preview any more. The land's history is worth finishing: it takes long, and
    // close-ups need it too.
    if !std::mem::take(&mut app.close_ups.preview.asked) && app.close_ups.is_prepared() {
        app.close_ups.preview.job = None;
    }
    if still && waits(app) {
        // Those that came by themselves are made again (`detail.rs`), one after the other. Until then
        // the old ones stay: better than the bare planet.
        // The land's history is the same for every shape.
        if app.close_ups.passing_place().is_some() {
            app.close_ups.drop_passing();
        }
        // Not while a thread reads the world: that would copy all of it.
        if app.world.as_ref().is_some_and(|w| Arc::strong_count(w) == 1) {
            take(app);
        } else {
            ctx.request_repaint_after(std::time::Duration::from_millis(100));
        }
    }
}

/// Whether the picture in the making is done.
fn poll(app: &mut RealmApp, ctx: &egui::Context) {
    let p = &mut app.close_ups.preview;
    if let Some((job, shape, place)) = &mut p.job {
        match job.poll().1 {
            Poll::Working => ctx.request_repaint_after(std::time::Duration::from_millis(100)),
            Poll::Done(made) => {
                let image = egui::ColorImage::from_rgba_unmultiplied([PREVIEW_N, PREVIEW_N], &made.rgba);
                p.made = Some((*shape, *place));
                p.picture = Some(ctx.load_texture("land-shape", image, egui::TextureOptions::LINEAR));
                p.job = None;
                app.close_ups.prepared = Some(made.prepared);
            }
            // Not again and again the same.
            Poll::Cancelled | Poll::Failed(_) => (p.made, p.job) = (Some((*shape, *place)), None),
        }
    }
}

/// Why there is no preview now.
pub enum Wait {
    /// Is on its way for the first time: the land's history has to be worked out before.
    History,
    Sea,
    /// Something larger is being made.
    Busy,
    Nothing,
}

/// Keep the preview up to date with the sliders and the middle of the view. Call while it shows.
pub fn preview(app: &mut RealmApp, ctx: &egui::Context) -> Wait {
    app.close_ups.preview.asked = true;
    let Some(world) = app.world.clone() else { return Wait::Nothing };
    let wait = if app.close_ups.is_prepared() { Wait::Nothing } else { Wait::History };
    if app.close_ups.preview.busy() {
        return wait;
    }
    let Some(r) = app.shown_region() else { return Wait::Nothing };
    let [lat, lon] = r.centre_deg;
    let window = Window::new(lat, lon, PREVIEW_KM * 1000.0, PREVIEW_N, world.params.tectonics.radius_m);
    if app.terrain.as_ref().is_none_or(|t| t.macro_height(window.centre) <= 0.0) {
        return Wait::Sea;
    }
    // One that somebody asked for comes first, and a first preparation isn't made twice.
    if app.generating() || app.close_ups.making().is_some() || (app.close_ups.job.is_some() && !app.close_ups.is_prepared()) {
        return Wait::Busy;
    }
    let shape = app.params.shape;
    let moved_km = |d: DVec3| d.angle_between(window.centre) * window.radius_m / 1000.0;
    let done = app.close_ups.preview.made.is_some_and(|(s, d)| s == shape && (moved_km(d) < FOLLOWS_KM || ctx.input(|i| i.pointer.any_down())));
    if done {
        return Wait::Nothing;
    }
    let prepared = app.close_ups.prepared.clone();
    let job = Job::spawn("land-shape", now_s(), move |report| {
        let prepared = match prepared {
            Some(p) => p,
            None => Arc::new(close_up::prepare(&world, report)?),
        };
        let c = close_up::preview(&world, &prepared, window, shape, report)?;
        Some(Made { rgba: terrain_controls::picture(&c, &world), prepared })
    });
    match job {
        Ok(job) => app.close_ups.preview.job = Some((job, shape, window.centre)),
        Err(e) => {
            app.close_ups.preview.made = Some((shape, window.centre));
            app.log(format!("⚠ Couldn't start the preview: {e}"));
        }
    }
    ctx.request_repaint();
    wait
}
