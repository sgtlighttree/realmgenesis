//! The shown world's climate follows the settings: the sliders of the World tab and the strokes of
//! `ui/climate.rs`. Paint takes milliseconds; anything else runs the model again, on a thread.

use crate::app::RealmApp;
use rg_pipeline::climate_by_hand::{self, CameOut, ClimateEdits};
use rg_pipeline::{PlanetParams, World};
#[cfg(not(target_arch = "wasm32"))]
use crate::worldgen::{Job, Poll};
#[cfg(not(target_arch = "wasm32"))]
use std::sync::Arc;

/// What a climate is made from, besides the ground.
#[derive(Clone, PartialEq)]
pub struct Causes {
    seed: u64,
    planet: PlanetParams,
    edits: ClimateEdits,
}

impl Causes {
    pub fn of(w: &World) -> Self {
        Self { seed: w.params.tectonics.seed, planet: w.params.planet, edits: w.params.climate_by_hand.clone() }
    }
}

#[derive(Default)]
pub struct ClimateJobs {
    #[cfg(not(target_arch = "wasm32"))]
    running: Option<Job<World>>,
    /// `running` only works out the currents that an old file lacks.
    only_currents: bool,
    #[cfg(not(target_arch = "wasm32"))]
    telling: Option<Job<Vec<CameOut>>>,
    /// The climate that `Climate::came_out` tells about, or will.
    told: Option<Causes>,
}

impl ClimateJobs {
    #[cfg(not(target_arch = "wasm32"))]
    pub fn running(&self) -> bool {
        self.running.is_some()
    }
    #[cfg(target_arch = "wasm32")]
    pub fn running(&self) -> bool {
        false
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn only_currents(&self) -> bool {
        self.only_currents
    }
    #[cfg(target_arch = "wasm32")]
    fn only_currents(&self) -> bool {
        false
    }

    /// Another world is shown.
    pub fn forget(&mut self) {
        *self = Self::default();
    }
}

/// Call once a frame. `idle`: no button is down and nobody is typing.
pub fn follow(app: &mut RealmApp, rs: &egui_wgpu::RenderState, ctx: &egui::Context, idle: bool) {
    #[cfg(not(target_arch = "wasm32"))]
    poll(app, rs, ctx);
    #[cfg(target_arch = "wasm32")]
    let _ = ctx;
    if !idle || app.generating() || app.climate_jobs.running() {
        return;
    }
    let Some(w) = &app.world else { return };
    // The planet's size is the world's own until a new one is made. Strokes for another seed can
    // wait too.
    let has = Causes::of(w);
    let planet = PlanetParams { radius_m: w.params.tectonics.radius_m, ..app.params.planet };
    let edits = app.params.climate_by_hand.clone();
    // Files from before currents were kept: they are worked out when somebody wants to see them.
    let lacks_currents = app.layers.shows_currents(app.layer) && w.climate.current_u.is_empty();
    let same = planet == has.planet && edits == has.edits;
    if same && !lacks_currents {
        tell(app, has);
        return;
    }
    if !same && planet == has.planet && edits.on(has.seed).eq(has.edits.on(has.seed)) {
        // A stroke that is switched off, or the switch for the rivers: the climate stays.
        app.world_mut(|w| w.params.climate_by_hand = edits);
        return;
    }
    #[cfg(not(target_arch = "wasm32"))]
    if same || planet != has.planet || edits.causes(has.seed) != has.edits.causes(has.seed) {
        let from = Arc::clone(w);
        let job = Job::spawn("climate", crate::app::now_s(), move |_| {
            let mut w = (*from).clone();
            if same {
                rg_pipeline::rerun_climate(&mut w, &planet);
            } else {
                climate_by_hand::apply(&mut w, &planet, &edits);
            }
            Some(w)
        });
        match job {
            Ok(job) => (app.climate_jobs.running, app.climate_jobs.only_currents) = (Some(job), same),
            Err(e) => app.tell(Err(format!("Couldn't work out the climate: {e}"))),
        }
        return;
    }
    app.world_mut(|w| {
        climate_by_hand::apply(w, &planet, &edits);
    });
    app.climate_changed(rs);
}

/// Does the shown world still wait for the climate that was asked for?
pub fn waits(app: &RealmApp) -> bool {
    let asked = |w: &World| PlanetParams { radius_m: w.params.tectonics.radius_m, ..app.params.planet } != w.params.planet || app.params.climate_by_hand != w.params.climate_by_hand;
    app.climate_jobs.running() && !app.climate_jobs.only_currents() || app.world.as_ref().is_some_and(|w| asked(w)) && !app.generating()
}

/// Find out what the strokes did, if nobody has yet.
fn tell(app: &mut RealmApp, has: Causes) {
    if app.climate_jobs.told.as_ref() == Some(&has) {
        return;
    }
    let Some(w) = &app.world else { return };
    #[cfg(not(target_arch = "wasm32"))]
    {
        let from = Arc::clone(w);
        app.climate_jobs.telling = Job::spawn("climate-list", crate::app::now_s(), move |_| Some(climate_by_hand::came_out(&from))).ok();
    }
    #[cfg(target_arch = "wasm32")]
    {
        app.climate.came_out = climate_by_hand::came_out(w);
    }
    app.climate_jobs.told = Some(has);
}

#[cfg(not(target_arch = "wasm32"))]
fn poll(app: &mut RealmApp, rs: &egui_wgpu::RenderState, ctx: &egui::Context) {
    let soon = std::time::Duration::from_millis(100);
    if let Some(job) = &mut app.climate_jobs.running {
        let started = job.started_s;
        match job.poll().1 {
            Poll::Working => ctx.request_repaint_after(soon),
            Poll::Done(made) => {
                app.climate_jobs.running = None;
                if app.climate_jobs.only_currents {
                    // The climate itself stays as it was saved. (Empty fields would be asked for again and again.)
                    let of = made.climate;
                    app.world_mut(|w| (w.climate.current_u, w.climate.current_v) = (of.current_u, of.current_v));
                    return;
                }
                // Names may have changed meanwhile, so only the climate is taken.
                app.world_mut(|w| climate_by_hand::take(w, *made));
                app.climate_changed(rs);
                app.log(format!("Climate worked out in {:.1} s", crate::app::now_s() - started));
            }
            Poll::Cancelled | Poll::Failed(_) => {
                app.climate_jobs.running = None;
                app.tell(Err("Working out the climate failed. That is a bug.".into()));
                // Or it would start again at once.
                if let Some(w) = &app.world {
                    (app.params.planet, app.params.climate_by_hand) = (w.params.planet, w.params.climate_by_hand.clone());
                }
            }
        }
    }
    if let Some(job) = &mut app.climate_jobs.telling {
        match job.poll().1 {
            Poll::Working => ctx.request_repaint_after(soon),
            Poll::Done(list) => (app.climate_jobs.telling, app.climate.came_out) = (None, *list),
            Poll::Cancelled | Poll::Failed(_) => app.climate_jobs.telling = None,
        }
    }
}
