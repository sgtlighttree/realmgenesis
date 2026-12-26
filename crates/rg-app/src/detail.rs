//! Detail that comes by itself (`docs/design/close-ups.md`): when the view has come near and holds
//! still, the land in it is worked out as a close-up that is only to look at. It goes when others
//! need its room, and becomes a part of the world when the user keeps it.

use crate::app::{now_s, RealmApp};
use crate::close_ups;
use glam::DVec3;
use rg_geo::Window;
use rg_pipeline::close_up::{self, CloseUp, SIZES_KM};
use rg_pipeline::World;

/// The view holds still for so long before anything starts, s.
const REST_S: f64 = 0.8;
/// From views that show more, north to south, the planet looks sharp enough, km.
const NEAR_KM: f64 = 700.0;
/// From here on the preparation starts: the user may be on the way down.
const PREPARE_KM: f64 = 1600.0;
/// A view may show so many times as much as the square it gets.
const FILLS: f64 = 1.4;
/// A coarser close-up will do unless its samples are more than so many times as far apart.
const COARSER: f64 = 3.0;
/// How long a new one takes to come in, s.
const FADE_S: f64 = 0.7;

pub struct Detail {
    /// The user wants it.
    pub on: bool,
    /// What the view shows, and since when.
    view: Option<(View, f64)>,
    /// The user stopped one while the view showed this.
    declined: Option<View>,
    /// The one that is coming in, and when it came.
    new: Option<(u32, f64)>,
}

impl Default for Detail {
    fn default() -> Self {
        // Pictures made by a script have to come out the same each time.
        let scripted = ["RG_SHOT", "RG_CLOSE_UP"].iter().any(|v| std::env::var_os(v).is_some());
        let on = std::env::var("RG_DETAIL").map_or(!scripted, |v| v != "0");
        Self { on, view: None, declined: None, new: None }
    }
}

/// The middle of the view, and how much it shows from north to south.
#[derive(Clone, Copy, PartialEq, Debug)]
struct View {
    middle: DVec3,
    km: f64,
}

impl Detail {
    /// Another world is shown.
    pub fn forget(&mut self) {
        (self.view, self.declined, self.new) = (None, None, None);
    }

    /// Not here, not now.
    pub fn decline(&mut self) {
        self.declined = self.view.map(|v| v.0);
    }

    pub fn arrived(&mut self, id: u32) {
        self.new = Some((id, now_s()));
    }

    /// The one that is coming in, and how much of it shows, up to 1 once.
    pub fn fading(&mut self, now_s: f64) -> Option<(u32, f32)> {
        let (id, since) = self.new?;
        let t = ((now_s - since) / FADE_S).clamp(0.0, 1.0);
        if t >= 1.0 {
            self.new = None;
        }
        Some((id, (t * t * (3.0 - 2.0 * t)) as f32))
    }
}

fn view(app: &RealmApp) -> Option<View> {
    let r = app.shown_region()?;
    let [lat, lon] = r.centre_deg.map(f64::to_radians);
    Some(View { middle: DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()), km: r.size_km[1] })
}

fn inside(w: &Window, d: DVec3) -> bool {
    w.place(d).is_some_and(|p| w.contains(p))
}

/// The one in the middle of the view that isn't kept.
pub fn shown(app: &RealmApp) -> Option<&CloseUp> {
    let v = view(app)?;
    let c = app.world.as_ref()?.close_ups.iter().find(|c| inside(&c.window, v.middle))?;
    (!c.kept && v.km < 2.0 * c.window.size_m / 1000.0).then_some(c)
}

/// What to work out for this view. `land`: whether a place is on land.
fn wanted(world: &World, v: &View, land: &dyn Fn(DVec3) -> bool) -> Option<Window> {
    if v.km > NEAR_KM || close_up::kept(world).count() >= close_up::MOST {
        return None;
    }
    let km = SIZES_KM.into_iter().find(|&s| FILLS * s >= v.km).unwrap_or(SIZES_KM[2]);
    let there = world.close_ups.iter().find(|c| inside(&c.window, v.middle));
    if there.is_some_and(|c| c.kept || c.window.size_m <= COARSER * km * 1000.0) {
        return None;
    }
    let radius_m = world.params.tectonics.radius_m;
    // On fixed places a third of its size apart, so that coming back shows the same mountains.
    let step = km * 1000.0 / 3.0 / radius_m;
    let (lat, lon) = (v.middle.z.clamp(-1.0, 1.0).asin(), v.middle.y.atan2(v.middle.x));
    let row = (lat / step).round();
    let mut places: Vec<Window> = (-1..=1)
        .flat_map(|i| {
            let lat = ((row + i as f64) * step).clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
            // A whole number of them around each circle of latitude.
            let around = (std::f64::consts::TAU * lat.cos() / step).round().max(1.0);
            let k = (lon / std::f64::consts::TAU * around).round();
            (-1..=1).map(move |j| close_ups::window(lat.to_degrees(), (k + j as f64) / around * 360.0, km, radius_m))
        })
        .filter(|w| inside(w, v.middle) && !close_up::overlaps(world, w))
        .collect();
    places.sort_by(|a, b| b.centre.dot(v.middle).total_cmp(&a.centre.dot(v.middle)));
    let w = places.into_iter().next()?;
    // Not for open sea with a rock in it.
    const SIDE: usize = 12;
    let at = |k: usize| (k as f64 + 0.5) / SIDE as f64 * w.n as f64;
    let on_land = (0..SIDE * SIDE).filter(|k| land(w.dir(at(k % SIDE), at(k / SIDE)))).count();
    (on_land * 25 >= SIDE * SIDE).then_some(w)
}

/// Whether the user is at something that this would disturb.
fn occupied(app: &RealmApp) -> bool {
    app.generating() || app.exporting() || app.people_job.is_some() || app.climate_jobs.running() || app.finished_maps.drawn.is_some() || app.finished_maps.drawing() || app.close_up_tool.placing || app.coasts.brush.is_some() || app.mountains.tool.is_some() || app.climate.tool.is_some()
}

/// Start what the view needs once it rests, and give up what it no longer shows. Call once a frame.
pub fn follow(app: &mut RealmApp, ctx: &egui::Context) {
    let now = now_s();
    let v = view(app).filter(|v| v.km <= PREPARE_KM);
    let detail = &mut app.close_ups.detail;
    if detail.view.map(|x| x.0) != v {
        detail.view = v.map(|v| (v, now));
    }
    let left = |w: &Window| v.is_none_or(|v| !inside(w, v.middle) || v.km > NEAR_KM.max(2.0 * w.size_m / 1000.0));
    if !detail.on || app.generating() || app.close_ups.passing_place().is_some_and(left) {
        app.close_ups.drop_passing();
    }
    let detail = &mut app.close_ups.detail;
    let Some((v, since)) = detail.view.filter(|_| detail.on && !cfg!(target_arch = "wasm32")) else { return };
    // A little to the side is still the same place.
    let same = |d: &View| d.middle.angle_between(v.middle) * app.camera.radius_m / 1000.0 < 0.3 * v.km && (d.km / v.km).clamp(0.5, 2.0) == d.km / v.km;
    if detail.declined.is_some_and(|d| same(&d)) {
        return;
    }
    detail.declined = None;
    if app.close_ups.busy() || occupied(app) {
        return;
    }
    if now - since < REST_S || ctx.input(|i| i.pointer.any_down()) {
        return ctx.request_repaint_after(std::time::Duration::from_secs_f64((REST_S - (now - since)).max(0.05)));
    }
    let Some(world) = app.world.as_ref().filter(|w| close_up::can_have(w)) else { return };
    let land = |d: DVec3| app.terrain.as_ref().is_some_and(|t| t.macro_height(d) > 0.0);
    let window = wanted(world, &v, &land);
    // The preparation comes first, and already on the way down.
    let (prepared, near) = (app.close_ups.is_prepared(), v.km <= NEAR_KM);
    if window.is_none() && (prepared || near) {
        return;
    }
    let window = window.filter(|_| prepared);
    app.log(window.map_or("Getting ready for detail".into(), |w| format!("Adding detail: {:.0} km", w.size_m / 1000.0)));
    close_ups::launch(app, window, true);
    ctx.request_repaint(); // the job is looked after once a frame
}
