//! Detail that comes by itself (`docs/design/close-ups.md`): when the view has come near and holds
//! still, the land in it is worked out as a close-up that is only to look at. It goes when others
//! need its room, and becomes a part of the world when the user keeps it.

use crate::app::{now_s, RealmApp};
use crate::close_ups;
use glam::DVec3;
use rg_geo::Window;
use rg_render::earth_camera::EarthCamera;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;
use rg_pipeline::close_up::{self, CloseUp, FINEST_KM, SIZES_KM};

/// The view holds still for so long before anything starts, s.
const REST_S: f64 = 0.8;
/// From views that show more, north to south, the planet looks sharp enough, km.
const NEAR_KM: f64 = 700.0;
/// So near the view may always get, although the detail for it isn't there yet, km.
pub const BARE_KM: f64 = 200.0;
/// From here on the preparation starts: the user may be on the way down.
const PREPARE_KM: f64 = 1600.0;
/// A world that is there for so long gets it anyway, s: it takes a while for an opened one.
const SETTLED_S: f64 = 4.0;
/// A view may show so many times as much as the square it gets, from north to south. Its samples are
/// then about as far apart as a pixel, and few squares fill the view.
const FILLS: f64 = 0.75;
/// A coarser close-up will do unless its samples are more than so many times as far apart.
const COARSER: f64 = 1.5;
/// Squares beside each other are so far apart, as a share of their size: they overlap where they
/// fade out (`close_up::crowd`).
const APART: f64 = 0.75;
/// The middle part of a square that shows all its detail, and a little more so that none is missing
/// between two.
const CLEAR: f64 = 0.8;
/// A view tilted more than this, in radians, shows land far behind its middle.
const TILTED: f64 = 0.35;
/// Land farther away than this from the middle stays the planet's, km.
const FAR_KM: f64 = 1200.0;
/// So many are left for the land far behind.
const FOR_FAR: usize = 2;
/// How long a new one takes to come in, s.
const FADE_S: f64 = 0.7;

pub struct Detail {
    /// The user wants it.
    pub on: bool,
    /// What the view shows, and since when.
    view: Option<(View, f64)>,
    /// The user stopped one while the view showed this.
    declined: Option<View>,
    /// The view that needs no more, with so many close-ups in the world. Finding that out takes a while.
    enough: Option<(View, usize)>,
    /// When this world was first seen here. `INFINITY`: the preparation was started for it.
    came: Option<f64>,
    /// The one that is coming in, and when it came.
    new: Option<(u32, f64)>,
}

impl Default for Detail {
    fn default() -> Self {
        // Pictures made by a script have to come out the same each time.
        let scripted = ["RG_SHOT", "RG_CLOSE_UP"].iter().any(|v| std::env::var_os(v).is_some());
        let on = std::env::var("RG_DETAIL").map_or(!scripted, |v| v != "0");
        Self { on, view: None, declined: None, enough: None, came: None, new: None }
    }
}

/// The middle of the view, and how much it shows from north to south.
#[derive(Clone, Copy, PartialEq, Debug)]
struct View {
    middle: DVec3,
    km: f64,
    /// From west to east, as a share of that.
    aspect: f64,
    /// Where it is seen from, if it is tilted.
    tilted: Option<EarthCamera>,
}

impl View {
    /// Places all over the picture, as far apart as the eye sees them, if it is tilted. None in the
    /// sky and none too far away.
    fn seen(&self) -> Vec<DVec3> {
        const ACROSS: usize = 24;
        const DOWN: usize = 16;
        let Some(c) = self.tilted else { return Vec::new() };
        let at = |k: usize| c.pick(((k % ACROSS) as f64 + 0.5) / ACROSS as f64, ((k / ACROSS) as f64 + 0.5) / DOWN as f64, self.aspect);
        let places = (0..ACROSS * DOWN).filter_map(at).map(|(lat, lon)| rg_render::earth_camera::dir(lat, lon));
        places.filter(|d| d.angle_between(self.middle) * c.radius_m < FAR_KM * 1000.0).collect()
    }

    /// Whether some of a square shows, out to the corners.
    fn shows(&self, w: &Window) -> bool {
        w.distance_m(self.middle) < 0.7 * self.km * 1000.0 || self.seen().iter().any(|&d| inside(w, d))
    }
}

impl Detail {
    /// Whether this world gets detail when the user zooms in.
    pub fn comes_to(&self, world: &rg_pipeline::World) -> bool {
        self.on && !cfg!(target_arch = "wasm32") && close_up::can_have(world)
    }

    /// Another world is shown.
    pub fn forget(&mut self) {
        (self.view, self.declined, self.enough, self.came, self.new) = (None, None, None, None, None);
    }

    /// What was enough may be out of date.
    pub fn look_again(&mut self) {
        (self.declined, self.enough) = (None, None);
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
    let tilted = app.view == rg_render::ViewMode::Globe && app.camera.tilt > TILTED;
    // The ground under it moves a little while finer tiles come in: that is no other view.
    let tilted = tilted.then_some(EarthCamera { target_height_m: 0.0, ..app.camera });
    Some(View { middle: DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()), km: r.size_km[1], aspect: r.size_km[0] / r.size_km[1], tilted })
}

fn inside(w: &Window, d: DVec3) -> bool {
    w.place(d).is_some_and(|p| w.contains(p))
}

/// Where it shows all its detail.
fn clear(w: &Window, d: DVec3) -> bool {
    inside(&Window { size_m: CLEAR * w.size_m, ..*w }, d)
}

/// Whether the user can see that something is missing here, and it is being worked out.
pub fn on_its_way(app: &RealmApp) -> bool {
    app.close_ups.busy() && app.close_ups.passing && view(app).is_some_and(|v| v.km <= NEAR_KM)
}

/// The one in the middle of the view that isn't kept, once it is finished.
pub fn shown(app: &RealmApp) -> Option<&CloseUp> {
    let v = view(app)?;
    let all = &app.world.as_ref()?.close_ups;
    // The finest ones are never kept, but the one around them can be.
    let others: Vec<&Arc<CloseUp>> = all.iter().filter(|c| !close_up::is_finest(&c.window)).collect();
    let c = others[rg_geo::layered(others.iter().map(|c| &c.window), v.middle)?.main()];
    (!c.kept && !app.close_ups.is_rough(c.id) && v.km < 2.0 * c.window.size_m / 1000.0).then_some(c)
}

/// Where there is a close-up.
struct Place {
    window: Window,
    kept: bool,
}

/// What to work out for this view: first the land in its middle, then what is still bare around it,
/// then the finest ones in that if the view is near enough, then coarse squares for the land far
/// behind it. `land`: whether a place is on land.
fn wanted(there: &[Place], v: &View, radius_m: f64, land: &dyn Fn(DVec3) -> bool) -> Option<Window> {
    let km = SIZES_KM.into_iter().find(|&s| FILLS * s >= v.km).unwrap_or(SIZES_KM[2]);
    let finest = || (v.km <= FILLS * FINEST_KM).then(|| around(there, v, FINEST_KM, radius_m, land)).flatten();
    around(there, v, km, radius_m, land).or_else(finest).or_else(|| far_behind(there, v, radius_m, land))
}

/// The one that goes for a new one when there are too many.
fn oldest(there: &[Place]) -> Option<&Place> {
    let all: Vec<_> = there.iter().map(|p| (p.window, p.kept)).collect();
    close_ups::goes_next(&all, None).map(|k| &there[k])
}

/// Whether the oldest one that isn't kept would have to go for a new one although it shows.
fn no_room(there: &[Place], v: &View) -> bool {
    let full = there.len() >= close_up::MOST || there.iter().filter(|p| !p.kept).count() >= close_ups::PASSING;
    full && oldest(there).is_none_or(|p| v.shows(&p.window))
}

/// Whether something can go for this one if there are too many.
fn fits(there: &[Place], new: &Window) -> bool {
    let all: Vec<_> = there.iter().map(|p| (p.window, p.kept)).collect();
    let full = there.len() >= close_up::MOST || all.iter().filter(|p| !p.1).count() >= close_ups::PASSING;
    !full || close_ups::goes_next(&all, Some(new)).is_some()
}

/// A square of the largest size where most of the picture is still bare. They lie below finer ones.
fn far_behind(there: &[Place], v: &View, radius_m: f64, land: &dyn Fn(DVec3) -> bool) -> Option<Window> {
    /// How many of the places in the picture a square must add to be worth it.
    const WORTH: usize = 10;
    if v.km > NEAR_KM || no_room(there, v) {
        return None;
    }
    let bare = |d: &DVec3| !there.iter().any(|p| clear(&p.window, *d));
    let empty: Vec<DVec3> = v.seen().into_iter().filter(|d| bare(d) && land(*d)).collect();
    let adds = |w: &Window| empty.iter().filter(|&&d| clear(w, d)).count();
    // A few of them will do to find the best one.
    let squares = empty.iter().step_by(5).filter_map(|&d| square_at(there, d, SIZES_KM[2], radius_m, false));
    squares.map(|w| (adds(&w), w)).filter(|(n, w)| *n >= WORTH && has_land(w, land)).max_by_key(|x| x.0).map(|x| x.1)
}

/// Squares of this size, first in the middle of the view, then beside that.
fn around(there: &[Place], v: &View, km: f64, radius_m: f64, land: &dyn Fn(DVec3) -> bool) -> Option<Window> {
    /// Places looked at from north to south, and how many of all a square must add to be worth it.
    const SIDE: i32 = 7;
    const WORTH: usize = 8;
    /// Beside the finest ones the others look blurred.
    const WORTH_FINEST: usize = 2;
    if v.km > NEAR_KM || there.iter().filter(|p| p.kept).count() >= close_up::MOST {
        return None;
    }
    let kept_will_do = km > FINEST_KM;
    let covers = |p: &Place, d: DVec3| clear(&p.window, d) && (p.kept && kept_will_do || p.window.size_m <= COARSER * km * 1000.0);
    let bare = |d: DVec3| !there.iter().any(|p| covers(p, d));
    // A finest one in the middle needs all the detail around it.
    let ready = |p: &Place| v.km > FILLS * FINEST_KM || p.kept || inside(&Window { size_m: 0.75 * p.window.size_m, ..p.window }, v.middle);
    if !there.iter().any(|p| covers(p, v.middle) && (!kept_will_do || ready(p)))
        && let Some(w) = square_at(there, v.middle, km, radius_m, true).filter(|w| has_land(w, land) && fits(there, w))
    {
        return Some(w);
    }
    // Those at the sides never push each other out of the view: it would go on forever.
    let shown = there.iter().filter(|p| !p.kept && v.shows(&p.window)).count();
    if no_room(there, v) || (v.tilted.is_some() && shown + FOR_FAR >= close_ups::PASSING) {
        return None;
    }
    let (east, north) = Window { centre: v.middle, ..close_ups::window(0.0, 0.0, km, radius_m) }.axes();
    let step = 0.9 * v.km * 1000.0 / radius_m / (SIDE - 1) as f64;
    // From west to east there are more or fewer of them.
    let across = (0.5 * (SIDE - 1) as f64 * v.aspect.clamp(0.5, 2.0)).round() as i32;
    let at = |x: i32, y: i32| (v.middle + (x as f64 * east + y as f64 * north) * step).normalize();
    let all = (-SIDE / 2..=SIDE / 2).flat_map(|y| (-across..=across).map(move |x| at(x, y)));
    let mut empty: Vec<DVec3> = all.filter(|&d| bare(d) && land(d)).collect();
    empty.sort_by(|a, b| b.dot(v.middle).total_cmp(&a.dot(v.middle)));
    let adds = |w: &Window| empty.iter().filter(|&&d| clear(w, d)).count();
    empty.iter().filter_map(|&d| square_at(there, d, km, radius_m, false)).find(|w| adds(w) >= if kept_will_do { WORTH } else { WORTH_FINEST } && has_land(w, land))
}

/// A square with this place in it that takes no other's room: right beside one of them, else as near
/// to its middle as it goes.
/// `instead`: else one in place of others that aren't kept.
fn square_at(there: &[Place], middle: DVec3, km: f64, radius_m: f64, instead: bool) -> Option<Window> {
    let free = |w: &Window, over_passing: bool| {
        // The finest ones lie in others, kept or not.
        let finest = close_up::is_finest(w);
        (!finest || there.iter().any(|p| close_up::can_hold(&p.window, w)))
            && !there.iter().any(|p| if p.kept && !finest { close_up::crowd(&p.window, w) } else { !over_passing && close_ups::takes_room(w, &p.window) })
    };
    let near = |w: &Window| w.centre.dot(middle);
    let around = |p: &Place| {
        let w = p.window;
        let (half, step) = (0.5 * (w.n - 1) as f64, APART * (w.n - 1) as f64);
        (0..9).map(move |k| Window { centre: w.dir(half + (k % 3 - 1) as f64 * step, half + (k / 3 - 1) as f64 * step), ..w })
    };
    let beside = there.iter().filter(|p| p.window.size_m == km * 1000.0).flat_map(around);
    if let Some(w) = beside.filter(|w| clear(w, middle) && free(w, false)).max_by(|a, b| near(a).total_cmp(&near(b))) {
        return Some(w);
    }
    // On fixed places a third of its size apart, so that coming back finds them again. Beside
    // others there may be room only on places in between.
    [(3.0, false), (12.0, false), (3.0, true), (12.0, true)].iter().filter(|t| instead || !t.1).find_map(|&(parts, over_passing)| {
        let step = km * 1000.0 / parts / radius_m;
        let around_it = (parts / 2.0) as i32;
        let (lat, lon) = (middle.z.clamp(-1.0, 1.0).asin(), middle.y.atan2(middle.x));
        let row = (lat / step).round();
        let places = (-around_it..=around_it).flat_map(|i| {
            let lat = ((row + i as f64) * step).clamp(-FRAC_PI_2, FRAC_PI_2);
            // A whole number of them around each circle of latitude.
            let around = (TAU * lat.cos() / step).round().max(1.0);
            let k = (lon / TAU * around).round();
            (-around_it..=around_it).map(move |j| close_ups::window(lat.to_degrees(), (k + j as f64) / around * 360.0, km, radius_m))
        });
        places.filter(|w| clear(w, middle) && free(w, over_passing)).max_by(|a, b| near(a).total_cmp(&near(b)))
    })
}

/// Not for open sea with a rock in it.
fn has_land(w: &Window, land: &dyn Fn(DVec3) -> bool) -> bool {
    const SIDE: usize = 12;
    let at = |k: usize| (k as f64 + 0.5) / SIDE as f64 * w.n as f64;
    (0..SIDE * SIDE).filter(|k| land(w.dir(at(k % SIDE), at(k / SIDE)))).count() * 25 >= SIDE * SIDE
}

/// Whether the user is at something that this would disturb.
fn occupied(app: &RealmApp) -> bool {
    app.generating() || app.close_ups.preview.busy() || crate::land_shape::waits(app) || app.exporting() || app.people_job.is_some() || app.climate_jobs.running() || app.finished_maps.drawn.is_some() || app.finished_maps.drawing() || app.close_up_tool.placing || app.coasts.brush.is_some() || app.mountains.tool.is_some() || app.climate.tool.is_some()
}

/// Wherever the view is: so nobody waits for the preparation on the way down. Once for each world.
fn prepare_early(app: &mut RealmApp, ctx: &egui::Context) {
    let Some(world) = &app.world else { return };
    if app.close_ups.is_prepared() || !app.close_ups.detail.comes_to(world) || app.measure_first {
        return;
    }
    let now = now_s();
    let since = now - *app.close_ups.detail.came.get_or_insert(now);
    if since < 0.0 {
        return; // it was started, and stopped
    }
    if since < SETTLED_S {
        return ctx.request_repaint_after(std::time::Duration::from_secs_f64(SETTLED_S - since));
    }
    if app.close_ups.busy() || occupied(app) || ctx.input(|i| i.pointer.any_down()) {
        return;
    }
    app.close_ups.detail.came = Some(f64::INFINITY);
    close_ups::launch(app, None, true);
    ctx.request_repaint();
}

/// Start what the view needs once it rests, and give up what it no longer shows. Call once a frame.
pub fn follow(app: &mut RealmApp, ctx: &egui::Context) {
    let now = now_s();
    let v = view(app).filter(|v| v.km <= PREPARE_KM);
    let detail = &mut app.close_ups.detail;
    if detail.view.map(|x| x.0) != v {
        detail.view = v.map(|v| (v, now));
    }
    let left = |w: &Window| v.is_none_or(|v| !v.shows(w) || v.km > NEAR_KM.max(2.0 * w.size_m / 1000.0));
    if !detail.on || app.generating() || app.close_ups.passing_place().is_some_and(left) {
        app.close_ups.drop_passing();
    }
    prepare_early(app, ctx);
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
    let state = (v, world.close_ups.len());
    if app.close_ups.detail.enough == Some(state) {
        return;
    }
    let land = |d: DVec3| app.terrain.as_ref().is_some_and(|t| t.macro_height(d) > 0.0);
    let there: Vec<Place> = world.close_ups.iter().filter(|c| c.kept || !crate::land_shape::is_stale(world, c)).map(|c| Place { window: c.window, kept: c.kept }).collect();
    let window = wanted(&there, &v, world.params.tectonics.radius_m, &land);
    // The preparation comes first, and already on the way down.
    let (prepared, near) = (app.close_ups.is_prepared(), v.km <= NEAR_KM);
    if window.is_none() && (prepared || near) {
        app.close_ups.detail.enough = Some(state);
        return;
    }
    let window = window.filter(|_| prepared);
    app.log(window.map_or("Getting ready for detail".into(), |w| format!("Adding detail: {:.0} km", w.size_m / 1000.0)));
    close_ups::launch(app, window, true);
    ctx.request_repaint(); // the job is looked after once a frame
}

#[cfg(test)]
mod tests {
    use super::*;

    const R: f64 = 6_371_000.0;

    fn view_of(lat: f64, lon: f64, km: f64) -> View {
        let (lat, lon) = (lat.to_radians(), lon.to_radians());
        View { middle: DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()), km, aspect: 1.4, tilted: None }
    }

    /// The same from a height that shows as much, looking north.
    fn tilted(v: View, tilt: f64) -> View {
        let mut c = EarthCamera::new(R);
        (c.lat, c.lon, c.tilt) = (v.middle.z.asin(), v.middle.y.atan2(v.middle.x), tilt);
        c.distance_m = v.km * 1000.0 / (2.0 * (0.5 * c.fov_y).tan());
        View { tilted: Some(c), ..v }
    }

    #[test]
    fn a_tilted_view_gets_detail_far_behind_too() {
        for km in [60.0, 110.0, 300.0, 600.0] {
            for tilt in [0.5, 0.8, 1.1] {
                let v = tilted(view_of(20.0, 7.6, km), tilt);
                let mut there: Vec<Place> = Vec::new();
                while let Some(window) = choose(&there, &v) {
                    put_in(&mut there, window);
                    assert!(there.len() <= close_ups::PASSING && v.shows(&window), "{km} km, tilt {tilt}");
                }
                let seen = v.seen();
                let covered = seen.iter().filter(|&&d| there.iter().any(|p| inside(&p.window, d))).count();
                assert!(covered * 10 > seen.len() * 8, "{km} km, tilt {tilt}: {covered} of {} with {}", seen.len(), there.len());
            }
        }
    }

    /// As `close_ups::put_in` does it.
    fn put_in(there: &mut Vec<Place>, window: Window) {
        there.retain(|p| p.kept || !close_ups::takes_room(&window, &p.window));
        while there.len() >= close_up::MOST || there.iter().filter(|p| !p.kept).count() >= close_ups::PASSING {
            let all: Vec<_> = there.iter().map(|p| (p.window, p.kept)).collect();
            there.remove(close_ups::goes_next(&all, Some(&window)).expect("something can go"));
        }
        there.push(Place { window, kept: false });
        let all: Vec<Window> = there.iter().map(|p| p.window).collect();
        there.retain(|p| !close_ups::is_orphan(&all, Some(&window), &p.window));
        assert!(there.iter().any(|p| p.window == window), "it goes at once");
    }

    #[test]
    fn a_near_view_gets_the_finest_ones() {
        for (km, aspect) in [(6.0, 1.4), (20.0, 1.4), (37.0, 1.7)] {
            for kept in [0, 2, 5, 6, 7] {
                // Going along, across the seams of the squares that the finest ones lie in.
                let mut there: Vec<Place> = (0..kept).map(|k| Place { window: close_ups::window(-30.0, 10.0 * k as f64, 300.0, R), kept: true }).collect();
                for step in 0..30 {
                    let v = View { aspect, ..view_of(53.2, 7.6 + 0.15 * step as f64, km) };
                    let mut made = 0;
                    while let Some(window) = choose(&there, &v) {
                        assert!(v.shows(&window));
                        put_in(&mut there, window);
                        made += 1;
                        assert!(made < 12, "no end at {km} km beside {kept} kept ones");
                    }
                    let fine = |p: &&Place| close_up::is_finest(&p.window) && clear(&p.window, v.middle);
                    assert!(kept == 7 || there.iter().any(|p| fine(&p)), "{km} km, step {step}, {kept} kept: {}", there.len());
                }
            }
        }
    }

    fn choose(there: &[Place], v: &View) -> Option<Window> {
        wanted(there, v, R, &|_| true)
    }

    #[test]
    fn the_square_fits_the_view_and_has_its_middle() {
        for lat in [-90.0, -67.0, -30.0, 0.0, 53.2, 89.9] {
            for lon in [-180.0, -147.3, 0.1, 179.9] {
                for (km, size_km) in [(20.0, 150.0), (110.0, 150.0), (200.0, 300.0), (600.0, 600.0)] {
                    let v = view_of(lat, lon, km);
                    let w = choose(&[], &v).expect("nothing is in the way");
                    assert_eq!(w.size_m, size_km * 1000.0);
                    let off = w.centre.angle_between(v.middle) * R;
                    assert!(off < 0.25 * w.size_m, "{lat} {lon}: {off} m from the middle");
                }
            }
        }
        assert!(choose(&[], &view_of(0.0, 0.0, 900.0)).is_none(), "too far away");
        assert!(wanted(&[], &view_of(0.0, 0.0, 200.0), R, &|_| false).is_none(), "open sea");
    }

    #[test]
    fn a_view_fills_up_and_then_rests() {
        for km in [100.0, 210.0, 380.0, 420.0, 690.0] {
            for (aside, kept) in [(0.0, 0), (2.0, 0), (2.0, 5), (2.0, 7)] {
                let v = view_of(53.2, 7.6, km);
                // Kept ones elsewhere, then one that the user has moved to the edge of.
                let elsewhere = (0..kept).map(|k| Place { window: close_ups::window(-30.0, 10.0 * k as f64, 300.0, R), kept: true });
                let mut there: Vec<Place> = elsewhere.collect();
                there.push(Place { window: close_ups::window(53.2, 7.6 - aside, 300.0, R), kept: false });
                let mut made = 0;
                while let Some(window) = choose(&there, &v) {
                    assert!(v.shows(&window), "given up as soon as it starts");
                    put_in(&mut there, window);
                    made += 1;
                    assert!(made < 12, "no end at {km} km beside {kept} kept ones");
                }
                assert!(there.iter().any(|p| inside(&p.window, v.middle)));
                assert!(made > 0 || km < 380.0 || kept == 7 || aside == 0.0, "{km} km: the side stays bare");
            }
        }
    }

    #[test]
    fn coming_back_shows_the_same_land() {
        // A few km aside, and a little farther away.
        assert_eq!(choose(&[], &view_of(53.2, 7.6, 150.0)), choose(&[], &view_of(53.3, 7.7, 170.0)));
    }

    #[test]
    fn what_is_there_already_counts() {
        let v = view_of(53.2, 7.6, 150.0);
        let place = |km: f64, lon: f64, kept| Place { window: close_ups::window(53.2, lon, km, R), kept };
        assert!(choose(&[place(300.0, 7.6, false)], &v).is_none());
        // Much too coarse for a view this near: only a kept one stays.
        let near = view_of(53.2, 7.6, 80.0);
        assert!(choose(&[place(600.0, 7.6, false)], &near).is_some());
        assert!(choose(&[place(600.0, 7.6, true)], &near).is_none());
        // Nearer still it gets a finest one, from whichever is there.
        let nearest = view_of(53.2, 7.6, 25.0);
        assert!([150.0, 300.0, 600.0].iter().all(|&km| choose(&[place(km, 7.6, true)], &nearest).is_some_and(|w| close_up::is_finest(&w))));
        // Beside others, without taking their room.
        let kept = place(300.0, 4.6, true);
        let beside = choose(std::slice::from_ref(&kept), &v).expect("there is room");
        assert!(!close_up::crowd(&beside, &kept.window) && inside(&beside, v.middle));
        let passing = Place { kept: false, ..kept };
        assert_eq!(choose(&[passing], &v), Some(beside));
        // No room beside them: those that aren't kept make way.
        let ring = |kept| [5.35, 9.85].map(|lon| place(300.0, lon, kept));
        assert!(choose(&ring(false), &v).is_some_and(|w| inside(&w, v.middle)));
        assert!(choose(&ring(true), &v).is_none_or(|w| !inside(&w, v.middle)));
        let full: Vec<Place> = (0..close_up::MOST).map(|k| place(150.0, 60.0 + 10.0 * k as f64, true)).collect();
        assert!(choose(&full, &v).is_none(), "one more than a world can have");
    }
}
