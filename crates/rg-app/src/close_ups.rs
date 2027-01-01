//! Close-ups in the app (`docs/design/close-ups.md`): making them on a thread, handing them to the
//! renderer, and how near the camera may get.

use crate::app::{now_s, RealmApp};
use crate::land_shape::is_stale_among;
use crate::shown::Shown;
use crate::worldgen::{Job, Poll};
use glam::DVec3;
use rg_pipeline::close_up::{self, CloseUp, Preparation};
use rg_pipeline::alive::Alive;
use rg_pipeline::{LandShape, Layer, Stage, World};
use rg_geo::Window;
use rg_pipeline::river_lines::mesh_height;
use rg_terrain::TileGenerator;
use rg_render::{CloseRiver, CloseUpColours, CloseUpImage, RiverPoint};
use std::collections::BTreeMap;
use std::sync::mpsc::{Receiver, Sender, TryRecvError, channel};
use std::sync::{Arc, Weak};

/// A finished close-up, and what the next one of the same world can start from.
pub struct Made {
    prepared: Arc<Preparation>,
    /// None: only the preparation was wanted.
    close_up: Option<CloseUp>,
}

pub type CloseUpJob = Job<Made>;

impl CloseUpJob {
    /// `first` gets a rough version while the rest is still being worked out.
    fn make(world: Arc<World>, prepared: Option<Arc<Preparation>>, window: Option<Window>, passing: bool, first: Sender<CloseUp>) -> Result<Self, String> {
        Self::spawn("close-up", now_s(), move |report| {
            let prepared = match prepared {
                Some(p) => p,
                None => Arc::new(close_up::prepare(&world, report)?),
            };
            let hand_over = |c: CloseUp| drop(first.send(CloseUp { kept: false, ..c }));
            let close_up = match window {
                Some(w) => Some(CloseUp { kept: !passing, ..close_up::make_with_first(&world, &prepared, w, report, Some(&hand_over))? }),
                None => None,
            };
            Some(Made { prepared, close_up })
        })
    }
}

/// A change to the close-ups of the world that is shown.
enum Change {
    Add(Arc<CloseUp>),
    Remove(u32),
}

impl Change {
    fn apply(&self, close_ups: &mut Vec<Arc<CloseUp>>) {
        match self {
            Change::Add(c) => {
                // Its rough version.
                close_ups.retain(|o| o.id != c.id);
                put_in(close_ups, Arc::clone(c));
            }
            Change::Remove(id) => {
                close_ups.retain(|c| c.id != *id);
                drop_orphans(close_ups, None);
            }
        }
    }
}

/// Changes on their way into the world: what the app draws then takes seconds to work out.
struct Settling {
    /// The world they were worked out for. If it was edited meanwhile, all is done again.
    from: Weak<World>,
    /// How many of the waiting ones.
    count: usize,
    done: Receiver<Settled>,
}

struct Settled {
    world: Arc<World>,
    shown: Shown,
    /// Colours of the new ones on the Satellite layer, which take longest.
    painted: Vec<(u32, Arc<CloseUpColours>)>,
}

#[derive(Default)]
pub struct CloseUps {
    waiting: Vec<Arc<Change>>,
    settling: Option<Settling>,
    pub job: Option<CloseUpJob>,
    /// Where its rough version comes from, and that one's number once it is there.
    first: Option<Receiver<CloseUp>>,
    rough: Option<u32>,
    /// Where that one goes.
    place: Option<Window>,
    /// Kept for the next one (about 70 MB). It fits only the world it was made from.
    pub prepared: Option<Arc<Preparation>>,
    /// `RG_CLOSE_UP`: made as soon as there is a world.
    pub at_start: Option<Window>,
    /// Pictures of the close-ups (by id) on the layers that take long to paint: Satellite, 0.2 s each.
    painted: BTreeMap<u32, Arc<CloseUpColours>>,
    /// The job is one that nobody asked for (`detail.rs`), only to look at.
    pub passing: bool,
    pub detail: crate::detail::Detail,
    pub preview: crate::land_shape::Preview,
}

impl CloseUps {
    /// The ground is another one now. Returns whether a close-up was in the making.
    pub fn new_world(&mut self) -> bool {
        self.prepared = None;
        self.preview = Default::default();
        self.detail.forget();
        (self.waiting, self.settling) = (Vec::new(), None);
        (self.first, self.rough) = (None, None);
        self.job.take().is_some() && !self.passing
    }

    pub fn is_prepared(&self) -> bool {
        self.prepared.is_some()
    }

    /// The world has another shape of the land now. Those to look at are made again one by one, and until
    /// then the old ones stay. Under a kept one no new one would come, though, and the finest ones would
    /// take their land from the old one: those go now.
    pub fn drop_covered(&mut self, world: &World) {
        self.waiting.extend(covered(&world.close_ups, world.params.shape).into_iter().map(|id| Arc::new(Change::Remove(id))));
    }

    /// Give up the job, if nobody asked for it. Its thread ends at its next step.
    pub fn drop_passing(&mut self) {
        if self.passing && let Some(job) = self.job.take() {
            job.cancel();
            self.drop_rough();
        }
    }

    /// The job came to nothing: nobody will finish its rough version.
    fn drop_rough(&mut self) {
        self.first = None;
        if let Some(id) = self.rough.take() {
            self.waiting.push(Arc::new(Change::Remove(id)));
        }
    }

    /// The climate or the ground has changed, and with it the colours.
    pub fn repaint(&mut self) {
        self.painted.clear();
        self.preview.out_of_date();
    }

    /// Colours of a close-up of this world. `people`: as they are drawn.
    pub fn colours(&mut self, world: &World, c: &CloseUp, layer: Layer, people: Option<&Alive>) -> Arc<CloseUpColours> {
        if layer != Layer::Satellite {
            return Arc::new(CloseUpColours::new(&c.paint(world, layer, people)));
        }
        self.painted.entry(c.id).or_insert_with(|| Arc::new(CloseUpColours::new(&c.photo(world)))).clone()
    }

    /// The place of the one that the user asked for.
    pub fn making(&self) -> Option<&Window> {
        self.place.as_ref().filter(|_| self.job.is_some() && !self.passing)
    }

    /// The place of the one that nobody asked for.
    pub fn passing_place(&self) -> Option<&Window> {
        self.place.as_ref().filter(|_| self.job.is_some() && self.passing)
    }

    /// Changes that the shown world hasn't got yet.
    pub fn has_waiting(&self) -> bool {
        !self.waiting.is_empty()
    }

    /// The close-ups as they will be with those changes.
    pub fn apply_waiting(&self, close_ups: &mut Vec<Arc<CloseUp>>) {
        self.waiting.iter().for_each(|c| c.apply(close_ups));
    }

    pub fn busy(&self) -> bool {
        self.job.is_some() || self.at_start.is_some() || !self.waiting.is_empty()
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
    } else if app.close_ups.has_waiting() {
        // The next one starts from the world with it, and takes the next free number.
        Some("The last one is still being put in place. Try again in a moment.")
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

/// Make one again, with the shape of the land as it is set now.
pub fn remake(app: &mut RealmApp, id: u32) {
    let Some(old) = app.world.as_ref().and_then(|w| w.close_ups.iter().find(|c| c.id == id)) else { return };
    let window = old.window;
    if app.generating() || app.close_ups.making().is_some() || app.close_ups.has_waiting() {
        return app.log("One close-up at a time.");
    }
    app.close_ups.drop_passing();
    launch(app, Some(window), false);
    // The old one stays until this one is done, so nobody needs its rough version.
    app.close_ups.first = None;
}

/// `window`: None for the preparation alone. `passing`: nobody asked for it.
pub fn launch(app: &mut RealmApp, window: Option<Window>, passing: bool) {
    crate::land_shape::take(app);
    let Some(world) = &app.world else { return };
    let (tx, first) = channel();
    match CloseUpJob::make(Arc::clone(world), app.close_ups.prepared.clone(), window, passing, tx) {
        Ok(job) => {
            (app.close_ups.job, app.close_ups.place, app.close_ups.passing) = (Some(job), window, passing);
            (app.close_ups.first, app.close_ups.rough) = (Some(first), None);
        }
        Err(e) => app.log(format!("⚠ Couldn't start the close-up: {e}")),
    }
}

/// So many that are only to look at stay for when the view comes back.
pub const PASSING: usize = 6;

/// Whether a new one goes in the place of another that isn't kept: not if either is much finer.
pub fn takes_room(new: &Window, old: &Window) -> bool {
    (0.67..1.5).contains(&(new.size_m / old.size_m)) && close_up::crowd(new, old)
}

/// Which one goes when there are too many: the oldest that isn't kept, but none that a finer one
/// lies in. `new`: the one that needs the room.
pub fn goes_next(all: &[(Window, bool)], new: Option<&Window>) -> Option<usize> {
    let holders: Vec<usize> = all.iter().map(|o| &o.0).chain(new).filter_map(|w| close_up::holder(all.iter().map(|o| &o.0), w)).collect();
    (0..all.len()).find(|k| !all[*k].1 && !holders.contains(k))
}

/// The finest ones can't be without the one that they took their land from, nor in a `new` one.
pub fn is_orphan(all: &[Window], new: Option<&Window>, w: &Window) -> bool {
    close_up::is_finest(w) && close_up::holder(all.iter(), w).is_none_or(|k| Some(&all[k]) == new)
}

fn drop_orphans(close_ups: &mut Vec<Arc<CloseUp>>, new: Option<&Window>) {
    let all: Vec<Window> = close_ups.iter().map(|c| c.window).collect();
    close_ups.retain(|c| !is_orphan(&all, new, &c.window));
}

/// Those to look at that have another shape than `now` and lie under or beside a kept one.
fn covered(all: &[Arc<CloseUp>], now: LandShape) -> Vec<u32> {
    let gone = |c: &CloseUp| !c.kept && is_stale_among(all, now, c) && all.iter().any(|k| k.kept && close_up::touch(&k.window, &c.window));
    all.iter().filter(|c| gone(c)).map(|c| c.id).collect()
}

/// Put one into the world. Those that are only to look at make room: where it lies, and the oldest
/// when there are too many. Returns whether there was room.
fn put_in(close_ups: &mut Vec<Arc<CloseUp>>, new: Arc<CloseUp>) -> bool {
    // Those with another shape of the land go from beside it, too: they don't fit together. (The finest
    // ones go with the one that they lie in.)
    let other_land = |c: &CloseUp| c.shape != new.shape && !close_up::is_finest(&new.window) && !close_up::is_finest(&c.window) && close_up::touch(&c.window, &new.window);
    // A coarser one stays below a finer one. A kept one goes only for itself, made again.
    close_ups.retain(|c| if c.kept { !(new.kept && c.window == new.window) } else { !takes_room(&new.window, &c.window) && !other_land(c) });
    let most = if new.kept { usize::MAX } else { PASSING - 1 };
    while close_ups.len() >= close_up::MOST || close_ups.iter().filter(|c| !c.kept).count() > most {
        let all: Vec<_> = close_ups.iter().map(|c| (c.window, c.kept)).collect();
        let Some(oldest) = goes_next(&all, Some(&new.window)) else { return false };
        close_ups.remove(oldest);
    }
    let window = new.window;
    close_ups.push(new);
    drop_orphans(close_ups, Some(&window));
    true
}

/// One that was only to look at now belongs to the world.
pub fn keep(app: &mut RealmApp, id: u32) {
    let Some(world) = &mut app.world else { return };
    if world.close_ups.iter().any(|c| c.id == id && close_up::overlaps(world, &c.window)) {
        return app.log("Close-ups that belong to the world can't overlap.");
    }
    // One that is being made has its place already.
    let coming = app.close_ups.making();
    if coming.is_some_and(|w| world.close_ups.iter().any(|c| c.id == id && close_up::touch(&c.window, w))) {
        return app.log("The close-up that is being made needs this place.");
    }
    if close_up::kept(world).count() + coming.is_some() as usize >= close_up::MOST {
        return app.log("This world has as many close-ups as it can hold. Remove one first.");
    }
    if let Some(c) = Arc::make_mut(world).close_ups.iter_mut().find(|c| c.id == id) {
        Arc::make_mut(c).kept = true;
        app.finished_maps.forget_ground();
        app.log("The close-up is part of the world now. Save the world to keep it.");
    }
}

pub fn remove(app: &mut RealmApp, id: u32) {
    app.close_ups.waiting.push(Arc::new(Change::Remove(id)));
}

impl CloseUps {
    /// Is it still being worked on?
    pub fn is_rough(&self, id: u32) -> bool {
        self.rough == Some(id)
    }

    /// Is it about to go?
    pub fn is_leaving(&self, id: u32) -> bool {
        self.waiting.iter().any(|c| matches!(**c, Change::Remove(k) if k == id))
    }
}

/// Bring waiting changes into the world, off the UI thread.
fn settle(app: &mut RealmApp, rs: &egui_wgpu::RenderState, ctx: &egui::Context) {
    let Some(world) = &app.world else { return };
    if let Some(s) = &app.close_ups.settling {
        let settled = match s.done.try_recv() {
            Ok(done) => done,
            Err(TryRecvError::Empty) => return ctx.request_repaint_after(std::time::Duration::from_millis(50)),
            Err(TryRecvError::Disconnected) => {
                (app.close_ups.waiting, app.close_ups.settling) = (Vec::new(), None);
                app.close_ups.detail.decline(); // else it would be made again, forever
                return app.log("⚠ The close-ups couldn't be changed. That is a bug.");
            }
        };
        let (count, is_same) = (s.count, s.from.as_ptr() == Arc::as_ptr(world));
        app.close_ups.settling = None;
        if is_same {
            let before: Vec<u32> = world.close_ups.iter().map(|c| c.id).collect();
            let there = |id: u32| settled.world.close_ups.iter().any(|c| c.id == id);
            let (mut news, mut lost) = (Vec::new(), false);
            for change in app.close_ups.waiting.drain(..count) {
                match &*change {
                    Change::Add(c) if there(c.id) => news.push(c.id),
                    Change::Add(c) if c.kept => lost = true,
                    _ => {}
                }
            }
            app.world = Some(settled.world);
            app.close_ups.painted.extend(settled.painted);
            take_over(app, rs, settled.shown);
            if lost {
                app.log("⚠ There was no room left for the close-up.");
            }
            // The finished one takes the place of its rough version at once.
            news.into_iter().filter(|id| !before.contains(id)).for_each(|id| app.close_ups.detail.arrived(id));
            return;
        }
    }
    if app.close_ups.waiting.is_empty() {
        return;
    }
    let Some(world) = &app.world else { return };
    let (tx, rx) = channel();
    let (from, changes, level, again) = (Arc::downgrade(world), app.close_ups.waiting.clone(), app.planet_level(), ctx.clone());
    let base = Arc::clone(world);
    let work = move || {
        let mut with = World::clone(&base);
        // Else it would count as another owner, and an edit meanwhile would copy the whole world.
        drop(base);
        changes.iter().for_each(|c| c.apply(&mut with.close_ups));
        let shown = Shown::of(&with, level);
        let new = |c: &&Arc<CloseUp>| changes.iter().any(|change| matches!(&**change, Change::Add(a) if Arc::ptr_eq(a, c)));
        let painted = with.close_ups.iter().filter(new).map(|c| (c.id, Arc::new(CloseUpColours::new(&c.photo(&with))))).collect();
        drop(tx.send(Settled { world: Arc::new(with), shown, painted }));
        again.request_repaint();
    };
    app.close_ups.settling = Some(Settling { from, count: app.close_ups.waiting.len(), done: rx });
    #[cfg(not(target_arch = "wasm32"))]
    if let Err(e) = std::thread::Builder::new().name("close-ups".into()).spawn(work) {
        app.log(format!("⚠ The close-ups couldn't be changed: {e}"));
    }
    #[cfg(target_arch = "wasm32")]
    work();
}

/// The world has other close-ups now, and `shown` is what the app draws of it.
fn take_over(app: &mut RealmApp, rs: &egui_wgpu::RenderState, shown: Shown) {
    let there: Vec<u32> = app.world.iter().flat_map(|w| &w.close_ups).map(|c| c.id).collect();
    app.close_ups.painted.retain(|k, _| there.contains(k)); // the next one can get the same id
    app.finished_maps.forget_ground();
    app.after_close_ups_changed(rs, shown);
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
    settle(app, rs, ctx);
    if let Some(c) = app.close_ups.first.as_ref().and_then(|rx| rx.try_recv().ok()) {
        app.close_ups.rough = Some(c.id);
        app.close_ups.waiting.push(Arc::new(Change::Add(Arc::new(c))));
        ctx.request_repaint();
    }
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
    if made.is_none() {
        app.close_ups.drop_rough();
    }
    if passing && made.is_none() {
        app.close_ups.detail.decline();
        if cancelled {
            return;
        }
    }
    let Some(made) = made else {
        return app.log(if cancelled { "Close-up stopped.".into() } else { format!("⚠ The close-up couldn't be made ({why}).") });
    };
    (app.close_ups.first, app.close_ups.rough) = (None, None);
    app.close_ups.prepared = Some(made.prepared);
    let Some(new) = made.close_up else { return };
    app.close_ups.waiting.push(Arc::new(Change::Add(Arc::new(new))));
    app.log(format!("Close-up ready in {:.0} s", now_s() - started));
    ctx.request_repaint();
}

/// What the renderer needs besides the colours, which follow the layer.
pub fn images(world: &World) -> Vec<CloseUpImage> {
    world.close_ups.iter().map(|c| CloseUpImage::new(c.window, &c.relief())).collect()
}

/// Their rivers, on the terrain as `tiles` draws it. Like the planet's (`river_lines::mesh_height`)
/// they'd sink under it in narrow valleys.
pub fn river_lines(world: &World, tiles: &TileGenerator, field_width: u32) -> Vec<Vec<RiverPoint>> {
    let point = |p: &close_up::RiverPoint, level: u8| RiverPoint {
        dir: p.dir,
        height_m: p.height_m.max(mesh_height(&tiles.sampler, level, p.dir) as f32),
        bonus: rg_pipeline::river_lines::bonus_of(p.area_km2 as f64, field_width) as f32,
        water: None,
        close: Some(CloseRiver { half_m: 0.5 * p.width_m, seen_m: p.seen_m, rgb: p.rgb, sand: p.kind == close_up::Kind::Sand, fades: p.kind == close_up::Kind::Mouth }),
    };
    let levels: Vec<u8> = world.close_ups.iter().map(|c| tiles.patch_level(&c.window)).collect();
    // The larger rivers run on through the finest close-ups.
    let level = |k: usize, d: DVec3| rg_geo::layered(world.close_ups.iter().map(|c| &c.window), d).map_or(levels[k], |l| levels[l.main()]);
    close_up::rivers(world).iter().map(|(k, line)| line.iter().map(|p| point(p, level(*k, p.dir))).collect()).collect()
}

/// Metres between the finest samples at a place, for how near the camera may get. It rises evenly
/// with the distance from a close-up, so the view never jumps at its edge. It stops
/// where the finest ones are still sharp, with about 10 km in the picture.
pub fn texel_m(world: &World, dir: DVec3, planet_m: f64) -> f64 {
    /// Texel per distance: at the usual 32 pixels a texel the camera may then be about as near as
    /// the close-up's edge is.
    const RISE: f64 = 1.0 / 40.0;
    const LEAST_M: f64 = 290.0;
    world.close_ups.iter().map(|c| c.window.cell_m() + RISE * c.window.distance_m(dir)).fold(planet_m, f64::min).max(LEAST_M)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn empty(id: u32, lon: f64, kept: bool) -> CloseUp {
        let window = window(0.0, lon, 300.0, 6_371_000.0);
        CloseUp { id, kept, window, band_m: 0.0, made_by: 0, height_m: Vec::new(), water: Vec::new(), lake_level_m: Vec::new(), drainage_km2: Vec::new(), receiver: Vec::new(), shape: Default::default() }
    }

    #[test]
    fn only_those_to_look_at_make_room() {
        let ids = |all: &[Arc<CloseUp>]| all.iter().map(|c| c.id).collect::<Vec<_>>();
        let mut all = Vec::new();
        for (id, lon, kept) in [(0, 0.0, true), (1, 10.0, false), (2, 20.0, false), (3, 30.0, false), (12, 130.0, false), (13, 140.0, false), (14, 150.0, false)] {
            put_in(&mut all, Arc::new(empty(id, lon, kept)));
        }
        assert_eq!(ids(&all), [0, 1, 2, 3, 12, 13, 14]);
        put_in(&mut all, Arc::new(empty(4, 40.0, false)));
        assert_eq!(ids(&all), [0, 2, 3, 12, 13, 14, 4], "the oldest goes");
        put_in(&mut all, Arc::new(empty(5, 31.0, true)));
        assert_eq!(ids(&all), [0, 2, 12, 13, 14, 4, 5], "the one that it lies on goes");
        for id in 6..12 {
            put_in(&mut all, Arc::new(empty(id, 10.0 * id as f64, true)));
        }
        assert_eq!(ids(&all), [0, 5, 6, 7, 8, 9, 10, 11]);
    }

    /// Else the finest ones take their land from one that is out of date, and are so at once, and are
    /// made again without end.
    #[test]
    fn with_a_new_shape_no_old_land_stays_under_a_kept_one() {
        let steep = LandShape { slopes: 50, ..Default::default() };
        let at = |id, km, kept, shape| Arc::new(CloseUp { window: window(0.0, 0.0, km, 6_371_000.0), shape, ..empty(id, 0.0, kept) });
        let mut all = Vec::new();
        for c in [at(0, 150.0, false, LandShape::default()), at(1, 600.0, true, LandShape::default()), at(2, 50.0, false, LandShape::default())] {
            put_in(&mut all, c);
        }
        assert_eq!(all.len(), 3, "sizes so different lie over each other");
        assert!(covered(&all, LandShape::default()).is_empty());
        for id in covered(&all, steep) {
            Change::Remove(id).apply(&mut all);
        }
        assert_eq!(all.iter().map(|c| c.id).collect::<Vec<_>>(), [1]);
        // The next finest one has the land of the kept one, and stays.
        put_in(&mut all, at(3, 50.0, false, LandShape::default()));
        assert!(!is_stale_among(&all, steep, &all[1]) && covered(&all, steep).is_empty());
        // One beside the kept one, of the new shape, leaves it alone.
        put_in(&mut all, Arc::new(CloseUp { shape: steep, ..empty(4, 3.0, false) }));
        assert_eq!(all.iter().map(|c| c.id).collect::<Vec<_>>(), [1, 3, 4]);
    }
}
