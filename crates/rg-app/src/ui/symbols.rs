//! Mountains, woods and towns as drawings over the planet, when it is shown as a drawn map whose
//! look has them. Where they stand is worked out in the background (`looks::live`).

use super::people::{Screen, Spot};
use crate::app::RealmApp;
use crate::drawn_view::LARGER;
use egui::{Color32, Mesh, Painter, Pos2, Rect, Shape, TextureHandle, TextureOptions, Vec2, pos2, vec2};
use glam::DVec3;
use rg_render::{EarthCamera, ViewMode};
use rg_pipeline::World;
use rg_pipeline::alive::labels;
use rg_pipeline::looks::live::{self, Area, Atlas, Placed};
use rg_pipeline::looks::look::{SymbolStyle, Towns};
use rg_pipeline::looks::symbols::Kind;
use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::sync::{Arc, Weak};

/// How long new ones take to appear, s.
const FADE_S: f64 = 0.25;

#[derive(Default)]
pub struct Symbols {
    drawings: Option<Drawings>,
    shown: Option<Set>,
    /// Those from before, while the new ones appear.
    before: Option<Set>,
    since: f64,
    job: Option<Receiver<Set>>,
    /// What couldn't be drawn or placed: not tried again and again.
    failed: Option<(SymbolStyle, f32)>,
}

struct Drawings {
    /// What they were made for: the look, and pixels per point.
    of: (SymbolStyle, f32),
    atlas: Atlas,
    texture: TextureHandle,
}

/// The world and the look. As it is a weak one, a world that is changed gets another address
/// (`Arc::make_mut`), and no other world gets this one.
type Of = (Weak<World>, SymbolStyle);

/// What stands in an area.
struct Set {
    of: Of,
    area: Area,
    all: Vec<Placed>,
}

impl Set {
    fn is_for(&self, of: &Of, centre: DVec3, reach: f64, level: i32) -> bool {
        self.of.0.ptr_eq(&of.0) && self.of.1 == of.1 && self.area.level == level && (self.area.reach >= std::f64::consts::PI || self.area.centre.angle_between(centre) + reach <= self.area.reach)
    }
}

impl Symbols {
    /// The planet is another one: nothing stands where it stood.
    pub fn forget(&mut self) {
        (self.shown, self.before, self.job, self.failed) = (None, None, None, None);
    }
}

/// Get what the view needs. `reach`: how far (radians) it shows the planet around `centre`.
pub fn prepare(app: &mut RealmApp, ctx: &egui::Context, centre: DVec3, reach: f64) {
    let look = app.map_look.as_ref().and_then(|l| l.symbols.clone());
    let (Some(style), Some(world)) = (look, app.world.clone()) else {
        app.symbols = Symbols::default();
        return;
    };
    let level = live::level_for(app.people.km_per_pt * LARGER);
    let s = &mut app.symbols;
    let for_these = (style.clone(), ctx.pixels_per_point());
    if s.failed.as_ref() == Some(&for_these) {
        return;
    }
    if s.drawings.as_ref().is_none_or(|d| d.of != for_these) {
        // Up to 1.2 times as large as they were drawn.
        let atlas = match live::atlas(&style, LARGER * 1.2 * ctx.pixels_per_point() as f64) {
            Ok(atlas) => atlas,
            Err(e) => {
                eprintln!("no symbols: {e}");
                *s = Symbols { failed: Some(for_these), ..Default::default() };
                return;
            }
        };
        let width = atlas.picture.width as usize;
        let image = egui::ColorImage::from_rgba_unmultiplied([width, atlas.picture.pixels.len() / 4 / width], &atlas.picture.pixels);
        s.drawings = Some(Drawings { of: for_these.clone(), atlas, texture: ctx.load_texture("symbols", image, TextureOptions::LINEAR) });
    }
    let now = ctx.input(|i| i.time);
    match s.job.as_ref().map(|j| j.try_recv()) {
        Some(Ok(set)) => (s.job, s.before, s.since) = (None, s.shown.replace(set), now),
        // Its thread is gone without a result.
        Some(Err(TryRecvError::Disconnected)) => {
            (s.job, s.failed) = (None, Some(for_these));
            return;
        }
        Some(Err(TryRecvError::Empty)) | None => {}
    }
    if now - s.since < FADE_S {
        ctx.request_repaint();
    } else {
        s.before = None;
    }
    let of = (Arc::downgrade(&world), style);
    if s.job.is_some() || s.shown.as_ref().is_some_and(|x| x.is_for(&of, centre, reach, level)) {
        return;
    }
    // Some more around the view, so that a little movement needs nothing new.
    let reach = if reach > 0.8 { (reach + 0.4).min(std::f64::consts::PI) } else { reach * 1.5 };
    let area = Area { centre, reach, level };
    let (tx, rx) = channel();
    let ctx = ctx.clone();
    let work = move || {
        rg_geo::lower_priority();
        let all = live::place(&world, &of.1, area);
        drop(tx.send(Set { of, area, all }));
        ctx.request_repaint();
    };
    match std::thread::Builder::new().name("symbols".into()).spawn(work) {
        Ok(_) => s.job = Some(rx),
        Err(e) => eprintln!("no symbols: {e}"),
    }
}

/// Mountains, trees and all that stands on the ground, from north to south. `names`: where names are,
/// to be read easily.
pub fn draw(app: &RealmApp, painter: &Painter, screen: &Screen, names: &[Rect]) {
    let s = &app.symbols;
    let Some(d) = &s.drawings else { return };
    let age = ((painter.ctx().input(|i| i.time) - s.since) / FADE_S).clamp(0.0, 1.0) as f32;
    let near = screen.rect.expand(40.0);
    let perspective = Perspective::of(app);
    // The old ones stay until the new ones are there: they are mostly the same.
    for (set, strength) in [(&s.before, 1.0 - age), (&s.shown, if s.before.is_some() { age.sqrt() } else { age })] {
        let Some(set) = set.as_ref().filter(|_| strength > 0.0) else { continue };
        let scale = (live::km_per_pt(set.area.level) / screen.km_per_pt()).clamp(LARGER * 0.4, LARGER * 2.5) as f32;
        let mut mesh = Mesh::with_texture(d.texture.id());
        for p in &set.all {
            let spot = Spot { dir: p.dir, height_m: p.height_m as f64 };
            let Some(at) = screen.at(spot).filter(|at| near.contains(*at)) else { continue };
            let is_growth = !matches!(p.kind, Kind::Mountain | Kind::Volcano | Kind::Hill);
            let behind = is_growth && names.iter().any(|r| r.expand2(vec2(2.0, 4.0)).contains(at - vec2(0.0, 3.0)));
            let (size, seen) = perspective.at(p.dir);
            let clear = screen.strength(spot) * strength * seen * if behind { 0.2 } else { 1.0 };
            if clear > 0.0 {
                put(&mut mesh, &d.atlas, p, at, scale * size, clear);
            }
        }
        painter.add(Shape::mesh(mesh));
    }
}

/// In a tilted view, what is far away is smaller, and what is too small is left out.
struct Perspective {
    eye: DVec3,
    radius_m: f64,
    /// Where things have their usual size.
    usual_m: f64,
    /// 0: seen from above, all of one size as on a map.
    tilted: f64,
}

/// The smallest that are drawn whole, in their usual size.
const SMALLEST: f64 = 0.42;

impl Perspective {
    fn of(app: &RealmApp) -> Self {
        let c = &app.camera;
        let tilted = if app.view == ViewMode::Globe { (c.tilt / 0.3).clamp(0.0, 1.0) } else { 0.0 };
        Self { eye: c.eye(), radius_m: c.radius_m, usual_m: c.distance_m, tilted }
    }

    /// How large, and how clearly it is seen.
    fn at(&self, dir: DVec3) -> (f32, f32) {
        if self.tilted == 0.0 {
            return (1.0, 1.0);
        }
        let size = (self.usual_m / self.eye.distance(dir * self.radius_m).max(1.0)).min(1.5);
        let seen = ((size - 0.8 * SMALLEST) / (0.2 * SMALLEST)).clamp(0.0, 1.0);
        ((1.0 + self.tilted * (size - 1.0)) as f32, (1.0 + self.tilted * (seen - 1.0)) as f32)
    }
}

/// The part of the ground that a tilted view shows with symbols: its middle, and how far it reaches.
pub fn footprint(camera: &EarthCamera, aspect: f64) -> Option<(DVec3, f64)> {
    const N: usize = 9;
    let eye = camera.eye();
    let spots = (0..N * N).filter_map(|k| {
        let (lat, lon) = camera.pick((k % N) as f64 / (N - 1) as f64, (k / N) as f64 / (N - 1) as f64, aspect)?;
        let d = rg_render::earth_camera::dir(lat, lon);
        (eye.distance(d * camera.radius_m) * 0.8 * SMALLEST <= camera.distance_m).then_some(d)
    });
    let spots: Vec<DVec3> = spots.collect();
    let middle = spots.iter().sum::<DVec3>().try_normalize()?;
    Some((middle, spots.iter().map(|d| d.angle_between(middle)).fold(0.0, f64::max) * 1.1))
}

fn put(mesh: &mut Mesh, atlas: &Atlas, p: &Placed, at: Pos2, scale: f32, strength: f32) -> Option<()> {
    let c = atlas.cell(p)?;
    let by = scale * p.size / c.size;
    let rect = Rect::from_min_max(at + Vec2::from(c.from) * by, at + Vec2::from(c.to) * by);
    let [a, b] = c.uv.map(|v| pos2(v[0], v[1]));
    mesh.add_rect_with_uv(rect, Rect::from_min_max(a, b), Color32::WHITE.gamma_multiply(strength));
    Some(())
}

/// A town as houses, if the look draws them. Returns the space they take.
pub fn town(app: &RealmApp, painter: &Painter, id: u32, look: labels::Look, strength: f32, at: Pos2) -> Option<Rect> {
    let d = app.symbols.drawings.as_ref().filter(|_| app.map_look.as_ref().is_some_and(|l| l.towns == Towns::Drawn))?;
    // Widths on paper, by how large its mark would be.
    let (kind, size) = match look.size {
        s if look.square => (Kind::Castle, if s > 5.0 { 14.0 } else { 10.4 }),
        s if s > 5.5 => (Kind::Town(3), 18.0),
        s if s > 4.5 => (Kind::Town(2), 14.0),
        s if s > 3.5 => (Kind::Town(1), 10.4),
        _ => (Kind::Town(0), 8.0),
    };
    let p = Placed { kind, dir: DVec3::Z, height_m: 0.0, size, tall: 0.0, pick: id };
    let mut mesh = Mesh::with_texture(d.texture.id());
    let foot = at + vec2(0.0, size * 0.25 * LARGER as f32);
    put(&mut mesh, &d.atlas, &p, foot, LARGER as f32, strength)?;
    painter.add(Shape::mesh(mesh));
    // About as high as three quarters of its width, without the room around it.
    let body = vec2(size, size * 0.75) * LARGER as f32;
    Some(Rect::from_min_size(foot - vec2(body.x * 0.5, body.y), body))
}
