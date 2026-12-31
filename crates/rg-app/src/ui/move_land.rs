//! Moving, turning and resizing a landmass (`docs/design/move-land.md`): its part of the Land tab,
//! picking and dragging it on the planet, and a sketch of it in its new place until the world is made
//! again.

use super::brush::{Canvas, Patchwork};
use super::mountains::{self, Tool, on_its_planet, tint};
use super::widgets::{Slide, note};
use super::{icons, theme};
use crate::app::RealmApp;
use egui::{Color32, Rect, RichText};
use glam::DVec3;
use rg_geo::CubeField;
use rg_pipeline::World;
use rg_pipeline::by_hand::landmass::{LARGEST, SMALLEST, Way, find};
use rg_pipeline::by_hand::{ByHand, Move, Refused, Shape};
use rg_pipeline::mask::on_height_map;
use std::sync::{Arc, Weak};

const FROM_MAP: &str = "This land comes from a map you brought. Move the map itself under Coasts.";
const ONTO_MAP: &str = "Land can't be put on a map you brought.";
/// The place land was taken from.
const SEA: Color32 = Color32::from_rgb(20, 44, 88);
/// Nearer to a pole than this (sine of the latitude), dragged land turns with the globe instead of keeping to north.
const POLAR: f64 = 0.94;

#[derive(Default)]
pub struct Moving {
    picked: Option<Picked>,
    /// The world it was picked on.
    on: Weak<World>,
    held: Option<Held>,
    /// This drag began beside any land: it turns the planet.
    beside: bool,
    sketches: Vec<Sketch>,
}

/// The landmass in hand.
#[derive(Clone, PartialEq)]
struct Picked {
    /// Its number in the list. None: it was clicked, but nothing about it changed yet.
    id: Option<u32>,
    /// Where it is wanted.
    now: Move,
}

struct Held {
    /// The place of the land that the mouse holds, as it was before the move.
    place: DVec3,
    /// To go back to if it can't stay where it is dropped.
    before: Move,
}

/// A move as the planet in the view has it, and as it is wanted. None: not moved.
struct Change<'a> {
    shown: Option<&'a Move>,
    wanted: Option<&'a Move>,
}

impl Change<'_> {
    fn land(&self) -> Option<&Move> {
        self.wanted.or(self.shown)
    }
}

fn way(m: Option<&Move>) -> Option<Way> {
    m.map(Way::of)
}

/// Every move that is wanted otherwise than the world has it.
fn changes<'a>(world: &'a World, wanted: &'a ByHand) -> Vec<Change<'a>> {
    let seed = world.params.tectonics.seed;
    let there: Vec<(u32, &Move)> = world.params.tectonics.by_hand.moves(seed).filter(|m| !world.tectonics.not_moved.iter().any(|n| n.0 == m.0)).collect();
    let wish: Vec<(u32, &Move)> = wanted.moves(seed).collect();
    let mut ids: Vec<u32> = there.iter().chain(&wish).map(|m| m.0).collect();
    ids.sort_unstable();
    ids.dedup();
    let of = |list: &[(u32, &'a Move)], id: u32| list.iter().find(|m| m.0 == id).map(|m| m.1);
    ids.into_iter().map(|id| Change { shown: of(&there, id), wanted: of(&wish, id) }).filter(|c| c.shown != c.wanted).collect()
}

/// The part of the Land tab.
pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    if app.generating() {
        ui.label(note("Wait until the world is made."));
        return;
    }
    let on = app.mountains.tool == Some(Tool::Move);
    if ui.add(egui::Button::new("Move land").selected(on)).on_hover_text("Take a continent or an island somewhere else, turn it, or make it larger or smaller.").clicked() {
        mountains::take(app, (!on).then_some(Tool::Move));
    }
    follow(app);
    // Above the sliders, so that a row stays under the mouse when they come and go.
    list(app, ui);
    if let Some(p) = app.mountains.moving.picked.clone() {
        let mut m = p.now.clone();
        ui.add_space(4.0);
        Slide::new("Turn", -180.0..=180.0).suffix("°").tip("Clockwise.").show(ui, &mut m.turn_deg);
        let mut percent = 100.0 * m.size;
        Slide::new("Size", 100.0 * SMALLEST..=100.0 * LARGEST).logarithmic().suffix("%").tip("Across. Mountains grow wider, not higher.").show(ui, &mut percent);
        if (percent - 100.0 * m.size).abs() > 1e-6 {
            m.size = (percent / 100.0).clamp(SMALLEST, LARGEST);
        }
        if m != p.now {
            set(app, m);
        }
    }
    let picked = app.mountains.moving.picked.is_some();
    ui.label(note(match (on, picked) {
        (true, false) => "Click a continent or an island. Small islands near its coast go along.",
        (true, true) => "Drag it to its new place. Press Apply changes: the sea closes behind it, and it gets the climate and rivers of the new place.",
        (false, true) => "Pick up Move land to drag it.",
        (false, false) => "Mountains, their age and what you drew on the land go with it. Climate, rivers and people come anew.",
    }));
}

/// One row for each move: on or off, choose, delete.
fn list(app: &mut RealmApp, ui: &mut egui::Ui) {
    let seed = app.params.tectonics.seed;
    let made = app.world.as_ref().filter(|w| w.params.tectonics.seed == seed);
    let (mut gone, mut choose) = (None, None);
    let picked = app.mountains.moving.picked.as_ref().and_then(|p| p.id);
    for e in app.params.tectonics.by_hand.edits.iter_mut().filter(|e| e.seed.is_none_or(|s| s == seed)) {
        let Shape::Move(m) = &e.shape else { continue };
        let mut text = "Moved land".to_string();
        if (m.size - 1.0).abs() > 0.005 {
            text += &format!(" · {:.0}%", 100.0 * m.size);
        }
        let on = picked == Some(e.id);
        let size = egui::vec2(ui.available_width(), ui.spacing().interact_size.y);
        let m = m.clone();
        ui.allocate_ui_with_layout(size, egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.button(icons::TRASH).on_hover_text("Put it back where it was (⌘Z undoes this)").clicked() {
                gone = Some(e.id);
            }
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.checkbox(&mut e.enabled, "").on_hover_text("Off puts the land back, but keeps the move in the list.");
                let ink = if e.enabled { theme::TEXT } else { theme::MUTED };
                if ui.add(egui::Button::selectable(on, RichText::new(text).color(ink)).truncate()).on_hover_text("Move it on, turn it or change its size").clicked() {
                    choose = Some((!on).then_some(Picked { id: Some(e.id), now: m }));
                }
            });
        });
        if !e.enabled {
            continue;
        }
        let in_world = made.is_some_and(|w| w.params.tectonics.by_hand.edits.contains(e));
        let refused = made.and_then(|w| w.tectonics.not_moved.iter().find(|n| n.0 == e.id)).map(|n| n.1);
        match (in_world, refused) {
            (false, _) => drop(ui.label(note("Not in the world yet."))),
            (true, None) => {}
            (true, Some(Refused::NoLand)) => drop(ui.label(note("Not moved: there is no land where this takes it from."))),
            (true, Some(Refused::FromMap)) => drop(ui.label(note(format!("Not moved. {FROM_MAP}")))),
            (true, Some(Refused::OntoMap)) => drop(ui.label(note(format!("Not moved. {ONTO_MAP}")))),
        }
    }
    if let Some(id) = gone {
        app.params.tectonics.by_hand.remove(id);
    }
    if let Some(choose) = choose {
        app.mountains.moving.picked = choose;
    }
}

/// An undo can change the landmass in hand, or take its move away. One that nothing was done with yet
/// belongs to the world it was clicked on.
fn follow(app: &mut RealmApp) {
    let t = &app.params.tectonics;
    let moving = &mut app.mountains.moving;
    let Some(p) = &mut moving.picked else { return };
    let Some(id) = p.id else {
        if !app.world.as_ref().is_some_and(|w| moving.on.ptr_eq(&Arc::downgrade(w))) {
            (moving.picked, moving.held) = (None, None);
        }
        return;
    };
    match t.by_hand.edits.iter().find(|e| e.id == id && e.applies(t.seed)).map(|e| &e.shape) {
        Some(Shape::Move(m)) => {
            if p.now != *m {
                p.now = m.clone();
            }
        }
        _ => (moving.picked, moving.held) = (None, None),
    }
}

/// The landmass in hand is wanted so.
fn set(app: &mut RealmApp, m: Move) {
    let t = &mut app.params.tectonics;
    let Some(p) = &mut app.mountains.moving.picked else { return };
    match p.id {
        Some(id) => {
            if let Some(e) = t.by_hand.edits.iter_mut().find(|e| e.id == id) {
                e.shape = Shape::Move(m.clone());
            }
        }
        None => match t.by_hand.add(Shape::Move(m.clone()), t.seed) {
            Ok(id) => p.id = Some(id),
            Err(why) => {
                app.status = format!("⚠ {why}");
                return;
            }
        },
    }
    p.now = m;
}

/// The landmass at a place in the view, sketches first. And the place of it, as it was before its move.
fn pick(world: &World, wanted: &ByHand, at: DVec3) -> Option<(Picked, DVec3)> {
    let height = |d: DVec3| world.tectonics.height_m.sample(d);
    let there = |w: &Option<Way>, d: DVec3| w.as_ref().map_or(d, |w| w.there(d));
    let back = |w: &Option<Way>, d: DVec3| w.as_ref().map_or(d, |w| w.back(d));
    let seed = world.params.tectonics.seed;
    let changed = changes(world, wanted);
    let id_of = |m: &Move| wanted.moves(seed).find(|w| w.1 == m).map(|w| w.0);
    for c in changed.iter().rev() {
        let Some(m) = c.wanted else { continue };
        let place = way(c.wanted).map_or(at, |w| w.back(at));
        if m.land.open().holds(place) && height(there(&way(c.shown), place)) > 0.0 {
            return Some((Picked { id: id_of(m), now: m.clone() }, place));
        }
    }
    if height(at) <= 0.0 {
        return None;
    }
    // Nothing is left where the sketch has taken the land away.
    if changed.iter().any(|c| c.land().is_some_and(|m| m.land.open().holds(back(&way(c.shown), at)))) {
        return None;
    }
    // Land that was moved goes on by the same move, unless something was built on that since.
    let mut later: Vec<DVec3> = Vec::new();
    for e in wanted.on(seed).collect::<Vec<_>>().into_iter().rev() {
        let Shape::Move(m) = &e.shape else {
            later.extend(e.shape.path());
            continue;
        };
        let (w, inside) = (Way::of(m), m.land.open());
        if inside.holds(w.back(at)) {
            if later.iter().any(|&d| inside.holds(w.back(d))) {
                break;
            }
            return Some((Picked { id: Some(e.id), now: m.clone() }, w.back(at)));
        }
        later.push(m.from);
    }
    let f = find(&world.tectonics.height_m, at, world.params.tectonics.radius_m)?;
    let now = Move { land: f.land, from: f.middle, to: f.middle, turn_deg: 0.0, size: 1.0 };
    Some((Picked { id: None, now }, at))
}

/// Moves the land so that the place the mouse holds comes to lie under it.
fn drag_to(m: &mut Move, place: DVec3, under: DVec3) {
    let now = Way::of(m).there(place);
    m.drag(now, under, m.to.z.abs() < POLAR);
}

/// Viewport hook, as `mountains::paint`: a click picks a landmass, a drag moves it.
pub fn paint(app: &mut RealmApp, dragging: bool, released: bool, clicked: bool, from: Option<(f64, f64)>, at: Option<(f64, f64)>) -> bool {
    if !dragging && !released {
        app.mountains.moving.beside = false;
        return false;
    }
    if app.mountains.moving.beside {
        return false;
    }
    if !on_its_planet(app) {
        app.mountains.moving.held = None;
        app.status = if app.generating() { "Wait until the world is made" } else { "Make this world first (G): the planet you see has another seed" }.into();
        return true;
    }
    let dir = |p: (f64, f64)| rg_render::earth_camera::dir(p.0, p.1);
    let Some(world) = app.world.clone() else { return false };
    let radius_m = world.params.tectonics.radius_m;
    if app.mountains.moving.held.is_none() && (dragging || clicked) {
        let Some(start) = from.or(at).map(dir) else {
            app.mountains.moving.beside = dragging;
            return false;
        };
        let Some((picked, place)) = pick(&world, &app.params.tectonics.by_hand, start) else {
            // The sea turns with the planet.
            app.mountains.moving.beside = dragging;
            if clicked {
                app.mountains.moving.picked = None;
                app.status = "There is no land here".into();
            }
            return clicked;
        };
        if picked.id.is_none() && on_height_map(&app.params.tectonics.conditioning, start, radius_m) {
            app.mountains.moving.beside = dragging;
            app.status = FROM_MAP.into();
            return true;
        }
        app.mountains.moving.held = (!clicked).then(|| Held { place, before: picked.now.clone() });
        app.mountains.moving.picked = Some(picked);
        app.mountains.moving.on = Arc::downgrade(&world);
    }
    let (Some(held), Some(p)) = (&app.mountains.moving.held, &app.mountains.moving.picked) else { return true };
    let mut m = p.now.clone();
    if let Some(at) = at {
        drag_to(&mut m, held.place, dir(at));
    }
    if released {
        let before = held.before.clone();
        app.mountains.moving.held = None;
        if lies_on_map(app, &m) {
            m = before;
            app.status = ONTO_MAP.into();
        } else {
            app.status = "Moved · press Apply changes".into();
        }
    }
    set(app, m);
    true
}

fn lies_on_map(app: &RealmApp, m: &Move) -> bool {
    let t = &app.params.tectonics;
    if !t.conditioning.masks.iter().any(|m| m.enabled && m.elevation.is_some()) {
        return false;
    }
    let w = Way::of(m);
    app.mountains.moving.sketches.iter().filter(|s| s.is_of(m)).flat_map(|s| s.land.dirs.iter().zip(&s.land.colours)).filter(|l| *l.1 != Color32::TRANSPARENT).any(|l| on_height_map(&t.conditioning, w.there(*l.0), t.radius_m))
}

/// Over the view: land that isn't in its wanted place yet, and the coast of the landmass in hand.
pub fn overlay(app: &mut RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64) {
    let Some(world) = app.world.clone().filter(|_| on_its_planet(app)) else { return };
    follow(app);
    let picked = app.mountains.moving.picked.clone();
    let wanted = app.params.tectonics.by_hand.clone();
    let changed = changes(&world, &wanted);
    let in_world = |id: u32| world.params.tectonics.by_hand.moves(world.params.tectonics.seed).find(|m| m.0 == id).map(|m| m.1);
    // What has to be drawn: a landmass, where the world has it, where it is wanted.
    let mut draw: Vec<(&Move, Option<&Move>, Option<&Move>, bool)> = Vec::new();
    for c in &changed {
        if let Some(m) = c.land() {
            draw.push((m, c.shown, c.wanted, picked.as_ref().is_some_and(|p| Some(&p.now) == c.wanted)));
        }
    }
    if let Some(p) = picked.as_ref().filter(|_| !draw.iter().any(|d| d.3)) {
        let shown = p.id.and_then(in_world);
        draw.push((&p.now, shown, p.id.map(|_| &p.now), true));
    }
    let sketches = &mut app.mountains.moving.sketches;
    sketches.retain(|s| s.of.ptr_eq(&Arc::downgrade(&world)) && draw.iter().any(|d| s.is_of(d.0) && s.shown.as_ref() == d.1));
    for d in &draw {
        if !sketches.iter().any(|s| s.is_of(d.0) && s.shown.as_ref() == d.1) {
            sketches.push(Sketch::new(&world, d.0, d.1.cloned()));
        }
    }
    let canvas = Canvas::new(app, ui, rect, aspect);
    let of = |d: &(&Move, Option<&Move>, Option<&Move>, bool)| app.mountains.moving.sketches.iter().find(|s| s.is_of(d.0) && s.shown.as_ref() == d.1);
    let moved = |d: &(&Move, Option<&Move>, Option<&Move>, bool)| way(d.1) != way(d.2);
    // First every place that was left, then what lies there now.
    for s in draw.iter().filter(|d| moved(d)).filter_map(of) {
        canvas.patchwork(&s.left);
    }
    for d in &draw {
        let Some(s) = of(d) else { continue };
        let w = way(d.2);
        let at = |d: DVec3| w.as_ref().map_or(d, |w| w.there(d));
        if moved(d) {
            canvas.patchwork(&Patchwork { dirs: s.land.dirs.iter().map(|&d| at(d)).collect(), colours: s.land.colours.clone(), cells: s.land.cells.clone() });
        }
        if d.3 {
            for [a, b] in &s.coast {
                canvas.line(&[at(*a), at(*b)], false, 1.6, theme::ACCENT);
            }
        }
    }
}

/// A landmass cut out of the planet in the view.
struct Sketch {
    of: Weak<World>,
    /// Which one: its land and middle, and how the world has it.
    which: Move,
    shown: Option<Move>,
    /// Places as before the move.
    land: Patchwork,
    coast: Vec<[DVec3; 2]>,
    /// The sea over the place where the world has it.
    left: Patchwork,
}

/// More cells than this are drawn half as fine.
const MOST_CELLS: usize = 45_000;

impl Sketch {
    fn is_of(&self, m: &Move) -> bool {
        self.which.from == m.from && self.which.land == m.land
    }

    fn new(world: &Arc<World>, m: &Move, shown: Option<Move>) -> Self {
        let mut res = world.tectonics.height_m.res.min(320);
        loop {
            let s = Self::at_res(world, m, shown.clone(), res);
            if s.land.cells.len() < MOST_CELLS || res <= 64 {
                return s;
            }
            res /= 2;
        }
    }

    fn at_res(world: &Arc<World>, m: &Move, shown: Option<Move>, res: u32) -> Self {
        let (inside, w) = (m.land.open(), way(shown.as_ref()));
        let field = CubeField::<u8>::new(res);
        let height = &world.tectonics.height_m;
        let of = |d: DVec3| {
            let before = w.as_ref().map_or(d, |w| w.back(d));
            (d, before, if inside.holds(before) { height.sample(d) } else { -1.0 })
        };
        let places: Vec<(DVec3, DVec3, f32)> = field.iter_samples().map(|s| of(s.4)).collect();
        let step = 0.7 * field.spacing_rad();
        let mut out = Self { of: Arc::downgrade(world), which: m.clone(), shown, land: Patchwork::default(), coast: Vec::new(), left: Patchwork::default() };
        let mut number = vec![u32::MAX; places.len()];
        let edge = res + 1;
        for k in (0..places.len() as u32).filter(|k| k % edge < res && k / edge % edge < res) {
            let corners = [k, k + 1, k + edge + 1, k + edge];
            let h = corners.map(|c| places[c as usize].2);
            if h.iter().all(|h| *h <= 0.0) {
                continue;
            }
            let cell = corners.map(|c| {
                let c = c as usize;
                if number[c] == u32::MAX {
                    number[c] = out.land.dirs.len() as u32;
                    let (d, before, h) = places[c];
                    // Lit from the north-west, like the planet below.
                    let east = DVec3::Z.cross(d).normalize_or_zero();
                    let toward = (d + (d.cross(east) - east).normalize_or_zero() * step).normalize();
                    let rise = (h.max(0.0) - height.sample(toward).max(0.0)) as f64;
                    let lit = (1.15 + rise / 1800.0).clamp(0.7, 1.4);
                    out.land.dirs.push(before);
                    out.land.colours.push(if h > 0.0 { tint(h as f64, lit) } else { Color32::TRANSPARENT });
                    out.left.dirs.push(d);
                    out.left.colours.push(if h > 0.0 { SEA } else { Color32::TRANSPARENT });
                }
                number[c]
            });
            out.land.cells.push(cell);
            out.left.cells.push(cell);
            // Where the coast crosses the sides of the cell.
            let cross: Vec<DVec3> = (0..4)
                .filter(|&s| (h[s] > 0.0) != (h[(s + 1) % 4] > 0.0))
                .map(|s| {
                    let (a, b) = (places[corners[s] as usize], places[corners[(s + 1) % 4] as usize]);
                    (a.1 + b.1).normalize()
                })
                .collect();
            out.coast.extend(cross.chunks_exact(2).map(|c| [c[0], c[1]]));
        }
        out
    }
}

/// Put the landmass down.
pub fn drop_it(app: &mut RealmApp) {
    let m = &mut app.mountains.moving;
    (m.picked, m.held, m.beside) = (None, None, false);
}

pub fn in_hand(app: &RealmApp) -> bool {
    app.mountains.moving.picked.is_some()
}

#[cfg(test)]
mod tests {
    use super::*;
    use rg_pipeline::mask::dir_of;

    fn world() -> Arc<World> {
        let mut p = rg_pipeline::WorldParams::default();
        (p.tectonics.res, p.erosion.enabled) = (96, false);
        Arc::new(rg_pipeline::generate(&p))
    }

    /// The highest place, which is well inside some land.
    fn high(w: &World) -> DVec3 {
        let h = &w.tectonics.height_m;
        h.iter_samples().max_by(|a, b| h.data[a.0].total_cmp(&h.data[b.0])).unwrap().4
    }

    #[test]
    fn a_dragged_place_stays_under_the_mouse() {
        let w = world();
        let at = high(&w);
        let (picked, place) = pick(&w, &ByHand::default(), at).unwrap();
        assert!(picked.id.is_none() && picked.now.from == picked.now.to);
        for size in [0.5, 1.0, 2.0] {
            let mut m = Move { size, turn_deg: 30.0, ..picked.now.clone() };
            let mut under = Way::of(&m).there(place);
            for (lat, lon) in [(0.0, 0.0), (20.0, 50.0), (60.0, 170.0), (50.0, -160.0), (-30.0, -100.0)] {
                let (from, to) = (under, dir_of(lat, lon));
                for k in 1..=60 {
                    under = from.lerp(to, k as f64 / 60.0).normalize();
                    drag_to(&mut m, place, under);
                    assert!((Way::of(&m).there(place) - under).length() < 1e-3, "{size} {lat} {lon} {k}");
                }
            }
        }
        // Slowly over a pole: it never spins.
        let mut m = Move { from: dir_of(60.0, 0.0), to: dir_of(60.0, 0.0), ..picked.now };
        let beside = dir_of(60.0, 5.0);
        let mut last = beside;
        for k in 0..60 {
            let lat = 60.0 + k as f64;
            let place = m.from;
            drag_to(&mut m, place, if lat <= 90.0 { dir_of(lat, 0.0) } else { dir_of(180.0 - lat, 180.0) });
            let now = Way::of(&m).there(beside);
            assert!((now - last).length() < 0.04, "{k}: {:.3}", (now - last).length());
            last = now;
        }
    }

    #[test]
    fn a_landmass_is_picked_where_it_is_wanted() {
        let w = world();
        let at = high(&w);
        let (picked, _) = pick(&w, &ByHand::default(), at).unwrap();
        let mut wanted = ByHand::default();
        let m = Move { to: -picked.now.from, ..picked.now };
        let id = wanted.add(Shape::Move(m.clone()), w.params.tectonics.seed).unwrap();
        let (again, place) = pick(&w, &wanted, Way::of(&m).there(at)).unwrap();
        assert!(again.id == Some(id) && (place - at).length() < 1e-9);
        assert!(pick(&w, &wanted, at).is_none(), "nothing is left where it was");
        let s = Sketch::new(&w, &m, None);
        assert!(s.land.cells.len() > 50 && s.land.cells.len() == s.left.cells.len() && s.coast.len() > 10);
    }

    /// Once made, dragging it again changes the same move; with something built on it, a new one.
    #[test]
    fn a_move_goes_on_until_something_stands_on_it() {
        let w = world();
        let seed = w.params.tectonics.seed;
        let (picked, _) = pick(&w, &ByHand::default(), high(&w)).unwrap();
        let mut p = w.params.clone();
        let m = Move { turn_deg: 20.0, ..picked.now };
        let id = p.tectonics.by_hand.add(Shape::Move(m), seed).unwrap();
        let made = rg_pipeline::generate(&p);
        let at = high(&made);
        assert_eq!(pick(&made, &p.tectonics.by_hand, at).unwrap().0.id, Some(id));
        let lake = rg_pipeline::by_hand::Lake { path: vec![at], width_km: 200.0, depth_m: 50.0 };
        p.tectonics.by_hand.add(Shape::Lake(lake), seed).unwrap();
        assert_eq!(pick(&made, &p.tectonics.by_hand, at).unwrap().0.id, None);
    }
}
