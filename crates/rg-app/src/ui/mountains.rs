//! Mountains, plateaus, lowlands, rivers and lakes by hand (`docs/design/terrain-by-hand.md`): the part of the
//! Land tab, drawing them on the planet, and a sketch of them until the world is made again.

use super::brush::{Canvas, Patchwork, extend};
use super::people::thousands;
use super::widgets::{Slide, note, segments};
use super::{icons, theme};
use crate::app::RealmApp;
use egui::{Color32, Rect, RichText};
use glam::DVec3;
use rg_pipeline::World;
use rg_pipeline::by_hand::{Age, ByHand, DEEPEST_LAKE_M, HIGHEST_M, Lake, NARROWEST_LAKE_KM, WIDEST_LAKE_KM, covers, depth_of, NARROWEST_KM, Edit, Relief, ReliefKind, River, Shape, flows, preview, reached};
use std::collections::{BTreeMap, HashMap};
use std::sync::{Arc, Weak};

const KINDS: [(ReliefKind, &str, &str); 3] = [
    (ReliefKind::Range, "Mountains", "A mountain range along the line you draw."),
    (ReliefKind::Plateau, "Plateau", "High, flat land, like Tibet or the Altiplano."),
    (ReliefKind::Basin, "Lowland", "Low land. It stays land: the sea is painted with the brush under Coasts."),
];

const RIVER_TIP: &str = "A river from its source to the sea. It cuts its own valley, through mountains too, and other rivers run into it.";
/// Colour of a river that isn't in the world yet.
const RIVER: Color32 = Color32::from_rgb(98, 176, 236);
/// Distance between the points of a drawn river, m.
const RIVER_STEP_M: f64 = 12_000.0;

#[derive(Clone, Copy, PartialEq)]
pub enum Tool {
    Relief(ReliefKind),
    River,
    Lake,
    /// Move a landmass (`move_land`).
    Move,
}

const LAKE_TIP: &str = "A lake. Rivers run into it, and one runs out of it.";

/// What the next stroke of a kind will be.
#[derive(Clone, Copy)]
struct Wish {
    height_m: f64,
    width_km: f64,
    age: Age,
}

pub struct Mountains {
    /// The tool in hand.
    pub tool: Option<Tool>,
    /// For each of [`KINDS`].
    wishes: [Wish; 3],
    /// Width of the next lake, km, and its depth, m.
    lake: (f64, f64),
    /// The stroke in the list that the sliders change.
    chosen: Option<u32>,
    pub moving: super::move_land::Moving,
    drawing: Vec<DVec3>,
    sketch: Sketch,
    /// How high the strokes of this world came out, and how deep its lakes. For a river any number:
    /// it is there.
    came_out: (Weak<World>, Vec<(u32, Option<f64>)>),
}

impl Default for Mountains {
    fn default() -> Self {
        let wish = |height_m, width_km| Wish { height_m, width_km, age: Age::Young };
        Self { tool: None, wishes: [wish(4000.0, 300.0), wish(2500.0, 800.0), wish(100.0, 600.0)], lake: (150.0, 200.0), chosen: None, moving: Default::default(), drawing: Vec::new(), sketch: Sketch::default(), came_out: Default::default() }
    }
}

fn place(kind: ReliefKind) -> usize {
    KINDS.iter().position(|k| k.0 == kind).unwrap_or(0)
}

/// Take a tool, or put it down.
pub fn take(app: &mut RealmApp, tool: Option<Tool>) {
    if tool.is_some() {
        super::people_tools::take(app, None);
        super::close_ups::take(app, false);
        super::measure::take(app, false);
        (app.climate.tool, app.climate.chosen) = (None, None);
        (app.coasts.brush, app.coasts.placing) = (None, false);
        app.mountains.chosen = None;
        super::move_land::drop_it(app);
    }
    app.mountains.tool = tool;
    app.mountains.drawing.clear();
}

/// Esc: first the tool, then the chosen stroke.
pub fn escape(app: &mut RealmApp) {
    if app.mountains.tool.is_some() {
        take(app, None);
    } else {
        app.mountains.chosen = None;
        super::move_land::drop_it(app);
    }
}

pub fn wants_escape(app: &RealmApp) -> bool {
    app.mountains.tool.is_some() || app.mountains.chosen.is_some() || super::move_land::in_hand(app)
}

/// The part of the Land tab.
pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    if app.generating() {
        ui.label(note("Wait until the world is made."));
        return;
    }
    let seed = app.params.tectonics.seed;
    ui.horizontal_wrapped(|ui| {
        let tools = KINDS.map(|(kind, name, tip)| (Tool::Relief(kind), name, tip));
        for (tool, name, tip) in tools.into_iter().chain([(Tool::River, "River", RIVER_TIP), (Tool::Lake, "Lake", LAKE_TIP)]) {
            let on = app.mountains.tool == Some(tool);
            if ui.add(egui::Button::new(name).selected(on)).on_hover_text(tip).clicked() {
                take(app, (!on).then_some(tool));
            }
        }
    });
    let edits = &mut app.params.tectonics.by_hand;
    let m = &mut app.mountains;
    // An undo can take the chosen one away.
    let chosen = m.chosen.and_then(|id| edits.edits.iter_mut().find(|e| e.id == id && e.seed.is_none_or(|s| s == seed)));
    let tool = m.tool.filter(|t| *t != Tool::Move);
    let kind = match (&chosen, tool) {
        (Some(Edit { shape: Shape::Relief(r), .. }), _) => {
            m.wishes[place(r.kind)] = Wish { height_m: r.height_m, width_km: r.width_km, age: r.age };
            Some(r.kind)
        }
        (Some(Edit { shape: Shape::Lake(l), .. }), _) => {
            m.lake = (l.width_km, l.depth_m);
            None
        }
        (Some(_), _) => None,
        (None, tool) => {
            m.chosen = None;
            tool.and_then(|t| if let Tool::Relief(kind) = t { Some(kind) } else { None })
        }
    };
    let lake = matches!(chosen, Some(Edit { shape: Shape::Lake(_), .. })) || (chosen.is_none() && tool == Some(Tool::Lake));
    if lake {
        ui.add_space(4.0);
        Slide::new("Width", NARROWEST_LAKE_KM..=WIDEST_LAKE_KM).logarithmic().suffix(" km").show(ui, &mut m.lake.0);
        Slide::new("Depth", 5.0..=DEEPEST_LAKE_M).logarithmic().suffix(" m").tip("In the middle. The bed can't lie below the sea.").show(ui, &mut m.lake.1);
        if let Some(Edit { shape: Shape::Lake(l), .. }) = chosen {
            (l.width_km, l.depth_m) = m.lake;
        }
    } else if let Some(kind) = kind {
        ui.add_space(4.0);
        let wish = &mut m.wishes[place(kind)];
        sliders(ui, kind, wish);
        if let Some(Edit { shape: Shape::Relief(r), .. }) = chosen {
            (r.height_m, r.width_km, r.age) = (wish.height_m, wish.width_km, wish.age);
        }
    }
    ui.label(note(match tool {
        Some(Tool::River) => "Draw it from the source to the sea. Where the line stops on land, the river finds its own way from there. Press Apply changes and it cuts its valley.",
        Some(Tool::Relief(ReliefKind::Range)) => "Draw a line on the planet; the right mouse button still turns it. What you see is a sketch: press Apply changes and rivers cut the valleys.",
        Some(_) => "Click the planet for a round one, or draw a line. What you see is a sketch: press Apply changes and rivers shape it.",
        None if kind.is_some() || lake => "The sliders change the chosen one.",
        None => "Pick one and draw it on the planet. Rivers and ice carve the land as they do everywhere.",
    }));
    let made = app.world.as_ref().filter(|w| w.params.tectonics.seed == seed);
    if let Some(w) = made.filter(|w| !m.came_out.0.ptr_eq(&Arc::downgrade(w))) {
        let t = &w.params.tectonics;
        let placed = t.by_hand.placed(seed);
        let water = placed.on(seed).filter_map(|e| match &e.shape {
            Shape::River(r) => Some((e.id, flows(w, r).then_some(0.0))),
            Shape::Lake(l) => Some((e.id, depth_of(w, l))),
            Shape::Relief(_) | Shape::Move(_) => None,
        });
        m.came_out = (Arc::downgrade(w), reached(w).into_iter().chain(water).collect());
    }
    let in_world = made.map(|w| &w.params.tectonics.by_hand);
    list(ui, m, edits, in_world, seed, app.params.tectonics.radius_m);
}

fn sliders(ui: &mut egui::Ui, kind: ReliefKind, wish: &mut Wish) {
    if kind == ReliefKind::Range {
        ui.horizontal(|ui| {
            segments(ui, &mut wish.age, &[(Age::Young, "Young and sharp", "Still rising: sharp, with deep valleys. The Alps, the Himalaya."), (Age::Old, "Old and round", "Worn down and rounded. The Urals, the Appalachians.")]);
        });
    }
    let (name, range, tip) = match kind {
        ReliefKind::Range => ("Height", 500.0..=HIGHEST_M, "Along the crest, as an average over about 30 km: single peaks stand higher."),
        ReliefKind::Plateau => ("Height", 200.0..=5500.0, "Of the middle, above the sea."),
        ReliefKind::Basin => ("Height above the sea", 0.0..=1500.0, "Of the middle. A lowland can't lie below the river that leaves it."),
    };
    Slide::new(name, range).suffix(" m").tip(tip).show(ui, &mut wish.height_m);
    let least = if kind == ReliefKind::Range { NARROWEST_KM } else { 150.0 };
    Slide::new("Width", least..=2000.0).logarithmic().suffix(" km").show(ui, &mut wish.width_km);
}

/// One row for each stroke: on or off, choose, delete.
fn list(ui: &mut egui::Ui, m: &mut Mountains, edits: &mut ByHand, in_world: Option<&ByHand>, seed: u64, radius_m: f64) {
    let mut gone = None;
    for e in edits.edits.iter_mut().filter(|e| e.seed.is_none_or(|s| s == seed) && !matches!(e.shape, Shape::Move(_))) {
        // What it was made with: until the next "Apply changes" that is what stands there.
        let same = in_world.is_some_and(|w| w.edits.contains(e));
        let stands = m.came_out.1.iter().find(|c| same && c.0 == e.id).and_then(|c| c.1);
        let text = match &e.shape {
            Shape::Relief(r) if r.kind == ReliefKind::Range && r.age == Age::Old => format!("Old mountains · {} m", thousands(r.height_m)),
            Shape::Relief(r) => format!("{} · {} m", KINDS[place(r.kind)].1, thousands(r.height_m)),
            Shape::River(r) => {
                let long: f64 = r.path.windows(2).map(|w| (w[1] - w[0]).length()).sum();
                format!("River · {} km", thousands(10.0 * (long * radius_m / 1e4).round()))
            }
            Shape::Lake(l) => format!("Lake · {} km", thousands(l.width_km)),
            Shape::Move(_) => "Moved land".into(),
        };
        let tip = match e.shape {
            Shape::Relief(_) => "Change its height and width",
            Shape::River(_) => "Show its line",
            Shape::Lake(_) => "Change its width and depth",
            Shape::Move(_) => "Move it on",
        };
        let size = egui::vec2(ui.available_width(), ui.spacing().interact_size.y);
        ui.allocate_ui_with_layout(size, egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.button(icons::TRASH).on_hover_text("Delete (⌘Z brings it back)").clicked() {
                gone = Some(e.id);
            }
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.checkbox(&mut e.enabled, "").on_hover_text("Off keeps it in the list, but not in the world.");
                let on = m.chosen == Some(e.id);
                let ink = if e.enabled { theme::TEXT } else { theme::MUTED };
                if ui.add(egui::Button::selectable(on, RichText::new(text).color(ink)).truncate()).on_hover_text(tip).clicked() {
                    m.chosen = (!on).then_some(e.id);
                    m.tool = None;
                }
            });
        });
        if e.enabled && let Some(says) = says(&e.shape, same, stands) {
            ui.label(note(says));
        }
    }
    if let Some(id) = gone {
        edits.remove(id);
    }
}

/// What to know about a stroke, if anything.
fn says(shape: &Shape, in_world: bool, stands: Option<f64>) -> Option<String> {
    if !in_world {
        return Some("Not in the world yet.".into());
    }
    let r = match shape {
        Shape::Relief(r) => r,
        Shape::Move(_) => return None,
        Shape::River(_) => return stands.is_none().then(|| "Not all of this river is there: it has to run over land, can't cross a map you brought, and a lake has only one way out.".into()),
        Shape::Lake(l) => {
            return match stands {
                None => Some("This lake isn't there: it has to lie on land, away from the coast, and not on a map you brought.".into()),
                Some(deep) if deep < 0.8 * l.depth_m - 2.0 => Some(format!("Only {deep:.0} m deep here: its bed can't lie below the sea.")),
                Some(_) => None,
            };
        }
    };
    let stands = stands?;
    let off = stands - r.height_m;
    if off.abs() < 0.15 * r.height_m + 50.0 {
        return None;
    }
    let stands = thousands(10.0 * (stands / 10.0).round());
    Some(match r.kind {
        ReliefKind::Basin if off > 0.0 => format!("Stands at {stands} m: no lower than the river that leaves it. Nearer to the sea it can lie lower."),
        _ if off < 0.0 => format!("Stands at {stands} m: rivers wear it down as fast as it rises. A wider one stands higher."),
        _ => format!("Stands at {stands} m."),
    })
}

/// Viewport hook: with a tool in hand, a drag draws. `released`: a drag or a click ended. `from`:
/// where the button went down.
pub fn paint(app: &mut RealmApp, dragging: bool, released: bool, clicked: bool, from: Option<(f64, f64)>, at: Option<(f64, f64)>) -> bool {
    let Some(tool) = app.mountains.tool else { return false };
    if tool == Tool::Move {
        return super::move_land::paint(app, dragging, released, clicked, from, at);
    }
    // The right button turns the planet; only a click or the end of a drawing counts.
    let released = released && (clicked || !app.mountains.drawing.is_empty());
    if !dragging && !released {
        return false;
    }
    if !on_its_planet(app) {
        app.mountains.drawing.clear();
        app.status = if app.generating() { "Wait until the world is made" } else { "Make this world first (G): the planet you see has another seed" }.into();
        return true;
    }
    let m = &mut app.mountains;
    let radius_m = app.params.tectonics.radius_m;
    let apart = match tool {
        Tool::Relief(kind) => 0.5 * m.wishes[place(kind)].width_km * 1000.0 / radius_m,
        Tool::River => RIVER_STEP_M / radius_m,
        Tool::Lake => 0.25 * m.lake.0 * 1000.0 / radius_m,
        Tool::Move => return false, // above
    };
    let start = from.filter(|_| m.drawing.is_empty());
    for (lat, lon) in start.into_iter().chain(at) {
        extend(&mut m.drawing, rg_render::earth_camera::dir(lat, lon), apart);
    }
    if released && !m.drawing.is_empty() {
        let path = std::mem::take(&mut m.drawing);
        let Some(shape) = m.shape(tool, path) else { return true };
        let t = &mut app.params.tectonics;
        match t.by_hand.add(shape, t.seed) {
            Ok(_) => app.status = "Drawn · press Apply changes".into(),
            Err(why) => app.status = format!("⚠ {why}"),
        }
    }
    true
}

/// Is the planet in the view the one that strokes are for?
pub fn on_its_planet(app: &RealmApp) -> bool {
    !app.generating() && app.world.as_ref().is_some_and(|w| w.params.tectonics.seed == app.params.tectonics.seed)
}

impl Mountains {
    fn shape(&self, tool: Tool, path: Vec<DVec3>) -> Option<Shape> {
        Some(match tool {
            Tool::Relief(kind) => relief(kind, self.wishes[place(kind)], path),
            Tool::River => Shape::River(River { path }),
            Tool::Lake => Shape::Lake(Lake { path, width_km: self.lake.0, depth_m: self.lake.1 }),
            Tool::Move => return None,
        })
    }
}

fn relief(kind: ReliefKind, wish: Wish, path: Vec<DVec3>) -> Shape {
    Shape::Relief(Relief { kind, path, width_km: wish.width_km, height_m: wish.height_m, age: wish.age })
}

/// Over the view: a sketch of what isn't in the world yet, the line of the chosen one, and the
/// width of the tool under the pointer.
pub fn overlay(app: &mut RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64, hover: Option<(f64, f64)>) {
    let Some(world) = app.world.clone().filter(|_| on_its_planet(app)) else { return };
    super::move_land::overlay(app, ui, rect, aspect);
    let t = &app.params.tectonics;
    let mut wanted = t.by_hand.clone();
    if let Some(shape) = app.mountains.tool.filter(|_| !app.mountains.drawing.is_empty()).and_then(|t| app.mountains.shape(t, app.mountains.drawing.clone())) {
        // A stroke too large to be allowed is refused when it ends; until then nothing shows.
        let _ = wanted.add(shape, t.seed);
    }
    if !app.mountains.sketch.follow(&world, &wanted) {
        ui.ctx().request_repaint();
    }
    let canvas = Canvas::new(app, ui, rect, aspect);
    canvas.patchwork(&app.mountains.sketch.ground);
    let radius_m = app.params.tectonics.radius_m;
    let now = wanted.placed(t.seed);
    for e in now.on(t.seed).filter(|e| is_new(&world, &wanted, e.id)) {
        if let Shape::River(r) = &e.shape {
            canvas.line(&r.path, false, 3.0, RIVER);
        }
    }
    if let Some(e) = app.mountains.chosen.and_then(|id| now.edits.iter().chain(&wanted.edits).find(|e| e.id == id)) {
        let path = e.shape.path();
        canvas.line(path, false, 2.0, theme::ACCENT);
        path.first().into_iter().chain(path.last()).for_each(|&p| canvas.dot(p, 4.0, theme::ACCENT));
    }
    if let Some((tool, (lat, lon))) = app.mountains.tool.zip(hover) {
        let half = match tool {
            Tool::Relief(kind) => 0.5 * app.mountains.wishes[place(kind)].width_km * 1000.0 / radius_m,
            Tool::River => RIVER_STEP_M / radius_m,
            Tool::Lake => 0.5 * app.mountains.lake.0 * 1000.0 / radius_m,
            Tool::Move => return,
        };
        canvas.cursor(rg_render::earth_camera::dir(lat, lon), half, [255, 206, 92]);
    }
}

/// The ground as strokes would change it, without valleys.
#[derive(Default)]
struct Sketch {
    of: Weak<World>,
    wanted: ByHand,
    ground: Patchwork,
    /// When the last one was done and how long it took, s.
    last: Option<(web_time::Instant, f64)>,
}

impl Sketch {
    /// On a fine world a sketch takes a quarter of a second. So that drawing stays smooth, the next
    /// one waits for three times as long; false: not up to date yet.
    fn follow(&mut self, world: &Arc<World>, wanted: &ByHand) -> bool {
        if self.of.ptr_eq(&Arc::downgrade(world)) && self.wanted == *wanted {
            return true;
        }
        if self.last.is_some_and(|(done, took)| done.elapsed().as_secs_f64() < 3.0 * took) {
            return false;
        }
        let start = web_time::Instant::now();
        (self.of, self.wanted) = (Arc::downgrade(world), wanted.clone());
        self.ground = drawn(world, &sketched(world, wanted));
        self.last = Some((web_time::Instant::now(), start.elapsed().as_secs_f64()));
        true
    }
}

/// Isn't it in the world yet? (As it is stored: one that a move carries along is there.)
fn is_new(world: &World, wanted: &ByHand, id: u32) -> bool {
    wanted.edits.iter().any(|e| e.id == id && !world.params.tectonics.by_hand.edits.contains(e))
}

/// Samples that would change: height and whether water stands there.
fn sketched(world: &World, wanted: &ByHand) -> Vec<(u32, f32, bool)> {
    let now = wanted.placed(world.params.tectonics.seed);
    let mut out: BTreeMap<u32, (f32, bool)> = preview(world, wanted).into_iter().map(|(k, h)| (k, (h, false))).collect();
    let new: Vec<&Lake> = now.edits.iter().filter(|e| is_new(world, wanted, e.id)).filter_map(|e| if let Shape::Lake(l) = &e.shape { Some(l) } else { None }).collect();
    if !new.is_empty() {
        for k in covers(world, &new) {
            let h = out.get(&k).map_or(world.tectonics.height_m.data[k as usize], |o| o.0);
            out.insert(k, (h, true));
        }
    }
    out.into_iter().map(|(k, (h, water))| (k, h, water)).collect()
}

/// Coloured by height and lit from the north-west, like the planet below.
fn drawn(world: &World, changed: &[(u32, f32, bool)]) -> Patchwork {
    let field = &world.tectonics.height_m;
    let edge = field.res + 1;
    let new: HashMap<u32, f32> = changed.iter().map(|c| (c.0, c.1)).collect();
    let height = |k: u32| new.get(&k).copied().unwrap_or(field.data[k as usize]).max(0.0) as f64;
    let radius = world.params.tectonics.radius_m;
    let mut out = Patchwork::default();
    let mut number: HashMap<u32, u32> = HashMap::new();
    for &(k, now, water) in changed {
        let (face, j, i) = (k / (edge * edge), k / edge % edge, k % edge);
        let face = rg_geo::CubeFace::ALL[face as usize];
        let dir = |i: u32, j: u32| field.sample_dir(face, i, j);
        // Steepness from the neighbours on this face. The planet is drawn with its relief
        // exaggerated too.
        let ground = |i: u32, j: u32| dir(i, j) * (1.0 + 25.0 * height(field.index(face, i, j) as u32) / radius);
        let (left, right) = (i.saturating_sub(1), (i + 1).min(edge - 1));
        let (low, high) = (j.saturating_sub(1), (j + 1).min(edge - 1));
        let d = dir(i, j);
        let normal = (ground(right, j) - ground(left, j)).cross(ground(i, high) - ground(i, low)).normalize_or_zero();
        let normal = if normal.dot(d) < 0.0 { -normal } else { normal };
        let east = DVec3::Z.cross(d).normalize_or_zero();
        let light = (d + (d.cross(east) - east).normalize_or_zero()).normalize();
        let lit = 0.45 + 0.75 * normal.dot(light).max(0.0);
        let strong = ((now - field.data[k as usize]).abs() / 200.0).min(1.0) * if now > 0.0 { 1.0 } else { 0.0 };
        number.insert(k, out.dirs.len() as u32);
        out.dirs.push(d);
        out.colours.push(if water { RIVER.gamma_multiply(0.85) } else { tint(now as f64, lit).gamma_multiply(strong) });
    }
    for &(k, ..) in changed {
        // The cell towards the next column and row, unless this is the face's last.
        if k % edge + 1 < edge && k / edge % edge + 1 < edge {
            let corners = [k, k + 1, k + edge + 1, k + edge].map(|c| number.get(&c).copied());
            if let [Some(a), Some(b), Some(c), Some(d)] = corners {
                out.cells.push([a, b, c, d]);
            }
        }
    }
    out
}

/// From lowland to snow.
pub(super) fn tint(height_m: f64, lit: f64) -> Color32 {
    const STEPS: [(f64, [f64; 3]); 6] =
        [(0.0, [84.0, 116.0, 66.0]), (500.0, [128.0, 138.0, 84.0]), (1500.0, [160.0, 138.0, 96.0]), (3000.0, [140.0, 112.0, 90.0]), (4200.0, [172.0, 162.0, 156.0]), (5500.0, [240.0, 242.0, 246.0])];
    let k = STEPS.iter().rposition(|s| s.0 <= height_m).unwrap_or(0).min(STEPS.len() - 2);
    let (a, b) = (STEPS[k], STEPS[k + 1]);
    let t = ((height_m - a.0) / (b.0 - a.0)).clamp(0.0, 1.0);
    let [r, g, b] = [0, 1, 2].map(|c| ((a.1[c] + (b.1[c] - a.1[c]) * t) * lit).clamp(0.0, 255.0) as u8);
    Color32::from_rgb(r, g, b)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn says_so_when_a_stroke_came_out_differently() {
        let of = |kind, height_m, stands| says(&relief(kind, Wish { height_m, width_km: 600.0, age: Age::Young }, vec![DVec3::X]), true, stands);
        assert_eq!(of(ReliefKind::Range, 4500.0, Some(4582.0)), None);
        assert!(of(ReliefKind::Basin, 200.0, Some(1302.0)).unwrap().contains("1,300 m"));
        assert!(of(ReliefKind::Plateau, 3000.0, Some(1500.0)).unwrap().contains("wear"));
        let river = Shape::River(River { path: vec![DVec3::X, DVec3::Y] });
        assert!(says(&river, false, None).unwrap().contains("yet") && says(&river, true, None).unwrap().contains("over land"));
        assert_eq!(says(&river, true, Some(0.0)), None);
        let lake = Shape::Lake(Lake { path: vec![DVec3::X], width_km: 200.0, depth_m: 300.0 });
        assert!(says(&lake, true, Some(29.0)).unwrap().contains("29 m") && says(&lake, true, Some(290.0)).is_none());
    }

    #[test]
    fn the_sketch_covers_what_changed() {
        let mut p = rg_pipeline::WorldParams::default();
        (p.tectonics.res, p.erosion.enabled) = (48, false);
        let world = Arc::new(rg_pipeline::generate(&p));
        let land = world.tectonics.height_m.iter_samples().max_by(|a, b| world.tectonics.height_m.data[a.0].total_cmp(&world.tectonics.height_m.data[b.0])).unwrap().4;
        let mut wanted = ByHand::default();
        wanted.add(relief(ReliefKind::Plateau, Wish { height_m: 3000.0, width_km: 1500.0, age: Age::Young }, vec![land]), p.tectonics.seed).unwrap();
        let mut s = Sketch::default();
        s.follow(&world, &wanted);
        assert!(s.ground.cells.len() > 20 && s.ground.dirs.len() == s.ground.colours.len());
        while !s.follow(&world, &ByHand::default()) {}
        assert!(s.ground.cells.is_empty());
    }
}
