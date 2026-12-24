//! Borders, towns and names, drawn over the planet image with egui (alive-world.md §3).
//!
//! `build` turns the world's people into marks once per world. `draw` projects them every
//! frame, so nothing here touches the renderer or the world.

use crate::app::RealmApp;
use egui::{Align2, Color32, FontId, Painter, Pos2, Rect, Shape, Stroke, Vec2};
use glam::DVec3;
use rg_pipeline::World;
use rg_pipeline::alive::rg_names::Kind;
use rg_pipeline::alive::rg_realms::{BorderKind, NOBODY, Realms};
use rg_pipeline::alive::rg_settle::{SOCIETY_RES, SettlementClass, Society};
use rg_render::ViewMode;
use rg_render::graticule::GlobeProjector;
use rg_terrain::TerrainSampler;
use std::f64::consts::{PI, TAU};

const INK: Color32 = Color32::from_rgb(246, 242, 230);
const HALO: Color32 = Color32::from_black_alpha(170);
/// More names than this at once is noise.
const MAX_NAMES: usize = 150;

pub struct PeopleView {
    /// The master switch (B).
    pub shown: bool,
    pub borders: bool,
    pub towns: bool,
    pub names: bool,
    marks: Marks,
    /// Ground size of a screen point in the last frame, km. For the readout under the cursor.
    km_per_pt: f64,
}

impl Default for PeopleView {
    fn default() -> Self {
        Self { shown: true, borders: true, towns: true, names: true, marks: Marks::default(), km_per_pt: 0.0 }
    }
}

#[derive(Default)]
struct Marks {
    borders: Vec<BorderMark>,
    /// Most people first: the order in which names get their place.
    states: Vec<StateMark>,
    /// Seats of large states, seats of small ones, then the rest, largest first.
    towns: Vec<TownMark>,
}

#[derive(Clone, Copy)]
struct Spot {
    dir: DVec3,
    height_m: f64,
}

struct BorderMark {
    line: Vec<Spot>,
    /// Against land nobody holds.
    frontier: bool,
}

struct StateMark {
    name: String,
    at: Spot,
    /// Distance from the label to the nearest border or coast.
    room_km: f64,
}

struct TownMark {
    name: String,
    at: Spot,
    look: Look,
}

/// How a town is drawn. The last two numbers are zoom levels: ground km per screen point at
/// which the symbol, and then its name, appears.
#[derive(Clone, Copy)]
struct Look {
    square: bool,
    size: f32,
    font: f32,
    symbol_km: f64,
    name_km: f64,
}

const GREAT_SEAT: Look = Look { square: true, size: 6.0, font: 13.0, symbol_km: 40.0, name_km: 12.0 };
const SMALL_SEAT: Look = Look { square: true, size: 4.5, font: 12.0, symbol_km: 20.0, name_km: 6.0 };

fn look_of(class: SettlementClass) -> Look {
    let look = |size, font, symbol_km, name_km| Look { square: false, size, font, symbol_km, name_km };
    match class {
        SettlementClass::GreatCity => look(6.0, 13.0, 12.0, 8.0),
        SettlementClass::City => look(5.0, 12.0, 6.0, 4.0),
        SettlementClass::Town => look(4.0, 11.0, 3.0, 3.0),
        SettlementClass::SmallTown => look(3.0, 11.0, 1.5, 1.0),
    }
}

/// Everything that stays the same until the world changes.
fn marks(world: &World, terrain: &TerrainSampler) -> Marks {
    let Some(a) = &world.alive else { return Marks::default() };
    let spot = |dir: DVec3| Spot { dir, height_m: terrain.macro_height(dir) };
    let name = |kind, id| a.name(kind, id).map_or(String::new(), |n| n.text.clone());
    let borders = a.realms.state_borders.lines.iter().filter(|b| b.kind != BorderKind::Water);
    let borders = borders.map(|b| BorderMark { line: b.line.iter().map(|&d| spot(d)).collect(), frontier: b.kind == BorderKind::Frontier }).collect();

    let room = room_for_names(&a.realms, &a.society, terrain.radius_m / 1000.0);
    let mut order: Vec<usize> = (0..a.realms.states.len()).collect();
    order.sort_by(|&p, &q| a.realms.states[q].people.total_cmp(&a.realms.states[p].people));
    let state = |k: usize| StateMark { name: name(Kind::State, a.realms.states[k].id.0).to_uppercase(), at: spot(room[k].0), room_km: room[k].1 };
    let states = order.into_iter().map(state).collect();

    let mut towns: Vec<(u8, TownMark)> = Vec::new();
    for t in &a.society.settlements {
        let seat = a.realms.states.iter().find(|s| s.id.0 == t.id.0);
        let (order, look) = match seat {
            Some(s) if s.great => (0, GREAT_SEAT),
            Some(_) => (1, SMALL_SEAT),
            None => (2, look_of(t.class)),
        };
        towns.push((order, TownMark { name: name(Kind::Settlement, t.id.0), at: spot(t.dir), look }));
    }
    towns.sort_by_key(|t| t.0); // stable: largest first within each group
    Marks { borders, states, towns: towns.into_iter().map(|t| t.1).collect() }
}

/// For every state, the place on its land farthest from any border or coast, and how far (km).
fn room_for_names(r: &Realms, s: &Society, radius_km: f64) -> Vec<(DVec3, f64)> {
    let grid = rg_pipeline::alive::society_grid();
    debug_assert_eq!(grid.res, SOCIETY_RES);
    let owner = |n: usize| {
        let k = grid.node_sample[n] as usize;
        if s.land_km2.data[k] > 0.0 { r.state.data[k] } else { NOBODY }
    };
    let edge = |n: &usize| owner(*n) == NOBODY || grid.neighbors(*n).iter().any(|&m| owner(m as usize) != owner(*n));
    let edges: Vec<u32> = (0..grid.n).filter(edge).map(|n| n as u32).collect();
    let far = grid.nearest_source(&edges, 1.0);
    // A state too small to have an inside is named at its seat.
    let mut best: Vec<(DVec3, f64)> = r.states.iter().map(|t| (t.seat, 0.0)).collect();
    for n in 0..grid.n {
        let o = owner(n);
        if o != NOBODY && far.dist_rad[n] as f64 * radius_km > best[o as usize].1 {
            best[o as usize] = (grid.dir[n], far.dist_rad[n] as f64 * radius_km);
        }
    }
    best
}

/// Call whenever the world changes.
pub fn rebuild(app: &mut RealmApp) {
    app.people.marks = match (&app.world, &app.terrain) {
        (Some(w), Some(t)) => marks(w, t),
        _ => Marks::default(),
    };
}

/// From a place on the planet to the screen, for this frame.
struct Screen<'a> {
    app: &'a RealmApp,
    globe: GlobeProjector,
    rect: Rect,
    aspect: f64,
    exaggeration: f64,
}

impl Screen<'_> {
    fn at(&self, s: Spot) -> Option<Pos2> {
        let [fx, fy] = match self.app.view {
            ViewMode::Globe => self.globe.project(s.dir, s.height_m * self.exaggeration)?,
            ViewMode::Map => {
                let m = &self.app.map;
                let (lat, lon) = (s.dir.z.clamp(-1.0, 1.0).asin(), s.dir.y.atan2(s.dir.x));
                let dlon = (lon - m.center_lon + PI).rem_euclid(TAU) - PI;
                [0.5 + dlon / m.width_rad, 0.5 - (lat - m.center_lat) / (m.width_rad / self.aspect)]
            }
        };
        Some(self.rect.min + Vec2::new(fx as f32 * self.rect.width(), fy as f32 * self.rect.height()))
    }

    /// How strongly to draw a town or a name there: they fade out where the ground turns away from us,
    /// or they would hang over the globe's edge into space.
    fn strength(&self, s: Spot) -> f32 {
        if self.app.view == ViewMode::Map {
            return 1.0;
        }
        let ground = s.dir * (self.app.camera.radius_m + s.height_m.max(0.0) * self.exaggeration);
        let tilt = s.dir.angle_between(self.app.camera.eye() - ground).to_degrees();
        ((75.0 - tilt) / 10.0).clamp(0.0, 1.0) as f32
    }
}

/// `covered`: places where other things are written, such as the legend. No names there.
pub fn draw(app: &mut RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64, covered: Vec<Rect>) {
    let radius_km = app.style.radius_m / 1000.0;
    app.people.km_per_pt = match app.view {
        ViewMode::Globe => app.camera.metres_per_px(rect.height() as f64) / 1000.0,
        ViewMode::Map => app.map.width_rad * radius_km / rect.width() as f64,
    };
    let v = &app.people;
    if !v.shown {
        return;
    }
    let painter = ui.painter().with_clip_rect(rect);
    let globe = GlobeProjector::new(&app.camera, aspect);
    let screen = Screen { app, globe, rect, aspect, exaggeration: app.stats.exaggeration };
    if v.borders {
        // On the map, a line across the seam opposite the centre would jump a whole world.
        let half_world = match app.view {
            ViewMode::Globe => f32::INFINITY,
            ViewMode::Map => (PI / app.map.width_rad) as f32 * rect.width(),
        };
        for b in &v.marks.borders {
            draw_border(&painter, &screen, b, half_world);
        }
    }
    let mut taken = covered;
    let mut towns: Vec<(&TownMark, Pos2)> = Vec::new();
    if v.towns {
        for t in v.marks.towns.iter().filter(|t| v.km_per_pt <= t.look.symbol_km) {
            let Some(p) = screen.at(t.at).filter(|p| rect.contains(*p)) else { continue };
            let strength = screen.strength(t.at);
            if strength <= 0.0 {
                continue;
            }
            draw_town(&painter, t.look, strength, p);
            taken.push(Rect::from_center_size(p, Vec2::splat(t.look.size + 3.0)));
            towns.push((t, p));
        }
    }
    if !v.names {
        return;
    }
    let mut names = Names { painter: &painter, rect, taken, count: 0 };
    for s in &v.marks.states {
        let room = (s.room_km / v.km_per_pt) as f32; // in points
        let Some(p) = screen.at(s.at) else { continue };
        if room < 10.0 {
            continue;
        }
        let size = (room * 0.3).clamp(12.0, 26.0);
        let up = Vec2::new(0.0, size * 1.3);
        names.put(&s.name, size, screen.strength(s.at), room * 3.6, &[(p, Align2::CENTER_CENTER), (p - up, Align2::CENTER_CENTER), (p + up, Align2::CENTER_CENTER)]);
    }
    for (t, p) in towns.iter().filter(|(t, _)| v.km_per_pt <= t.look.name_km) {
        let gap = t.look.size * 0.5 + 4.0;
        let places = [
            (*p + Vec2::new(gap, 0.0), Align2::LEFT_CENTER),
            (*p - Vec2::new(gap, 0.0), Align2::RIGHT_CENTER),
            (*p - Vec2::new(0.0, gap), Align2::CENTER_BOTTOM),
            (*p + Vec2::new(0.0, gap), Align2::CENTER_TOP),
        ];
        names.put(&t.name, t.look.font, screen.strength(t.at), f32::INFINITY, &places);
    }
}

fn draw_border(painter: &Painter, screen: &Screen, b: &BorderMark, half_world: f32) {
    let near = screen.rect.expand(40.0);
    let flush = |run: &mut Vec<Pos2>| {
        let run = std::mem::take(run);
        if run.len() < 2 {
            return;
        }
        if b.frontier {
            painter.extend(Shape::dashed_line(&run, Stroke::new(2.6, HALO), 5.0, 4.0));
            painter.extend(Shape::dashed_line(&run, Stroke::new(1.2, INK), 5.0, 4.0));
        } else {
            painter.add(Shape::line(run.clone(), Stroke::new(3.4, HALO)));
            painter.add(Shape::line(run, Stroke::new(1.6, INK)));
        }
    };
    let mut run: Vec<Pos2> = Vec::new();
    for s in &b.line {
        let p = screen.at(*s);
        let joins = |a: &Pos2, b: Pos2| (a.x - b.x).abs() < half_world && near.intersects(Rect::from_two_pos(*a, b));
        if !p.is_some_and(|p| run.last().is_none_or(|a| joins(a, p))) {
            flush(&mut run);
        }
        run.extend(p);
    }
    flush(&mut run);
}

fn draw_town(painter: &Painter, look: Look, strength: f32, p: Pos2) {
    let (ink, halo) = (INK.gamma_multiply(strength), HALO.gamma_multiply(strength));
    if look.square {
        let r = Rect::from_center_size(p, Vec2::splat(look.size));
        painter.rect_filled(r.expand(1.5), 0.0, halo);
        painter.rect_filled(r, 0.0, ink);
    } else {
        painter.circle_filled(p, look.size * 0.5 + 1.2, halo);
        painter.circle_filled(p, look.size * 0.5, ink);
    }
}

/// Places names one after another, each only where nothing is yet.
struct Names<'a> {
    painter: &'a Painter,
    rect: Rect,
    taken: Vec<Rect>,
    count: usize,
}

impl Names<'_> {
    /// Draw `text` at the first of `places` that is free. Skips it when it is wider than `max_width`.
    fn put(&mut self, text: &str, size: f32, strength: f32, max_width: f32, places: &[(Pos2, Align2)]) {
        if self.count >= MAX_NAMES || text.is_empty() || strength <= 0.0 || !places.iter().any(|p| self.rect.contains(p.0)) {
            return;
        }
        let galley = self.painter.layout_no_wrap(text.to_string(), FontId::proportional(size), INK);
        if galley.size().x > max_width {
            return;
        }
        for (p, align) in places {
            let r = align.anchor_size(*p, galley.size());
            if !self.rect.contains_rect(r) || self.taken.iter().any(|t| t.intersects(r)) {
                continue;
            }
            for d in [(-1.0, 0.0), (1.0, 0.0), (0.0, -1.0), (0.0, 1.0)] {
                self.painter.galley_with_override_text_color(r.min + Vec2::from(d), galley.clone(), HALO.gamma_multiply(strength));
            }
            self.painter.galley_with_override_text_color(r.min, galley, INK.gamma_multiply(strength));
            self.taken.push(r.expand(3.0));
            self.count += 1;
            return;
        }
    }
}

/// For the readout under the cursor: the state and the town there.
pub fn describe(app: &RealmApp, dir: DVec3) -> Option<String> {
    let a = app.world.as_ref()?.alive.as_ref()?;
    let mut out = match a.state_at(dir) {
        Some(s) => a.name(Kind::State, s.id.0)?.text.clone(),
        None => "unclaimed".to_string(),
    };
    let reach = 10.0 * app.people.km_per_pt * 1000.0 / app.style.radius_m; // 10 points, in radians
    let near = a.society.settlements.iter().max_by(|p, q| p.dir.dot(dir).total_cmp(&q.dir.dot(dir)))?;
    if near.dir.angle_between(dir) < reach {
        let seat = if a.realms.states.iter().any(|s| s.id.0 == near.id.0) { "seat, " } else { "" };
        out += &format!(" · {} ({seat}{} people)", a.name(Kind::Settlement, near.id.0)?.text, thousands(near.population));
    }
    Some(out)
}

/// 48213 → "48,000" (two figures that mean something, no false precision).
fn thousands(n: u32) -> String {
    let step = 10u32.pow(n.max(1).ilog10().saturating_sub(1));
    let n = (n + step / 2) / step * step;
    let digits = n.to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// The switches in the View section.
pub fn switches(app: &mut RealmApp, ui: &mut egui::Ui) {
    let has_world = app.world.is_some();
    let has_people = app.world.as_ref().is_some_and(|w| w.alive.is_some());
    ui.add_enabled_ui(has_people || !has_world, |ui| {
        ui.checkbox(&mut app.people.shown, "Peoples").on_hover_text("Borders, towns and names together (B).");
        ui.add_enabled_ui(app.people.shown, |ui| {
            ui.horizontal(|ui| {
                ui.checkbox(&mut app.people.borders, "Borders")
                    .on_hover_text("Solid: between two states. Dashed: the edge of land nobody holds.");
                ui.checkbox(&mut app.people.towns, "Towns")
                    .on_hover_text("Squares are seats of states, dots are other towns. Zoom in for smaller ones.");
                ui.checkbox(&mut app.people.names, "Names").on_hover_text("More names appear as you zoom in.");
            });
        });
    });
    if has_world && !has_people {
        let text = "Nobody lives here yet. Choose Normal or higher, with river erosion on, and generate: people settle along rivers, and Draft has none.";
        ui.label(egui::RichText::new(text).small().color(super::theme::MUTED));
    }
}

#[cfg(test)]
mod tests {
    use super::thousands;

    #[test]
    fn numbers_are_rounded_for_reading() {
        assert_eq!(thousands(48_213), "48,000");
        assert_eq!(thousands(1_249), "1,200");
        assert_eq!(thousands(1_260_000), "1,300,000");
        assert_eq!(thousands(0), "0");
    }
}
