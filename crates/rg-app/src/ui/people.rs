//! Borders, towns and names, drawn over the planet image with egui (alive-world.md §3).
//!
//! `build` turns the world's people into marks once per world. `draw` projects them every
//! frame, so nothing here touches the renderer or the world.

use super::armies::{self, ArmyMark};
use super::nature::{self, NatureMark};
use super::people_card::Card;
use super::people_tools::{Hand, Tool};
use super::pens::{self, Letters, Pens};
use super::ways::{self, Course, Ways};
use crate::app::RealmApp;
use crate::people_edits::Thing;
use egui::{Align2, Color32, Painter, Pos2, Rect, Shape, Stroke, Vec2};
use glam::{DVec2, DVec3};
use rg_pipeline::{Layer, World};
use rg_pipeline::alive::symbols::{self, Part};
use rg_pipeline::alive::{Alive, Landmark, LandmarkKind, Stance, What};
use rg_pipeline::alive::labels::{self, Boxes, Look};
use rg_pipeline::alive::rg_names::Kind;
use rg_pipeline::alive::rg_realms::{Border, BorderKind, Borders, StateId};
use rg_pipeline::alive::rg_routes::RoadEdit;
use rg_pipeline::alive::rg_settle::Settlement;
use rg_render::ViewMode;
use rg_render::graticule::GlobeProjector;
use rg_terrain::TerrainSampler;
use std::collections::HashMap;
use std::f64::consts::TAU;

/// More names than this at once is noise.
const MAX_NAMES: usize = 150;

pub struct PeopleView {
    /// The master switch (B).
    pub shown: bool,
    pub borders: bool,
    /// The lines and names of provinces, from close by.
    pub provinces: bool,
    /// Roads and sea routes.
    pub roads: bool,
    /// Roads and routes as wide as their trade.
    pub trade: bool,
    /// A journey to show, for this frame (`ways::Trip::legs`).
    pub journey: Vec<rg_pipeline::alive::rg_routes::travel::Leg>,
    pub towns: bool,
    pub landmarks: bool,
    pub names: bool,
    /// Coats of arms beside the names of states.
    pub arms: bool,
    /// Flags of armies and the garrisons of towns.
    pub armies: bool,
    /// The parts of the arms on the card can be chosen.
    pub edit_arms: bool,
    /// Counts "New arms", so that each gives another idea.
    pub arms_tried: u64,
    pub shields: super::arms::Shields,
    /// Names of seas, lakes, mountains and rivers.
    pub nature: bool,
    /// The thing whose card is open.
    pub selected: Option<Thing>,
    pub card: Option<Card>,
    /// Names given by hand that have no place in this world now.
    pub waiting: Vec<String>,
    /// Something that will exist once the people are settled again: open its card then.
    pub select_next: Option<Thing>,
    /// What counts as north in gazetteers, clockwise from true north, for stories with a turned map.
    pub north_deg: f64,
    /// The tool in hand for borders, towns and roads.
    pub tool: Option<Tool>,
    pub hand: Hand,
    /// `RG_SELECT=lat,lon`: select what is there once a world is shown.
    pub select_at: Option<(f64, f64)>,
    /// The people of the world shown, with bends in their borders and roads.
    pub drawn: Option<Alive>,
    marks: Marks,
    /// Where names stood in the last frame, to click on.
    written: Vec<(Thing, Rect)>,
    /// Ground size of a screen point in the last frame, km. For the readout under the cursor.
    pub km_per_pt: f64,
}

impl Default for PeopleView {
    fn default() -> Self {
        Self { shown: true, borders: true, provinces: true, roads: true, trade: false, journey: Vec::new(), towns: true, landmarks: true, names: true, arms: true, armies: false, edit_arms: false, arms_tried: 0, shields: Default::default(), nature: true, selected: None, card: None, waiting: Vec::new(), select_next: None, north_deg: 0.0, tool: None, hand: Hand::default(), select_at: None, drawn: None, marks: Marks::default(), written: Vec::new(), km_per_pt: 0.0 }
    }
}

#[derive(Default)]
pub struct Marks {
    states: Areas,
    cultures: Areas,
    religions: Areas,
    /// Here `frontier` means that the state ends there too. Names only where a state has more than one.
    provinces: Areas,
    /// In the order of `labels::towns`.
    towns: Vec<TownMark>,
    /// In the order in which they get a place.
    landmarks: Vec<LandmarkMark>,
    armies: Vec<ArmyMark>,
    nature: Vec<NatureMark>,
    ways: Ways,
}

/// All states, all cultures or all religions.
#[derive(Default)]
struct Areas {
    borders: Vec<BorderMark>,
    /// The colors of states, for drawn maps.
    tints: HashMap<u32, Color32>,
    /// Most people first: the order in which names get their place.
    names: Vec<AreaMark>,
}

#[derive(Clone, Copy)]
pub struct Spot {
    pub dir: DVec3,
    pub height_m: f64,
}

impl Spot {
    pub fn on(terrain: &TerrainSampler, dir: DVec3) -> Self {
        Self { dir, height_m: terrain.macro_height(dir) }
    }
}

struct BorderMark {
    course: Course,
    /// Against land nobody holds.
    frontier: bool,
    /// Who is on both sides (ids).
    sides: [Option<u32>; 2],
    /// Between two states that know each other.
    stance: Option<Stance>,
}

struct AreaMark {
    id: u32,
    name: String,
    at: Spot,
    /// Distance from the label to the nearest border or coast.
    room_km: f64,
}

struct TownMark {
    id: u32,
    name: String,
    at: Spot,
    look: Look,
}

struct LandmarkMark {
    key: u32,
    kind: LandmarkKind,
    title: String,
    at: Spot,
    look: Look,
}

fn landmark_marks(a: &Alive, terrain: &TerrainSampler) -> Vec<LandmarkMark> {
    let mark = |l: &Landmark| LandmarkMark { key: l.key(), kind: l.kind, title: a.landmark_title(l), at: Spot::on(terrain, l.at), look: labels::landmark(l.kind, l.by_hand) };
    let mut out: Vec<LandmarkMark> = a.sights().map(mark).collect();
    out.sort_by(|p, q| q.look.symbol_km.total_cmp(&p.look.symbol_km));
    out
}

impl PeopleView {
    /// Road `k` of `Routes` as it is drawn.
    pub fn road(&self, k: usize) -> Vec<DVec3> {
        self.marks.ways.road(k)
    }
}

/// What the borders and names are of, on this map.
fn kind_on(layer: Layer) -> Kind {
    match layer {
        Layer::Cultures => Kind::People,
        Layer::Religions => Kind::Religion,
        _ => Kind::State,
    }
}

/// The name of a state, culture, religion or province, as written across its land.
fn area_name(a: &Alive, kind: Kind, id: u32) -> String {
    match kind {
        Kind::Religion => a.religions.iter().find(|r| r.id.0 == id).map_or(String::new(), |r| a.religion_title(r)),
        _ => a.name(kind, id).map_or(String::new(), |n| n.text.clone()),
    }
    .to_uppercase()
}

/// Everything that stays the same until the world changes.
fn marks(world: &World, a: &Alive, terrain: &TerrainSampler) -> Marks {
    let spot = |dir: DVec3| Spot::on(terrain, dir);
    let name = |kind, id| a.name(kind, id).map_or(String::new(), |n| n.text.clone());
    let areas = |kind: Kind, borders: &Borders, ids: Vec<u32>| {
        let id = |owner: u16| ids.get(owner as usize).copied();
        let mark = |b: &Border| BorderMark { course: Course::new(&b.line, terrain), frontier: b.kind == BorderKind::Frontier, sides: [id(b.left), id(b.right)], stance: None };
        let borders = borders.lines.iter().filter(|b| b.kind != BorderKind::Water).map(mark).collect();
        let area = |s: labels::Area| AreaMark { id: s.id, name: area_name(a, kind, s.id), at: spot(s.at), room_km: s.room_km };
        let tint = |id: &u32| rg_pipeline::alive::colour_of(a, kind, *id).map(|[r, g, b]| (*id, Color32::from_rgb(r, g, b)));
        let tints = if kind == Kind::State { ids.iter().filter_map(tint).collect() } else { HashMap::new() };
        Areas { borders, tints, names: labels::areas(a, kind, terrain.radius_m / 1000.0, |_| true).into_iter().map(area).collect() }
    };
    let r = &a.realms;
    let mut states = areas(Kind::State, &r.state_borders, r.states.iter().map(|s| s.id.0).collect());
    see_stances(a, &mut states);
    let cultures = areas(Kind::People, &r.culture_borders, r.cultures.iter().map(|c| c.id.0).collect());
    let religions = areas(Kind::Religion, &a.religion_borders, a.religions.iter().map(|r| r.id.0).collect());
    let ids: Vec<u32> = r.provinces.iter().map(|p| p.id.0).collect();
    let state_of = |o: u16| r.provinces.get(o as usize).map(|p| p.state);
    let line = |b: &Border| BorderMark { course: Course::new(&b.line, terrain), frontier: state_of(b.left) != state_of(b.right), sides: [b.left, b.right].map(|o| ids.get(o as usize).copied()), stance: None };
    let area = |p: labels::Area| AreaMark { id: p.id, name: area_name(a, Kind::Region, p.id), at: spot(p.at), room_km: p.room_km };
    let provinces = Areas {
        tints: HashMap::new(),
        borders: r.province_borders.lines.iter().filter(|b| b.kind != BorderKind::Water).map(line).collect(),
        names: labels::areas(a, Kind::Region, terrain.radius_m / 1000.0, |_| true).into_iter().filter(|p| a.shares_state(p.id)).map(area).collect(),
    };
    let town = |(t, look): (&Settlement, Look)| TownMark { id: t.id.0, name: name(Kind::Settlement, t.id.0), at: spot(t.dir), look };
    Marks { states, cultures, religions, provinces, towns: labels::towns(a).into_iter().map(town).collect(), landmarks: landmark_marks(a, terrain), armies: armies::marks(a, terrain), nature: nature::marks(a, terrain), ways: ways::ways(&a.routes, &a.trade, &rg_pipeline::river_lines::boat_lines(world), terrain) }
}

fn see_stances(a: &Alive, states: &mut Areas) {
    for b in &mut states.borders {
        b.stance = if let [Some(p), Some(q)] = b.sides { a.relation(StateId(p), StateId(q)).map(|r| r.stance) } else { None };
    }
}

pub fn stance_ink(s: Stance) -> Color32 {
    match s {
        Stance::War => Color32::from_rgb(255, 92, 78),
        Stance::Hostile => Color32::from_rgb(255, 158, 84),
        Stance::Cold => Color32::from_rgb(158, 190, 224),
        Stance::Neutral => Color32::from_rgb(214, 214, 206),
        Stance::Friendly => Color32::from_rgb(176, 224, 140),
        Stance::Allied => Color32::from_rgb(98, 220, 160),
    }
}

/// Call whenever the world changes.
pub fn rebuild(app: &mut RealmApp) {
    if let (Some(w), Some(t)) = (&app.world, &app.terrain) {
        let drawn = make_drawn(w, t);
        take_drawn(app, drawn);
    }
}

/// The people as the view shows them. It takes a second or two.
pub fn make_drawn(world: &World, terrain: &TerrainSampler) -> (Option<Alive>, Marks) {
    let drawn = rg_pipeline::alive::as_drawn(world);
    let marks = drawn.as_ref().map_or(Marks::default(), |a| marks(world, a, terrain));
    (drawn, marks)
}

pub fn take_drawn(app: &mut RealmApp, drawn: (Option<Alive>, Marks)) {
    (app.people.drawn, app.people.marks) = drawn;
    app.people_history.made_anew();
    // A name being typed survives, if its thing does.
    let typing = app.people.selected.zip(app.people.card.as_ref().and_then(|c| c.unsent()).map(str::to_string));
    if let Some((lat, lon)) = app.people.select_at.take() {
        let found = thing_at(app, DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()), f64::INFINITY);
        app.people.selected = found;
    }
    if let Some(next) = app.people.select_next.take() {
        app.people.selected = Some(next);
    }
    refresh_card(app);
    if let (Some((thing, text)), Some(card)) = (typing, &mut app.people.card)
        && app.people.selected == Some(thing)
    {
        card.keep_typing(text);
    }
}

/// Names changed; everything else is as it was.
pub fn relabel(app: &mut RealmApp) {
    let Some(a) = app.world.as_ref().and_then(|w| w.alive.as_ref()) else { return refresh_card(app) };
    let name = |kind, id| a.name(kind, id).map_or(String::new(), |n| n.text.clone());
    let marks = &mut app.people.marks;
    for (kind, areas) in [(Kind::State, &mut marks.states), (Kind::People, &mut marks.cultures), (Kind::Religion, &mut marks.religions), (Kind::Region, &mut marks.provinces)] {
        for s in &mut areas.names {
            s.name = area_name(a, kind, s.id);
        }
    }
    see_stances(a, &mut marks.states);
    for t in &mut marks.towns {
        t.name = name(Kind::Settlement, t.id);
    }
    // These can be new ones.
    if let Some(t) = &app.terrain {
        marks.landmarks = landmark_marks(a, t);
        marks.armies = armies::marks(a, t);
    }
    // The same list in the same order.
    for (m, p) in marks.nature.iter_mut().zip(&a.nature) {
        m.name = nature::title(a, p);
    }
    refresh_card(app);
}

/// The people or their names changed.
fn refresh_card(app: &mut RealmApp) {
    let waiting = |w: &World| {
        let waits = w.params.alive.edits.waiting(w);
        let count = |n: usize, one: &str, many: &str| match n {
            0 => None,
            1 => Some(one.to_string()),
            n => Some(format!("{n} {many}")),
        };
        let mut out: Vec<String> = waits.names.iter().map(|n| n.text.clone()).collect();
        out.extend(count(waits.towns, "a town you placed", "towns you placed"));
        out.extend(count(waits.notes.len(), "a note you wrote", "notes you wrote"));
        out.extend(waits.roads.iter().filter_map(|r| {
            let RoadEdit::Build { from, to, .. } = r.what else { return None };
            let a = w.alive.as_ref()?;
            Some(match (a.name(Kind::Settlement, from), a.name(Kind::Settlement, to)) {
                (Some(p), Some(q)) => format!("a road from {} to {}: there is no way over land", p.text, q.text),
                _ => "a road to a town that isn't there".into(),
            })
        }));
        out.extend(count(waits.relations, "a relation you set", "relations you set"));
        out.extend(count(waits.arms, "a coat of arms you made", "coats of arms you made"));
        out.extend(count(waits.armies, "an army you changed", "armies you changed"));
        out.extend(count(waits.landmarks, "a landmark you changed", "landmarks you changed"));
        out.extend(count(waits.borders, "a border you drew", "borders you drew"));
        out.extend(count(waits.founded, "a state or religion you founded", "states and religions you founded"));
        out
    };
    app.people.waiting = app.world.as_ref().map_or(Vec::new(), |w| waiting(w));
    let selected = app.people.selected;
    // A note that isn't finished stays in its field.
    let note = app.people.card.as_ref().filter(|c| c.thing == selected).and_then(|c| c.unsent_note()).map(str::to_string);
    select(app, selected);
    if let (Some(note), Some(card)) = (note, &mut app.people.card) {
        card.keep_note(note);
    }
}

/// The town under the pointer, and where it stands: one that is shown at this zoom.
pub fn town_at(app: &RealmApp, dir: DVec3) -> Option<(u32, DVec3)> {
    let km_per_pt = app.people.km_per_pt;
    let reach = 12.0 * km_per_pt * 1000.0 / app.style.radius_m;
    let shown = app.people.marks.towns.iter().filter(|t| km_per_pt <= t.look.symbol_km);
    let near = shown.map(|t| (t.at.dir.angle_between(dir), t)).filter(|t| t.0 < reach).min_by(|p, q| p.0.total_cmp(&q.0));
    near.map(|(_, t)| (t.id, t.at.dir))
}

/// The road under the pointer: index into `Routes::roads`.
pub fn road_at(app: &RealmApp, dir: DVec3) -> Option<usize> {
    let km_per_pt = app.people.km_per_pt;
    app.people.marks.ways.road_at(dir, 8.0 * km_per_pt * 1000.0 / app.style.radius_m, km_per_pt)
}

/// Open the card of a thing. Closes it when the thing doesn't exist (any more).
pub fn select(app: &mut RealmApp, thing: Option<Thing>) {
    let card = thing.zip(app.world.as_ref()).and_then(|(t, w)| super::people_card::make(w, t));
    app.people.selected = thing.filter(|_| card.is_some());
    app.people.card = card;
}

/// The town whose symbol is at most `reach` (radians) away and shown at this zoom, else the state, or on their
/// maps the culture or religion.
fn thing_at(app: &RealmApp, dir: DVec3, km_per_pt: f64) -> Option<Thing> {
    let a = app.world.as_ref()?.alive.as_ref()?;
    let reach = 10.0 * km_per_pt * 1000.0 / app.style.radius_m; // 10 points
    let visible = app.people.marks.towns.iter().filter(|t| app.people.towns && km_per_pt <= t.look.symbol_km);
    let town = visible.map(|t| (t.at.dir.angle_between(dir), t.id)).min_by(|p, q| p.0.total_cmp(&q.0));
    match town {
        Some((d, id)) if d < reach => Some(Thing { kind: Kind::Settlement, id }),
        _ if app.layer == Layer::Cultures => {
            let c = a.realms.cultures.get(a.realms.culture.nearest(dir) as usize);
            c.map(|c| Thing { kind: Kind::People, id: c.id.0 })
        }
        _ if app.layer == Layer::Religions => a.religion_at(dir).map(|r| Thing { kind: Kind::Religion, id: r.id.0 }),
        _ => {
            let state = a.state_at(dir).map(|s| Thing { kind: Kind::State, id: s.id.0 });
            // The first click gets the state, the next one there the province.
            let province = a.province_at(dir).filter(|p| app.people.provinces && km_per_pt <= labels::PROVINCE_KM && a.shares_state(p.id.0));
            let inside = |t: Thing| t.kind == Kind::Region && a.realms.provinces.iter().any(|p| p.id.0 == t.id && a.state_at(dir).is_some_and(|s| a.realms.states[p.state as usize].id == s.id));
            match (app.people.selected, province) {
                (Some(now), Some(p)) if state == Some(now) || inside(now) && now.id != p.id.0 => Some(Thing { kind: Kind::Region, id: p.id.0 }),
                _ => state,
            }
        }
    }
}

/// A click in the view. Selects the thing whose name is there, else the town or state at that
/// place, else the sea or lake.
pub fn click(app: &mut RealmApp, at: Option<Pos2>, lat: f64, lon: f64) {
    if !app.people.shown {
        return;
    }
    let dir = DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin());
    if let (Some(thing), Some(text)) = (app.people.selected, app.people.card.as_ref().and_then(|c| c.unsent()).map(str::to_string)) {
        crate::people_edits::apply(app, crate::commands::Command::Rename { thing, text });
    }
    if let (Some(thing), Some(text)) = (app.people.selected, app.people.card.as_ref().and_then(|c| c.unsent_note()).map(str::to_string)) {
        crate::people_edits::apply(app, crate::commands::Command::WriteNote { thing, text });
    }
    // It couldn't be taken over just now: the card stays, and says why.
    if app.people.card.as_ref().is_some_and(|c| c.unsent_note().is_some()) {
        return;
    }
    let named = app.people.written.iter().find(|w| at.is_some_and(|p| w.1.contains(p))).map(|w| w.0);
    if named.is_some() {
        return select(app, named);
    }
    let dry = app.terrain.as_ref().is_some_and(|t| t.bare().macro_height(dir) > 0.0);
    // `water` knows only the middle of each cell: on a coast, the ground decides.
    let water = app.world.as_ref().and_then(|w| w.alive.as_ref()?.water_at(dir)).map(|w| Thing { kind: w.what.kind(), id: w.id });
    let water = water.filter(|w| !dry || w.kind == Kind::Lake);
    let found = thing_at(app, dir, app.people.km_per_pt).filter(|t| dry && water.is_none() || t.kind == Kind::Settlement);
    select(app, found.or(water));
}

/// From a place on the planet to the screen, for this frame.
pub struct Screen<'a> {
    app: &'a RealmApp,
    globe: GlobeProjector,
    pub rect: Rect,
    pub pens: Pens,
    aspect: f64,
    exaggeration: f64,
    sight: Option<Sight>,
}

impl Screen<'_> {
    pub fn at(&self, s: Spot) -> Option<Pos2> {
        let [fx, fy] = match self.app.view {
            ViewMode::Globe => self.globe.project(s.dir, s.height_m * self.exaggeration)?,
            ViewMode::Map => self.app.map.on(self.aspect).at(s.dir)?,
        };
        Some(self.pos([fx, fy]))
    }

    fn pos(&self, [fx, fy]: [f64; 2]) -> Pos2 {
        self.rect.min + Vec2::new(fx as f32 * self.rect.width(), fy as f32 * self.rect.height())
    }

    /// The parts in view of a line through these places. On the flat map it ends where the map is cut.
    pub fn runs(&self, line: &[Spot]) -> Vec<Vec<Pos2>> {
        const NEAR: f32 = 40.0;
        if self.app.view == ViewMode::Map {
            let runs = self.app.map.on(self.aspect).line(line.iter().map(|s| s.dir), (NEAR / self.rect.size().min_elem()) as f64);
            return runs.into_iter().map(|run| run.into_iter().map(|p| self.pos(p)).collect()).collect();
        }
        let near = self.rect.expand(NEAR);
        let mut out = Vec::new();
        let mut run: Vec<Pos2> = Vec::new();
        for s in line {
            let p = self.at(*s);
            let joins = |a: &Pos2, b: Pos2| near.intersects(Rect::from_two_pos(*a, b));
            if !p.is_some_and(|p| run.last().is_none_or(|a| joins(a, p))) {
                // Most points are out of view: no new list for each of them.
                if run.len() > 1 {
                    out.push(std::mem::take(&mut run));
                }
                run.clear();
            }
            run.extend(p);
        }
        if run.len() > 1 {
            out.push(run);
        }
        out
    }

    /// Ground size of a point, km.
    pub fn km_per_pt(&self) -> f64 {
        self.app.people.km_per_pt
    }

    /// On the plain grid: how many points the whole world is wide.
    pub fn around(&self) -> Option<f64> {
        let grid = self.app.map.plain().filter(|_| self.app.view == ViewMode::Map);
        grid.map(|m| self.rect.width() as f64 * TAU / m.width_rad)
    }

    /// Does the map have a gap between these two places?
    pub fn parted(&self, a: Spot, b: Spot) -> bool {
        self.app.view == ViewMode::Map && self.app.map.plain().is_none() && self.app.map.on(self.aspect).parted(a.dir, b.dir)
    }

    /// What is under a point of the screen.
    fn ground(&self, p: Pos2) -> Option<DVec3> {
        let f = (p - self.rect.min) / self.rect.size();
        let (lat, lon) = match self.app.view {
            ViewMode::Globe => self.app.camera.pick(f.x as f64, f.y as f64, self.aspect)?,
            ViewMode::Map => return self.app.map.on(self.aspect).ground([f.x as f64, f.y as f64]),
        };
        Some(DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()))
    }

    /// Where the name of a sea, state or culture goes, with the room around it in points: its own
    /// widest spot, or when that is out of sight, the widest part in view.
    pub fn place(&self, thing: Thing, at: Spot, room_km: f64) -> Option<(Pos2, f32, f32)> {
        let own = self.at(at).filter(|p| self.rect.shrink(20.0).contains(*p) && self.strength(at) > 0.6);
        match (own, &self.sight) {
            (Some(p), _) => Some((p, (room_km / self.app.people.km_per_pt) as f32, self.strength(at))),
            (None, Some(s)) => s.place(thing).map(|(p, room)| (p, room, 1.0)),
            (None, None) => None,
        }
    }

    /// Does a rectangle, turned by `turn` around its middle, lie on the map with all of it? On the
    /// globe always.
    fn on_paper(&self, centre: Pos2, size: Vec2, turn: egui::emath::Rot2) -> bool {
        let corner = |x: f32, y: f32| {
            let f = (centre + turn * (size * Vec2::new(x, y)) - self.rect.min) / self.rect.size();
            [f.x as f64, f.y as f64]
        };
        self.app.view == ViewMode::Globe || self.app.map.on(self.aspect).holds([corner(-0.5, -0.5), corner(0.5, -0.5), corner(0.5, 0.5), corner(-0.5, 0.5)])
    }

    /// How strongly to draw a town or a name there: they fade out where the ground turns away from us,
    /// or they would hang over the globe's edge into space.
    pub fn strength(&self, s: Spot) -> f32 {
        if self.app.view == ViewMode::Map {
            return self.app.map.on(self.aspect).strength(s.dir) as f32;
        }
        let ground = s.dir * (self.app.camera.radius_m + s.height_m.max(0.0) * self.exaggeration);
        let tilt = s.dir.angle_between(self.app.camera.eye() - ground).to_degrees();
        ((75.0 - tilt) / 10.0).clamp(0.0, 1.0) as f32
    }
}

/// What the view shows at points `STEP` apart, to name what is larger than the view: its own
/// label may be far outside.
struct Sight {
    corner: Pos2,
    columns: usize,
    things: Vec<Option<Thing>>,
    /// Steps to the nearest point where something else is.
    inside: Vec<u32>,
}

impl Sight {
    const STEP: f32 = 36.0;

    fn new(screen: &Screen, covered: &[Rect]) -> Option<Self> {
        let a = screen.app.world.as_ref()?.alive.as_ref()?;
        let kind = kind_on(screen.app.layer);
        let (columns, rows) = ((screen.rect.width() / Self::STEP) as usize, (screen.rect.height() / Self::STEP) as usize);
        let corner = screen.rect.min + Vec2::splat(Self::STEP * 0.5);
        let thing = |k: usize| {
            let p = corner + Vec2::new((k % columns) as f32, (k / columns) as f32) * Self::STEP;
            let dir = screen.ground(p)?;
            if covered.iter().any(|r| r.contains(p)) || screen.strength(Spot { dir, height_m: 0.0 }) < 1.0 {
                return None;
            }
            if let Some(w) = a.water_at(dir) {
                return Some(Thing { kind: w.what.kind(), id: w.id });
            }
            // States and cultures run on a little beyond the coast.
            (a.society.land_km2.nearest(dir) > 0.0).then_some(())?;
            let id = match kind {
                Kind::People => a.realms.cultures.get(a.realms.culture.nearest(dir) as usize)?.id.0,
                Kind::Religion => a.religion_at(dir)?.id.0,
                _ => a.state_at(dir)?.id.0,
            };
            Some(Thing { kind, id })
        };
        let things: Vec<Option<Thing>> = (0..columns * rows).map(thing).collect();
        // From the edges inwards, one ring after the other.
        let mut inside = vec![0; things.len()];
        for ring in 1..=(columns.max(rows) as u32) {
            let before = inside.clone();
            for y in 1..rows.saturating_sub(1) {
                for x in 1..columns.saturating_sub(1) {
                    let k = y * columns + x;
                    let around = [k - columns - 1, k - columns, k - columns + 1, k - 1, k + 1, k + columns - 1, k + columns, k + columns + 1];
                    if things[k].is_some() && around.iter().all(|&n| things[n] == things[k] && before[n] + 1 >= ring) {
                        inside[k] = ring;
                    }
                }
            }
            if before == inside {
                break;
            }
        }
        Some(Self { corner, columns, things, inside })
    }

    /// The best point for this thing's name, and the room around it in points.
    fn place(&self, thing: Thing) -> Option<(Pos2, f32)> {
        let mine = (0..self.things.len()).filter(|&k| self.things[k] == Some(thing) && self.inside[k] > 0);
        let best = mine.max_by_key(|&k| (self.inside[k], std::cmp::Reverse(k)))?;
        let at = Vec2::new((best % self.columns) as f32, (best / self.columns) as f32) * Self::STEP;
        Some((self.corner + at, self.inside[best] as f32 * Self::STEP))
    }
}

/// `covered`: places where other things are written, such as the legend. No names there.
pub fn draw(app: &mut RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64, covered: Vec<Rect>) {
    let radius_km = app.style.radius_m / 1000.0;
    app.people.km_per_pt = match app.view {
        ViewMode::Globe => app.camera.metres_per_px(rect.height() as f64) / 1000.0,
        ViewMode::Map if app.map.plain().is_some() => app.map.width_rad() * radius_km / rect.width() as f64,
        ViewMode::Map => app.map.width_rad() / app.map.scale_at(app.map.on(aspect).middle()) * radius_km / rect.width() as f64,
    };
    // Where names stood just now; slanted ones have boxes much larger than they are.
    let names: Vec<Rect> = app.people.written.drain(..).map(|w| w.1).filter(|r| r.height() < 40.0).collect();
    let (centre, horizon) = match app.view {
        // A little further than the horizon at sea level, for what is on mountains behind it.
        ViewMode::Globe => (rg_pipeline::layers::dir(app.camera.lat, app.camera.lon), (app.camera.radius_m / app.camera.eye().length()).min(1.0).acos() + 0.05),
        ViewMode::Map => {
            let view = app.map.on(aspect);
            (view.middle(), view.reach())
        }
    };
    // From the middle to the corners. Far from the middle the globe curves away.
    let corner = 0.5 * rect.size().length() as f64 * app.people.km_per_pt / radius_km;
    let near = if app.view == ViewMode::Globe && corner < 0.5 { (corner * 1.2).min(horizon) } else { horizon };
    let tilted = (app.view == ViewMode::Globe && app.camera.tilt > 0.02).then(|| super::symbols::footprint(&app.camera, aspect)).flatten();
    let (middle, reach) = tilted.unwrap_or((centre, near));
    super::symbols::prepare(app, ui.ctx(), middle, reach);
    let with_arms = app.people.shown && app.people.arms && kind_on(app.layer) == Kind::State;
    if let Some(a) = app.world.as_ref().and_then(|w| w.alive.as_ref()).filter(|_| with_arms) {
        app.people.shields.prepare(ui.ctx(), a);
    }
    let v = &app.people;
    let painter = ui.painter().with_clip_rect(rect);
    let globe = GlobeProjector::new(&app.camera, aspect);
    let mut screen = Screen { app, globe, rect, pens: Pens::now(app.map_look.as_ref()), aspect, exaggeration: app.stats.exaggeration, sight: None };
    let kind = kind_on(app.layer);
    if v.shown && v.borders && kind == Kind::State {
        state_edges(&painter, &screen, &v.marks.states, centre, horizon);
    }
    super::symbols::draw(app, &painter, &screen, &names);
    if !v.shown {
        return;
    }
    if v.names || v.nature {
        screen.sight = Sight::new(&screen, &covered);
    }
    let screen = screen;
    let pens = &screen.pens;
    // The maps of cultures and religions have their borders and names instead of the states'.
    let areas = match kind {
        Kind::People => &v.marks.cultures,
        Kind::Religion => &v.marks.religions,
        _ => &v.marks.states,
    };
    let map_ink = if app.view == ViewMode::Globe { app.scenery.map_ink(&app.camera) } else { 1.0 };
    let mut lines = painter.clone();
    lines.multiply_opacity(map_ink);
    if v.roads || v.trade {
        v.marks.ways.draw(&lines, &screen, v.trade, centre, horizon);
    }
    let provinces = v.provinces && kind == Kind::State && v.km_per_pt <= labels::PROVINCE_KM;
    if provinces {
        for b in v.marks.provinces.borders.iter().filter(|b| !b.frontier && b.course.is_within(horizon, centre)) {
            for run in b.course.runs(&screen) {
                pens.province_border.draw(&lines, &run);
            }
        }
    }
    if v.borders {
        let near = || areas.borders.iter().filter(|b| b.course.is_within(horizon, centre));
        for b in near() {
            draw_border(&lines, &screen, b, b.stance.filter(|s| *s == Stance::War).map(stance_ink));
        }
        // The selected one's on top, in another colour.
        let selected = v.selected.filter(|t| t.kind == kind).map(|t| t.id);
        for b in areas.borders.iter().filter(|b| selected.is_some() && b.sides.contains(&selected)) {
            draw_border(&painter, &screen, b, Some(b.stance.map_or(pens.chosen, stance_ink)));
        }
    }
    if let Some(Thing { kind: Kind::Region, id }) = v.selected {
        for b in v.marks.provinces.borders.iter().filter(|b| b.sides.contains(&Some(id))) {
            for run in b.course.runs(&screen) {
                painter.add(Shape::line(run, Stroke::new(1.8, pens.chosen)));
            }
        }
    }
    if let Some(m) = v.marks.nature.iter().find(|m| v.selected == Some(m.thing)) {
        nature::draw_course(&painter, &screen, m, pens.chosen);
    }
    v.marks.ways.draw_journey(&painter, &screen, &v.journey, pens.chosen);
    let mut taken = covered;
    let mut towns: Vec<(&TownMark, Pos2, Rect)> = Vec::new();
    if v.towns {
        for t in v.marks.towns.iter().filter(|t| v.km_per_pt <= t.look.symbol_km) {
            let Some(p) = screen.at(t.at).filter(|p| rect.contains(*p)) else { continue };
            let strength = screen.strength(t.at);
            if strength <= 0.0 {
                continue;
            }
            let drawn = super::symbols::town(app, &painter, t.id, t.look, strength, p);
            if drawn.is_none() {
                draw_town(&painter, pens, t.look, strength, p);
            }
            if v.selected == Some(Thing { kind: Kind::Settlement, id: t.id }) {
                painter.circle_stroke(p, drawn.map_or(t.look.size as f32, |r| r.width() * 0.5) + 3.0, Stroke::new(1.6, pens.chosen));
            }
            let own = drawn.unwrap_or(Rect::from_center_size(p, Vec2::splat(t.look.size as f32 + 3.0)));
            taken.push(own);
            towns.push((t, p, own));
        }
    }
    let mut standing: Vec<(&LandmarkMark, Pos2)> = Vec::new();
    let is_chosen = |l: &LandmarkMark| v.selected == Some(Thing { kind: Kind::Landmark, id: l.key });
    for l in v.marks.landmarks.iter().filter(|l| is_chosen(l) || v.landmarks && kind == Kind::State && v.km_per_pt <= l.look.symbol_km) {
        let Some(p) = screen.at(l.at).filter(|p| rect.contains(*p)) else { continue };
        let chosen = is_chosen(l);
        let (own, strength) = (Rect::from_center_size(p, Vec2::splat(l.look.size as f32 + 2.0)), screen.strength(l.at));
        // Two symbols on top of each other can't be read. Closer by, there is room.
        if strength <= 0.0 || !chosen && taken.iter().any(|t| t.intersects(own)) {
            continue;
        }
        draw_symbol(&painter, l.kind, p, l.look.size as f32 * 0.5, if chosen { pens.chosen } else { pens.landmark.ink }.gamma_multiply(strength), pens.halo.gamma_multiply(strength));
        taken.push(own);
        standing.push((l, p));
    }
    // Armies: those of the selected state always, the others when they are switched on.
    let mut flags: Vec<(u32, Rect)> = Vec::new();
    for m in v.marks.armies.iter().filter(|_| v.armies && kind == Kind::State) {
        if let Some((t, p, _)) = m.garrison.and_then(|id| towns.iter().find(|t| t.0.id == id)) {
            armies::draw_garrison(&painter, m, *p, screen.strength(t.at));
        }
    }
    for m in v.marks.armies.iter().filter(|m| kind == Kind::State && m.garrison.is_none()) {
        let chosen = v.selected == Some(Thing { kind: Kind::State, id: m.state });
        if !(chosen || v.armies && v.km_per_pt <= armies::ARMY_KM) {
            continue;
        }
        let Some(p) = screen.at(m.at).filter(|p| rect.contains(*p)) else { continue };
        let strength = screen.strength(m.at);
        if strength <= 0.0 {
            continue;
        }
        let places = armies::places(p);
        let is_free = |c: &&Pos2| screen.on_paper(**c, armies::FLAG, Default::default()) && !taken.iter().any(|t| t.intersects(Rect::from_center_size(**c, armies::FLAG)));
        let Some(&centre) = places.iter().find(is_free).or(chosen.then_some(&places[0])) else { continue };
        armies::draw_flag(&painter, m, p, centre, strength, if chosen { pens.chosen } else { Color32::WHITE });
        let flag = Rect::from_center_size(centre, armies::FLAG);
        taken.push(flag);
        flags.push((m.state, flag));
    }
    let mut names = Names { painter: &painter, screen: &screen, rect, boxes: Boxes { frame: box_of(rect), taken: taken.into_iter().map(box_of).collect() }, written: Vec::new(), count: 0, selected: v.selected };
    names.written.extend(flags.into_iter().map(|(id, r)| (Thing { kind: Kind::State, id }, r))); // to click on
    if v.nature {
        nature::draw_seas(&mut names, &screen, &v.marks.nature);
    }
    let chosen = v.selected.filter(|t| t.kind == Kind::State).map(|t| StateId(t.id));
    for s in areas.names.iter().filter(|_| v.names && map_ink > 0.0) {
        let thing = Thing { kind, id: s.id };
        let Some((p, room, strength)) = screen.place(thing, s.at, s.room_km) else { continue };
        let strength = strength * map_ink;
        let Some(size) = labels::area_size(room as f64, labels::ON_SCREEN) else { continue };
        let up = Vec2::new(0.0, size as f32 * 1.3);
        let places: Vec<_> = labels::lines(room as f64, size).map(|k| (p + up * k as f32, Align2::CENTER_CENTER)).collect();
        let size = size as f32;
        let label = Label { thing, text: &s.name, size, letters: &pens.state, strength };
        if !names.put(&label, room * 3.6, &places) {
            continue;
        }
        let at = names.written.last().copied();
        // Under the name: how it stands with the selected state.
        let stands = chosen.filter(|_| kind == Kind::State).and_then(|c| app.world.as_ref()?.alive.as_ref()?.relation(c, StateId(s.id)));
        if let (Some(r), Some((_, above))) = (stands, at) {
            let letters = pens.town.with(pens.readable(stance_ink(r.stance)));
            let label = Label { thing, text: r.stance.word(), size: (size * 0.62).max(11.0), letters: &letters, strength };
            // The name keeps 3 points around it free, of this too.
            let gap = Vec2::new(0.0, 3.5);
            let (low, high) = (above.translate(gap), above.translate(-gap));
            let places = [(low.center_bottom(), Align2::CENTER_TOP), (low.left_bottom(), Align2::LEFT_TOP), (low.right_bottom(), Align2::RIGHT_TOP), (high.center_top(), Align2::CENTER_BOTTOM), (high.left_top(), Align2::LEFT_BOTTOM), (high.right_top(), Align2::RIGHT_BOTTOM)];
            names.put(&label, f32::INFINITY, &places);
        }
        let arms = || app.world.as_ref()?.alive.as_ref()?.arms(StateId(s.id));
        let picture = arms().filter(|_| with_arms).and_then(|a| v.shields.on_map(ui.ctx(), &a.shown));
        if let (Some((picture, size)), Some((_, name))) = (picture, at) {
            let gap = Vec2::splat(3.5);
            let places = [(name.center_top() - gap * Vec2::Y, Align2::CENTER_BOTTOM), (name.left_center() - gap * Vec2::X, Align2::RIGHT_CENTER), (name.right_center() + gap * Vec2::X, Align2::LEFT_CENTER), (name.center_bottom() + gap * Vec2::Y, Align2::CENTER_TOP)];
            names.put_picture(thing, picture, size, strength, &places);
        }
    }
    for (t, _, own) in towns.iter().filter(|(t, ..)| v.names && v.km_per_pt <= t.look.name_km) {
        let thing = Thing { kind: Kind::Settlement, id: t.id };
        let label = Label { thing, text: &t.name, size: t.look.font as f32, letters: if t.look.square { &pens.seat } else { &pens.town }, strength: screen.strength(t.at) };
        names.put(&label, f32::INFINITY, &beside(*own));
    }
    for (l, p) in &standing {
        let thing = Thing { kind: Kind::Landmark, id: l.key };
        names.written.push((thing, Rect::from_center_size(*p, Vec2::splat(l.look.size as f32 + 4.0)))); // to click on
        if v.names && v.km_per_pt <= l.look.name_km {
            let label = Label { thing, text: &l.title, size: l.look.font as f32, letters: &pens.landmark, strength: screen.strength(l.at) };
            names.put(&label, f32::INFINITY, &beside(Rect::from_center_size(*p, Vec2::splat(l.look.size as f32 + 3.0))));
        }
    }
    for p in v.marks.provinces.names.iter().filter(|_| provinces && v.names && map_ink > 0.0) {
        let thing = Thing { kind: Kind::Region, id: p.id };
        let room = (p.room_km / v.km_per_pt) as f32;
        let (Some(at), Some(size)) = (screen.at(p.at), labels::province_size(room as f64)) else { continue };
        let up = Vec2::new(0.0, size as f32 * 1.3);
        let places: Vec<_> = labels::lines(room as f64, size).map(|k| (at + up * k as f32, Align2::CENTER_CENTER)).collect();
        let size = size as f32;
        names.put(&Label { thing, text: &p.name, size, letters: &pens.province, strength: map_ink * screen.strength(p.at) }, room * 3.4, &places);
    }
    if v.nature {
        nature::draw_rest(&mut names, &screen, &v.marks.nature, v.km_per_pt);
    }
    let written = names.written;
    app.people.written = written;
    app.people.journey.clear(); // the card asks for it again as long as the pointer is there
}

/// The states' own colors along the inside of their borders, if the look has them.
fn state_edges(painter: &Painter, screen: &Screen, states: &Areas, centre: DVec3, horizon: f64) {
    let Some((wide, strong)) = screen.pens.edge else { return };
    for b in states.borders.iter().filter(|b| b.course.is_within(horizon, centre)) {
        for run in b.course.clear_runs(screen) {
            // Softer towards the middle of the state.
            for (side, wide) in b.sides.iter().zip([wide, -wide]) {
                let Some(tint) = side.and_then(|id| states.tints.get(&id)) else { continue };
                painter.extend([(1.0, 0.5), (0.45, 0.45)].map(|(w, s)| pens::band(&run, wide * w, tint.gamma_multiply(strong * s))));
            }
        }
    }
}

/// `ink`: not the usual one.
fn draw_border(painter: &Painter, screen: &Screen, b: &BorderMark, ink: Option<Color32>) {
    let pens = &screen.pens;
    let pen = if b.frontier { &pens.frontier } else { &pens.border };
    let pen = pen.with(ink.map_or(pen.ink, |c| if c == pens.chosen { c } else { pens.readable(c) }));
    for run in b.course.runs(screen) {
        pen.draw(painter, &run);
    }
}

/// Where the name of a symbol can go.
fn beside(own: Rect) -> [(Pos2, Align2); 4] {
    let r = own.expand(2.5);
    [(r.right_center(), Align2::LEFT_CENTER), (r.left_center(), Align2::RIGHT_CENTER), (r.center_top(), Align2::CENTER_BOTTOM), (r.center_bottom(), Align2::CENTER_TOP)]
}

/// `half`: half its size.
fn draw_symbol(painter: &Painter, kind: LandmarkKind, at: Pos2, half: f32, ink: Color32, halo: Color32) {
    let points = |l: &[[f32; 2]]| l.iter().map(|q| at + Vec2::new(q[0], q[1]) * half).collect::<Vec<_>>();
    for (more, colour) in [(2.6, halo), (0.0, ink)] {
        for part in symbols::symbol(kind) {
            painter.add(match part {
                Part::Line(l) => Shape::line(points(l), Stroke::new(1.2 + more, colour)),
                Part::Fill(l) => Shape::convex_polygon(points(l), colour, Stroke::new(more, colour)),
            });
        }
    }
}

fn draw_town(painter: &Painter, pens: &Pens, look: Look, strength: f32, p: Pos2) {
    let (ink, halo, size) = (pens.ink.gamma_multiply(strength), pens.halo.gamma_multiply(strength), look.size as f32);
    if look.square {
        let r = Rect::from_center_size(p, Vec2::splat(size));
        painter.rect_filled(r.expand(1.5), 0.0, halo);
        painter.rect_filled(r, 0.0, ink);
    } else {
        painter.circle_filled(p, size * 0.5 + 1.2, halo);
        painter.circle_filled(p, size * 0.5, ink);
    }
}

pub fn point_of(p: Pos2) -> DVec2 {
    DVec2::new(p.x as f64, p.y as f64)
}

pub fn pos_of(p: DVec2) -> Pos2 {
    Pos2::new(p.x as f32, p.y as f32)
}

fn box_of(r: Rect) -> labels::Box2 {
    [point_of(r.min), point_of(r.max)]
}

/// A name to be written.
pub struct Label<'a> {
    pub thing: Thing,
    pub text: &'a str,
    pub size: f32,
    pub letters: &'a Letters,
    pub strength: f32,
}

/// Places names one after another, each only where nothing is yet.
pub struct Names<'a> {
    painter: &'a Painter,
    screen: &'a Screen<'a>,
    rect: Rect,
    boxes: Boxes,
    /// Where each name was written, for clicks.
    written: Vec<(Thing, Rect)>,
    count: usize,
    selected: Option<Thing>,
}

impl Names<'_> {
    fn galley(&self, l: &Label) -> std::sync::Arc<egui::Galley> {
        let font = l.letters.font(l.size);
        let format = egui::TextFormat { extra_letter_spacing: l.letters.spacing * font.size, ..egui::TextFormat::simple(font, l.letters.ink) };
        self.painter.layout_job(egui::text::LayoutJob::single_section(l.letters.text(l.text), format))
    }

    pub fn width(&self, l: &Label) -> f32 {
        self.galley(l).size().x
    }

    /// Write it at the first of `places` that is free, unless it is wider than `max_width`.
    pub fn put(&mut self, l: &Label, max_width: f32, places: &[(Pos2, Align2)]) -> bool {
        if self.full(l) || !places.iter().any(|p| self.rect.contains(p.0)) {
            return false;
        }
        let galley = self.galley(l);
        let size = galley.size();
        size.x <= max_width && places.iter().any(|(p, align)| {
            let centre = align.anchor_size(*p, size).center();
            // The name of an area may move over to stay on the paper; one beside a symbol belongs there.
            let centre = if *align == Align2::CENTER_CENTER { self.moved_in(centre, size) } else { Some(centre) };
            centre.is_some_and(|c| self.write(l, &galley, c, 0.0))
        })
    }

    /// The nearest place to the left or right where the whole name is on the map, up to half its
    /// width away.
    fn moved_in(&self, centre: Pos2, size: Vec2) -> Option<Pos2> {
        const STEPS: i32 = 10;
        let by = |k: i32| centre + Vec2::new(size.x * 0.5 * k as f32 / STEPS as f32, 0.0);
        (0..=STEPS).flat_map(|k| [by(k), by(-k)]).find(|p| self.screen.on_paper(*p, size, Default::default()))
    }

    /// A picture, at the first of `places` that is free.
    fn put_picture(&mut self, thing: Thing, picture: egui::TextureId, size: Vec2, strength: f32, places: &[(Pos2, Align2)]) {
        for (p, align) in places {
            let at = align.anchor_size(*p, size);
            if self.screen.on_paper(at.center(), size, Default::default()) && self.boxes.take(point_of(at.center()), DVec2::new(size.x as f64, size.y as f64), 0.0).is_some() {
                self.painter.image(picture, at, Rect::from_min_max(Pos2::ZERO, Pos2::new(1.0, 1.0)), Color32::WHITE.gamma_multiply(strength));
                self.written.push((thing, at));
                return;
            }
        }
    }

    /// The same, but in the direction `along` (or against it: never upside down), and with the
    /// text's middle on the places.
    pub fn put_turned(&mut self, l: &Label, max_width: f32, along: Vec2, centres: &[Pos2]) -> bool {
        if self.full(l) || !centres.iter().any(|p| self.rect.contains(*p)) {
            return false;
        }
        let galley = self.galley(l);
        let angle = labels::upright(DVec2::new(along.x as f64, along.y as f64)) as f32;
        galley.size().x <= max_width && centres.iter().any(|&p| self.write(l, &galley, p, angle))
    }

    fn full(&self, l: &Label) -> bool {
        self.count >= MAX_NAMES || l.text.is_empty() || l.strength <= 0.0
    }

    fn write(&mut self, l: &Label, galley: &std::sync::Arc<egui::Galley>, centre: Pos2, angle: f32) -> bool {
        let size = galley.size();
        let turn = egui::emath::Rot2::from_angle(angle);
        if !self.screen.on_paper(centre, size, turn) {
            return false;
        }
        let Some(boxes) = self.boxes.take(point_of(centre), DVec2::new(size.x as f64, size.y as f64), angle as f64) else { return false };
        let corner = centre - turn * (size * 0.5);
        let text = |by: Vec2, color: Color32| {
            let mut shape = egui::epaint::TextShape::new(corner + by, galley.clone(), color).with_override_text_color(color);
            shape.angle = angle;
            self.painter.add(shape);
        };
        for d in [(-1.0, 0.0), (1.0, 0.0), (0.0, -1.0), (0.0, 1.0)] {
            text(Vec2::from(d), self.screen.pens.halo.gamma_multiply(l.strength));
        }
        let ink = if self.selected == Some(l.thing) { self.screen.pens.chosen } else { l.letters.ink };
        text(Vec2::ZERO, ink.gamma_multiply(l.strength));
        self.written.extend(boxes.iter().map(|b| (l.thing, Rect::from_min_max(pos_of(b[0]), pos_of(b[1])))));
        self.count += 1;
        true
    }
}

/// For the readout under the cursor: the state (or on their maps the culture or religion) and the
/// town there, or the lake or sea.
pub fn describe(app: &RealmApp, dir: DVec3) -> Option<String> {
    let a = app.world.as_ref()?.alive.as_ref()?;
    if app.terrain.as_ref()?.macro_height(dir) < 0.0 {
        return a.water_at(dir).map(|w| nature::plain_title(a, w));
    }
    if let Some(lake) = a.water_at(dir).filter(|w| w.what == What::Lake) {
        return Some(nature::plain_title(a, lake));
    }
    let mut out = if app.layer == Layer::Cultures {
        match a.realms.cultures.get(a.realms.culture.nearest(dir) as usize) {
            Some(c) => a.name(Kind::People, c.id.0)?.text.clone(),
            None => "wilderness".to_string(),
        }
    } else if app.layer == Layer::Religions {
        a.religion_at(dir).map_or("wilderness".to_string(), |r| a.religion_title(r))
    } else {
        match a.state_at(dir) {
            Some(s) => a.name(Kind::State, s.id.0)?.text.clone(),
            None => "unclaimed".to_string(),
        }
    };
    let reach = 10.0 * app.people.km_per_pt * 1000.0 / app.style.radius_m; // 10 points, in radians
    let near = a.society.settlements.iter().max_by(|p, q| p.dir.dot(dir).total_cmp(&q.dir.dot(dir)))?;
    if near.dir.angle_between(dir) < reach {
        let seat = if a.realms.states.iter().any(|s| s.id.0 == near.id.0) { "seat, " } else { "" };
        out += &format!(" · {} ({seat}{} people)", a.name(Kind::Settlement, near.id.0)?.text, thousands(near.population as f64));
    }
    Some(out)
}

/// 48213 → "48,000" (two figures that mean something, no false precision); millions in words.
pub fn thousands(n: f64) -> String {
    let step = 10f64.powf(n.max(1.0).log10().floor() - 1.0).max(1.0);
    let n = (n / step).round() * step;
    if n >= 1e6 {
        let m = n / 1e6;
        return if m < 10.0 { format!("{m:.1} M") } else { format!("{m:.0} M") };
    }
    let digits = format!("{n:.0}");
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
                ui.checkbox(&mut app.people.provinces, "Provinces")
                    .on_hover_text("Dark dashed lines inside the states. They appear as you zoom in. Click a state, then again for the province there.");
            });
            ui.horizontal(|ui| {
                ui.checkbox(&mut app.people.towns, "Towns")
                    .on_hover_text("Squares are seats of states, dots are other towns. Zoom in for smaller ones.");
                ui.checkbox(&mut app.people.names, "Names").on_hover_text("Of towns and states. More of them appear as you zoom in.");
            });
            ui.horizontal(|ui| {
                ui.checkbox(&mut app.people.arms, "Coats of arms").on_hover_text("Of the states, beside their names.");
                ui.checkbox(&mut app.people.armies, "Armies").on_hover_text("Flags: armies in the field and how many men they have. Crossed swords: towns with a garrison. The armies of a selected state are always shown.");
            });
            ui.checkbox(&mut app.people.landmarks, "Landmarks").on_hover_text("Volcanoes, waterfalls, gorges, passes, bridges, lighthouses, and what you add. They appear as you zoom in; each has a reason in the terrain, on its card.");
            ui.horizontal(|ui| {
                ui.checkbox(&mut app.people.roads, "Roads and ships").on_hover_text("They appear as you zoom in: main roads and dashed sea routes first, then side roads, boats on rivers and dashed trails. A town's card tells how long journeys take.");
                ui.checkbox(&mut app.people.trade, "Trade").on_hover_text("Roads and routes by how much is carried on them: the wider, the more. What each town sells and buys is on its card.");
            });
            ui.checkbox(&mut app.people.nature, "Seas, mountains, rivers").on_hover_text("Their names. Click a name for its card.");
        });
    });
}

#[cfg(test)]
mod tests {
    use super::thousands;

    #[test]
    fn numbers_are_rounded_for_reading() {
        assert_eq!(thousands(48_213.0), "48,000");
        assert_eq!(thousands(1_249.0), "1,200");
        assert_eq!(thousands(1_260_000.0), "1.3 M");
        assert_eq!(thousands(0.0), "0");
    }
}
