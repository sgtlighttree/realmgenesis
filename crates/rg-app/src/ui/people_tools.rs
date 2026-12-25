//! Tools that change the people with the mouse: paint borders, claim land, place and move towns,
//! build roads (alive-world.md §6). A finished gesture becomes a `Command::EditPeople`.

use super::brush::{self, Canvas};
use crate::app::RealmApp;
use crate::commands::Command;
use crate::people_edits::{ArmyEdit, LandmarkEdit, PeopleEdit, Thing};
use egui::{Color32, Rect};
use glam::DVec3;
use rg_pipeline::alive::rg_names::Kind;
use rg_pipeline::alive::rg_realms::{CultureId, ProvinceId, Shape, StateId, To};
use rg_pipeline::World;
use rg_pipeline::alive::rg_routes::{RoadClass, RoadEdit};
use rg_pipeline::alive::{ArmyOf, BorderEdit, HandRoad, LandmarkKind, ReligionId, colour_of};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Tool {
    /// Give land to a state, province or culture (`thing`), or take it away.
    Paint { thing: Thing, to: PaintTo },
    /// Clicks go around an area that this state claims.
    Claim { state: u32 },
    /// The next click puts a town there: a new one, or this one.
    Town { moving: Option<u32> },
    /// The next click puts a landmark there: a new one, or this one.
    Landmark { kind: LandmarkKind, moving: Option<u32> },
    /// The next click puts an army of this state there: a new one, or this one.
    Army { state: u32, moving: Option<ArmyOf> },
    /// Click two towns to build a road between them; `from` is the first.
    Road { class: RoadClass, from: Option<u32> },
    /// Click a road to take it away.
    NoRoad { class: RoadClass },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PaintTo {
    Thing,
    Nobody,
    Generated,
}

/// What the hand is doing.
pub struct Hand {
    /// The stroke in progress, or the corners of the claim so far.
    drawing: Vec<DVec3>,
    brush_km: f64,
    /// Why the last click did nothing.
    pub refused: Option<String>,
}

impl Default for Hand {
    fn default() -> Self {
        Self { drawing: Vec::new(), brush_km: 250.0, refused: None }
    }
}

/// What an army with its carts covers in a day, in a straight line on the map: 20 km of road.
const MARCH_KM: f64 = 16.0;
const FREE: [u8; 3] = [200, 200, 190];
const ROAD: [u8; 3] = [255, 206, 92];
/// A road that is being taken away.
const LEAVING: Color32 = Color32::from_rgb(255, 92, 80);

/// Pick up a tool, or put it down.
pub fn take(app: &mut RealmApp, tool: Option<Tool>) {
    app.people.tool = tool;
    app.people.hand.drawing.clear();
    app.people.hand.refused = None;
    if tool.is_some() {
        // One tool at a time; and what it changes should be visible.
        app.coasts.brush = None;
        app.coasts.placing = false;
        app.close_up_tool.placing = false;
        app.people.shown = true;
        match tool {
            Some(Tool::Town { .. }) => app.people.towns = true,
            Some(Tool::Landmark { .. }) => app.people.landmarks = true,
            Some(Tool::Army { .. }) => {} // those of the selected state are always shown
            Some(Tool::Road { .. } | Tool::NoRoad { .. }) => (app.people.towns, app.people.roads) = (true, true),
            _ => app.people.borders = true,
        }
    }
}

pub fn keys(app: &mut RealmApp, esc: bool, enter: bool) {
    if esc && !app.people.hand.drawing.is_empty() {
        app.people.hand.drawing.clear(); // first the area, then the tool
    } else if esc && let Some(Tool::Road { class, from: Some(_) }) = app.people.tool {
        take(app, Some(Tool::Road { class, from: None }));
    } else if esc {
        take(app, None);
    } else if enter && matches!(app.people.tool, Some(Tool::Claim { .. })) {
        close_claim(app);
    }
}

fn what(tool: Tool) -> BorderEdit {
    match tool {
        Tool::Paint { thing, to } if thing.kind == Kind::People => BorderEdit::Culture(match to {
            PaintTo::Thing => To::Owner(CultureId(thing.id)),
            PaintTo::Nobody => To::Nobody,
            PaintTo::Generated => To::Generated,
        }),
        Tool::Paint { thing, to } if thing.kind == Kind::Religion => BorderEdit::Religion(match to {
            PaintTo::Thing => To::Owner(ReligionId(thing.id)),
            PaintTo::Nobody => To::Nobody,
            PaintTo::Generated => To::Generated,
        }),
        // Land inside a state always belongs to one of its provinces: there is no `Nobody`.
        Tool::Paint { thing, to } if thing.kind == Kind::Region => BorderEdit::Province(if to == PaintTo::Thing { To::Owner(ProvinceId(thing.id)) } else { To::Generated }),
        Tool::Paint { thing, to } => BorderEdit::State(match to {
            PaintTo::Thing => To::Owner(StateId(thing.id)),
            PaintTo::Nobody => To::Nobody,
            PaintTo::Generated => To::Generated,
        }),
        Tool::Claim { state } => BorderEdit::Claim(StateId(state)),
        Tool::Town { .. } | Tool::Landmark { .. } | Tool::Army { .. } | Tool::Road { .. } | Tool::NoRoad { .. } => unreachable!("towns aren't drawn"),
    }
}

fn direction(lat: f64, lon: f64) -> DVec3 {
    DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
}

/// A drag in the view. Returns true when the brush used it.
pub fn drag(app: &mut RealmApp, dragging: bool, released: bool, at: Option<(f64, f64)>) -> bool {
    let Some(tool @ Tool::Paint { .. }) = app.people.tool else { return false };
    let radius_rad = app.people.hand.brush_km * 500.0 / app.style.radius_m;
    if dragging && let Some((lat, lon)) = at {
        brush::extend(&mut app.people.hand.drawing, direction(lat, lon), radius_rad);
    }
    if released && !app.people.hand.drawing.is_empty() {
        let path = std::mem::take(&mut app.people.hand.drawing);
        app.push(Command::EditPeople(PeopleEdit::Draw { what: what(tool), area: Shape::Brush { path, radius_rad } }));
    }
    dragging || released
}

/// A click in the view with a tool in hand. `twice`: a double click.
pub fn click(app: &mut RealmApp, lat: f64, lon: f64, twice: bool) {
    let d = direction(lat, lon);
    app.people.hand.refused = None;
    match app.people.tool {
        Some(tool @ Tool::Paint { .. }) => {
            let radius_rad = app.people.hand.brush_km * 500.0 / app.style.radius_m;
            app.push(Command::EditPeople(PeopleEdit::Draw { what: what(tool), area: Shape::Brush { path: vec![d], radius_rad } }));
        }
        // The first click of the two has closed it already, on the first corner.
        Some(Tool::Claim { .. }) if twice && app.people.hand.drawing.is_empty() => {}
        // The first click of the two has already put the last corner there.
        Some(Tool::Claim { .. }) if twice || at_first_corner(app, d) => close_claim(app),
        Some(Tool::Claim { .. }) => app.people.hand.drawing.push(d),
        Some(Tool::Town { moving }) => {
            app.push(Command::EditPeople(match moving {
                Some(id) => PeopleEdit::MoveTown { id, to: d },
                None => PeopleEdit::AddTown(d),
            }));
        }
        Some(Tool::Landmark { kind, moving }) => app.push(Command::EditLandmark(match moving {
            Some(key) => LandmarkEdit::Move { key, to: d },
            None => LandmarkEdit::Add { kind, at: d },
        })),
        Some(Tool::Army { state, moving }) => app.push(Command::EditArmy(match moving {
            Some(of) => ArmyEdit::Change { state, of, at: Some(d), men: None },
            None => ArmyEdit::Add { state, at: d },
        })),
        Some(Tool::Road { class, from }) => match (from, super::people::town_at(app, d)) {
            (_, None) => app.people.hand.refused = Some("No town there. Zoom in to see more of them.".into()),
            (Some(from), Some((to, _))) if from != to => {
                app.push(Command::EditPeople(PeopleEdit::BuildRoad { from, to, class }));
                app.people.tool = Some(Tool::Road { class, from: None });
            }
            (_, Some((id, _))) => app.people.tool = Some(Tool::Road { class, from: Some(id) }),
        },
        Some(Tool::NoRoad { .. }) => match road_at(app, d) {
            Some(road) => app.push(Command::EditPeople(PeopleEdit::RemoveRoad(road))),
            None => app.people.hand.refused = Some("No road there. Zoom in to see the smaller ones.".into()),
        },
        None => {}
    }
}

/// The road under the pointer, unless it is on its way out already.
fn road_at(app: &RealmApp, d: DVec3) -> Option<usize> {
    super::people::road_at(app, d).filter(|k| !leaving(app).contains(k))
}

/// The roads that go away once the world has caught up with the edits.
fn leaving(app: &RealmApp) -> Vec<usize> {
    let Some((w, a)) = app.world.as_ref().and_then(|w| Some((w, w.alive.as_ref()?))) else { return Vec::new() };
    let road = |r: &HandRoad| match &r.what {
        RoadEdit::Remove { at, .. } => a.routes.roads.iter().position(|r| r.line.contains(at)),
        RoadEdit::Build { .. } => None,
    };
    pending(app, w).filter_map(road).collect()
}

/// Edits of roads that the world hasn't caught up with.
fn pending<'a>(app: &'a RealmApp, w: &'a World) -> impl Iterator<Item = &'a HandRoad> {
    let (done, seed) = (&w.params.alive.edits.roads, w.params.tectonics.seed);
    app.params.alive.edits.roads.iter().filter(move |r| r.seed == seed && !done.contains(r))
}

/// Like a pen tool, a claim also closes on its first corner.
fn at_first_corner(app: &RealmApp, d: DVec3) -> bool {
    let ring = &app.people.hand.drawing;
    ring.len() > 2 && ring[0].angle_between(d) < 10.0 * app.people.km_per_pt * 1000.0 / app.style.radius_m
}

fn close_claim(app: &mut RealmApp) {
    let Some(tool) = app.people.tool else { return };
    let ring = app.people.hand.drawing.clone();
    if ring.len() < 3 {
        app.people.hand.refused = Some("A claim needs at least three corners.".into());
        return;
    }
    // Both sides of a ring on a globe are finite; an area over half of it can't be told apart.
    let middle = ring.iter().sum::<DVec3>().normalize_or(DVec3::X);
    if ring.iter().any(|p| p.dot(middle) < 0.1) {
        app.people.hand.refused = Some("That is too large for one claim. Draw it in parts (Esc drops the corners).".into());
        return;
    }
    app.people.hand.drawing.clear();
    app.push(Command::EditPeople(PeopleEdit::Draw { what: what(tool), area: Shape::Polygon(ring) }));
}

fn colour(app: &RealmApp, edit: BorderEdit) -> [u8; 3] {
    let Some(a) = app.world.as_ref().and_then(|w| w.alive.as_ref()) else { return FREE };
    let thing = match edit {
        BorderEdit::State(to) => to.owner().map(|s| (Kind::State, s.0)),
        BorderEdit::Claim(s) => Some((Kind::State, s.0)),
        BorderEdit::Culture(to) => to.owner().map(|c| (Kind::People, c.0)),
        BorderEdit::Province(_) => None,
        BorderEdit::Religion(to) => to.owner().map(|r| (Kind::Religion, r.0)),
    };
    thing.and_then(|(kind, id)| colour_of(a, kind, id)).unwrap_or(FREE)
}

/// What is being drawn, and what is drawn but not yet worked out.
pub fn overlay(app: &RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64, hover: Option<(f64, f64)>) {
    let canvas = Canvas::new(app, ui, rect, aspect);
    let area = |edit: BorderEdit, shape: &Shape| match shape {
        Shape::Brush { path, radius_rad } => canvas.band(path, *radius_rad, colour(app, edit), 110),
        Shape::Polygon(ring) => claim_line(&canvas, ring, true, colour(app, edit)),
    };
    if app.people.shown && let Some(w) = &app.world {
        let done = &w.params.alive.edits.borders;
        let seed = w.params.tectonics.seed;
        for b in app.params.alive.edits.borders.iter().filter(|b| b.seed == seed && !done.contains(b)) {
            area(b.what, &b.area);
        }
        if let Some(a) = &w.alive {
            let at = |id: u32| a.society.settlements.iter().find(|t| t.id.0 == id).map(|t| t.dir);
            for r in pending(app, w) {
                if let RoadEdit::Build { from, to, .. } = r.what && let (Some(p), Some(q)) = (at(from), at(to)) {
                    claim_line(&canvas, &[p, q], false, ROAD);
                }
            }
            for k in leaving(app) {
                canvas.line(&a.routes.roads[k].line, false, 3.0, LEAVING);
            }
        }
    }
    let Some(tool) = app.people.tool else { return };
    let hover = hover.map(|(lat, lon)| direction(lat, lon));
    let hand = &app.people.hand;
    match tool {
        Tool::Paint { .. } => {
            let radius_rad = hand.brush_km * 500.0 / app.style.radius_m;
            canvas.band(&hand.drawing, radius_rad, colour(app, what(tool)), 110);
            if let Some(d) = hover {
                canvas.cursor(d, radius_rad, colour(app, what(tool)));
            }
        }
        Tool::Claim { .. } => {
            let closing = hover.is_some_and(|d| at_first_corner(app, d));
            let mut ring = hand.drawing.clone();
            ring.extend(hover.filter(|_| !closing));
            claim_line(&canvas, &ring, ring.len() > 2, colour(app, what(tool)));
            for &d in &hand.drawing {
                canvas.dot(d, 3.5, Color32::WHITE);
            }
            if closing {
                canvas.dot(hand.drawing[0], 7.0, Color32::WHITE);
            }
        }
        Tool::Army { state, moving } => {
            let Some(d) = hover else { return };
            let from = moving.and_then(|of| {
                let a = app.world.as_ref()?.alive.as_ref()?;
                a.army_at(a.army(StateId(state))?.field.iter().find(|f| f.of == of)?)
            });
            if let Some(from) = from {
                claim_line(&canvas, &[from, d], false, ROAD);
                let km = from.angle_between(d) * app.style.radius_m / 1000.0;
                canvas.text(d, &format!("{km:.0} km, about {:.0} days' march", (km / MARCH_KM).max(1.0)));
            }
            canvas.dot(d, 5.0, Color32::BLACK);
            canvas.dot(d, 3.5, Color32::WHITE);
        }
        Tool::Town { .. } | Tool::Landmark { .. } => {
            if let Some(d) = hover {
                canvas.dot(d, 5.0, Color32::BLACK);
                canvas.dot(d, 3.5, Color32::WHITE);
            }
        }
        Tool::Road { from, .. } => {
            let near = hover.and_then(|d| super::people::town_at(app, d));
            let first = from.and_then(|id| app.world.as_ref()?.alive.as_ref()?.society.settlements.iter().find(|t| t.id.0 == id));
            if let (Some(t), Some(d)) = (first, hover) {
                claim_line(&canvas, &[t.dir, near.map_or(d, |n| n.1)], false, ROAD);
            }
            for d in [first.map(|t| t.dir), near.map(|n| n.1)].into_iter().flatten() {
                canvas.dot(d, 7.0, Color32::BLACK);
                canvas.dot(d, 5.5, Color32::WHITE);
            }
        }
        Tool::NoRoad { .. } => {
            let a = app.world.as_ref().and_then(|w| w.alive.as_ref());
            if let (Some(a), Some(k)) = (a, hover.and_then(|d| road_at(app, d))) {
                canvas.line(&a.routes.roads[k].line, false, 5.0, Color32::from_black_alpha(160));
                canvas.line(&a.routes.roads[k].line, false, 3.0, LEAVING);
            }
        }
    }
}

/// The outline of a claim, or a straight way, along the ground.
fn claim_line(canvas: &Canvas, ring: &[DVec3], closed: bool, [r, g, b]: [u8; 3]) {
    let n = ring.len();
    let mut line = Vec::new();
    for k in 0..n.saturating_sub(usize::from(!closed)) {
        let (p, q) = (ring[k], ring[(k + 1) % n]);
        let steps = (p.angle_between(q) / 0.03).ceil().max(1.0) as usize;
        line.extend((0..steps).map(|i| p.lerp(q, i as f64 / steps as f64).normalize_or(p)));
    }
    if !closed {
        line.extend(ring.last());
    }
    canvas.line(&line, closed, 4.0, Color32::from_black_alpha(140));
    canvas.line(&line, closed, 2.0, Color32::from_rgb(r, g, b));
}

/// The bar at the top of the view while a tool is in hand.
pub fn bar(app: &mut RealmApp, ui: &egui::Ui, view: Rect) {
    let Some(mut tool) = app.people.tool else { return };
    let name = |app: &RealmApp, t: Thing| app.world.as_ref().and_then(|w| Some(w.alive.as_ref()?.name(t.kind, t.id)?.text.clone()));
    let gone = match tool {
        Tool::Paint { thing, .. } => name(app, thing).is_none(),
        Tool::Army { state, moving: Some(of) } => {
            let army = |a: &rg_pipeline::alive::Alive| a.army(StateId(state)).is_some_and(|x| x.field.iter().any(|f| f.of == of));
            !app.world.as_ref().and_then(|w| w.alive.as_ref()).is_some_and(army)
        }
        Tool::Claim { state } | Tool::Army { state, moving: None } => name(app, Thing { kind: Kind::State, id: state }).is_none(),
        Tool::Town { moving } => moving.is_some_and(|id| name(app, Thing { kind: Kind::Settlement, id }).is_none()),
        Tool::Road { from, .. } => from.is_some_and(|id| name(app, Thing { kind: Kind::Settlement, id }).is_none()),
        Tool::NoRoad { .. } => false,
        Tool::Landmark { moving, .. } => moving.is_some_and(|id| name(app, Thing { kind: Kind::Landmark, id }).is_none()),
    };
    // It can vanish while the tool is in hand (undo, new settings).
    if gone && app.people_job.is_none() {
        return take(app, None);
    }
    let mut done = false;
    let at = view.left_top() + egui::vec2(52.0, 8.0); // beside the button for the sidebar
    egui::Area::new(egui::Id::unique("people-tool")).fixed_pos(at).constrain_to(view).show(ui.ctx(), |ui| {
        egui::Frame::window(ui.style()).show(ui, |ui| {
            ui.horizontal(|ui| {
                match &mut tool {
                    Tool::Paint { thing, to } => {
                        ui.label("Paint land for");
                        let who = name(app, *thing).unwrap_or_default();
                        let none = match thing.kind {
                            Kind::People => "Wilderness",
                            Kind::Religion => "The old ways",
                            _ => "Nobody",
                        };
                        ui.selectable_value(to, PaintTo::Thing, who);
                        if thing.kind != Kind::Region {
                            ui.selectable_value(to, PaintTo::Nobody, none);
                        }
                        ui.selectable_value(to, PaintTo::Generated, "Rub out").on_hover_text("Take your paint away: the land goes to whoever would have it without.");
                        ui.add(egui::Slider::new(&mut app.people.hand.brush_km, 80.0..=3000.0).logarithmic(true).suffix(" km")).on_hover_text("Width of the brush. The map of states is made of squares of 39 km.");
                    }
                    Tool::Claim { state } => {
                        let who = name(app, Thing { kind: Kind::State, id: *state }).unwrap_or_default();
                        ui.label(format!("Claim land for {who}: click around it, back to the first corner"));
                    }
                    Tool::Army { state, moving } => {
                        let who = name(app, Thing { kind: Kind::State, id: *state }).unwrap_or_default();
                        let which = if moving.is_some() { "the" } else { "a new" };
                        ui.label(format!("Click where {which} army of {who} should stand"));
                    }
                    Tool::Town { moving: None } => {
                        ui.label("Click where the new town should stand");
                    }
                    Tool::Town { moving: Some(id) } => {
                        let who = name(app, Thing { kind: Kind::Settlement, id: *id }).unwrap_or_default();
                        ui.label(format!("Click where {who} should stand"));
                    }
                    Tool::Landmark { moving: Some(id), .. } => {
                        let who = name(app, Thing { kind: Kind::Landmark, id: *id }).unwrap_or_default();
                        ui.label(format!("Click where {who} should be"));
                    }
                    Tool::Landmark { kind, moving: None } => {
                        egui::ComboBox::from_id_salt("landmark").height(400.0).selected_text(kind.word()).show_ui(ui, |ui| {
                            for k in LandmarkKind::ALL {
                                ui.selectable_value(kind, k, k.word());
                            }
                        });
                        ui.label("Click where it should be");
                    }
                    Tool::Road { class, .. } | Tool::NoRoad { class } => {
                        let (now, mut takes_away) = (*class, matches!(tool, Tool::NoRoad { .. }));
                        let mut picked = now;
                        for (c, word, tip) in [(RoadClass::Main, "Main road", "For carts, with bridges and inns. Seen from far away."), (RoadClass::Side, "Road", "For carts, with bridges."), (RoadClass::Trail, "Path", "On foot and on horseback only.")] {
                            if ui.selectable_label(!takes_away && now == c, word).on_hover_text(tip).clicked() {
                                (picked, takes_away) = (c, false);
                            }
                        }
                        takes_away |= ui.selectable_label(takes_away, "Take away").on_hover_text("Click a road: it goes, up to the next town or fork on both sides.").clicked();
                        let from = if let Tool::Road { from, .. } = tool { from } else { None };
                        let first = from.and_then(|id| name(app, Thing { kind: Kind::Settlement, id }));
                        ui.label(match first {
                            _ if takes_away => "Click the road that should go".into(),
                            Some(town) => format!("From {town}: click the other town"),
                            None => "Click the first town".into(),
                        });
                        tool = if takes_away { Tool::NoRoad { class: picked } } else { Tool::Road { class: picked, from } };
                    }
                }
                if let Some(why) = &app.people.hand.refused {
                    ui.colored_label(egui::Color32::from_rgb(240, 180, 90), why);
                }
                done = ui.button("Done").on_hover_text("Esc").clicked();
            });
        });
    });
    app.people.tool = Some(tool);
    if done {
        take(app, None);
    }
}
