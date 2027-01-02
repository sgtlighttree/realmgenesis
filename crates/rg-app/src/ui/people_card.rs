//! The Peoples section of the sidebar and the card of the selected town, state or culture.

use super::widgets::Slide;
use super::theme;
use crate::app::RealmApp;
use crate::commands::Command;
use super::people_tools::{PaintTo, Tool};
use super::ways::{Trip, trips};
use crate::people_edits::{LandmarkEdit, PeopleEdit, Thing};
use crate::ui::people::thousands;
use rg_pipeline::Layer;
use rg_pipeline::World;
use rg_pipeline::alive::rg_names::{Kind, Preset};
use rg_pipeline::alive::rg_realms::{BorderKind, Kinship, NOBODY, ProvinceKind, StateId, WayOfLife};
use rg_pipeline::alive::rg_routes::RoadClass;
use rg_pipeline::alive::rg_settle::{PortKind, Settlement, SettlementClass, SettlementId, Site, TechLevel};
use rg_pipeline::alive::religion::sacred;
use rg_pipeline::alive::trade::{Deal, listed};
use rg_pipeline::alive::{Alive, Good, LandmarkKind, NamedAfter, Relation, Scope, Stance, Tongue, by_hand, climate_words, note, sound_by_hand};

/// What the card says. Made once when something is selected or changed.
#[derive(Default)]
pub struct Card {
    pub thing: Option<Thing>,
    /// The name in the text field.
    typing: String,
    name: String,
    by_hand: bool,
    pub lines: Vec<String>,
    /// A word before the name of another thing; click to go there.
    pub links: Vec<(&'static str, Vec<(String, Thing)>)>,
    /// For a culture: its sound, and whether the user chose it.
    sound: Option<(String, bool)>,
    /// For a religion: the town (`SettlementId`) where it was founded.
    ends_religion: Option<u32>,
    town: Option<TownCard>,
    /// For a state: how it stands with those it knows.
    relations: Vec<RelationRow>,
    arms: Option<super::arms::ArmsCard>,
    army: Option<super::armies::ArmyCard>,
    /// What the user wrote about it: in the text field, and stored.
    note: String,
    stored_note: String,
    trade: Option<TradeCard>,
    /// For a town: the nearest ones over land, and by ship.
    trips: [Vec<Trip>; 2],
}

struct RelationRow {
    stance: Stance,
    by_hand: bool,
    why: String,
    with: (String, Thing),
}

/// What a town sells and buys, each with the town most of it goes to or comes from.
struct TradeCard {
    rank: u32,
    of: usize,
    sells: Vec<(&'static str, (String, Thing))>,
    buys: Vec<(&'static str, (String, Thing))>,
}

/// What can be changed about a town.
struct TownCard {
    /// In the number field.
    people: u32,
    now: u32,
    /// The user has placed, moved, sized or pinned it.
    by_hand: bool,
    /// The generator would have it too, there or nearby.
    generated: bool,
    /// The state it rules.
    rules: Option<String>,
    /// It lies in a state but rules none of its provinces.
    may_rule_province: bool,
    /// No religion began here.
    may_found: bool,
}

impl Card {
    /// A name typed but not entered yet.
    pub fn unsent(&self) -> Option<&str> {
        (self.typing != self.name).then_some(self.typing.as_str())
    }

    /// Notes that aren't stored yet.
    pub fn unsent_note(&self) -> Option<&str> {
        (self.note.trim() != self.stored_note).then_some(self.note.as_str())
    }

    pub fn keep_note(&mut self, text: String) {
        self.note = text;
    }

    pub fn keep_typing(&mut self, text: String) {
        self.typing = text;
    }
}

pub fn make(w: &World, thing: Thing) -> Option<Card> {
    let a = w.alive.as_ref()?;
    let n = a.name(thing.kind, thing.id)?;
    let mut card = Card { thing: Some(thing), typing: n.text.clone(), name: n.text.clone(), by_hand: by_hand(w, thing.kind, thing.id), ..Card::default() };
    card.stored_note = note(w, thing.kind, thing.id).into();
    card.note = card.stored_note.clone();
    let mut meaning = String::new();
    if !n.say.is_empty() {
        meaning = format!("“{}”", n.say);
    }
    if let Some(g) = &n.gloss {
        meaning += &format!(" · {g}");
    }
    if !meaning.is_empty() {
        card.lines.push(meaning);
    }
    match thing.kind {
        Kind::Settlement => town(w, a, thing.id, &mut card)?,
        Kind::State => state(w, a, thing.id, &mut card)?,
        Kind::Region => province(a, thing.id, &mut card)?,
        Kind::People => culture(w, a, thing.id, &mut card)?,
        Kind::Landmark => landmark(w, a, thing.id, &mut card)?,
        Kind::Religion => religion(a, thing.id, &mut card)?,
        _ => super::nature::describe(a, thing, w.params.tectonics.radius_m / 1000.0, &mut card)?,
    }
    Some(card)
}

pub fn link(a: &Alive, kind: Kind, id: u32) -> (String, Thing) {
    let name = match kind {
        Kind::Religion => a.religions.iter().find(|r| r.id.0 == id).map_or(String::new(), |r| a.religion_title(r)),
        _ => a.name(kind, id).map_or(String::new(), |n| n.text.clone()),
    };
    (name, Thing { kind, id })
}

/// "Known for wine and salt". What the towns in an area sell, the most common first.
fn known_for(a: &Alive, inside: impl Fn(&Settlement) -> bool) -> Option<String> {
    let mut much: Vec<(Good, f64)> = Good::ALL.iter().map(|&g| (g, 0.0)).collect();
    // `markets` are in the order of the towns. The first good of a town counts most.
    for (t, m) in a.society.settlements.iter().zip(&a.trade.markets).filter(|(t, _)| inside(t)) {
        for (k, d) in m.sells.iter().enumerate() {
            much[d.good as usize].1 += (t.population as f64).sqrt() / (k + 1) as f64;
        }
    }
    much.sort_by(|p, q| q.1.total_cmp(&p.1)); // stable: the same every time
    let words: Vec<&str> = much.iter().filter(|m| m.1 > 0.0).take(3).map(|m| m.0.word()).collect();
    (!words.is_empty()).then(|| format!("Known for {}", listed(&words)))
}

fn town(w: &World, a: &Alive, id: u32, card: &mut Card) -> Option<()> {
    let t = a.society.settlements.iter().find(|t| t.id.0 == id)?;
    let class = match t.class {
        SettlementClass::SmallTown => "Small town",
        SettlementClass::Town => "Town",
        SettlementClass::City => "City",
        SettlementClass::GreatCity => "Great city",
    };
    card.lines.push(class.into());
    let edit = w.params.alive.edits.town(w.params.tectonics.seed, id);
    let rules = a.realms.states.iter().any(|s| s.id.0 == id).then(|| link(a, Kind::State, id).0);
    let province = a.province_at(t.id.cell_centre()).filter(|p| a.shares_state(p.id.0));
    let may_rule_province = a.state_at(t.id.cell_centre()).is_some() && a.realms.provinces.iter().all(|p| p.id.0 != id); // also for the seat of the state
    card.town = Some(TownCard { may_found: false, may_rule_province, people: t.population, now: t.population, by_hand: edit.is_some(), generated: edit.is_none_or(|e| e.instead_of.is_some()), rules });
    let site = match t.site {
        Site::Inland => "Among its fields",
        Site::Riverside => "On a river",
        Site::Confluence => "Where two rivers meet",
        Site::LakeShore => "On a lake",
        Site::LakeOutlet => "Where a river leaves a lake",
        Site::Coast => "On the open coast",
        Site::Harbour => "In a sheltered bay",
        Site::RiverMouth => "At a river mouth",
    };
    let port = match t.port.map(|p| p.kind) {
        Some(PortKind::Sea) => ", sea port",
        Some(PortKind::Lake) => ", lake port",
        Some(PortKind::River) => ", river port",
        None => "",
    };
    card.lines.push(format!("{site}{port}"));
    card.lines.push(format!("{:.0} m · {}", t.elevation_m.max(0.0), climate_words(t.koppen)));
    if let Some((_, g)) = a.garrison(id) {
        card.lines.push(format!("Garrison of {} men: {}", thousands(g.men as f64), a.garrison_words(g.reason)));
    }
    if a.realms.states.iter().any(|s| s.id.0 == id) {
        let crownland = province.filter(|p| p.id.0 == id).map(|p| link(a, Kind::Region, p.id.0));
        card.links.push(("Seat of", [Some(link(a, Kind::State, id)), crownland].into_iter().flatten().collect()));
    } else if let Some(s) = a.state_at(t.id.cell_centre()) {
        card.links.push(("In", vec![link(a, Kind::State, s.id.0)]));
    } else {
        card.lines.push("Belongs to no state".into());
    }
    if let Some(p) = province.filter(|p| p.id.0 != id || !a.realms.states.iter().any(|s| s.id.0 == id)) {
        card.links.push((if p.id.0 == id { "Seat of" } else { "Province" }, vec![link(a, Kind::Region, p.id.0)]));
    }
    if let Some(c) = a.realms.cultures.get(a.realms.culture.nearest(t.id.cell_centre()) as usize) {
        card.links.push(("Culture", vec![link(a, Kind::People, c.id.0)]));
    }
    if let Some(r) = a.religion_at(t.id.cell_centre()) {
        card.links.push(("Religion", vec![link(a, Kind::Religion, r.id.0)]));
    }
    if let Some(m) = a.market(id) {
        let deals = |deals: &[Deal]| -> Vec<(&'static str, (String, Thing))> { deals.iter().map(|d| (d.good.word(), link(a, Kind::Settlement, d.with))).collect() };
        card.trade = Some(TradeCard { rank: m.rank, of: a.trade.markets.len(), sells: deals(&m.sells), buys: deals(&m.buys) });
    }
    if let Some(t) = &mut card.town {
        t.may_found = a.religions.iter().all(|r| r.id.city() != Some(id));
    }
    card.trips = trips(a, id);
    Some(())
}

fn state(w: &World, a: &Alive, id: u32, card: &mut Card) -> Option<()> {
    let r = &a.realms;
    let at = r.states.iter().position(|s| s.id.0 == id)?;
    let s = &r.states[at];
    card.lines.push(format!("{} people · {} km²", thousands(s.people), thousands(s.land_km2)));
    card.links.push(("Seat", vec![link(a, Kind::Settlement, id)]));
    if let Some(c) = r.cultures.get(s.culture as usize) {
        card.links.push(("Culture", vec![link(a, Kind::People, c.id.0)]));
    }
    if let Some(f) = main_religion(a, |t| r.state.nearest(t.id.cell_centre()) as usize == at) {
        card.links.push(("Religion", vec![f]));
    }
    if let Some(o) = s.overlord.and_then(|o| r.states.get(o as usize)) {
        card.links.push(("Vassal of", vec![link(a, Kind::State, o.id.0)]));
    }
    let vassals: Vec<_> = r.states.iter().filter(|v| v.overlord == Some(at as u16)).map(|v| link(a, Kind::State, v.id.0)).collect();
    card.links.push(("Overlord of", vassals));
    if a.provinces_of(at).len() > 1 {
        card.links.push(("Provinces", a.provinces_of(at).iter().map(|p| link(a, Kind::Region, p.id.0)).collect()));
    }
    let row = |(other, r): (StateId, &Relation)| {
        let reasons: Vec<String> = r.reasons.iter().map(|x| a.reason_words(x)).collect();
        let why = if reasons.is_empty() { "Nothing speaks for or against it.".into() } else { reasons.join("\n") };
        RelationRow { stance: r.stance, by_hand: r.by_hand, why, with: link(a, Kind::State, other.0) }
    };
    card.arms = super::arms::card(a, StateId(id));
    card.army = super::armies::card(w, a, StateId(id));
    card.relations = a.relations_of(StateId(id)).into_iter().map(row).collect();
    let mut beside: Vec<u16> = Vec::new();
    for b in r.state_borders.lines.iter().filter(|b| b.kind == BorderKind::Land) {
        let other = if b.left as usize == at { b.right } else if b.right as usize == at { b.left } else { continue };
        if other != NOBODY && !beside.contains(&other) {
            beside.push(other);
        }
    }
    beside.sort_unstable();
    card.lines.extend(known_for(a, |t| r.state.nearest(t.id.cell_centre()) as usize == at));
    // Those with a relation have a line of their own. Overlord and vassals are above.
    beside.retain(|_| a.relations.is_empty());
    card.links.push(("Neighbors", beside.iter().map(|&b| link(a, Kind::State, r.states[b as usize].id.0)).collect()));
    Some(())
}

/// The one that most people of these towns follow.
fn main_religion(a: &Alive, inside: impl Fn(&Settlement) -> bool) -> Option<(String, Thing)> {
    let mut follow = vec![0u64; a.religions.len()];
    for t in a.society.settlements.iter().filter(|t| inside(t)) {
        if let Some(n) = follow.get_mut(a.religion.nearest(t.id.cell_centre()) as usize) {
            *n += t.population as u64;
        }
    }
    let most = (0..follow.len()).filter(|&k| follow[k] > 0).max_by_key(|&k| (follow[k], std::cmp::Reverse(k)))?;
    Some(link(a, Kind::Religion, a.religions[most].id.0))
}

fn religion(a: &Alive, id: u32, card: &mut Card) -> Option<()> {
    let at = a.religions.iter().position(|r| r.id.0 == id)?;
    let r = &a.religions[at];
    card.lines.insert(0, a.religion_title(r));
    card.lines.push(r.belief.words().into());
    if let Some(c) = a.realms.cultures.iter().find(|c| c.id.0 == r.culture) {
        card.lines.push(format!("Most sacred: {}", sacred(c.way)));
        card.links.push((if r.id.city().is_some() { "Began among the" } else { "Of the" }, vec![link(a, Kind::People, c.id.0)]));
    }
    card.lines.push(format!("{} people · {} km²", thousands(r.people), thousands(r.land_km2)));
    if let Some(city) = r.id.city() {
        card.links.push(("Founded in", vec![link(a, Kind::Settlement, city)]));
        card.ends_religion = Some(city);
    }
    let of = |k: usize| link(a, Kind::Religion, a.religions[k].id.0);
    card.links.push((if r.id.city().is_some() { "Split from" } else { "Grew out of" }, r.parent.map(|p| of(p as usize)).into_iter().collect()));
    card.links.push(("Later split off", (0..a.religions.len()).filter(|&k| a.religions[k].parent == Some(at as u16)).map(of).collect()));
    let mut states: Vec<&rg_pipeline::alive::rg_realms::State> = a.realms.states.iter().filter(|s| a.religion_at(SettlementId(s.id.0).cell_centre()).is_some_and(|q| q.id == r.id)).collect();
    states.sort_by(|p, q| q.people.total_cmp(&p.people));
    card.links.push(("Followed in the capitals of", states.iter().map(|s| link(a, Kind::State, s.id.0)).collect()));
    Some(())
}

fn landmark(w: &World, a: &Alive, key: u32, card: &mut Card) -> Option<()> {
    let l = a.landmark(key)?;
    card.lines.push(if l.by_hand { "You put it here.".into() } else { l.why.clone() });
    let height = w.tectonics.height_m.sample(l.at);
    if height > 0.0 {
        card.lines.push(format!("About {} m above the sea", thousands(height as f64)));
    }
    match l.after {
        Some(NamedAfter::Town(id)) => card.links.push((if l.kind == LandmarkKind::Lighthouse { "Shows the way to" } else { "Near" }, vec![link(a, Kind::Settlement, id)])),
        Some(NamedAfter::River(id)) => card.links.push(("On the river", vec![link(a, Kind::River, id)])),
        None => {}
    }
    let cell = SettlementId(l.cell).cell_centre();
    if let Some(s) = a.state_at(cell) {
        card.links.push(("In", vec![link(a, Kind::State, s.id.0)]));
    }
    Some(())
}

fn province(a: &Alive, id: u32, card: &mut Card) -> Option<()> {
    let r = &a.realms;
    let p = r.provinces.iter().find(|p| p.id.0 == id)?;
    let what = match p.kind {
        ProvinceKind::Crownland => "The land around the state's seat",
        ProvinceKind::Plain => "A province",
        ProvinceKind::March => "A border province",
        ProvinceKind::Island => "Islands",
    };
    card.lines.push(what.into());
    card.lines.push(format!("{} people · {} km²", thousands(p.people), thousands(p.land_km2)));
    card.links.push(("In", vec![link(a, Kind::State, r.states[p.state as usize].id.0)]));
    card.links.push(("Seat", vec![link(a, Kind::Settlement, id)]));
    let mut towns: Vec<_> = a.society.settlements.iter().filter(|t| t.id.0 != id && a.province_at(t.id.cell_centre()).is_some_and(|q| q.id == p.id)).collect();
    towns.sort_by_key(|t| t.rank);
    card.links.push(("Towns", towns.iter().map(|t| link(a, Kind::Settlement, t.id.0)).collect()));
    Some(())
}

fn culture(w: &World, a: &Alive, id: u32, card: &mut Card) -> Option<()> {
    let r = &a.realms;
    let at = r.cultures.iter().position(|c| c.id.0 == id)?;
    let c = &r.cultures[at];
    let way = match c.way {
        WayOfLife::Farmers => "Farmers",
        WayOfLife::RiverPeople => "People of the rivers",
        WayOfLife::Seafarers => "Seafarers",
        WayOfLife::Highlanders => "Highlanders",
        WayOfLife::Nomads => "Nomads",
        WayOfLife::Woodlanders => "Woodlanders",
    };
    card.lines.push(way.into());
    card.lines.push(format!("{} people · {} km²", thousands(c.people), thousands(c.land_km2)));
    if let Some(p) = c.parent {
        let how = match p.kinship {
            Kinship::Dialect => "Close kin of",
            Kinship::Sister => "Sister of",
            Kinship::Cousin => "Cousin of",
        };
        card.links.push((how, vec![link(a, Kind::People, r.cultures[p.culture as usize].id.0)]));
    }
    let states: Vec<_> = r.states.iter().filter(|s| s.culture as usize == at).map(|s| link(a, Kind::State, s.id.0)).collect();
    card.links.push(("States", states));
    let word = match &a.tongues[at] {
        Tongue::Own { preset } => preset.clone(),
        Tongue::Daughter { .. } => "Like its kin".into(),
    };
    card.sound = Some((word, sound_by_hand(w, id)));
    Some(())
}

/// Each with a menu to change it. Returns the state that was clicked.
fn relations(app: &mut RealmApp, ui: &mut egui::Ui, id: u32, rows: &[RelationRow]) -> Option<Thing> {
    let mut to = None;
    for r in rows {
        ui.horizontal(|ui| {
            let mut set = |stance| app.push(Command::SetRelation { states: [id, r.with.1.id], stance });
            let word = egui::RichText::new(r.stance.word()).color(super::people::stance_ink(r.stance));
            let menu = ui.menu_button(word, |ui| {
                for s in Stance::ALL {
                    if ui.selectable_label(r.by_hand && s == r.stance, s.word()).clicked() {
                        set(Some(s));
                        ui.close();
                    }
                }
                if r.by_hand && ui.button("As worked out").clicked() {
                    set(None);
                    ui.close();
                }
            });
            let why = if r.by_hand { format!("You set this. Otherwise it would come from:\n{}", r.why) } else { r.why.clone() };
            menu.response.on_hover_text(why);
            if ui.link(&r.with.0).clicked() {
                to = Some(r.with.1);
            }
        });
    }
    to
}

/// Where a thing is, and what the view should show around it, km. Its size orders things of a kind.
pub fn place_of(a: &Alive, thing: Thing) -> Option<(glam::DVec3, f64)> {
    let r = &a.realms;
    let across = |land_km2: f64| (land_km2.sqrt() * 2.2).clamp(500.0, 9000.0);
    match thing.kind {
        Kind::Settlement => a.society.settlements.iter().find(|t| t.id.0 == thing.id).map(|t| (t.dir, 250.0 + (t.population as f64).sqrt() * 0.4)),
        Kind::State => r.states.iter().find(|s| s.id.0 == thing.id).map(|s| (s.seat, across(s.land_km2))),
        Kind::People => r.cultures.iter().find(|c| c.id.0 == thing.id).map(|c| (c.hearth, across(c.land_km2))),
        Kind::Region => r.provinces.iter().find(|p| p.id.0 == thing.id).map(|p| (p.seat, across(p.land_km2))),
        Kind::Landmark => a.landmark(thing.id).map(|l| (l.at, 200.0)),
        Kind::Religion => a.religions.iter().find(|r| r.id.0 == thing.id).map(|r| (r.at, across(r.land_km2))),
        _ => a.nature.iter().find(|p| p.what.kind() == thing.kind && p.id == thing.id).map(|p| (p.at, (p.room_km * 3.5).clamp(300.0, 12_000.0))),
    }
}

/// Turn the view to a thing and select it. The distance stays as it is.
fn go(app: &mut RealmApp, thing: Thing) {
    app.push(Command::Select(Some(thing)));
    let at = app.world.as_ref().and_then(|w| place_of(w.alive.as_ref()?, thing));
    if let Some((d, _)) = at {
        app.fly_to(d, 0.0);
    }
}

/// What doesn't fit into this height scrolls.
fn scrolling(ui: &mut egui::Ui, height: f32, add: impl FnOnce(&mut egui::Ui)) {
    ui.set_max_height(height); // or the height the window had at first would be the limit for good
    ui.spacing_mut().scroll.floating_allocated_width = 10.0; // beside the text, not on it
    egui::ScrollArea::vertical().max_height(height).show(ui, add);
}

/// The card, at the right edge of the view.
pub fn show(app: &mut RealmApp, ui: &egui::Ui, view: egui::Rect) {
    let Some(thing) = app.people.selected.filter(|_| app.people.shown) else { return };
    let Some(mut card) = app.people.card.take() else { return };
    let width = 250.0;
    let place = egui::pos2((view.right() - width - 30.0).max(view.left() + 8.0), view.top() + 10.0);
    let height = (view.height() - 90.0).max(200.0); // a long card scrolls
    let (mut close, mut to) = (false, None);
    egui::Window::new("people-card").title_bar(false).resizable(false).fixed_pos(place).constrain_to(view).show(ui.ctx(), |ui| scrolling(ui, height, |ui| {
        ui.set_width(width);
        ui.horizontal(|ui| {
            let what = match thing.kind {
                Kind::Settlement => "Town",
                Kind::State => "State",
                Kind::Region => "Province",
                Kind::People => "Culture",
                Kind::Religion => "Religion",
                Kind::Landmark => rg_pipeline::alive::landmarks::of_key(thing.id).map_or("", |k| k.0.word()),
                _ => super::nature::word(app.world.as_ref().and_then(|w| w.alive.as_ref()), thing),
            };
            theme::section(ui, what);
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| close = ui.small_button("×").on_hover_text("Close (Esc)").clicked());
        });
        if crate::people_edits::catching_up(app) && !app.generating() {
            ui.label(egui::RichText::new("Working out your last change…").small().color(theme::MUTED));
            ui.disable();
        }
        let field = ui.add(egui::TextEdit::singleline(&mut card.typing).desired_width(f32::INFINITY).font(egui::TextStyle::Heading));
        if ui.input(|i| i.key_pressed(egui::Key::Escape)) {
            card.typing = card.name.clone();
        }
        if field.lost_focus() && card.typing != card.name {
            app.push(Command::Rename { thing, text: card.typing.clone() });
        }
        field.on_hover_text("Type a name and press Enter. Empty: back to a generated one.");
        ui.horizontal(|ui| {
            if ui.button("New name").on_hover_text("Another idea in the same language").clicked() {
                app.push(Command::NewName(thing));
            }
            if card.by_hand {
                let tip = "You gave this name; it stays when the world is made again. Click to go back to a generated one.";
                if ui.button("Use generated").on_hover_text(tip).clicked() {
                    app.push(Command::Rename { thing, text: String::new() });
                }
            }
        });
        ui.add_space(4.0);
        if let Some(arms) = &card.arms {
            super::arms::show(app, ui, thing.id, arms);
        }
        for l in &card.lines {
            ui.label(l);
        }
        if thing.kind == Kind::Settlement {
            app.typhoons.wanted = true;
            if let Some(words) = app.typhoons.found().and_then(|t| t.near(SettlementId(thing.id).cell_centre()).words()) {
                ui.label(words);
            }
        }
        for (word, things) in card.links.iter().filter(|(_, t)| !t.is_empty()) {
            ui.horizontal_wrapped(|ui| {
                ui.weak(*word);
                ui.add_space(6.0);
                ui.spacing_mut().item_spacing.x = 0.0;
                const MOST: usize = 12;
                for (i, (name, t)) in things.iter().take(MOST).enumerate() {
                    if i > 0 {
                        ui.weak(", ");
                    }
                    if ui.link(name).clicked() {
                        to = Some(*t);
                    }
                }
                if things.len() > MOST {
                    ui.weak(format!(" and {} more", things.len() - MOST));
                }
            });
        }
        if !card.relations.is_empty() {
            ui.add_space(4.0);
            to = relations(app, ui, thing.id, &card.relations).or(to);
        }
        if let Some(army) = &mut card.army {
            super::armies::show(app, ui, thing.id, army);
        }
        if let Some((word, chosen)) = &card.sound {
            ui.horizontal(|ui| {
                ui.weak("Sounds");
                let mut pick = None;
                egui::ComboBox::from_id_salt("sound").selected_text(word).show_ui(ui, |ui| {
                    if ui.selectable_label(!chosen, "As generated").clicked() {
                        pick = Some(None);
                    }
                    for p in Preset::ALL {
                        if ui.selectable_label(*chosen && p.name() == word, p.name()).on_hover_text(p.sound()).clicked() {
                            pick = Some(Some(p.name()));
                        }
                    }
                });
                if let Some(sound) = pick {
                    app.push(Command::SetSound { culture: thing.id, sound });
                }
            });
            ui.label(egui::RichText::new("A new sound renames everything in this language and its daughters, except names you gave.").small().color(theme::MUTED));
        }
        ui.add_space(4.0);
        let r = ui.add(egui::TextEdit::multiline(&mut card.note).desired_rows(1).desired_width(f32::INFINITY).hint_text("Your notes about it"));
        if r.lost_focus() && card.unsent_note().is_some() {
            app.push(Command::WriteNote { thing, text: card.note.clone() });
        }
        if thing.kind == Kind::Landmark {
            ui.horizontal(|ui| {
                if ui.button("Move").on_hover_text("Click a new place for it. It keeps its name and your notes.").clicked()
                    && let Some((kind, ..)) = rg_pipeline::alive::landmarks::of_key(thing.id)
                {
                    app.push(Command::TakeTool(Some(Tool::Landmark { kind, moving: Some(thing.id) })));
                }
                if ui.button("Remove").on_hover_text("Undo with ⌘Z.").clicked() {
                    app.push(Command::EditLandmark(LandmarkEdit::Remove(thing.id)));
                }
            });
        }
        if let Some(t) = &mut card.town {
            town_buttons(app, ui, thing.id, t);
            buildings(app, ui, thing.id, false);
        }
        let paint = |app: &mut RealmApp, layer| {
            app.push(Command::TakeTool(Some(Tool::Paint { thing, to: PaintTo::Thing })));
            // The borders that change should be the ones on the map.
            if app.layer != layer && (layer != Layer::States || app.layer.is_people()) {
                app.push(Command::SetLayer(layer));
            }
        };
        let scope = match thing.kind {
            Kind::Settlement => Some((Scope::Around { town: thing.id, km: 300.0 }, "all towns within 300 km of here")),
            Kind::State => Some((Scope::State(thing.id), "all towns of this state")),
            _ => None,
        };
        if let Some((scope, which)) = scope {
            let tip = format!("Writes a file for stories: {which}, with travel times, directions, climate and rivers. Made to be read by a language model. It goes to the export folder.");
            ui.horizontal(|ui| {
                if ui.button("Write gazetteer").on_hover_text(tip).clicked() {
                    app.push(Command::ExportGazetteer(scope));
                }
                if thing.kind == Kind::Settlement && !cfg!(target_arch = "wasm32") {
                    let tip = "The town in 3D as one .glb file, in real meters: ground, water, houses, walls and trees each as an object of its own. Blender opens it with File > Import > glTF 2.0. Zoom in on the town first: then it stands on the fine ground with its real hills. It goes to the export folder.";
                    if ui.add_enabled(!app.exporting(), egui::Button::new("Save for Blender")).on_hover_text(tip).clicked() {
                        app.push(Command::ExportTown(thing.id));
                    }
                }
                let turn = egui::DragValue::new(&mut app.people.north_deg).range(-180.0..=180.0).speed(1.0).max_decimals(0).prefix("north at ").suffix("°");
                ui.add(turn).on_hover_text("For a story whose map is turned: directions in the file count from here, clockwise from true north.");
            });
        }
        if thing.kind == Kind::State {
            buildings(app, ui, thing.id, true);
            ui.horizontal(|ui| {
                if ui.button("Paint land").on_hover_text("Give it land with a brush, or take land from it").clicked() {
                    paint(app, Layer::States);
                }
                if ui.button("Claim land").on_hover_text("Draw around an area. Weaker than paint; where claims of two states overlap, the closer town decides.").clicked() {
                    app.push(Command::TakeTool(Some(Tool::Claim { state: thing.id })));
                }
                if ui.button("Dissolve").on_hover_text("The state ends, its towns stay. Neighbors take the land they can reach.").clicked() {
                    app.push(Command::EditPeople(PeopleEdit::State { id: thing.id, exists: false }));
                }
            });
        } else if thing.kind == Kind::Region {
            ui.horizontal(|ui| {
                if ui.button("Paint land").on_hover_text("Move its borders with a brush, inside its state").clicked() {
                    paint(app, Layer::States);
                }
                if ui.button("Dissolve").on_hover_text("Its neighbors in the state take the land. Its towns stay.").clicked() {
                    app.push(Command::EditPeople(PeopleEdit::Province { id: thing.id, exists: false }));
                }
            });
        } else if thing.kind == Kind::Religion {
            ui.horizontal(|ui| {
                if ui.button("Paint land").on_hover_text("Say where people follow it").clicked() {
                    paint(app, Layer::Religions);
                }
                if let Some(id) = card.ends_religion && ui.button("End it").on_hover_text("It was never founded. Others spread over its land, or the old ways stay. Undo with ⌘Z.").clicked() {
                    app.push(Command::EditPeople(PeopleEdit::Religion { id, exists: false }));
                }
            });
        } else if thing.kind == Kind::People && ui.button("Paint land").on_hover_text("Say where this culture lives. Towns there get names in its language, except those you named.").clicked() {
            paint(app, Layer::Cultures);
        }
        // Long, so at the end.
        if let Some(t) = &card.trade {
            ui.add_space(2.0);
            ui.weak(if t.rank <= 100 { format!("Trade: no. {} of the world's {} towns", t.rank, thousands(t.of as f64)) } else { "Trade".to_string() });
            for (word, deals) in [("Sells", &t.sells), ("Buys", &t.buys)].into_iter().filter(|d| !d.1.is_empty()) {
                ui.horizontal_wrapped(|ui| {
                    ui.weak(word);
                    for (k, (good, (name, with))) in deals.iter().enumerate() {
                        ui.label(*good);
                        ui.weak(if word == "Sells" { "to" } else { "from" });
                        let comma = if k + 1 < deals.len() { "," } else { "" };
                        if ui.link(format!("{name}{comma}")).clicked() {
                            to = Some(*with);
                        }
                    }
                });
            }
        }
        for (word, trips) in ["On the road", "By water"].into_iter().zip(&card.trips).filter(|t| !t.1.is_empty()) {
            ui.add_space(2.0);
            ui.weak(word);
            for t in trips {
                let row = ui.horizontal(|ui| {
                    let name = ui.link(&t.to.0);
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| ui.label(egui::RichText::new(&t.text).small()));
                    name
                });
                if row.inner.clicked() {
                    to = Some(t.to.1);
                }
                // The way lights up on the map.
                if row.response.on_hover_text(&t.tip).contains_pointer() {
                    app.people.journey = t.legs.clone();
                    ui.ctx().request_repaint();
                }
            }
        }
    }));
    app.people.card = Some(card);
    if let Some(t) = to {
        go(app, t);
    } else if close {
        app.push(Command::Select(None));
    }
}

/// 102287 → "102,287".
pub fn grouped(n: u64) -> String {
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

/// How the houses look in 3D: of this town, or of the whole state it rules.
fn buildings(app: &mut RealmApp, ui: &mut egui::Ui, town: u32, state: bool) {
    use rg_scenery::{Style, town::usual_share};
    let Some(w) = &app.world else { return };
    let Some(a) = &w.alive else { return };
    let t = &w.params.tectonics;
    let chosen = w.params.alive.edits.buildings_now(t.seed, &a.society, t.radius_m);
    let found = chosen.iter().find(|h| (h.town, h.state) == (town, state));
    let now = found.map(|h| h.style);
    let share = found.map_or(0.5, |h| h.share);
    let word = |s: Option<Style>| match s {
        None if state => "Like its peoples",
        None => "Like its state or people",
        Some(Style::Gabled) => "Steep red gables",
        Some(Style::Hipped) => "Low tiled roofs",
        Some(Style::Flat) => "Flat roofs of clay",
        Some(Style::Huts) => "Round huts",
        Some(Style::Longhouses) => "Longhouses",
        Some(Style::TreeCity) => "Tree city",
        Some(Style::Modern) => "Modern city",
        Some(Style::Future) => "City of the future",
    };
    let mut pick = now;
    ui.horizontal(|ui| {
        let tip = if state { "How all its towns and villages build. A town with a choice of its own keeps that." } else { "How this town builds." };
        ui.label("Houses").on_hover_text(format!("{tip} You see it in 3D when you zoom in to a few kilometers."));
        egui::ComboBox::from_id_salt("houses").height(330.0).selected_text(word(now)).show_ui(ui, |ui| {
            for s in [None, Some(Style::Gabled), Some(Style::Hipped), Some(Style::Flat), Some(Style::Huts), Some(Style::Longhouses), Some(Style::TreeCity), Some(Style::Modern), Some(Style::Future)] {
                ui.selectable_value(&mut pick, s, word(s));
            }
        });
    });
    if pick != now {
        app.push(Command::SetBuildings { town, state, look: pick.map(|s| (s, usual_share(s))) });
    }
    let slide = now.and_then(|style| match style {
        Style::TreeCity => Some((style, Slide::new("Homes in trees", 0.0..=100.0).ends("houses", "giant trees").tip("How many people live in giant trees. The others have houses on the ground between them."))),
        Style::Modern | Style::Future => Some((style, Slide::new("High-rise", 0.0..=100.0).ends("low houses", "towers").tip("How much of the town is towers. Small towns stay low."))),
        _ => None,
    });
    if let Some((style, slide)) = slide {
        // Kept here while it is dragged: each change of the world builds the town again.
        let place = ui.scope_id().with(("share of homes", town, state));
        let mut percent = ui.data(|d| d.get_temp(place)).unwrap_or(100.0 * share);
        let change = slide.suffix(" %").show(ui, &mut percent);
        if change.changed {
            ui.data_mut(|d| d.insert_temp(place, percent));
        }
        if change.done {
            ui.data_mut(|d| d.remove::<f64>(place));
            app.push(Command::SetBuildings { town, state, look: Some((style, percent / 100.0)) });
        }
    }
}

fn town_buttons(app: &mut RealmApp, ui: &mut egui::Ui, id: u32, t: &mut TownCard) {
    let edit = |app: &mut RealmApp, e| app.push(Command::EditPeople(e));
    ui.horizontal(|ui| {
        let field = ui.add(egui::DragValue::new(&mut t.people).range(100..=50_000_000).speed(t.now as f64 * 0.01).update_while_editing(false).suffix(" people").custom_formatter(|n, _| grouped(n as u64)).custom_parser(|t| t.replace([',', ' '], "").trim_end_matches("people").parse().ok()));
        let field = field.on_hover_text("Drag, or click and type. A larger seat makes a stronger state.");
        if (field.drag_stopped() || field.changed() && !field.dragged()) && t.people != t.now {
            t.now = t.people;
            edit(app, PeopleEdit::Population { id, people: t.people });
        }
    });
    ui.horizontal(|ui| {
        if ui.button("Move").on_hover_text("Click a new place for it. It keeps its name, and a seat takes its state along.").clicked() {
            app.push(Command::TakeTool(Some(Tool::Town { moving: Some(id) })));
        }
        if !t.by_hand && ui.button("Keep").on_hover_text("It stays here with this many people, whatever you do to the settings. If the terrain changes, it stays as long as there is land.").clicked() {
            edit(app, PeopleEdit::KeepTown(id));
        }
        if t.by_hand && t.generated && ui.button("Let go").on_hover_text("You changed this town. Click to give it back to the generator: its old place and size.").clicked() {
            edit(app, PeopleEdit::ReleaseTown(id));
        }
        let mut tip = t.rules.as_ref().map_or("The town is gone.".to_string(), |s| format!("The town is gone, and {s} with it: this is its seat."));
        if !t.may_found {
            tip += " So is the religion that began here.";
        }
        if ui.button("Remove").on_hover_text(tip + " Undo with ⌘Z.").clicked() {
            edit(app, PeopleEdit::RemoveTown(id));
        }
    });
    ui.horizontal_wrapped(|ui| {
        if t.rules.is_none() && ui.button("Found a state here").on_hover_text("This town becomes the seat of a new state. A small town between strong neighbors gets little land: give it more people, or claim land for the state.").clicked() {
            edit(app, PeopleEdit::State { id, exists: true });
        }
        if t.may_rule_province && ui.button("Make it a province").on_hover_text("This town becomes the seat of a province of its own, inside the state.").clicked() {
            edit(app, PeopleEdit::Province { id, exists: true });
        }
        if t.may_found && ui.button("Found a religion here").on_hover_text("It spreads from here along the roads and sea routes. See the layer Religions.").clicked() {
            edit(app, PeopleEdit::Religion { id, exists: true });
        }
        if ui.button("Road to…").on_hover_text("Build a road from here: click the other town.").clicked() {
            app.push(Command::TakeTool(Some(Tool::Road { class: RoadClass::Side, from: Some(id) })));
        }
    });
}

/// The Peoples section of the sidebar.
pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    if let Some(a) = app.world.as_ref().and_then(|w| w.alive.as_ref()) {
        let text = format!(
            "{} people · {} towns · {} states · {} cultures",
            thousands(a.society.total_population),
            a.society.settlements.len(),
            a.realms.states.len(),
            a.realms.cultures.len()
        );
        ui.label(egui::RichText::new(text).small());
    }
    let mut changed = false;
    let working = app.people_job.is_some();
    ui.add_enabled_ui(!app.generating() && !working, |ui| {
        let p = &mut app.params.alive;
        ui.horizontal(|ui| {
            let word = |t: TechLevel| match t {
                TechLevel::EarlyFarming => "Early farming",
                TechLevel::Classical => "Classical",
                TechLevel::Medieval => "Medieval",
                TechLevel::EarlyModern => "Early modern",
                TechLevel::EarlyIndustrial => "Early industrial",
            };
            ui.label("Age").on_hover_text("How many people the land can feed, and how many of them live in towns.");
            egui::ComboBox::from_id_salt("tech").selected_text(word(p.settle.tech)).show_ui(ui, |ui| {
                for t in [TechLevel::EarlyFarming, TechLevel::Classical, TechLevel::Medieval, TechLevel::EarlyModern, TechLevel::EarlyIndustrial] {
                    changed |= ui.selectable_value(&mut p.settle.tech, t, word(t)).changed();
                }
            });
        });
        let mut slide = |ui: &mut egui::Ui, s: Slide, v: &mut f64| changed |= s.show(ui, v).done;
        slide(ui, Slide::new("Towns", 0.0..=3.0).decimals(1).suffix(" ×").ends("only capitals", "many"), &mut p.settle.settlement_density);
        let mut n = p.realms.cultures.unwrap_or(0) as f64;
        slide(ui, Slide::new("Cultures", 0.0..=60.0).zero("as many as fit").tip("As many as fit: by how much good land there is."), &mut n);
        p.realms.cultures = (n > 0.0).then_some(n as _);
        slide(ui, Slide::new("Small states", 0.0..=4.0).decimals(1).suffix(" ×").ends("only large ones", "many").tip("How many small states there are beside each large one."), &mut p.realms.lesser_states);
        slide(ui, Slide::new("Reach of the states", 0.2..=3.0).decimals(1).suffix(" ×").logarithmic().ends("much wilderness", "all land held").tip("How far states hold land. Less leaves more land to nobody."), &mut p.realms.reach);
    });
    let (has_world, has_people) = (app.world.is_some(), app.world.as_ref().is_some_and(|w| w.alive.is_some()));
    if app.world.as_ref().is_some_and(|w| w.alive.is_none() && rg_pipeline::alive::can_populate(w)) {
        // Saved before its people were ready, or stopped.
        ui.label(egui::RichText::new(if working { "People are settling…" } else { "Nobody lives here yet." }).small().color(theme::MUTED));
        if !working && !app.generating() && ui.small_button("Settle people").clicked() {
            app.push(Command::UpdatePeople);
        }
        return;
    }
    if has_world && !has_people {
        let text = "Nobody lives here yet. Choose Normal or higher, with river erosion on, and generate: people settle along rivers, and Draft has none.";
        ui.label(egui::RichText::new(text).small().color(theme::MUTED));
        return;
    }
    if has_people {
        let seed = app.world.as_ref().map(|w| w.params.tectonics.seed);
        let edits = &app.params.alive.edits;
        let borders = edits.borders.iter().filter(|b| Some(b.seed) == seed).count();
        ui.horizontal_wrapped(|ui| {
            if ui.button("New town").on_hover_text("Then click where it should stand").clicked() {
                app.push(Command::TakeTool(Some(Tool::Town { moving: None })));
            }
            if ui.button("New landmark").on_hover_text("A castle, a ruin, a mine or anything else. Choose what at the top of the view, then click where it should be.").clicked() {
                app.push(Command::TakeTool(Some(Tool::Landmark { kind: LandmarkKind::Castle, moving: None })));
            }
            if ui.button("Roads").on_hover_text("Build a road between two towns, or take one away.").clicked() {
                app.push(Command::TakeTool(Some(Tool::Road { class: RoadClass::Side, from: None })));
            }
            let what = if borders == 1 { "Clear 1 border edit".into() } else { format!("Clear {borders} border edits") };
            if borders > 0 && ui.button(what).on_hover_text("Everything you painted and claimed in this world. Undo with ⌘Z.").clicked() {
                app.push(Command::EditPeople(PeopleEdit::ClearBorders));
            }
        });
    }
    let stale = app.world.as_ref().is_some_and(|w| w.params.alive != app.params.alive || w.alive.as_ref().is_some_and(|a| a.behind || a.is_incomplete()));
    if has_people && changed && stale {
        app.push(Command::UpdatePeople);
    } else if has_people && stale && !working && !app.generating() && !ui.input(|i| i.pointer.any_down()) {
        // On lines of its own, so that it wraps instead of widening the sidebar.
        let behind = app.world.as_ref().is_some_and(|w| w.alive.as_ref().is_some_and(|a| a.behind || a.is_incomplete()));
        let text = if behind { "Since these people were made, the climate, your edits or the app changed: borders, seas or rivers may be missing or off." } else { "The people don't follow the settings yet." };
        ui.label(egui::RichText::new(text).small());
        if ui.small_button("Update").clicked() {
            app.push(Command::UpdatePeople);
        }
    }
    let waiting = &app.people.waiting;
    if !waiting.is_empty() {
        let text = format!("Without a place now: {}. They come back with it.", waiting.join(", "));
        ui.label(egui::RichText::new(text).small().color(theme::MUTED)).on_hover_text("What you did to things that aren't in this version of the world.");
    }
}

#[cfg(test)]
mod tests {
    use super::grouped;

    #[test]
    fn numbers_have_commas() {
        assert_eq!([7u64, 100, 4500, 102_287, 1_000_000].map(grouped), ["7", "100", "4,500", "102,287", "1,000,000"]);
    }
}
