//! Find a place by its name, or by latitude and longitude, and go there.

use super::people_card::{grouped, place_of};
use super::{icons, theme};
use crate::app::RealmApp;
use crate::commands::Command;
use crate::people_edits::Thing;
use egui::{Key, Popup, PopupCloseBehavior, RichText, TextEdit};
use glam::DVec3;
use rg_pipeline::alive::rg_names::Kind;
use rg_pipeline::alive::{Alive, landmarks};

const MOST: usize = 12;

#[derive(Default)]
pub struct Search {
    pub text: String,
    /// The field should take the keyboard.
    pub focus: bool,
    chosen: usize,
    found: Vec<Hit>,
    /// What `found` is the answer to.
    asked: String,
}

struct Hit {
    name: String,
    what: String,
    at: DVec3,
    /// What the view should show around it, km.
    km: f64,
    thing: Option<Thing>,
}

/// Lower case, without accents where the generator knows the plain spelling.
fn matches(text: &str, plain: &str, wanted: &str) -> Option<u8> {
    [text, plain].into_iter().filter_map(|t| {
        let t = t.to_lowercase();
        let at = t.find(wanted)?;
        Some(match at {
            0 if t.len() == wanted.len() => 0,
            0 => 1,
            _ if t[..at].ends_with([' ', '-', '\'']) => 2,
            _ => 3,
        })
    }).min()
}

/// "12.5, -30", "12.5 N 30 W", "48° S, 7° E".
fn position(text: &str) -> Option<(f64, f64)> {
    let mut numbers = Vec::new();
    let clean = text.replace(['°', ','], " ").to_uppercase();
    let mut word = String::new();
    for c in clean.chars().chain([' ']) {
        if c.is_ascii_digit() || c == '.' || c == '-' {
            word.push(c);
            continue;
        }
        if !word.is_empty() {
            numbers.push(word.parse::<f64>().ok()?);
            word.clear();
        }
        match c {
            ' ' | 'N' | 'E' => {}
            'S' | 'W' => *numbers.last_mut()? *= -1.0,
            _ => return None,
        }
    }
    match numbers[..] {
        [lat, lon] if lat.abs() <= 90.0 && lon.abs() <= 360.0 => Some((lat, lon)),
        _ => None,
    }
}

fn find(a: &Alive, wanted: &str) -> Vec<Hit> {
    // How well it matches, then how big it is.
    let mut found: Vec<((u8, u64), Thing, &str)> = Vec::new();
    for n in &a.names {
        let Some(how) = matches(&n.name.text, &n.name.ascii, wanted) else { continue };
        let thing = Thing { kind: n.kind, id: n.id as u32 };
        let Some((_, size)) = place_of(a, thing) else { continue };
        found.push(((how, u64::MAX - (size * 1000.0) as u64), thing, &n.name.text));
    }
    found.sort_by_key(|f| f.0);
    found
        .into_iter()
        .take(MOST)
        .filter_map(|(_, thing, name)| {
            let (at, km) = place_of(a, thing)?;
            let state = || a.state_at(at).and_then(|s| a.name(Kind::State, s.id.0)).map_or(String::new(), |n| format!(" in {}", n.text));
            let what = match thing.kind {
                Kind::Settlement => {
                    let people = a.society.settlements.iter().find(|t| t.id.0 == thing.id).map_or(0, |t| t.population);
                    format!("Town{} · {} people", state(), grouped(people as u64))
                }
                Kind::State => "State".into(),
                Kind::Region => format!("Province{}", state()),
                Kind::People => "Culture".into(),
                Kind::Religion => "Religion".into(),
                Kind::Landmark => format!("{}{}", landmarks::of_key(thing.id).map_or("Landmark", |k| k.0.word()), state()),
                _ => super::nature::word(Some(a), thing).into(),
            };
            Some(Hit { name: name.to_string(), what, at, km, thing: Some(thing) })
        })
        .collect()
}

fn answer(app: &RealmApp, text: &str) -> Vec<Hit> {
    if let Some((lat, lon)) = position(text) {
        let name = format!("{:.2}°{} {:.2}°{}", lat.abs(), if lat < 0.0 { 'S' } else { 'N' }, lon.abs(), if lon < 0.0 { 'W' } else { 'E' });
        return vec![Hit { name, what: "Position".into(), at: rg_pipeline::layers::dir(lat.to_radians(), lon.to_radians()), km: 600.0, thing: None }];
    }
    app.world.as_ref().and_then(|w| w.alive.as_ref()).map_or(Vec::new(), |a| find(a, text))
}

pub fn field(app: &mut RealmApp, ui: &mut egui::Ui) {
    if app.world.is_none() {
        return;
    }
    let edit = TextEdit::singleline(&mut app.shell.search.text).hint_text(format!("{}  Find a place   /", icons::SEARCH)).desired_width(210.0).margin(egui::vec2(9.0, 5.0));
    let r = ui.add(edit);
    let wanted = app.shell.search.text.trim().to_lowercase();
    if wanted != app.shell.search.asked || r.gained_focus() {
        let found = if wanted.is_empty() { Vec::new() } else { answer(app, &wanted) };
        let s = &mut app.shell.search;
        (s.found, s.chosen, s.asked) = (found, 0, wanted.clone());
    }
    let s = &mut app.shell.search;
    if std::mem::take(&mut s.focus) {
        r.request_focus();
    }
    let typing = r.has_focus() || r.lost_focus();
    let (up, down, enter, esc) = ui.input(|i| (i.key_pressed(Key::ArrowUp), i.key_pressed(Key::ArrowDown), i.key_pressed(Key::Enter), i.key_pressed(Key::Escape)));
    if typing && down {
        s.chosen = (s.chosen + 1).min(s.found.len().saturating_sub(1));
    }
    if typing && up {
        s.chosen = s.chosen.saturating_sub(1);
    }
    let mut go = (r.lost_focus() && enter && !s.found.is_empty()).then_some(s.chosen);
    if r.lost_focus() && esc {
        s.text.clear();
    }
    let open = !wanted.is_empty() && (r.has_focus() || Popup::is_id_open(ui.ctx(), Popup::default_response_id(&r)));
    let list = Popup::from_response(&r).open(open).close_behavior(PopupCloseBehavior::IgnoreClicks).width(r.rect.width() + 90.0).show(|ui| {
        if s.found.is_empty() {
            ui.label(super::widgets::note("Nothing here is called that."));
        }
        for (k, h) in s.found.iter().enumerate() {
            let text = RichText::new(&h.name).font(theme::strong(13.5));
            let row = egui::Button::selectable(k == s.chosen, text).right_text(super::widgets::note(&h.what)).min_size(egui::vec2(ui.available_width(), 0.0));
            // On the press: the field loses the keyboard with it, and the list is gone before the release.
            if ui.add(row).is_pointer_button_down_on() {
                go = Some(k);
            }
        }
    });
    drop(list);
    if let Some(h) = go.and_then(|k| s.found.get(k)) {
        let (at, km, thing) = (h.at, h.km, h.thing);
        s.text.clear();
        if let Some(t) = thing {
            app.people.shown = true;
            app.push(Command::Select(Some(t)));
        }
        r.surrender_focus();
        app.fly_to(at, km);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positions_are_read_the_usual_ways() {
        assert_eq!(position("12.5, -30"), Some((12.5, -30.0)));
        assert_eq!(position("48° S, 7.5° E"), Some((-48.0, 7.5)));
        assert_eq!(position("12n 30w"), Some((12.0, -30.0)));
        assert_eq!(position("95, 10"), None);
        assert_eq!(position("Swen"), None);
        assert_eq!(position("7"), None);
    }

    #[test]
    fn the_start_of_a_name_comes_first() {
        assert_eq!(matches("Caláren", "Calaren", "calaren"), Some(0));
        assert_eq!(matches("Caláren", "Calaren", "cal"), Some(1));
        assert_eq!(matches("Nieu Caláren", "Nieu Calaren", "cal"), Some(2));
        assert_eq!(matches("Caláren", "Calaren", "ren"), Some(3));
        assert_eq!(matches("Caláren", "Calaren", "x"), None);
    }
}
