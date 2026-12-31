//! Which layer colours the planet: the menu, the months, other layers laid over the first one, and
//! winds and currents as lines.

use super::brush::Canvas;
use super::widgets::{Slide, glass, note};
use super::{icons, theme};
use crate::app::RealmApp;
use crate::climate_job::Causes;
use crate::commands::Command;
use egui::{Button, Color32, Rect, RichText};
use rg_pipeline::flow_lines::{self, FlowLine};
use rg_pipeline::layers::{MONTHS, When};
use rg_pipeline::typhoons::{STRENGTHS, stretches};
use rg_pipeline::Layer;
use rg_render::{OVERLAYS, OverlayKind};

const YEAR: When = When::Year;
const GROUPS: [(&str, &[Layer]); 4] = [
    ("Land", &[Layer::Satellite, Layer::Elevation, Layer::Plain, Layer::Rocks, Layer::Plates, Layer::Margins, Layer::HeightBands]),
    ("Climate", &[Layer::Koppen, Layer::Temperature(YEAR), Layer::Rain(YEAR), Layer::Snow(YEAR), Layer::Dryness, Layer::Wind(YEAR), Layer::Currents]),
    ("Plants", &[Layer::GrowingSeason, Layer::PlantGrowth, Layer::Food]),
    ("Peoples", &[Layer::States, Layer::Cultures, Layer::Religions]),
];

/// The layers on the keys 1 to 8.
pub const KEYS: [Layer; 8] = [Layer::Satellite, Layer::Elevation, Layer::Koppen, Layer::Temperature(YEAR), Layer::Rain(YEAR), Layer::States, Layer::Cultures, Layer::Religions];

/// A layer over the first one, and how strong it is.
#[derive(Clone, Copy, PartialEq)]
pub struct Over {
    pub layer: Layer,
    pub strength: f32,
}

impl Layers {
    /// `first`: the layer that colours the planet.
    pub fn shows_currents(&self, first: Layer) -> bool {
        self.currents || first == Layer::Currents || self.over.iter().any(|o| o.layer == Layer::Currents)
    }
}

#[derive(Default)]
pub struct Layers {
    pub when: When,
    /// From the bottom up; at most [`OVERLAYS`].
    pub over: Vec<Over>,
    pub winds: bool,
    pub currents: bool,
    pub lines: Lines,
}

/// The winds or the currents of a climate, once they were needed.
#[derive(Default)]
pub struct Lines {
    winds: Option<(Causes, When, Vec<FlowLine>)>,
    currents: Option<(Causes, Vec<FlowLine>)>,
}

/// Without "· year": the months have their own buttons.
pub fn name(l: Layer) -> &'static str {
    l.label().split(" · ").next().unwrap_or("")
}

fn same(a: Layer, b: Layer) -> bool {
    a.at(YEAR) == b.at(YEAR)
}

/// What the menu holds, in the bar over the view and at the top of the window. True if a layer was chosen.
pub fn choices(app: &mut RealmApp, ui: &mut egui::Ui) -> bool {
    let mut chosen = None;
    let mut look = None;
    for (n, (title, layers)) in GROUPS.into_iter().enumerate() {
        if n == 1 {
            theme::section(ui, "Drawn maps");
            crate::my_looks::load(app);
            for l in rg_pipeline::looks::Look::built_in().iter().chain(app.my_looks.all()) {
                let on = app.map_look.as_ref().is_some_and(|now| now.name == l.name);
                if ui.add(Button::selectable(on, &l.name).wrap_mode(egui::TextWrapMode::Extend)).clicked() {
                    look = Some(l.clone());
                }
            }
        }
        theme::section(ui, title);
        for &l in layers {
            let key = KEYS.iter().position(|k| *k == l).map_or(String::new(), |k| (k + 1).to_string());
            if ui.add(Button::selectable(app.map_look.is_none() && same(app.layer, l), name(l)).shortcut_text(key).wrap_mode(egui::TextWrapMode::Extend)).clicked() {
                chosen = Some(l);
            }
        }
    }
    let any = chosen.is_some() || look.is_some();
    if let Some(l) = look {
        app.push(Command::SetMapLook(Box::new(l)));
    }
    if let Some(l) = chosen {
        app.push(Command::SetLayer(l.at(app.layers.when)));
    }
    any
}

/// The same colors as now, for another month or with other layers over them.
fn again(app: &RealmApp) -> Command {
    match &app.map_look {
        Some(l) => Command::SetMapLook(Box::new(l.clone())),
        None => Command::SetLayer(app.layer.at(app.layers.when)),
    }
}

/// Under the bar: the year or a month, if anything shown has months.
pub fn months(app: &mut RealmApp, ui: &mut egui::Ui) {
    let over = app.layers.over.iter().any(|o| o.layer.when().is_some());
    let clouds = app.clouds.on && app.layer == Layer::Satellite;
    if app.layer.when().is_none() && !over && !app.layers.winds && !app.typhoons.on && !clouds {
        return;
    }
    ui.add_space(4.0);
    glass().show(ui, |ui| {
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 1.0;
            ui.spacing_mut().button_padding.x = 5.0;
            let mut when = app.layers.when;
            if ui.add(Button::selectable(when == YEAR, "Year")).on_hover_text("The mean of the year, or all of it").clicked() {
                when = YEAR;
            }
            for (m, name) in MONTHS.iter().enumerate() {
                let month = When::Month(m as u8);
                if ui.add(Button::selectable(when == month, &name[..3])).on_hover_text(*name).clicked() {
                    when = month;
                }
            }
            if when != app.layers.when {
                app.layers.when = when;
                app.layers.over.iter_mut().for_each(|o| o.layer = o.layer.at(when));
                app.push(again(app));
            }
        });
    });
}

/// In the menu "Show": lines of the winds and currents, and other layers over the first one.
pub fn over(app: &mut RealmApp, ui: &mut egui::Ui) {
    ui.checkbox(&mut app.layers.winds, "Winds").on_hover_text("Lines along the wind near the ground, thicker where it blows harder.");
    ui.checkbox(&mut app.layers.currents, "Sea currents").on_hover_text("Red ones bring warm water, blue ones cold water.");
    ui.checkbox(&mut app.typhoons.on, "Typhoons").on_hover_text("The ways of the storms, from this planet's own warm seas, rain and winds. All those of three years, or those of one month in fifteen; choose it above the view. Other names for them: hurricanes, cyclones.");
    if app.typhoons.on {
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 4.0;
            for (_, name, c) in STRENGTHS {
                ui.label(RichText::new("—").strong().color(Color32::from_rgb(c[0], c[1], c[2])));
                ui.label(note(name));
                ui.add_space(4.0);
            }
        });
        if app.typhoons.found().is_some_and(|t| t.drawn(YEAR).next().is_none()) {
            ui.label(note("This planet has none: its seas are too cold, or it turns too slowly."));
        }
    }
    super::ores::switch(app, ui);
    ui.separator();
    let mut changed = false;
    let mut gone = None;
    for (k, o) in app.layers.over.iter_mut().enumerate() {
        ui.horizontal(|ui| {
            ui.label(name(o.layer));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.small_button(icons::TRASH).on_hover_text("Take it away").clicked() {
                    gone = Some(k);
                }
            });
        });
        ui.push_id(k, |ui| Slide::new("Strength", 0.0..=1.0).suffix(" %").show_f32(ui, &mut o.strength, 100.0));
    }
    if let Some(k) = gone {
        app.layers.over.remove(k);
        changed = true;
    }
    if app.layers.over.len() < OVERLAYS {
        ui.menu_button(format!("{}  Lay another layer over it", icons::PLUS), |ui| {
            for (title, layers) in GROUPS {
                let fitting = || layers.iter().filter(|l| !matches!(l, Layer::Satellite | Layer::Plain | Layer::HeightBands) && !same(app.layer, **l) && !app.layers.over.iter().any(|o| same(o.layer, **l)));
                if fitting().next().is_none() {
                    continue;
                }
                theme::section(ui, title);
                let chosen = fitting().find(|l| ui.add(Button::new(name(**l)).wrap_mode(egui::TextWrapMode::Extend)).clicked()).copied();
                if let Some(l) = chosen {
                    app.layers.over.push(Over { layer: l.at(app.layers.when), strength: 0.5 });
                    changed = true;
                    ui.close();
                }
            }
        });
    } else {
        ui.label(note("Three layers over the first one are the most."));
    }
    if changed {
        app.push(again(app));
    }
}

/// How an overlay lies on the planet.
pub fn kind(l: Layer) -> OverlayKind {
    match l {
        l if l.lies_as_areas() => OverlayKind::Areas,
        Layer::Wind(_) | Layer::Currents | Layer::Snow(_) | Layer::Plates | Layer::Margins => OverlayKind::LandAndWater,
        _ => OverlayKind::Land,
    }
}

/// Winds and currents over the view.
pub fn lines(app: &mut RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64) {
    let Some(world) = app.world.clone().filter(|_| !app.generating()) else { return };
    let winds = app.layers.winds || matches!(app.layer, Layer::Wind(_));
    let currents = app.layers.shows_currents(app.layer) && !world.climate.current_u.is_empty();
    let when = app.layers.when;
    if winds || currents {
        let now = Causes::of(&world);
        let l = &mut app.layers.lines;
        if winds && l.winds.as_ref().is_none_or(|x| x.0 != now || x.1 != when) {
            l.winds = Some((now.clone(), when, flow_lines::winds(&world, when, 450.0)));
        }
        if currents && l.currents.as_ref().is_none_or(|x| x.0 != now) {
            // Pieces of one colour each.
            l.currents = Some((now, flow_lines::currents(&world, 350.0)));
        }
    }
    let canvas = Canvas::new(app, ui, rect, aspect);
    let l = &app.layers.lines;
    let draw = |line: &FlowLine, colour: Color32, full: f32| {
        let mean = line.speed.iter().sum::<f32>() / line.speed.len().max(1) as f32;
        let width = 0.8 + 1.8 * (mean / full).min(1.0);
        canvas.line(&line.points, false, width, colour);
    };
    let heads = |line: &FlowLine, colour: Color32| line.heads(12, 0.012).iter().for_each(|h| canvas.line(h, false, 1.6, colour));
    if let Some((_, lines)) = l.currents.as_ref().filter(|_| currents) {
        for line in lines {
            for (kind, piece) in line.pieces() {
                let colour = match kind {
                    1 => Color32::from_rgb(255, 128, 92),
                    -1 => Color32::from_rgb(120, 186, 255),
                    _ => Color32::from_white_alpha(150),
                };
                draw(&piece, colour, 0.6);
                heads(&piece, colour);
            }
        }
    }
    if let Some(t) = app.typhoons.found().filter(|_| app.typhoons.on) {
        for s in t.drawn(when) {
            for (kind, way) in stretches(s) {
                let [r, g, b] = STRENGTHS[kind].2;
                canvas.line(way, false, [0.8, 1.1, 1.5, 1.9, 2.3][kind], Color32::from_rgb(r, g, b).gamma_multiply(0.85));
            }
        }
    }
    if let Some((_, _, lines)) = l.winds.as_ref().filter(|_| winds) {
        let colour = Color32::from_white_alpha(140);
        for line in lines {
            draw(line, colour, 12.0);
            heads(line, colour);
        }
    }
}

/// The name on the button in the bar.
pub fn title(app: &RealmApp) -> RichText {
    let more = match app.layers.over.len() {
        0 => String::new(),
        n => format!(" + {n}"),
    };
    let first = app.map_look.as_ref().map_or(name(app.layer), |l| &l.name);
    RichText::new(format!("{}  {first}{more}  {}", icons::LAYERS, icons::DOWN))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_layer_is_in_the_menu_once() {
        let mut there: Vec<Layer> = GROUPS.iter().flat_map(|g| g.1.iter().copied()).collect();
        for l in Layer::ALL {
            let k = there.iter().position(|x| *x == l).unwrap_or_else(|| panic!("{} is missing", l.label()));
            there.swap_remove(k);
        }
        assert!(there.is_empty());
    }
}
