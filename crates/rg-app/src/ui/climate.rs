//! Climate by hand (`docs/design/layers-and-climate-by-hand.md`): the part of the Land tab, and drawing the
//! strokes on the planet. `climate_job.rs` brings them into the world as soon as the hand lets go.

use super::brush::{Canvas, extend};
use super::people::thousands;
use super::widgets::{Slide, note, segments};
use super::{icons, theme};
use crate::app::RealmApp;
use egui::{Rect, RichText};
use glam::DVec3;
use rg_pipeline::climate_by_hand::{CameOut, Change, ClimateEdit, Here, Season, WIDTH_KM};

#[derive(Clone, Copy, PartialEq)]
pub enum Tool {
    Warmer,
    Colder,
    Wetter,
    Drier,
    WarmCurrent,
    ColdCurrent,
}

const TOOLS: [(Tool, &str, &str); 6] = [
    (Tool::Warmer, "Warmer", "Paint where it should be warmer."),
    (Tool::Colder, "Colder", "Paint where it should be colder: a frozen north, a cursed valley."),
    (Tool::Wetter, "Wetter", "Paint where more rain should fall."),
    (Tool::Drier, "Drier", "Paint where less rain should fall."),
    (Tool::WarmCurrent, "Warm current", "Draw a warm current in the sea, like the Gulf Stream. The wind carries its warmth and its rain to the coasts."),
    (Tool::ColdCurrent, "Cold current", "Draw a cold current in the sea, like the Humboldt Current. Coasts beside it get cool and dry."),
];

/// Of colours of strokes over the view.
const WARM: [u8; 3] = [232, 112, 64];
const COLD: [u8; 3] = [96, 158, 236];
const WET: [u8; 3] = [62, 178, 160];
const DRY: [u8; 3] = [222, 186, 96];

pub struct Climate {
    /// The tool in hand.
    pub tool: Option<Tool>,
    /// What the next stroke will do and its width in km, for each of [`TOOLS`].
    wishes: [(Change, f64); 6],
    /// The stroke in the list that the sliders change.
    pub chosen: Option<u32>,
    drawing: Vec<DVec3>,
    /// What the strokes of the shown world came out as (`climate_job.rs`).
    pub came_out: Vec<CameOut>,
}

impl Default for Climate {
    fn default() -> Self {
        let paint = |warmer_c, rain| (Change::Paint { warmer_c, rain, season: Season::AllYear }, 1500.0);
        let current = |warmer_c| (Change::Current { warmer_c }, 700.0);
        Self { tool: None, wishes: [paint(6.0, 1.0), paint(-6.0, 1.0), paint(0.0, 2.5), paint(0.0, 0.4), current(6.0), current(-6.0)], chosen: None, drawing: Vec::new(), came_out: Vec::new() }
    }
}

/// Take a tool, or put it down.
pub fn take(app: &mut RealmApp, tool: Option<Tool>) {
    if tool.is_some() {
        super::people_tools::take(app, None);
        super::close_ups::take(app, false);
        super::measure::take(app, false);
        super::mountains::take(app, None);
        (app.coasts.brush, app.coasts.placing) = (None, false);
        app.climate.chosen = None;
    }
    app.climate.tool = tool;
    app.climate.drawing.clear();
}

/// Esc: first the tool, then the chosen stroke.
pub fn escape(app: &mut RealmApp) {
    if app.climate.tool.is_some() {
        take(app, None);
    } else {
        app.climate.chosen = None;
    }
}

pub fn wants_escape(app: &RealmApp) -> bool {
    app.climate.tool.is_some() || app.climate.chosen.is_some()
}

/// The part of the Land tab.
pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    if app.generating() {
        ui.label(note("Wait until the world is made."));
        return;
    }
    ui.horizontal_wrapped(|ui| {
        for (tool, name, tip) in TOOLS {
            let on = app.climate.tool == Some(tool);
            if ui.add(egui::Button::new(name).selected(on)).on_hover_text(tip).clicked() {
                take(app, (!on).then_some(tool));
            }
        }
    });
    let seed = app.params.tectonics.seed;
    let edits = &mut app.params.climate_by_hand;
    let c = &mut app.climate;
    if c.chosen.is_some_and(|id| !edits.edits.iter().any(|e| e.id == id && mine(e, seed))) {
        c.chosen = None; // an undo took it away
    }
    if let Some(e) = edits.edits.iter_mut().find(|e| Some(e.id) == c.chosen) {
        sliders(ui, &mut e.change, &mut e.width_km);
        ui.label(note("The sliders change the chosen one."));
    } else if let Some(tool) = c.tool {
        let (change, width_km) = &mut c.wishes[tool as usize];
        sliders(ui, change, width_km);
        ui.label(note(if matches!(change, Change::Current { .. }) {
            "Draw a line in the sea, the way the water flows. The right mouse button still turns the planet."
        } else {
            "Paint on the planet, or click for a round patch. The right mouse button still turns it."
        }));
    } else {
        ui.label(note("Pick one and draw it on the planet. Biomes, snow and people follow at once."));
    }
    let mut gone = None;
    for e in edits.edits.iter_mut().filter(|e| mine(e, seed)) {
        let size = egui::vec2(ui.available_width(), ui.spacing().interact_size.y);
        ui.allocate_ui_with_layout(size, egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.button(icons::TRASH).on_hover_text("Delete (⌘Z brings it back)").clicked() {
                gone = Some(e.id);
            }
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.checkbox(&mut e.enabled, "").on_hover_text("Off keeps it in the list, but not in the world.");
                let on = c.chosen == Some(e.id);
                let ink = if e.enabled { theme::TEXT } else { theme::MUTED };
                if ui.add(egui::Button::selectable(on, RichText::new(words(&e.change)).color(ink)).truncate()).on_hover_text("Show it, and change it").clicked() {
                    c.chosen = (!on).then_some(e.id);
                    c.tool = None;
                }
            });
        });
        if e.enabled && let Some(came) = c.came_out.iter().find(|x| x.id == e.id) {
            says(&e.change, came).into_iter().for_each(|line| drop(ui.label(note(line))));
        }
    }
    if let Some(id) = gone {
        edits.remove(id);
    }
    if edits.edits.iter().any(|e| mine(e, seed)) {
        ui.checkbox(&mut edits.shapes_land, "Rivers feel it too").on_hover_text("Off: only the climate, the plants and the people change, at once.\nOn: Apply changes makes the land again with it: more rain cuts deeper valleys, and dry basins lose their lakes.");
    }
}

fn mine(e: &ClimateEdit, seed: u64) -> bool {
    e.seed.is_none_or(|s| s == seed)
}

fn sliders(ui: &mut egui::Ui, change: &mut Change, width_km: &mut f64) {
    ui.add_space(4.0);
    match change {
        Change::Paint { warmer_c, rain, season } => {
            Slide::new("Temperature", -30.0..=30.0).suffix(" °C").ends("colder", "warmer").tip("Added to what it is there.").show_f32(ui, warmer_c, 1.0);
            Slide::new("Rain", 0.0..=5.0).suffix(" ×").decimals(1).ends("none", "far more").tip("Times what falls there, as rain or snow. A desert stays dry even at 2 ×: there is little to multiply.").show_f32(ui, rain, 1.0);
            ui.horizontal(|ui| {
                segments(ui, season, &[(Season::AllYear, "All year", ""), (Season::Summer, "Summer", "Each place's own summer: July in the north, January in the south."), (Season::Winter, "Winter", "Each place's own winter.")]);
            });
        }
        Change::Current { warmer_c } => {
            Slide::new("Water", -15.0..=15.0).suffix(" °C").ends("colder", "warmer").tip("Against the water that is there now. The Gulf Stream is about 8 °C warmer than the sea beside it.").show_f32(ui, warmer_c, 1.0);
        }
    }
    Slide::new("Width", WIDTH_KM[0]..=6000.0).logarithmic().suffix(" km").tip("The change is full in the middle half and fades out to the sides.").show(ui, width_km);
}

fn words(change: &Change) -> String {
    let warmer = |c: f32| (c.abs() >= 0.5).then(|| format!("{:.0} °C {}", c.abs(), if c > 0.0 { "warmer" } else { "colder" }));
    match *change {
        Change::Current { warmer_c } if warmer_c < 0.0 => format!("Cold current · {:.0} °C", warmer_c),
        Change::Current { warmer_c } => format!("Warm current · +{warmer_c:.0} °C"),
        Change::Paint { warmer_c, rain, season } => {
            let rain = match rain {
                r if (r - 1.0).abs() < 0.05 => None,
                r if r < 0.05 => Some("no rain".into()),
                r => Some(format!("{r:.1} × the rain")),
            };
            let season = match season {
                Season::AllYear => None,
                Season::Summer => Some("in summer".into()),
                Season::Winter => Some("in winter".into()),
            };
            let parts: Vec<String> = [warmer(warmer_c), rain].into_iter().flatten().collect();
            if parts.is_empty() { "No change".into() } else { parts.into_iter().chain(season).collect::<Vec<_>>().join(" · ") }
        }
    }
}

/// What a stroke did, for its row in the list.
fn says(change: &Change, came: &CameOut) -> Option<String> {
    let current = matches!(change, Change::Current { .. });
    let Some(h) = came.land.as_ref() else {
        let sea = came.sea.as_ref()?;
        return Some(if current { "No coast near it feels it.".into() } else { format!("Over the sea: {}.", from_to(sea)) });
    };
    let place = if current { "On its coasts" } else { "There" };
    let zone = |k: usize| h.zone[k].map_or("", |z| rg_pipeline::alive::climate_words(z as u8));
    let zones = match (zone(0), zone(1)) {
        (a, b) if a == b || a.is_empty() || b.is_empty() => String::new(),
        (a, b) => format!(". From {a} to {b}"),
    };
    Some(format!("{place}: {}{zones}.", from_to(h)))
}

fn from_to(h: &Here) -> String {
    let ([t0, t1], [r0, r1]) = (h.temp_c, h.rain_mm);
    let warm = if t0.round() == t1.round() { format!("{t1:.0} °C") } else { format!("{t0:.0} → {t1:.0} °C") };
    let round = |mm: f32| thousands(10.0 * (mm as f64 / 10.0).round());
    let rain = if (r1 - r0).abs() < 15.0 { format!("{} mm of rain", round(r1)) } else { format!("{} → {} mm of rain", round(r0), round(r1)) };
    format!("{warm}, {rain}")
}

/// Viewport hook: with a tool in hand, a drag draws. As `mountains::paint`.
pub fn paint(app: &mut RealmApp, dragging: bool, released: bool, clicked: bool, from: Option<(f64, f64)>, at: Option<(f64, f64)>) -> bool {
    let Some(tool) = app.climate.tool else { return false };
    let released = released && (clicked || !app.climate.drawing.is_empty());
    if !dragging && !released {
        return false;
    }
    if !super::mountains::on_its_planet(app) {
        app.climate.drawing.clear();
        app.status = if app.generating() { "Wait until the world is made" } else { "Make this world first (G): the planet you see has another seed" }.into();
        return true;
    }
    let c = &mut app.climate;
    let (change, width_km) = c.wishes[tool as usize];
    let apart = 0.5 * width_km * 1000.0 / app.params.tectonics.radius_m;
    let start = from.filter(|_| c.drawing.is_empty());
    for (lat, lon) in start.into_iter().chain(at) {
        extend(&mut c.drawing, rg_render::earth_camera::dir(lat, lon), apart);
    }
    if released && !c.drawing.is_empty() {
        let path = std::mem::take(&mut c.drawing);
        if let Err(why) = app.params.climate_by_hand.add(path, width_km, change, app.params.tectonics.seed) {
            app.status = format!("⚠ {why}");
        }
    }
    true
}

fn colour(change: &Change) -> [u8; 3] {
    match *change {
        Change::Current { warmer_c } => if warmer_c < 0.0 { COLD } else { WARM },
        // Which of the two changes more.
        Change::Paint { warmer_c, rain, .. } if warmer_c.abs() / 6.0 >= (rain.max(0.05).ln() / 2.5f32.ln()).abs() => if warmer_c < 0.0 { COLD } else { WARM },
        Change::Paint { rain, .. } => if rain < 1.0 { DRY } else { WET },
    }
}

/// Over the view: the stroke being drawn, the chosen one, and the width of the tool under the
/// pointer. With a tool in hand also the outlines of the others.
pub fn overlay(app: &RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64, hover: Option<(f64, f64)>) {
    if !super::mountains::on_its_planet(app) {
        return;
    }
    let c = &app.climate;
    let (seed, radius_m) = (app.params.tectonics.seed, app.params.tectonics.radius_m);
    let half = |width_km: f64| 0.5 * width_km * 1000.0 / radius_m;
    let canvas = Canvas::new(app, ui, rect, aspect);
    let stroke = |path: &[DVec3], width_km: f64, change: &Change, strength: u8| {
        canvas.band(path, half(width_km), colour(change), strength);
        if matches!(change, Change::Current { .. }) {
            canvas.arrow(path, 0.6 * half(width_km), colour(change));
        }
    };
    for e in app.params.climate_by_hand.edits.iter().filter(|e| mine(e, seed) && e.enabled) {
        if c.chosen == Some(e.id) {
            stroke(&e.path, e.width_km, &e.change, 60);
        } else if c.tool.is_some() {
            stroke(&e.path, e.width_km, &e.change, 18);
        }
    }
    let Some(tool) = c.tool else { return };
    let (change, width_km) = &c.wishes[tool as usize];
    stroke(&c.drawing, *width_km, change, 80);
    if let Some((lat, lon)) = hover {
        canvas.cursor(rg_render::earth_camera::dir(lat, lon), half(*width_km), colour(change));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strokes_are_told_in_words() {
        let paint = |warmer_c, rain, season| words(&Change::Paint { warmer_c, rain, season });
        assert_eq!(paint(-6.0, 1.0, Season::Winter), "6 °C colder · in winter");
        assert_eq!(paint(3.0, 0.5, Season::AllYear), "3 °C warmer · 0.5 × the rain");
        assert_eq!(paint(0.0, 1.0, Season::Summer), "No change");
        assert_eq!(words(&Change::Current { warmer_c: -6.0 }), "Cold current · -6 °C");
        let here = Here { temp_c: [12.0, 17.6], rain_mm: [300.0, 302.0], zone: [None, None], rezoned: 0.0 };
        assert_eq!(says(&Change::Current { warmer_c: 5.0 }, &CameOut { id: 1, land: Some(here), sea: None }).unwrap(), "On its coasts: 12 → 18 °C, 300 mm of rain.");
    }

    #[test]
    fn each_tool_has_its_wish() {
        TOOLS.iter().enumerate().for_each(|(k, t)| assert_eq!(t.0 as usize, k));
    }
}
