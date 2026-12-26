//! The World tab: what the planet as a whole is like, and the button that makes it.

use super::widgets::{Slide, group, main_button, more, note};
use super::{icons, theme};
use crate::app::RealmApp;
use crate::commands::Command;
use rg_pipeline::mask::Placement;

pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    let busy = app.generating();
    ui.add_enabled_ui(!busy, |ui| {
        group(ui, "Shape", |ui| shape(app, ui));
        group(ui, "Climate", |ui| climate(app, ui));
        group(ui, "Detail", |ui| detail(ui, &mut app.params.tectonics.res, app.params.tectonics.radius_m));
        group(ui, "Seed", |ui| seed(app, ui));
        earlier_worlds(app, ui);
    });
}

fn seed(app: &mut RealmApp, ui: &mut egui::Ui) {
    ui.add(egui::DragValue::new(&mut app.params.tectonics.seed).range(0..=999_999).custom_formatter(|n, _| format!("{n:.0}")));
    ui.label(note("The same seed and settings always give the same world."));
}

fn shape(app: &mut RealmApp, ui: &mut egui::Ui) {
    let t = &mut app.params.tectonics;
    // An imported map of the world fixes the land itself; the amount only matters for generated
    // continents.
    let c = &t.conditioning;
    let land_used = c.outside_procedural && !c.masks.iter().any(|m| m.enabled && matches!(m.place, Placement::WorldEquirect));
    ui.add_enabled_ui(land_used, |ui| {
        Slide::new("Land", 5.0..=70.0).suffix(" %").ends("mostly ocean", "mostly land").tip("Earth: 29 %.").show_f32(ui, &mut t.land_fraction, 100.0);
        Slide::new("Continents", 1.0..=12.0).ends("one", "many").show_u32(ui, &mut t.continent_count_hint);
    });
    if !land_used {
        ui.label(note("Your map sets the land."));
    }
    Slide::new("Mountains", 0.3..=2.0).decimals(1).suffix(" ×").ends("low", "towering").show_f32(ui, &mut t.mountain_scale, 1.0);
    let e = &mut app.params.erosion;
    if e.enabled {
        Slide::new("Age of the mountains", 0.0..=150.0)
            .suffix(" Myr")
            .ends("young and sharp", "old and round")
            .tip("Time since they stopped rising. 0: still rising, like the Himalaya and the Andes. 100 and more: worn low and round, like the Urals.")
            .show(ui, &mut e.ages.quiet_myr);
    }
    more(ui, |ui| {
        let t = &mut app.params.tectonics;
        let mut radius_km = t.radius_m / 1000.0;
        if Slide::new("Size of the planet", 1500.0..=12000.0).suffix(" km").tip("Its radius. Earth: 6371 km.").show(ui, &mut radius_km).changed {
            t.radius_m = radius_km * 1000.0;
        }
        Slide::new("Inland seas", 0.0..=100.0)
            .suffix(" %")
            .ends("none", "many")
            .tip("Share of the basins inside continents that stay seas (the Caspian, the Baltic). The rest are low plains. At 15 % there are about as many as on Earth. Drawn coasts ignore it.")
            .show_f32(ui, &mut t.inland_seas, 100.0);
        Slide::new("Volcanic coasts", 0.0..=60.0)
            .suffix(" %")
            .ends("none", "many")
            .tip("Share of the coasts with a deep trench offshore and high mountains or a chain of islands along them (the Andes, Japan). The rest are gentle, with a wide shallow sea (the Atlantic). Earth: about 23 %. 0: a young world where every ocean is opening.")
            .show_f32(ui, &mut t.active_share, 100.0);
        Slide::new("Plates", 4.0..=30.0)
            .tip("Pieces of crust that drift and collide: more of them, more and shorter mountain ranges. Every landmass over 200,000 km² is its own plate, so there can be more.")
            .show_u32(ui, &mut t.plate_count);
        Slide::new("Roughness", 0.3..=2.0).decimals(1).suffix(" ×").ends("smooth", "rugged").show_f32(ui, &mut t.roughness, 1.0);
        rivers_and_ice(app, ui);
    });
}

fn rivers_and_ice(app: &mut RealmApp, ui: &mut egui::Ui) {
    let drawn = app.params.tectonics.conditioning.is_drawn();
    let e = &mut app.params.erosion;
    ui.checkbox(&mut e.enabled, "Rivers carve the land").on_hover_text("Off: bare mountains without valleys and rivers, and nobody settles.");
    if !e.enabled {
        return;
    }
    let a = &mut e.ages;
    let usual = rg_pipeline::WorldParams::default().erosion.ages.k;
    let mut wear = a.k / usual;
    if Slide::new("Wear by rivers", 0.25..=4.0).decimals(2).suffix(" ×").logarithmic().ends("high, blocky", "low, wide plains").show(ui, &mut wear).changed {
        a.k = usual * wear;
    }
    Slide::new("Width of the ranges", 0.4..=2.0).decimals(1).suffix(" ×").ends("narrow, like the Alps", "broad, like Tibet").show(ui, &mut a.belt_width);
    Slide::new("High plains", 0.0..=2.0)
        .decimals(1)
        .suffix(" ×")
        .ends("none", "many")
        .tip("Tablelands (southern Africa) and high plateaus without a river to the sea (Tibet, the Altiplano).")
        .show(ui, &mut a.plateaus);
    Slide::new("Smallest river shown", 2_000.0..=200_000.0).suffix(" km²").logarithmic().ends("many rivers", "only large ones").tip("By the land it drains.").show(ui, &mut e.river_min_area_km2);
    Slide::new("Wear by glaciers", 0.0..=2.0)
        .decimals(1)
        .suffix(" ×")
        .ends("none", "strong")
        .tip("Glaciers wear cold mountains down, so few stand far above the snow line. 1: as on Earth.")
        .show(ui, &mut a.glacier_cut);
    let f = &mut e.fjords;
    ui.checkbox(&mut f.enabled, "Fjords").on_hover_text("Glaciers of the ice ages dug the valleys of cold, steep coasts below the sea, as in Norway, Greenland and Chile.");
    if drawn && f.enabled {
        ui.checkbox(&mut f.on_drawn_coasts, "Also in the coasts I drew").on_hover_text("They cut into the coast you drew or imported.");
    }
    if f.enabled || a.glacier_cut > 0.0 {
        Slide::new("Cold of the ice ages", 0.0..=12.0)
            .suffix(" °C")
            .tip("How much colder than today the coldest one was. Earth: about 6 °C. More: more fjords, nearer to the equator, and lower mountains.")
            .show(ui, &mut f.colder_c);
    }
}

/// These work on the world that is there, in a few seconds.
fn climate(app: &mut RealmApp, ui: &mut egui::Ui) {
    let p = &mut app.params.planet;
    Slide::new("Temperature", -15.0..=15.0).suffix(" °C").decimals(1).ends("ice age", "hothouse").tip("Warmer or colder than Earth today.").show(ui, &mut p.global_temp_offset_c);
    Slide::new("Rain", 0.3..=2.5).suffix(" ×").decimals(1).ends("dry", "wet").show(ui, &mut p.global_precip_mult);
    more(ui, |ui| {
        let mut show = |slide: Slide, v: &mut f64| {
            slide.show(ui, v);
        };
        show(Slide::new("Tilt of the axis", 0.0..=60.0).suffix("°").ends("no seasons", "strong seasons").tip("Earth: 23°."), &mut p.axial_tilt_deg);
        show(Slide::new("Length of a day", 6.0..=96.0).suffix(" h").tip("A slow planet has broad bands of wind and other deserts; a fast one has many narrow ones."), &mut p.rotation_hours);
        show(Slide::new("Sunlight", 0.7..=1.3).suffix(" ×").decimals(2).tip("Earth: 1."), &mut p.solar_constant_rel);
    });
    if app.world.is_some() {
        ui.label(note("Climate changes show at once, without a new world. Under Land you can paint it where you like."));
    }
}

/// Do the sliders and the coasts still say what the shown world was made from?
pub fn up_to_date(app: &RealmApp) -> bool {
    app.world.as_ref().is_some_and(|w| same_ground(&w.params, &app.params) && w.eroded_by_hand.on(w.params.tectonics.seed).eq(app.params.climate_by_hand.for_land().on(w.params.tectonics.seed)))
}

/// The climate isn't compared, as it is applied at once: only the strokes the rivers should feel.
fn same_ground(a: &rg_pipeline::WorldParams, b: &rg_pipeline::WorldParams) -> bool {
    let ground = |p: &rg_pipeline::WorldParams| {
        let t = &p.tectonics;
        (t.seed, t.res, t.radius_m, t.plate_count, t.land_fraction, t.continent_count_hint, (t.mountain_scale, t.roughness, t.active_share, t.inland_seas))
    };
    // The pipeline sets this one from the world's own seed.
    let erosion = |p: &rg_pipeline::WorldParams| rg_pipeline::ErosionParams { seed: 0, ..p.erosion.clone() };
    ground(a) == ground(b) && erosion(a) == erosion(b) && crate::history::same_drawing(&a.tectonics, &b.tectonics)
}

/// The foot of the panel: make the world as the settings say, or another one.
pub fn make_buttons(app: &mut RealmApp, ui: &mut egui::Ui) {
    let (busy, current) = (app.generating(), up_to_date(app));
    ui.add_space(8.0);
    ui.horizontal(|ui| {
        const DICE: f32 = 40.0;
        let width = ui.available_width() - DICE - ui.spacing().item_spacing.x;
        let text = match (&app.world, current) {
            _ if busy => "Making it…",
            (None, _) => "Make this world",
            (_, true) => "Nothing to apply",
            (_, false) => "Apply changes",
        };
        let tip = "Makes the world again with these settings and what you drew (G). Names and edits stay where their places still exist.";
        if main_button(ui, text, width, !busy && !current).on_hover_text(tip).clicked() {
            app.push(Command::Regenerate);
        }
        let dice = egui::Button::new(egui::RichText::new(icons::DICE).size(17.0)).min_size(egui::vec2(DICE, 34.0));
        if ui.add_enabled(!busy, dice).on_hover_text("Another world with these settings (R)").clicked() {
            app.push(Command::RandomizeSeed);
        }
    });
    if app.world.is_some() && !busy && !current {
        let t = &app.params.tectonics;
        // Mountains by hand: the land is worked out without them first.
        let twice = if t.by_hand.any_on(t.seed) { 7.0 } else { 0.0 };
        ui.label(note(format!("Takes {}.", in_words(estimate_generate_s(t.res) + twice))));
    }
    ui.add_space(6.0);
}

/// How finely the world is worked out (cells per edge of a cube face). Cell size is about
/// `pi/2 * radius / res`, so on an Earth-sized planet a sketch has ~52 km and the finest ~10 km.
const DETAIL_PRESETS: [(&str, u32, &str); 5] = [
    ("Sketch", 192, "Coasts, climate and biomes in seconds, to look through many worlds. No carved valleys, no rivers, no people."),
    ("Normal", 320, "Everything, the quickest way."),
    ("Fine", 448, "Sharper mountains and valleys."),
    ("Finer", 640, "Sharper still."),
    ("Finest", 1024, "For the world you keep."),
];
const DETAIL_MIN_RES: u32 = 32;
// Native: up to res 2048 (~5 km cells on an Earth-size planet, ~7 GB peak).
// Matt confirmed Ultra (1024) runs well on the M1 (2026-11-02). Web: capped at 1024,
// since wasm32 can't address more than 4 GB and 1024 measured 1.04 GB peak.
#[cfg(not(target_arch = "wasm32"))]
const DETAIL_MAX_RES: u32 = 2048;
#[cfg(target_arch = "wasm32")]
const DETAIL_MAX_RES: u32 = 1024;

/// Estimated peak memory for generation, GB. Fitted to the scorer's peak in the cloud container
/// (s10): 0.7 GB at 320, 1.0 at 640, 2.0 at 1024, 6.9 at 2048.
fn estimate_peak_gb(res: u32) -> f64 {
    0.5 + 1.55 * (res as f64 / 1024.0).powi(2)
}

/// Size of one grid cell in km for a given resolution and planet radius.
fn cell_km(res: u32, radius_m: f64) -> f64 {
    std::f64::consts::FRAC_PI_2 * radius_m / 1000.0 / res as f64
}

fn detail(ui: &mut egui::Ui, res: &mut u32, radius_m: f64) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 4.0;
        for (name, preset, tip) in DETAIL_PRESETS {
            if ui.selectable_label(*res == preset, name).on_hover_text(tip).clicked() {
                *res = preset;
            }
        }
    });
    let gb = estimate_peak_gb(*res);
    let mut line = format!("{}, a height every {:.0} km", in_words(estimate_generate_s(*res)), cell_km(*res, radius_m));
    // Coarser than Normal: no erosion, so it can't disagree with Normal (s04). Matches
    // `rg_pipeline::is_seed_scanner`.
    if *res < rg_pipeline::WorldParams::default().erosion.canonical_res {
        line += ". Without rivers and people";
    }
    ui.label(note(line));
    if gb > 2.5 {
        ui.label(egui::RichText::new(format!("Needs about {gb:.0} GB of memory. Close other big apps first.")).small().color(egui::Color32::from_rgb(222, 170, 80)));
    }
    more(ui, |ui| {
        let mut km = cell_km(*res, radius_m);
        let finest = cell_km(DETAIL_MAX_RES, radius_m).ceil();
        if Slide::new("A height every", finest..=100.0).suffix(" km").decimals(1).logarithmic().show(ui, &mut km).changed {
            let cells = (std::f64::consts::FRAC_PI_2 * radius_m / 1000.0 / km).round();
            *res = (cells as u32).clamp(DETAIL_MIN_RES, DETAIL_MAX_RES);
        }
    });
}

/// Rough generation time on Matt's M1 Air. The app took 3.0 s at 320 and 40.5 s at 1024 there with
/// the old land (background thread at utility QoS, s02, n=1 each); land with ages takes 2.2 and 1.7
/// times as long in the cloud container (s10), and the new climate and the people make that 2.7 and
/// 2.0 times longer again (s11): this expects 18 s and 138 s. Not yet measured on the Mac. The web build is single-threaded, so it's several times slower.
pub fn estimate_generate_s(res: u32) -> f64 {
    let r = (res as f64 / 320.0).powf(2.3);
    let eroded = res >= rg_pipeline::WorldParams::default().erosion.canonical_res;
    let native = if eroded { 9.0 + 9.0 * r } else { 3.0 * r };
    if cfg!(target_arch = "wasm32") { native * 3.0 } else { native }
}

fn in_words(s: f64) -> String {
    match s {
        s if s < 8.0 => "a few seconds".into(),
        s if s < 50.0 => format!("about {:.0} seconds", (s / 10.0).round().max(1.0) * 10.0),
        s if s < 80.0 => "about a minute".into(),
        s => format!("about {:.0} minutes", s / 60.0),
    }
}

/// The worlds made since the app was started, newest first. Going back makes them again, which is
/// exact because generation is deterministic.
fn earlier_worlds(app: &mut RealmApp, ui: &mut egui::Ui) {
    if app.world_history.len() < 2 {
        return;
    }
    let mut restore = None;
    egui::CollapsingHeader::new(egui::RichText::new("Earlier worlds").font(theme::strong(14.0))).id_salt("world-history").show_unindented(ui, |ui| {
        for (i, p) in app.world_history.iter().enumerate().rev().skip(1) {
            let c = &p.tectonics.conditioning;
            let edits = c.strokes.iter().filter(|s| s.applies(p.tectonics.seed)).count() + c.masks.len() + p.tectonics.by_hand.on(p.tectonics.seed).count();
            let edits = match edits {
                0 => String::new(),
                1 => " · 1 edit".into(),
                n => format!(" · {n} edits"),
            };
            ui.horizontal(|ui| {
                ui.label(format!("Seed {}", p.tectonics.seed));
                ui.label(note(format!("{:.0} % land{edits}", p.tectonics.land_fraction * 100.0)));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.small_button("Bring back").on_hover_text("With its settings and coasts. It is made again.").clicked() {
                        restore = Some(i);
                    }
                });
            });
        }
    });
    if let Some(i) = restore {
        // Names stay: they belong to their seed, not to a moment.
        let edits = std::mem::take(&mut app.params.alive.edits);
        let maps = std::mem::take(&mut app.params.maps);
        app.params = app.world_history[i].clone();
        app.params.alive.edits = edits;
        app.params.maps = maps;
        super::coasts::after_params_replaced(app);
        app.push(Command::Regenerate);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_new_world_has_nothing_to_apply() {
        let mut p = rg_pipeline::WorldParams::default();
        (p.tectonics.res, p.tectonics.seed, p.erosion.enabled) = (32, 4711, false);
        let w = rg_pipeline::generate(&p);
        assert!(same_ground(&w.params, &p));
        p.tectonics.land_fraction += 0.01;
        assert!(!same_ground(&w.params, &p));
    }
}
