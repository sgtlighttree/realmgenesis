//! The egui front end. It reads `RealmApp` state and pushes `Command`s; it never runs
//! generation itself.

pub mod armies;
pub mod arms;
pub mod brush;
pub mod close_ups;
pub mod coasts;
pub mod nature;
pub mod ways;
pub mod people;
pub mod people_card;
pub mod people_tools;
pub mod theme;

use crate::app::RealmApp;
use crate::commands::{Command, Open};
use rg_pipeline::Layer;
use rg_render::ViewMode;
use theme::section;

pub fn draw(app: &mut RealmApp, ui: &mut egui::Ui, rs: &egui_wgpu::RenderState) {
    shortcuts(app, ui);
    let show = *app.show_panel.get_or_insert_with(|| ui.ctx().content_rect().width() >= 700.0);
    if show {
        egui::Panel::left("controls")
            .resizable(true)
            .default_size(290.0)
            .show(ui, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| controls(app, ui));
            });
    }
    egui::Panel::bottom("status").show(ui, |ui| status_bar(app, ui));
    if app.console_open {
        egui::Panel::bottom("console").resizable(true).default_size(150.0).show(ui, |ui| {
            egui::ScrollArea::vertical().stick_to_bottom(true).auto_shrink([false, false]).show(ui, |ui| {
                for line in app.console.lines() {
                    ui.label(egui::RichText::new(line).monospace().small());
                }
            });
        });
    }
    egui::CentralPanel::default()
        .frame(egui::Frame::NONE.fill(theme::BG))
        .show(ui, |ui| viewport(app, ui, rs));
}

fn shortcuts(app: &mut RealmApp, ui: &mut egui::Ui) {
    #[cfg(not(target_arch = "wasm32"))]
    if app.document.asks() {
        return;
    }
    // These always work, also while a slider or a text field has the keyboard.
    let file = ui.input_mut(|i| {
        use egui::{Key, Modifiers};
        // ⇧⌘S first: ⌘S would take it too.
        if i.consume_key(Modifiers::COMMAND | Modifiers::SHIFT, Key::S) {
            Some(Command::SaveWorldAs)
        } else if i.consume_key(Modifiers::COMMAND, Key::S) {
            Some(Command::SaveWorld)
        } else {
            i.consume_key(Modifiers::COMMAND, Key::O).then_some(Command::OpenWorld(Open::Ask))
        }
    });
    if let Some(c) = file {
        app.push(c);
    }
    if ui.ctx().egui_wants_keyboard_input() {
        return;
    }
    let (view, selected, tool) = (app.view, app.people.selected.is_some(), app.people.tool.is_some() || app.close_up_tool.placing);
    let keys = ui.input(|i| {
        let mut v = Vec::new();
        // Of the press itself: in a slow frame the ⌘ of ⌘R can be up again by now.
        let pressed = |key: egui::Key| i.events.iter().any(|e| matches!(e, egui::Event::Key { key: k, pressed: true, modifiers, .. } if *k == key && !modifiers.command && !modifiers.ctrl));
        if pressed(egui::Key::G) {
            v.push(Command::Regenerate);
        }
        if pressed(egui::Key::R) {
            v.push(Command::RandomizeSeed);
        }
        if pressed(egui::Key::Escape) && !tool {
            // First the tool in hand (`people_tools::keys`), then the open card, then the work in the background.
            v.push(if selected { Command::Select(None) } else { Command::CancelGeneration });
        }
        if pressed(egui::Key::B) {
            v.push(Command::TogglePeople);
        }
        if pressed(egui::Key::H) {
            v.push(Command::TogglePanel);
        }
        if pressed(egui::Key::F12) {
            v.push(Command::SaveScreenshot);
        }
        if pressed(egui::Key::M) {
            v.push(Command::SetView(if view == ViewMode::Globe { ViewMode::Map } else { ViewMode::Globe }));
        }
        let nums = [
            egui::Key::Num1,
            egui::Key::Num2,
            egui::Key::Num3,
            egui::Key::Num4,
            egui::Key::Num5,
            egui::Key::Num6,
            egui::Key::Num7,
            egui::Key::Num8,
        ];
        for (k, l) in nums.iter().zip(Layer::ALL) {
            if pressed(*k) {
                v.push(Command::SetLayer(l));
            }
        }
        v
    });
    for c in keys {
        app.push(c);
    }
}

fn controls(app: &mut RealmApp, ui: &mut egui::Ui) {
    ui.add_space(8.0);
    ui.heading("RealmGenesis");
    ui.label(egui::RichText::new("v2 · MVP preview").small().color(theme::MUTED));
    ui.separator();

    // ---------------------------------------------------------------- world
    section(ui, "World");
    let busy = app.generating();
    ui.add_enabled_ui(!busy, |ui| {
        let mut random = false;
        ui.horizontal(|ui| {
            ui.label("Seed");
            ui.add(egui::DragValue::new(&mut app.params.tectonics.seed).range(0..=999_999));
            random = ui.button("Random").on_hover_text("New random seed (R)").clicked();
        });
        if random {
            app.push(Command::RandomizeSeed);
        }
        // The achieved plate count can exceed the slider: every big landmass is its own plate.
        let achieved_plates = app.world.as_ref().map(|w| w.tectonics.plates.len());
        let t = &mut app.params.tectonics;
        let mut radius_km = t.radius_m / 1000.0;
        if ui.add(egui::Slider::new(&mut radius_km, 1500.0..=12000.0).text("radius km").integer()).changed() {
            t.radius_m = radius_km * 1000.0;
        }
        // An imported mask fixes the land itself; land % only matters for procedural
        // continents (no mask, or outside a regional patch).
        let cond = &t.conditioning;
        let land_used = cond.outside_procedural
            && !cond.masks.iter().any(|m| m.enabled && matches!(m.place, rg_pipeline::mask::Placement::WorldEquirect));
        let mut land = t.land_fraction * 100.0;
        let land_resp = ui.add_enabled(land_used, egui::Slider::new(&mut land, 5.0..=70.0).text("land %").integer());
        if land_resp.changed() {
            t.land_fraction = land / 100.0;
        }
        if !land_used {
            land_resp.on_disabled_hover_text("The imported mask sets the land. Land % applies only to procedural continents outside a regional patch.");
        }
        ui.horizontal(|ui| {
            ui.add(egui::Slider::new(&mut t.plate_count, 4..=30).text("plates"))
                .on_hover_text("A target. Each landmass over 200,000 km² is its own plate, so the result can be higher.");
            if let Some(n) = achieved_plates {
                ui.weak(format!("({n} made)"));
            }
        });
        ui.horizontal(|ui| {
            let mut act = t.active_share * 100.0;
            if ui
                .add(egui::Slider::new(&mut act, 0.0..=60.0).text("active coasts %").integer())
                .on_hover_text("Share of continental coast that is active: a trench offshore and a cordillera or island arc (Andes, Japan). The rest is passive: a wide shelf, no trench (Atlantic). Earth: about 23%.")
                .changed()
            {
                t.active_share = act / 100.0;
            }
            if ui.small_button("All passive").on_hover_text("A young, rifting world: every ocean is opening.").clicked() {
                t.active_share = 0.0;
            }
        });
        ui.add(egui::Slider::new(&mut t.continent_count_hint, 1..=12).text("continents"));
        let mut seas = t.inland_seas * 100.0;
        if ui
            .add(egui::Slider::new(&mut seas, 0.0..=100.0).text("inland seas %").integer())
            .on_hover_text("Share of the basins inside continents that stay seas (the Caspian, the Baltic). The rest are low plains. At 15% there are about as many as on Earth. Drawn coasts ignore it.")
            .changed()
        {
            t.inland_seas = seas / 100.0;
        }
        ui.add(egui::Slider::new(&mut t.mountain_scale, 0.3..=2.0).text("mountains"));
        ui.add(egui::Slider::new(&mut t.roughness, 0.3..=2.0).text("roughness"));
        detail_picker(ui, &mut t.res, t.radius_m);
        app.coasts.can_step = [false, true].map(|redo| crate::people_edits::next_step(app, redo).is_some());
        coasts::coasts_section(app, ui);
        if let Some(redo) = app.coasts.pending_step.take() {
            crate::people_edits::step(app, redo);
        }
        // ---------------------------------------------------------------- erosion
        let e = &mut app.params.erosion;
        ui.checkbox(&mut e.enabled, "River erosion")
            .on_hover_text("Stream-power erosion (Braun & Willett 2013): rivers carve valleys and drainage networks into the tectonic relief.");
        ui.add_enabled_ui(e.enabled, |ui| {
            let a = &mut e.ages;
            ui.add(egui::Slider::new(&mut a.quiet_myr, 0.0..=150.0).text("mountain age Myr"))
                .on_hover_text("Time since the mountains stopped rising. 0: still rising, high and sharp (Himalaya, Andes). 100 and more: worn low and round (Urals, Appalachians).");
            let usual = rg_pipeline::WorldParams::default().erosion.ages.k;
            let mut wear = a.k / usual;
            if ui
                .add(egui::Slider::new(&mut wear, 0.25..=4.0).logarithmic(true).text("erosion ×"))
                .on_hover_text("How fast rivers cut. Low: high, blocky land. High: low land, wide plains.")
                .changed()
            {
                a.k = usual * wear;
            }
            ui.add(egui::Slider::new(&mut a.belt_width, 0.4..=2.0).text("belt width ×"))
                .on_hover_text("How far mountains reach from a closing plate border. Low: narrow ranges like the Alps. High: broad blocks like Tibet.");
            ui.add(egui::Slider::new(&mut a.plateaus, 0.0..=2.0).text("plateaus ×"))
                .on_hover_text("Tablelands (southern Africa) and high plateaus without a river to the sea (Tibet, Altiplano). 0: none.");
            ui.add(egui::Slider::new(&mut e.river_min_area_km2, 2_000.0..=200_000.0).logarithmic(true).text("river km²"))
                .on_hover_text("Smallest drainage area drawn as a river.");
            let drawn = app.params.tectonics.conditioning.is_drawn();
            ui.add(egui::Slider::new(&mut a.glacier_cut, 0.0..=2.0).text("glacier wear ×"))
                .on_hover_text("Glaciers wear cold mountains down, so few stand far above the snow line. 1: as on Earth. 0: not at all.");
            let f = &mut e.fjords;
            ui.checkbox(&mut f.enabled, "Fjords")
                .on_hover_text("Glaciers of the ice ages dug the valleys of cold, steep coasts below the sea, as in Norway, Greenland and Chile.");
            if drawn && f.enabled {
                ui.checkbox(&mut f.on_drawn_coasts, "also on drawn coasts").on_hover_text("They cut into the coast you drew or imported.");
            }
            ui.add_enabled_ui(f.enabled || a.glacier_cut > 0.0, |ui| {
                ui.add(egui::Slider::new(&mut f.colder_c, 0.0..=12.0).text("ice age, °C colder"))
                    .on_hover_text("How cold the coldest ice age was. Earth's was about 6 °C colder than today. More: more fjords, and nearer to the equator, and lower mountains with glacier wear.");
            });
        });
        // The shown world no longer matches the edits (after an undo, a stroke, a toggle).
        let stale = app.world.is_some()
            && app.coasts.history.generated.as_ref().is_some_and(|g| !crate::history::same_edits(g, &app.params.tectonics.conditioning));
        let label = if stale { "Generate world  (edits not applied yet)" } else { "Generate world" };
        let generate = egui::Button::new(egui::RichText::new(label).strong())
            .fill(if stale { theme::ACCENT.linear_multiply(0.85) } else { theme::ACCENT.linear_multiply(0.45) });
        if ui.add_sized([ui.available_width(), 30.0], generate).on_hover_text("G").clicked() {
            app.push(Command::Regenerate);
        }
        world_history_ui(app, ui);
    });

    // ---------------------------------------------------------------- climate
    section(ui, "Planet & climate");
    let mut climate_changed = false;
    ui.add_enabled_ui(!busy, |ui| {
        let p = &mut app.params.planet;
        climate_changed |= ui.add(egui::Slider::new(&mut p.axial_tilt_deg, 0.0..=60.0).text("axial tilt °")).drag_stopped();
        climate_changed |= ui.add(egui::Slider::new(&mut p.rotation_hours, 6.0..=96.0).text("day length h")).drag_stopped();
        climate_changed |= ui.add(egui::Slider::new(&mut p.solar_constant_rel, 0.7..=1.3).text("sunlight ×")).drag_stopped();
        climate_changed |=
            ui.add(egui::Slider::new(&mut p.global_temp_offset_c, -15.0..=15.0).text("temp offset °C")).drag_stopped();
        climate_changed |= ui.add(egui::Slider::new(&mut p.global_precip_mult, 0.3..=2.5).text("rainfall ×")).drag_stopped();
        let rerun = ui.add_enabled(app.world.is_some(), egui::Button::new("Re-run climate"));
        if rerun.clicked() || (climate_changed && app.world.is_some()) {
            app.push(Command::RerunClimate);
        }
    });
    ui.label(egui::RichText::new("Sun, winds, currents and rain, fitted on Earth. Takes a few seconds.").small().color(theme::MUTED));

    // ---------------------------------------------------------------- peoples
    people_card::section(app, ui);

    // ---------------------------------------------------------------- close-ups
    close_ups::controls(app, ui);

    // ---------------------------------------------------------------- view
    section(ui, "View");
    ui.horizontal(|ui| {
        for (label, v) in [("Globe", ViewMode::Globe), ("Map", ViewMode::Map)] {
            if ui.selectable_label(app.view == v, label).on_hover_text("M toggles").clicked() {
                app.push(Command::SetView(v));
            }
        }
    });
    let mut layer = app.layer;
    egui::ComboBox::from_id_salt("layer")
        .width(ui.available_width() - 8.0)
        .selected_text(layer.label())
        .show_ui(ui, |ui| {
            for (n, l) in Layer::ALL.into_iter().enumerate() {
                ui.selectable_value(&mut layer, l, format!("{}  {}", n + 1, l.label()));
            }
        });
    if layer != app.layer {
        app.push(Command::SetLayer(layer));
    }
    ui.add(egui::Slider::new(&mut app.display.exaggeration, 1.0..=60.0).text("relief × (orbit)"))
        .on_hover_text("Vertical exaggeration seen from orbit. It fades to 1.5× as you zoom in to the ground, unless kept below.");
    ui.checkbox(&mut app.display.keep_relief, "Keep relief when zooming in")
        .on_hover_text("Use the same exaggeration at every distance instead of fading to 1.5× near the ground.");
    ui.add(egui::Slider::new(&mut app.style.map_exaggeration, 1.0..=40.0).text("map hillshade"));
    ui.add(egui::Slider::new(&mut app.display.sea_floor, 0.0..=1.0).text("sea floor"))
        .on_hover_text("How much of the sea floor shows through the water. 0 is what a satellite sees.");
    ui.checkbox(&mut app.style.graticule, "Lat/lon grid")
        .on_hover_text("Latitude and longitude lines with degree labels. The spacing adapts to the zoom.");
    people::switches(app, ui);
    ui.checkbox(&mut app.display.legend, "Legend").on_hover_text("Colour key for the active layer, bottom-left of the view.");
    ui.add(
        egui::Slider::new(&mut app.display.max_px_per_texel, 4.0..=512.0)
            .logarithmic(true)
            .text(format!("zoom floor ({:.0} km)", app.zoom_floor_m / 1000.0)),
    )
    .on_hover_text("How far you can zoom in: the screen pixels one texel of the stored terrain may cover. Higher goes closer (and blurrier).");
    if ui.button("Reset view").clicked() {
        app.push(Command::ResetCamera);
    }

    // ---------------------------------------------------------------- files
    section(ui, "File");
    #[cfg(not(target_arch = "wasm32"))]
    {
        let path = app.document.path.as_deref();
        let name = path.and_then(|p| p.file_name()).map_or("not saved yet".into(), |n| n.to_string_lossy());
        let label = ui.label(egui::RichText::new(name).small().color(theme::MUTED));
        if let Some(p) = path {
            label.on_hover_text(p.display().to_string());
        }
    }
    ui.horizontal_wrapped(|ui| {
        if ui.button("Save").on_hover_text("Into the file named above (⌘S). A world that isn't in a file yet gets a new one in ~/RealmGenesis/.").clicked() {
            app.push(Command::SaveWorld);
        }
        if ui.button("Save as…").on_hover_text("Under a name you choose (⇧⌘S).").clicked() {
            app.push(Command::SaveWorldAs);
        }
        ui.add_enabled_ui(!busy, |ui| {
            if ui.button("Open…").on_hover_text("A saved world (⌘O). You can also drop the file on the window.").clicked() {
                app.push(Command::OpenWorld(Open::Ask));
            }
            if ui.button("Open latest").on_hover_text("The world in ~/RealmGenesis/ that was saved last.").clicked() {
                app.push(Command::OpenWorld(Open::Latest));
            }
        });
        let export = if app.exporting() { "Stop export" } else { "Export maps" };
        let hint = "For Blender and After Effects, 8192×4096: heights (16-bit PNG and EXR), colour, land, lake and river masks, states and cultures. For Illustrator: SVG maps with borders, towns and names. Close-ups aren't in them. Goes to ~/RealmGenesis/export-<seed>/";
        if ui.button(export).on_hover_text(hint).clicked() {
            app.push(Command::ExportMaps);
        }
        let region = app.shown_region().is_some();
        let hint = "For Illustrator: what you see now as an SVG map with borders, towns, roads and names, north up. About 15 seconds. Goes to ~/RealmGenesis/export-<seed>/";
        let button = ui.add_enabled(region && !app.exporting(), egui::Button::new("Map of this view"));
        if button.on_hover_text(hint).on_disabled_hover_text("Zoom in first: the view shows too much for one flat map.").clicked() {
            app.push(Command::ExportView);
        }
    });

    // ---------------------------------------------------------------- perf
    section(ui, "Performance");
    let s = &app.stats;
    let fps = match s.fps(crate::app::now_s()) {
        Some(f) => format!("{f:6.0}"),
        None => "  idle".to_string(),
    };
    ui.monospace(format!("fps      {fps}"))
        .on_hover_text("Frames actually presented in the last second. 'idle' = not repainting (nothing is moving).");
    ui.monospace(format!("cpu      {:6.1} ms (worst {:.1})", s.cpu_avg_ms(), s.cpu_worst_ms()))
        .on_hover_text("Time our code spends per frame (UI + render submission), averaged over 2 s. GPU time isn't included.");
    if let Some(w) = app.world.as_ref() {
        ui.monospace(format!("tecton.  {:6.0} ms", w.timings.tectonics_ms));
        ui.monospace(format!("erosion  {:6.0} ms", w.timings.erosion_ms));
        if let Some(hy) = w.hydrology.as_ref().filter(|h| h.stats.grid_res > 0) {
            ui.monospace(format!("Hack h   {:6.2}   θ {:.2}", hy.stats.hack_h, hy.stats.concavity))
                .on_hover_text("Geomorphic checks. Hack's law exponent (real rivers 0.45–0.7) and channel concavity θ (real 0.3–0.7).");
        }
        ui.monospace(format!("climate  {:6.0} ms", w.timings.climate_ms));
    }
    ui.monospace(format!("bake     {:6.0} ms", s.bake_ms));
    if app.view == ViewMode::Globe {
        ui.monospace(format!("tiles    {:>4} drawn  {:>4} cached", s.tiles_drawn, s.tiles_resident))
            .on_hover_text("Terrain tiles on screen / held in memory. Each is 64×64 cells.");
        ui.monospace(format!("loading  {:>4}", s.tiles_in_flight));
        let alt = app.camera.altitude_m();
        let alt = if alt >= 10_000.0 { format!("{:.0} km", alt / 1000.0) } else { format!("{alt:.0} m") };
        ui.monospace(format!("altitude {alt:>8}  relief ×{:.1}", s.exaggeration));
    }
    ui.label(egui::RichText::new(&app.adapter_info).small().color(theme::MUTED));
    ui.add_space(4.0);
    ui.label(
        egui::RichText::new(
            "G generate · Esc cancel · R random · H panel · M map/globe · B peoples · 1–8 layers · drag to move · scroll to zoom · \
             right-drag (or Shift+drag, or two fingers) to tilt and turn",
        )
            .small()
            .color(theme::MUTED),
    );
}

/// Base-grid resolution presets (cube-face cells per edge). Cell size is about
/// `pi/2 * radius / res`, so on an Earth-sized planet Draft is ~52 km and Ultra ~10 km.
const DETAIL_PRESETS: [(&str, u32); 5] =
    [("Draft", 192), ("Normal", 320), ("High", 448), ("XHigh", 640), ("Ultra", 1024)];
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

/// The "Detail" row: preset buttons, a custom slider in km per cell, and a readout.
fn detail_picker(ui: &mut egui::Ui, res: &mut u32, radius_m: f64) {
    // Whether "Custom" is the chosen mode. It's kept in egui's temporary memory, because
    // a custom value can equal a preset's value and the buttons then look the same.
    let mode_id = ui.make_persistent_id("detail_custom_mode");
    let mut custom = ui.data(|d| d.get_temp::<bool>(mode_id)).unwrap_or(false);
    ui.horizontal_wrapped(|ui| {
        ui.label("Detail");
        for (label, preset) in DETAIL_PRESETS {
            if ui.selectable_label(!custom && *res == preset, label).clicked() {
                *res = preset;
                custom = false;
            }
        }
        let is_custom_value = !DETAIL_PRESETS.iter().any(|&(_, r)| r == *res);
        if ui.selectable_label(custom || is_custom_value, "Custom").clicked() {
            custom = true;
        }
    });
    if custom || !DETAIL_PRESETS.iter().any(|&(_, r)| r == *res) {
        let mut km = cell_km(*res, radius_m);
        let min_km = cell_km(DETAIL_MAX_RES, radius_m).ceil();
        let slider = egui::Slider::new(&mut km, min_km..=100.0).logarithmic(true).text("km / cell").max_decimals(1);
        if ui.add(slider).changed() {
            let cells = (std::f64::consts::FRAC_PI_2 * radius_m / 1000.0 / km).round();
            *res = (cells as u32).clamp(DETAIL_MIN_RES, DETAIL_MAX_RES);
        }
    }
    ui.data_mut(|d| d.insert_temp(mode_id, custom));

    let points = 6.0 * (*res as f64 + 1.0).powi(2);
    let gb = estimate_peak_gb(*res);
    let heavy = gb > 2.5;
    ui.label(
        egui::RichText::new(format!(
            "≈ {:.1} km cells · {:.1} M points · est. {} · ~{:.1} GB",
            cell_km(*res, radius_m),
            points / 1.0e6,
            fmt_seconds(estimate_generate_s(*res)),
            gb,
        ))
        .small()
        .color(if heavy { egui::Color32::from_rgb(222, 170, 80) } else { theme::MUTED }),
    )
    .on_hover_text("Estimated peak memory while generating. Above ~2.5 GB, close other heavy apps first.");
    // Coarser than the canonical (Normal) world: no erosion, so it can't disagree with
    // Normal (s04). Matches `rg_pipeline::is_seed_scanner` with the default canonical res.
    if *res < rg_pipeline::WorldParams::default().erosion.canonical_res {
        ui.label(
            egui::RichText::new("Seed scanner: coastlines, plates, biomes, climate. Mountains are carved from Normal up.")
                .small()
                .color(theme::MUTED),
        );
    }
}

/// Rough generation time on Matt's M1 Air. The app took 3.0 s at 320 and 40.5 s at 1024 there with
/// the old land (background thread at utility QoS, s02, n=1 each); land with ages takes 2.2 and 1.7
/// times as long in the cloud container (s10), and the new climate and the people make that 2.7 and
/// 2.0 times longer again (s11): this expects 18 s and 138 s. Not yet measured on the Mac. The web build is single-threaded, so it's several times slower.
fn estimate_generate_s(res: u32) -> f64 {
    let r = (res as f64 / 320.0).powf(2.3);
    let eroded = res >= rg_pipeline::WorldParams::default().erosion.canonical_res;
    let native = if eroded { 9.0 + 9.0 * r } else { 3.0 * r };
    if cfg!(target_arch = "wasm32") { native * 3.0 } else { native }
}

fn fmt_seconds(s: f64) -> String {
    if s < 10.0 { format!("{s:.1} s") } else { format!("{s:.0} s") }
}

fn status_bar(app: &mut RealmApp, ui: &mut egui::Ui) {
    let activity = app.activity(crate::app::now_s());
    let mut toggle_console = false;
    ui.horizontal(|ui| {
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.selectable_label(app.console_open, "Console").on_hover_text("Show what the app is doing (log)").clicked() {
                toggle_console = true;
            }
            if let Some(h) = &app.hover {
                ui.monospace(h);
            }
            // What is left of the width; hovering shows a text that was cut off.
            let status = match &activity {
                Some(a) => egui::RichText::new(a).monospace().small().color(theme::ACCENT),
                None => egui::RichText::new(&app.status).small(),
            };
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| ui.add(egui::Label::new(status).truncate()));
        });
    });
    if toggle_console {
        app.push(Command::ToggleConsole);
    }
}

fn viewport(app: &mut RealmApp, ui: &mut egui::Ui, rs: &egui_wgpu::RenderState) {
    let rect = ui.available_rect_before_wrap();
    let response = ui.allocate_rect(rect, egui::Sense::click_and_drag());
    // The first world is being made: nothing to look at or to move yet.
    if app.world.is_none() && app.generating() {
        ui.painter().rect_filled(rect, 0.0, egui::Color32::from_rgb(4, 5, 9));
        making_first_world(app, ui, rect);
        return;
    }
    let aspect = (rect.width() / rect.height().max(1.0)) as f64;
    let multi = ui.input(|i| i.multi_touch());
    let touching = multi.is_some();
    // R3.3 brush: with a brush active, a primary drag paints instead of panning.
    let lat_lon_at = |app: &RealmApp, p: egui::Pos2| -> Option<(f64, f64)> {
        let fx = ((p.x - rect.left()) / rect.width()) as f64;
        let fy = ((p.y - rect.top()) / rect.height()) as f64;
        match app.view {
            ViewMode::Globe => app.camera.pick(fx, fy, aspect),
            ViewMode::Map => {
                use std::f64::consts::{FRAC_PI_2, PI, TAU};
                let (lon, lat) = app.map.lonlat_at(fx, fy, aspect);
                (lat.abs() <= FRAC_PI_2).then(|| (lat, (lon + PI).rem_euclid(TAU) - PI))
            }
        }
    };
    let primary = response.dragged_by(egui::PointerButton::Primary) && !ui.input(|i| i.modifiers.shift);
    let brush_at = response.interact_pointer_pos().and_then(|p| lat_lon_at(app, p));
    // ⌘ held at the start of a drag: it moves the view, not the patch (s07, Matt: preview
    // the patch on the globe without leaving Move patch).
    let view_key = ui.input(|i| i.modifiers.command) && !app.coasts.dragging_patch();
    let placing = !view_key && coasts::place_drag(
        app,
        response.drag_started_by(egui::PointerButton::Primary),
        primary,
        response.drag_stopped(),
        response.interact_pointer_pos(),
        brush_at,
        rect,
        aspect,
    );
    if app.coasts.brush.is_some() || app.coasts.placing {
        app.people.tool = None; // one tool at a time
        app.close_up_tool.placing = false;
    }
    let painting = placing
        || coasts::paint(app, primary, response.drag_stopped(), brush_at)
        || people_tools::drag(app, primary, response.drag_stopped(), brush_at);
    if painting {
        // The brush owns this drag.
    } else if let (ViewMode::Globe, Some(mt)) = (app.view, multi) {
        // Two fingers: twist to turn, slide up/down to tilt (pinch zoom is handled below).
        app.camera.orbit(-mt.rotation_delta as f64, -mt.translation_delta.y as f64 * 0.005);
    } else if response.dragged() {
        let d = response.drag_delta();
        let rotate = response.dragged_by(egui::PointerButton::Secondary)
            || response.dragged_by(egui::PointerButton::Middle)
            || ui.input(|i| i.modifiers.shift);
        match app.view {
            ViewMode::Globe if rotate => app.camera.orbit(d.x as f64 * 0.006, -d.y as f64 * 0.006),
            ViewMode::Globe => app.camera.pan(d.x as f64, d.y as f64, rect.height() as f64),
            ViewMode::Map => app.map.drag(d.x as f64, d.y as f64, rect.width() as f64),
        }
    }
    if response.hovered() {
        let (mut scroll, zoom, alt) = ui.input(|i| (i.smooth_scroll_delta.y, i.zoom_delta(), i.modifiers.alt));
        // ⌥ + scroll scales an imported patch in "Move patch" mode instead of zooming.
        if coasts::place_scroll(app, scroll, alt) {
            scroll = 0.0;
        }
        let mut factor = 1.0;
        if scroll != 0.0 {
            factor *= (-scroll as f64 * 0.0025).exp();
        }
        if zoom != 1.0 {
            factor /= zoom as f64;
        }
        if factor != 1.0 {
            match app.view {
                ViewMode::Globe => app.camera.zoom(factor),
                ViewMode::Map => app.map.zoom(factor),
            }
        }
    }
    app.hover = response.hover_pos().and_then(|p| {
        let fx = ((p.x - rect.left()) / rect.width()) as f64;
        let fy = ((p.y - rect.top()) / rect.height()) as f64;
        let ll = match app.view {
            ViewMode::Globe => app.camera.pick(fx, fy, aspect),
            ViewMode::Map => {
                use std::f64::consts::{FRAC_PI_2, PI, TAU};
                let (lon, lat) = app.map.lonlat_at(fx, fy, aspect);
                (lat.abs() <= FRAC_PI_2).then(|| (lat, (lon + PI).rem_euclid(TAU) - PI))
            }
        };
        ll.and_then(|(lat, lon)| app.describe(lat, lon))
    });

    app.view_rect = rect;
    let ppp = ui.ctx().pixels_per_point();
    let size_px = [(rect.width() * ppp).round() as u32, (rect.height() * ppp).round() as u32];
    if let Some(id) = app.planet_texture(rs, size_px) {
        ui.painter().image(
            id,
            rect,
            egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)),
            egui::Color32::WHITE,
        );
    }
    let degrees = if app.style.graticule { degree_labels(app, ui, rect, size_px) } else { Vec::new() };
    let mut covered: Vec<egui::Rect> = degrees.iter().map(|(at, text)| egui::Rect::from_min_size(*at, text.size())).collect();
    // The legend's place is last frame's: it is drawn later, over everything.
    covered.extend(app.legend_rect);
    covered.push(egui::Rect::from_min_size(rect.min, egui::vec2(52.0, 52.0))); // the sidebar button
    if app.view == ViewMode::Globe {
        covered.push(egui::Rect::from_min_max(rect.right_top() - egui::vec2(262.0, 0.0), rect.right_top() + egui::vec2(0.0, 48.0)));
    }
    // Before drawing, so that the map and the card change in the same frame.
    coasts::handle_keys(app, ui.ctx());
    if response.clicked()
        && app.coasts.brush.is_none()
        && !app.coasts.placing
        && let Some((lat, lon)) = brush_at
    {
        if app.close_up_tool.placing {
            close_ups::click(app, lat, lon);
        } else if app.people.tool.is_some() {
            people_tools::click(app, lat, lon, response.double_clicked());
        } else {
            people::click(app, response.interact_pointer_pos(), lat, lon);
        }
    }
    people::draw(app, ui, rect, aspect, covered);
    let painter = ui.painter().with_clip_rect(rect);
    for (at, text) in degrees {
        painter.galley_with_override_text_color(at + egui::vec2(1.0, 1.0), text.clone(), egui::Color32::from_black_alpha(190));
        painter.galley(at, text, egui::Color32::WHITE);
    }
    // s06: the imported mask (tint + patch outline) before Generate.
    coasts::ensure_preview(app, ui.ctx());
    coasts::mask_overlay(app, ui, rect, aspect);
    if response.hovered() || response.dragged() {
        coasts::place_cursor(app, ui, rect, aspect, response.hover_pos(), response.dragged());
    }
    // R3.3: strokes, the stroke in progress and the circle cursor while a brush is active.
    let hover_ll = response.hover_pos().or(response.interact_pointer_pos()).and_then(|p| lat_lon_at(app, p));
    if hover_ll.is_some() && (app.coasts.brush.is_some() || app.people.tool.is_some() || app.close_up_tool.placing) {
        ui.ctx().set_cursor_icon(egui::CursorIcon::Crosshair);
    }
    people_tools::overlay(app, ui, rect, aspect, hover_ll);
    if !app.bare_view {
        close_ups::overlay(app, ui, rect, aspect, hover_ll);
    }
    if app.coasts.brush.is_some() {
        coasts::overlay(app, ui, rect, aspect, hover_ll);
    }
    coasts::handle_drops(app, ui, rect);
    // F12 with people on it: the planet with its names, without the buttons and the legend.
    if app.bare_view {
        app.legend_rect = None;
        return;
    }
    people_card::show(app, ui, rect);
    people_tools::bar(app, ui, rect);
    close_ups::bar(app, ui, rect);
    app.legend_rect = app.display.legend.then(|| legend_panel(app.layer, ui, rect));
    // Sidebar toggle, top-left of the viewport. Added after the viewport's drag area so
    // it wins the click.
    let open = app.show_panel.unwrap_or(true);
    let toggle = egui::Button::new(egui::RichText::new(if open { "«" } else { "»" }).size(18.0))
        .fill(theme::PANEL.gamma_multiply(0.85))
        .min_size(egui::vec2(36.0, 36.0));
    let toggle_rect = egui::Rect::from_min_size(rect.min + egui::vec2(8.0, 8.0), egui::vec2(36.0, 36.0));
    if ui
        .put(toggle_rect, toggle)
        .on_hover_text(if open { "Hide controls (H)" } else { "Show controls (H)" })
        .clicked()
    {
        app.push(Command::TogglePanel);
    }
    if app.view == ViewMode::Globe {
        stop_tiles_button(app, ui, rect);
    }
    if let Some(msg) = app.busy {
        let r = egui::Rect::from_center_size(rect.center(), egui::vec2(260.0, 48.0));
        ui.painter().rect_filled(r, 6.0, theme::PANEL.gamma_multiply(0.92));
        ui.painter().text(r.center(), egui::Align2::CENTER_CENTER, msg, egui::FontId::proportional(15.0), theme::TEXT);
    }
    // Repaint for real input only: hovering alone used to keep a 60 fps loop running.
    let input_moving = response.hovered()
        && ui.input(|i| i.pointer.is_moving() || i.smooth_scroll_delta != egui::Vec2::ZERO || i.zoom_delta() != 1.0);
    if response.dragged() || input_moving || touching || app.settling || app.busy.is_some() || app.streaming {
        ui.ctx().request_repaint();
    }
}

/// What the app is doing, in the middle of the empty view.
fn making_first_world(app: &RealmApp, ui: &egui::Ui, rect: egui::Rect) {
    let Some(text) = app.activity(crate::app::now_s()) else { return };
    let text = ui.painter().layout(text, egui::FontId::monospace(14.0), theme::ACCENT, rect.width() - 60.0);
    let r = egui::Rect::from_center_size(rect.center(), text.size() + egui::vec2(36.0, 26.0));
    ui.painter().rect_filled(r, 6.0, theme::PANEL.gamma_multiply(0.92));
    ui.painter().galley(r.min + egui::vec2(18.0, 13.0), text, theme::ACCENT);
}

/// Degree labels for the lat/lon grid and where they go. `size_px` is the planet texture's
/// size, which the lines' spacing was chosen for.
fn degree_labels(app: &RealmApp, ui: &egui::Ui, rect: egui::Rect, size_px: [u32; 2]) -> Vec<(egui::Pos2, std::sync::Arc<egui::Galley>)> {
    use rg_render::graticule::{LabelKind, labels};
    let font = egui::FontId::proportional(11.0);
    let mut out = Vec::new();
    // Labels whose anchor is within this many points of an earlier one are skipped.
    let min_gap = 34.0;
    let mut placed: Vec<egui::Pos2> = Vec::new();
    for l in labels(app.view, &app.camera, &app.map, size_px) {
        let at = egui::pos2(rect.left() + l.fx as f32 * rect.width(), rect.top() + l.fy as f32 * rect.height());
        if placed.iter().any(|p| p.distance(at) < min_gap) {
            continue;
        }
        placed.push(at);
        let (pos, align) = match (app.view, l.kind) {
            (ViewMode::Map, LabelKind::Parallel) => (egui::pos2(rect.left() + 5.0, at.y - 1.0), egui::Align2::LEFT_BOTTOM),
            (ViewMode::Map, LabelKind::Meridian) => (egui::pos2(at.x + 3.0, rect.bottom() - 4.0), egui::Align2::LEFT_BOTTOM),
            (_, LabelKind::Parallel) => (at + egui::vec2(4.0, -2.0), egui::Align2::LEFT_BOTTOM),
            (_, LabelKind::Meridian) => (at + egui::vec2(3.0, 3.0), egui::Align2::LEFT_TOP),
        };
        let text = ui.painter().layout_no_wrap(l.text.clone(), font.clone(), egui::Color32::from_white_alpha(225));
        out.push((align.anchor_size(pos, text.size()).min, text));
    }
    out
}

/// The red "stop background rendering" button, top-right of the viewport (the sidebar can
/// be hidden, so it isn't there). Stopping cancels queued terrain tiles; resuming picks up
/// whatever the view needs.
fn stop_tiles_button(app: &mut RealmApp, ui: &mut egui::Ui, rect: egui::Rect) {
    let paused = app.tiles_paused();
    let (label, fill, tip) = if paused {
        (
            "RESUME BACKGROUND RENDERING",
            theme::SURFACE.gamma_multiply(0.92),
            "Terrain tiles are stopped, so zooming in won't add detail. Click to resume.",
        )
    } else {
        (
            "STOP BACKGROUND RENDERING",
            theme::DANGER,
            "Stop generating terrain tiles in the background and free the CPU. \
             A tile already being built finishes first (under a second).",
        )
    };
    let size = egui::vec2(250.0, 32.0);
    // Right-aligned, but never over the sidebar toggle at the top-left.
    let x = (rect.right() - size.x - 8.0).max(rect.left() + 52.0);
    let r = egui::Rect::from_min_size(egui::pos2(x, rect.top() + 8.0), size);
    let button = egui::Button::new(egui::RichText::new(label).strong().color(egui::Color32::WHITE)).fill(fill);
    if ui.put(r, button).on_hover_text(tip).clicked() {
        app.push(Command::ToggleTileStreaming);
    }
}

/// Colour key for the active layer: a compact translucent panel, bottom-left of the view.
/// Returns the place it takes.
fn legend_panel(layer: Layer, ui: &egui::Ui, rect: egui::Rect) -> egui::Rect {
    use rg_pipeline::legend::{Legend, legend};
    let painter = ui.painter().with_clip_rect(rect);
    let font = egui::FontId::proportional(11.0);
    let title_font = egui::FontId::proportional(12.0);
    let pad = 8.0;
    let line = 15.0;
    let rgb = |c: [u8; 3]| egui::Color32::from_rgb(c[0], c[1], c[2]);
    let measure = |text: &str, f: &egui::FontId| {
        painter.layout_no_wrap(text.to_string(), f.clone(), theme::TEXT).size()
    };
    let draw_panel = |size: egui::Vec2| {
        let r = egui::Rect::from_min_size(egui::pos2(rect.left() + 8.0, rect.bottom() - 8.0 - size.y), size);
        painter.rect_filled(r, 6.0, theme::PANEL.gamma_multiply(0.82));
        r
    };
    match legend(layer) {
        Legend::Ramp { title, unit, min, max, ticks, colour_at } => {
            let (bar_w, bar_h) = (14.0, 190.0);
            let labels: Vec<String> = ticks.iter().map(|t| format!("{t:.0}")).collect();
            let label_w = labels.iter().map(|l| measure(l, &font).x).fold(0.0, f32::max);
            let title_text = format!("{title} ({unit})");
            let w = (bar_w + 6.0 + label_w).max(measure(&title_text, &title_font).x) + 2.0 * pad;
            let r = draw_panel(egui::vec2(w, bar_h + line + 2.0 * pad + 4.0));
            painter.text(r.min + egui::vec2(pad, pad), egui::Align2::LEFT_TOP, &title_text, title_font.clone(), theme::TEXT);
            let bar_top = r.top() + pad + line + 4.0;
            let steps = bar_h as usize;
            let y_of = |v: f32| bar_top + (1.0 - (v - min) / (max - min)) * bar_h;
            for i in 0..steps {
                let v = max - (i as f32 + 0.5) / steps as f32 * (max - min);
                let y = bar_top + i as f32;
                let bar = egui::Rect::from_min_size(egui::pos2(r.left() + pad, y), egui::vec2(bar_w, 1.0));
                painter.rect_filled(bar, 0.0, rgb(colour_at(v)));
            }
            for (t, text) in ticks.iter().zip(&labels) {
                let y = y_of(*t);
                let x = r.left() + pad + bar_w;
                painter.line_segment([egui::pos2(x - 3.0, y), egui::pos2(x + 2.0, y)], (1.0, theme::TEXT));
                painter.text(egui::pos2(x + 5.0, y), egui::Align2::LEFT_CENTER, text, font.clone(), theme::TEXT);
            }
            r
        }
        Legend::Swatches { title, items } => {
            // Two columns when the list is long.
            let cols = if items.len() > 16 { 2 } else { 1 };
            let rows = items.len().div_ceil(cols);
            let col_w: Vec<f32> =
                items.chunks(rows).map(|c| c.iter().map(|(_, l)| measure(l, &font).x).fold(0.0, f32::max) + 20.0).collect();
            let w = (col_w.iter().sum::<f32>() + 8.0 * (cols as f32 - 1.0)).max(measure(title, &title_font).x) + 2.0 * pad;
            let r = draw_panel(egui::vec2(w, line * (rows as f32 + 1.0) + 2.0 * pad + 2.0));
            painter.text(r.min + egui::vec2(pad, pad), egui::Align2::LEFT_TOP, title, title_font.clone(), theme::TEXT);
            let mut x = r.left() + pad;
            for (chunk, cw) in items.chunks(rows).zip(&col_w) {
                for (n, (c, text)) in chunk.iter().enumerate() {
                    let y = r.top() + pad + line + 2.0 + n as f32 * line;
                    let sw = egui::Rect::from_min_size(egui::pos2(x, y + 2.0), egui::vec2(12.0, 11.0));
                    painter.rect_filled(sw, 2.0, rgb(*c));
                    painter.rect_stroke(sw, 2.0, (1.0, egui::Color32::from_white_alpha(60)), egui::StrokeKind::Inside);
                    painter.text(egui::pos2(x + 17.0, y + line / 2.0), egui::Align2::LEFT_CENTER, text, font.clone(), theme::TEXT);
                }
                x += cw + 8.0;
            }
            r
        }
        Legend::Caption(text) => {
            let galley = painter.layout(text.to_string(), font.clone(), theme::TEXT, 230.0);
            let r = draw_panel(galley.size() + egui::vec2(2.0 * pad, 2.0 * pad));
            painter.galley(r.min + egui::vec2(pad, pad), galley, theme::TEXT);
            r
        }
    }
}

/// The worlds generated this session (their parameters; going back regenerates, which is
/// exact because generation is deterministic). Newest first.
fn world_history_ui(app: &mut RealmApp, ui: &mut egui::Ui) {
    if app.world_history.len() < 2 {
        return;
    }
    let mut restore = None;
    egui::CollapsingHeader::new(format!("World history ({})", app.world_history.len()))
        .id_salt("world-history")
        .show(ui, |ui| {
            for (i, p) in app.world_history.iter().enumerate().rev() {
                let c = &p.tectonics.conditioning;
                let edits = c.strokes.iter().filter(|s| s.applies(p.tectonics.seed)).count() + c.masks.len();
                let src = if !c.masks.is_empty() { "import" } else if !c.outside_procedural { "blank" } else if c.strict { "strict" } else { "procedural" };
                ui.horizontal(|ui| {
                    ui.label(
                        egui::RichText::new(format!("seed {} · {} cells · {src} · {edits} edits", p.tectonics.seed, p.tectonics.res))
                            .small(),
                    );
                    if ui.small_button("Restore").on_hover_text("Bring back these settings and edits, and regenerate").clicked() {
                        restore = Some(i);
                    }
                });
            }
        });
    if let Some(i) = restore {
        // Names stay: they belong to their seed, not to a moment.
        let edits = std::mem::take(&mut app.params.alive.edits);
        app.params = app.world_history[i].clone();
        app.params.alive.edits = edits;
        coasts::after_params_replaced(app);
        app.push(Command::Regenerate);
    }
}
