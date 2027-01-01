//! The window Performance: how fast the planet is drawn, what takes the time, X-ray views, the log.

use super::widgets::{Slide, group, more, note};
use super::theme;
use crate::app::RealmApp;
use crate::commands::Command;
use rg_render::{ViewMode, Xray};

const XRAYS: [(Xray, &str, &str); 5] = [
    (Xray::Off, "Off", "The picture as it is"),
    (Xray::Light, "Light", "Light and shadow on white ground"),
    (Xray::Slopes, "Slopes", "Which way the ground faces, as the light sees it. Globe only."),
    (Xray::Triangles, "Triangles", "The shape itself, without what is only painted on. Globe only."),
    (Xray::Detail, "Detail", "How fine the ground is that is known here: gray is the planet's own, close-ups go from blue to red"),
];

pub fn window(app: &mut RealmApp, ui: &egui::Ui) {
    let mut open = app.shell.developer;
    egui::Window::new("Performance").open(&mut open).default_width(330.0).default_pos(egui::pos2(400.0, 170.0)).show(ui.ctx(), |ui| contents(app, ui));
    app.shell.developer = open;
}

/// Green up to 60 frames per second, red below 20.
fn speed(ms: f32) -> egui::Color32 {
    if ms <= 17.0 {
        theme::GOOD
    } else if ms <= 50.0 {
        theme::TEXT
    } else {
        theme::BAD
    }
}

fn line(ui: &mut egui::Ui, name: &str, value: String, colour: egui::Color32, tip: &str) {
    ui.horizontal(|ui| {
        ui.scope(|ui| {
            ui.set_width(120.0);
            ui.label(note(name)).on_hover_text(tip);
        });
        ui.label(egui::RichText::new(value).monospace().color(colour)).on_hover_text(tip);
    });
}

fn contents(app: &mut RealmApp, ui: &mut egui::Ui) {
    let s = &app.stats;
    let fps = s.fps(crate::app::now_s());
    line(ui, "Frames per second", fps.map_or("resting".into(), |f| format!("{f:.0}")), fps.map_or(theme::MUTED, |f| speed(1000.0 / f.max(1.0))), "Frames shown in the last second. Nothing is drawn while nothing moves.");
    match s.frame_time {
        Some(t) => {
            let [shape, colours] = t.ms;
            let split = if app.view == ViewMode::Globe { format!("{:.1} ms  (shape {shape:.1}, colors {colours:.1})", shape + colours) } else { format!("{colours:.1} ms") };
            line(ui, "Graphics card", split, speed(shape + colours), "What the planet takes, by the card's own clock. 16 ms is 60 frames per second.");
        }
        None => line(ui, "Graphics card", "doesn't say".into(), theme::MUTED, "This card has no clock for it. \"Measure this view\" works all the same."),
    }
    line(ui, "Processor", format!("{:.1} ms, at worst {:.1}", s.cpu_avg_ms(), s.cpu_worst_ms()), speed(s.cpu_avg_ms()), "What the app itself takes per frame: names, borders, buttons, handing out the work. Over 2 seconds.");
    line(ui, "Picture", format!("{} x {}, {:.0}%", s.drawn_px[0], s.drawn_px[1], s.drawn_share * 100.0), theme::TEXT, "Pixels the planet is drawn with, and how many that is of the screen's along a side.");
    if app.view == ViewMode::Globe {
        line(ui, "Terrain tiles", format!("{} drawn, {} kept, {} to come", s.tiles_drawn, s.tiles_resident, s.tiles_in_flight), theme::TEXT, "Each is 64 x 64 cells.");
        let alt = app.camera.altitude_m();
        let alt = if alt >= 10_000.0 { format!("{:.0} km", alt / 1000.0) } else { format!("{alt:.0} m") };
        line(ui, "Height", format!("{alt}, relief x{:.1}", s.exaggeration), theme::TEXT, "How high you are, and how exaggerated the mountains.");
    }
    ui.label(note(&app.adapter_info));
    ui.add_space(4.0);

    group(ui, "Faster", |ui| {
        let r = &mut app.sharpness;
        Slide::new("Sharpness", 0.3..=1.0).decimals(2).ends("soft, fast", "sharp").tip("Pixels the planet is drawn with. Half of them along a side takes about a quarter of the time.").show_f32(ui, &mut r.share, 1.0);
        ui.checkbox(&mut r.softer_moving, "Softer while moving").on_hover_text("Only if the graphics card can't keep up. When the view rests it is sharp again.");
        let mut running = !app.tiles_paused();
        if ui.checkbox(&mut running, "Make terrain in the background").on_hover_text("Off frees the processor: zooming in then adds no detail.").changed() {
            app.push(Command::ToggleTileStreaming);
        }
    });
    group(ui, "Switch off to see what it costs", |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.checkbox(&mut app.clouds.on, "Clouds");
            ui.checkbox(&mut app.display.light, "Light and shadow");
            ui.checkbox(&mut app.style.river_lines, "Rivers up close");
            ui.checkbox(&mut app.people.shown, "People");
            ui.checkbox(&mut app.scenery.on, "Towns and woods in 3D");
        });
        ui.add_enabled_ui(app.world.is_some() && !app.generating(), |ui| {
            if ui.button("Measure this view").on_hover_text("Draws it again and again, without one thing after another and with other layers. The app stands still for some seconds.").clicked() {
                app.push(Command::MeasureDrawing);
            }
        });
        if let Some(done) = &app.measured {
            let text = done.text(&app.adapter_info);
            egui::ScrollArea::horizontal().id_salt("measured").show(ui, |ui| ui.label(egui::RichText::new(&text).monospace().small()));
            if ui.button("Copy").on_hover_text("As text, for a report").clicked() {
                ui.ctx().copy_text(text);
            }
        }
    });
    group(ui, "X-ray", |ui| {
        ui.horizontal_wrapped(|ui| {
            for (xray, name, tip) in XRAYS {
                ui.selectable_value(&mut app.style.xray, xray, name).on_hover_text(tip);
            }
        });
    });
    more(ui, |ui| {
        if let Some(w) = app.world.as_ref() {
            ui.monospace(format!("world    {:6} cells per face, {} plates", w.params.tectonics.res, w.tectonics.plates.len()));
            ui.monospace(format!("tecton.  {:6.0} ms", w.timings.tectonics_ms));
            ui.monospace(format!("erosion  {:6.0} ms", w.timings.erosion_ms));
            if let Some(hy) = w.hydrology.as_ref().filter(|h| h.stats.grid_res > 0) {
                ui.monospace(format!("Hack h   {:6.2}   θ {:.2}", hy.stats.hack_h, hy.stats.concavity))
                    .on_hover_text("Geomorphic checks. Hack's law exponent (real rivers 0.45–0.7) and channel concavity θ (real 0.3–0.7).");
            }
            ui.monospace(format!("climate  {:6.0} ms", w.timings.climate_ms));
        }
        ui.monospace(format!("bake     {:6.0} ms", app.stats.bake_ms));
        ui.add(egui::Slider::new(&mut app.display.max_px_per_texel, 4.0..=512.0).logarithmic(true).text(format!("closest zoom ({:.0} km)", app.zoom_floor_m / 1000.0)))
            .on_hover_text("How far you can zoom in: the screen pixels one texel of the stored terrain may cover. Higher goes closer (and blurrier).");
        egui::ScrollArea::vertical().id_salt("log").stick_to_bottom(true).auto_shrink([false, false]).max_height(160.0).show(ui, |ui| {
            for line in app.console.lines() {
                ui.label(egui::RichText::new(line).monospace().small());
            }
        });
    });
}
