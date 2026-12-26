//! For whoever works on the app: how fast it draws, how long the last world took, the log.

use crate::app::RealmApp;
use crate::commands::Command;
use rg_render::ViewMode;

pub fn window(app: &mut RealmApp, ui: &egui::Ui) {
    let mut open = app.shell.developer;
    egui::Window::new("Developer").open(&mut open).default_width(330.0).default_pos(egui::pos2(380.0, 120.0)).show(ui.ctx(), |ui| contents(app, ui));
    app.shell.developer = open;
}

fn contents(app: &mut RealmApp, ui: &mut egui::Ui) {
    let s = &app.stats;
    let fps = s.fps(crate::app::now_s()).map_or("  idle".to_string(), |f| format!("{f:6.0}"));
    ui.monospace(format!("fps      {fps}")).on_hover_text("Frames actually presented in the last second. 'idle' = not repainting (nothing is moving).");
    ui.monospace(format!("cpu      {:6.1} ms (worst {:.1})", s.cpu_avg_ms(), s.cpu_worst_ms()))
        .on_hover_text("Time our code spends per frame (UI + render submission), averaged over 2 s. GPU time isn't included.");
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
    ui.monospace(format!("bake     {:6.0} ms", s.bake_ms));
    if app.view == ViewMode::Globe {
        ui.monospace(format!("tiles    {:>4} drawn  {:>4} cached  {:>3} loading", s.tiles_drawn, s.tiles_resident, s.tiles_in_flight))
            .on_hover_text("Terrain tiles on screen / held in memory / being made. Each is 64×64 cells.");
        let alt = app.camera.altitude_m();
        let alt = if alt >= 10_000.0 { format!("{:.0} km", alt / 1000.0) } else { format!("{alt:.0} m") };
        ui.monospace(format!("altitude {alt:>8}  relief ×{:.1}", s.exaggeration));
    }
    ui.label(super::widgets::note(&app.adapter_info));
    let mut running = !app.tiles_paused();
    if ui.checkbox(&mut running, "Make terrain tiles in the background").on_hover_text("Off frees the CPU: zooming in then adds no detail.").changed() {
        app.push(Command::ToggleTileStreaming);
    }
    ui.add(egui::Slider::new(&mut app.display.max_px_per_texel, 4.0..=512.0).logarithmic(true).text(format!("closest zoom ({:.0} km)", app.zoom_floor_m / 1000.0)))
        .on_hover_text("How far you can zoom in: the screen pixels one texel of the stored terrain may cover. Higher goes closer (and blurrier).");
    ui.separator();
    egui::ScrollArea::vertical().stick_to_bottom(true).auto_shrink([false, false]).max_height(180.0).show(ui, |ui| {
        for line in app.console.lines() {
            ui.label(egui::RichText::new(line).monospace().small());
        }
    });
}
