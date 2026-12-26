//! The Map tab: what can be taken away, and for what.

use super::icons;
use super::widgets::{action, group, note};
use crate::app::RealmApp;
use crate::commands::Command;

pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    #[cfg(not(target_arch = "wasm32"))]
    group(ui, "Finished map", |ui| super::finished_map::section(app, ui));
    group(ui, "Export", |ui| export(app, ui));
    #[cfg(not(target_arch = "wasm32"))]
    group(ui, "For games and 3D", |ui| super::game::section(app, ui));
}

fn export(app: &mut RealmApp, ui: &mut egui::Ui) {
    let (world, idle) = (app.world.is_some(), !app.exporting());
    let people = app.world.as_ref().is_some_and(|w| w.alive.is_some());
    let mut stop = false;
    if let Some(job) = &app.export_job {
        ui.horizontal(|ui| {
            if ui.button("Stop").clicked() {
                stop = true;
            }
            ui.add(egui::ProgressBar::new(job.percent() as f32 / 100.0).text("Exporting"));
        });
    }
    if stop {
        app.push(Command::ExportMaps); // sent again, it stops
    }
    if action(ui, world, icons::IMAGE, "Picture of this view", "PNG, as you see it, without the buttons (F12)").clicked() {
        app.push(Command::SaveScreenshot);
    }
    let region = app.shown_region().is_some();
    let r = action(ui, world && idle && region, icons::MAP, "Plain map of this view", "SVG for Illustrator: coasts, borders, towns, roads, names. About 15 seconds");
    if r.on_disabled_hover_text("Zoom in first: this shows too much for one flat map.").clicked() {
        app.push(Command::ExportView);
    }
    let hint = "Heights (16-bit PNG and EXR), color, masks for land, lakes, rivers, states and cultures, 8192×4096, and SVG maps of the whole world. Close-ups aren't in them; each has its own Export in Land.";
    if action(ui, world && idle, icons::LAYERS, "The whole world", "Layers for Blender and After Effects, and SVG maps").on_hover_text(hint).clicked() {
        app.push(Command::ExportMaps);
    }
    let flat = app.finished_maps.wishes.kind.label();
    let hint = "SVG with a grid, and pictures of heights and color, 8192 pixels wide. Choose another kind of map under Finished map, Whole world.";
    if action(ui, world && idle, icons::GLOBE, "The world on paper", &format!("Laid flat as chosen above: {flat}")).on_hover_text(hint).clicked() {
        app.push(Command::ExportFlat);
    }
    let hint = "States, towns, travel times, climate and rivers as text (JSON). Made to be read by a language model that helps you write. A town's or state's card writes one for its surroundings.";
    if action(ui, people, icons::PEOPLE, "Facts for stories", "A gazetteer of the whole world").on_hover_text(hint).clicked() {
        app.push(Command::ExportGazetteer(rg_pipeline::alive::Scope::World));
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        ui.label(note("Everything goes into the RealmGenesis folder in your home folder."));
        if ui.button(format!("{}  Open the folder", icons::OPEN)).clicked() {
            app.push(Command::ShowFolder);
        }
    }
}
