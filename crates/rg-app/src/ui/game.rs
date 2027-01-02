//! A piece of the world as a landscape for a game engine or Blender (`rg_pipeline::export_game`).

use super::widgets::{main_button, note, Slide};
use super::close_ups;
use crate::app::RealmApp;
use crate::commands::Command;
use rg_geo::Window;
use rg_pipeline::export_game::{Engine, USUAL_TALLER, USUAL_WIDTH_M};
use rg_pipeline::close_up::kept;
use rg_pipeline::World;

pub struct Game {
    pub engine: Engine,
    /// Number of the close-up. `None`: what the view shows.
    pub close_up: Option<u32>,
    /// The user wants the view, although there are close-ups.
    view: bool,
    /// Place in `Engine::sizes`.
    pub size: usize,
    pub width_km: f64,
    pub taller: f64,
}

impl Default for Game {
    fn default() -> Self {
        Self { engine: Engine::Godot, close_up: None, view: false, size: 2, width_km: USUAL_WIDTH_M / 1000.0, taller: USUAL_TALLER }
    }
}

/// The square of ground in the middle of the view.
pub fn seen(app: &RealmApp) -> Option<Window> {
    let world = app.world.as_ref()?;
    let view = app.shown_region()?;
    let ([lat, lon], radius_m) = (view.centre_deg, world.params.tectonics.radius_m);
    // Larger squares would be bent too much.
    let size_m = view.size_km[0].min(view.size_km[1]) * 1000.0;
    (size_m < 0.5 * radius_m).then(|| Window::new(lat, lon, size_m, 16, radius_m))
}

fn close_up_name(world: &World, w: &Window) -> String {
    format!("{} · {:.0} km", close_ups::place_name(world, w), w.size_m / 1000.0)
}

pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    let Some(world) = app.world.clone() else {
        ui.label(note("Make a world first."));
        return;
    };
    let seen = seen(app);
    let g = &mut app.game;
    // The last close-up that was made, unless the user chose. The view only if it can be taken.
    g.view &= seen.is_some();
    if g.view {
        g.close_up = None;
    } else if !kept(&world).any(|c| Some(c.id) == g.close_up) {
        g.close_up = kept(&world).last().map(|c| c.id);
    }
    let chosen = kept(&world).find(|c| Some(c.id) == g.close_up).map(|c| c.window);
    let wide = ui.available_width();
    let view = "What you see now";
    let words = chosen.map_or(view.into(), |w| close_up_name(&world, &w));
    egui::ComboBox::from_id_salt("game place").width(wide).selected_text(words).show_ui(ui, |ui| {
        for c in kept(&world) {
            if ui.selectable_value(&mut g.close_up, Some(c.id), close_up_name(&world, &c.window)).clicked() {
                g.view = false;
            }
        }
        let on_view = ui.add_enabled(seen.is_some(), egui::Button::selectable(g.close_up.is_none(), view));
        if on_view.on_disabled_hover_text("Zoom in first: this shows too much").clicked() {
            g.view = true;
        }
    });
    if chosen.is_none() {
        ui.label(note("Make a close-up under Land for valleys, ridges and small rivers. Without one the ground is smooth."));
    }
    egui::ComboBox::from_id_salt("engine").width(wide).selected_text(g.engine.title()).show_ui(ui, |ui| {
        for e in Engine::ALL {
            ui.selectable_value(&mut g.engine, e, e.title());
        }
    });
    let sizes = g.engine.sizes();
    g.size = g.size.min(sizes.len() - 1);
    Slide::new("Width in the game", 1.0..=100.0).decimals(1).suffix(" km").logarithmic().show(ui, &mut g.width_km);
    Slide::new("Heights", 0.5..=10.0).decimals(1).suffix(" ×").logarithmic().show(ui, &mut g.taller);
    if let Some(w) = chosen.or(seen) {
        ui.label(note(format!("{:.0} km become {:.1} km. A point every {:.1} m.", w.size_m / 1000.0, g.width_km, g.width_km * 1000.0 / (sizes[g.size] - 1) as f64)));
    }
    let mut export = false;
    let idle = app.export_job.is_none();
    ui.horizontal(|ui| {
        egui::ComboBox::from_id_salt("game points").width(130.0).selected_text(format!("{0} × {0}", sizes[g.size])).show_ui(ui, |ui| {
            for (k, n) in sizes.iter().enumerate() {
                ui.selectable_value(&mut g.size, k, format!("{n} × {n}"));
            }
        });
        let on = idle && (chosen.is_some() || seen.is_some());
        let hint = "A folder with heights, colors, masks for woods, grass, rock, snow and water, and a README with the steps for this program.";
        if main_button(ui, "Export", ui.available_width(), on).on_hover_text(hint).clicked() {
            export = true;
        }
    });
    if export {
        app.push(Command::ExportGame);
    }
}
