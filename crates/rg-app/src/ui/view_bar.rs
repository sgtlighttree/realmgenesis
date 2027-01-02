//! What floats over the planet: how it is shown (top left), and zoom and scale (bottom right).

use super::widgets::{Slide, glass, more, note, segments};
use super::{icons, layers, measure, people, theme};
use crate::app::RealmApp;
use crate::commands::Command;
use egui::{Area, Id, Popup, PopupCloseBehavior, Rect, RichText};
use rg_geo::ProjectionKind;
use rg_render::ViewMode;

/// Globe or map, the colours, what is drawn over them, the ruler. Returns its place.
pub fn top(app: &mut RealmApp, ui: &egui::Ui, view: Rect) -> Rect {
    let at = view.left_top() + egui::vec2(10.0, 10.0);
    let r = Area::new(Id::unique("view-bar")).fixed_pos(at).constrain_to(view).show(ui.ctx(), |ui| {
        glass().show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 5.0;
                if !app.show_panel.unwrap_or(true) && ui.button(icons::SIDEBAR).on_hover_text("Show the panel (H)").clicked() {
                    app.push(Command::TogglePanel);
                }
                let mut v = app.view;
                if segments(ui, &mut v, &[(ViewMode::Globe, &format!("{}  Globe", icons::GLOBE), "M"), (ViewMode::Map, &format!("{}  Map", icons::MAP), "M")]) {
                    app.push(Command::SetView(v));
                }
                if app.view == ViewMode::Map {
                    projections(app, ui);
                }
                colours(app, ui);
                let hint = "Draw this view as a finished map in the same style, with title, frame and legend, to save as a picture, PDF or SVG";
                if app.map_look.is_some() && app.world.is_some() && ui.button(format!("{}  Finish", icons::PALETTE)).on_hover_text(hint).clicked() {
                    super::finished_map::finish_view(app);
                }
                shown(app, ui);
                let on = app.shell.measure.is_some();
                if ui.add(egui::Button::selectable(on, format!("{}  Measure", icons::RULER))).on_hover_text("Distances, days of travel, areas").clicked() {
                    measure::take(app, !on);
                }
            });
        });
        layers::months(app, ui);
    });
    r.response.rect
}

/// Where egui's memory, which eframe keeps between starts, holds the kind of flat map.
fn projection_id() -> Id {
    Id::unique("projection")
}

/// The kind of flat map chosen last.
pub fn last_projection(ctx: &egui::Context) -> ProjectionKind {
    let key = ctx.data_mut(|d| d.get_persisted::<String>(projection_id()));
    key.and_then(|k| ProjectionKind::from_key(&k)).unwrap_or_default()
}

fn projections(app: &mut RealmApp, ui: &mut egui::Ui) {
    let r = ui.button(format!("{}  {}", app.map.kind().label(), icons::DOWN)).on_hover_text("How the round planet is laid out flat");
    Popup::menu(&r).show(|ui| {
        ui.set_min_width(210.0);
        for kind in ProjectionKind::ALL {
            let choice = egui::Button::selectable(app.map.kind() == kind, kind.label()).wrap_mode(egui::TextWrapMode::Extend);
            if ui.add(choice).on_hover_text(kind.good_for()).clicked() {
                app.flight = None;
                app.map.change(kind, app.view_aspect);
                ui.data_mut(|d| d.insert_persisted(projection_id(), kind.key().to_string()));
            }
        }
        theme::popup_edge(ui);
    });
}

fn colours(app: &mut RealmApp, ui: &mut egui::Ui) {
    let r = ui.button(layers::title(app)).on_hover_text("What the colors show");
    Popup::menu(&r).show(|ui| {
        ui.set_min_width(210.0);
        layers::choices(app, ui);
        theme::popup_edge(ui);
    });
}

fn shown(app: &mut RealmApp, ui: &mut egui::Ui) {
    let r = ui.button(format!("{}  Show  {}", icons::EYE, icons::DOWN)).on_hover_text("What is drawn over the colors");
    Popup::from_toggle_button_response(&r).close_behavior(PopupCloseBehavior::CloseOnClickOutside).show(|ui| {
        ui.set_width(250.0);
        people::switches(app, ui);
        ui.separator();
        layers::over(app, ui);
        ui.separator();
        ui.checkbox(&mut app.display.legend, "Legend").on_hover_text("What the colors mean, bottom left.");
        ui.checkbox(&mut app.style.graticule, "Latitude and longitude");
        ui.separator();
        ui.add_enabled(!cfg!(target_arch = "wasm32"), egui::Checkbox::new(&mut app.scenery.on, "Towns and woods in 3D")).on_hover_text("On the globe, when you are down to a few kilometers: houses, streets, fields and trees, as this world's people, rivers and climate have them.");
        let mut night = app.style.night > 0.5;
        if ui.checkbox(&mut night, "Night").on_hover_text("The globe by the light of a full moon. Close to the ground there are lamps in the windows of the towns.").changed() {
            app.style.night = night as u8 as f32;
        }
        ui.checkbox(&mut app.clouds.on, "Clouds").on_hover_text("The weather of one day, from this planet's own winds, warmth and rain. On the layer Satellite; they fade away as you come closer.");
        if app.clouds.on {
            ui.horizontal(|ui| {
                if ui.button("Another day").on_hover_text("Other weather. Choose the month above the globe.").clicked() {
                    app.clouds.day += 1;
                }
                ui.checkbox(&mut app.clouds.moving, "Drift").on_hover_text("They go with the wind, 20 minutes in a second. The app keeps drawing, which costs power.");
            });
        }
        ui.separator();
        Slide::new("Height of the relief", 1.0..=60.0).suffix(" ×").tip("Mountains are drawn this many times as high, seen from far away. Close to the ground it fades to 1.5 ×.").show(ui, &mut app.display.exaggeration);
        Slide::new("Sea floor", 0.0..=1.0).decimals(1).ends("hidden", "clear").tip("How much of it shows through the water. 0 is what a satellite sees.").show_f32(ui, &mut app.display.sea_floor, 1.0);
        more(ui, |ui| {
            ui.checkbox(&mut app.display.keep_relief, "The same relief close to the ground");
            Slide::new("Shading of the flat map", 1.0..=40.0).show_f32(ui, &mut app.style.map_exaggeration, 1.0);
        });
        ui.separator();
        ui.checkbox(&mut app.shell.developer, "Performance").on_hover_text("How fast the planet is drawn, what takes the time, and X-ray views for finding faults.");
        theme::popup_edge(ui);
    });
}

/// Zoom, north, the whole planet and the scale. Returns its place.
pub fn corner(app: &mut RealmApp, ui: &egui::Ui, view: Rect) -> Rect {
    let at = view.right_bottom() - egui::vec2(10.0, 10.0);
    let r = Area::new(Id::unique("view-corner")).pivot(egui::Align2::RIGHT_BOTTOM).fixed_pos(at).constrain_to(view).show(ui.ctx(), |ui| {
        glass().show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 3.0;
                scale(app, ui);
                ui.add_space(6.0);
                let button = |ui: &mut egui::Ui, icon: &str, tip: &str| ui.add(egui::Button::new(RichText::new(icon).size(15.0)).min_size(egui::vec2(30.0, 28.0))).on_hover_text(tip).clicked();
                let zoom = [(icons::MINUS, "Farther away", 1.5), (icons::PLUS, "Closer", 1.0 / 1.5)].into_iter().find_map(|(i, t, f)| button(ui, i, t).then_some(f));
                if let Some(f) = zoom {
                    match app.view {
                        ViewMode::Globe => app.camera.zoom(f),
                        ViewMode::Map => app.map.zoom(f, [0.5, 0.5], app.view_aspect),
                    }
                }
                if app.view == ViewMode::Globe && (app.camera.heading.abs() > 0.01 || app.camera.tilt > 0.01) && button(ui, icons::COMPASS, "North up, seen from above") {
                    (app.camera.heading, app.camera.tilt) = (0.0, 0.0);
                }
                if button(ui, icons::HOME, "The whole planet") {
                    app.push(Command::ResetCamera);
                }
            });
        });
    });
    r.response.rect
}

/// Ground size of a screen point in the middle of the view, km. On the flat map from west to east.
pub fn km_per_point(app: &RealmApp) -> f64 {
    let rect = app.view_rect;
    let radius_km = app.style.radius_m / 1000.0;
    match app.view {
        ViewMode::Globe => app.camera.metres_per_px(rect.height() as f64) / 1000.0,
        ViewMode::Map => match app.map.plain() {
            Some(m) => m.width_rad * radius_km * m.center_lat.cos().max(0.02) / rect.width().max(1.0) as f64,
            None => app.map.on(app.view_aspect).ground_across() * radius_km / rect.width().max(1.0) as f64,
        },
    }
}

/// The largest of 1, 2, 5, 10, 20… that isn't above `most`.
fn round_below(most: f64) -> f64 {
    let ten = 10f64.powf(most.max(1e-6).log10().floor());
    [5.0, 2.0].into_iter().map(|k| k * ten).find(|v| *v <= most).unwrap_or(ten)
}

fn scale(app: &RealmApp, ui: &mut egui::Ui) {
    const WIDEST: f64 = 120.0;
    let km_per_pt = km_per_point(app);
    if app.world.is_none() || !km_per_pt.is_finite() || km_per_pt <= 0.0 {
        return;
    }
    let km = round_below(WIDEST * km_per_pt);
    let width = (km / km_per_pt) as f32;
    let text = if km >= 1.0 { format!("{} km", super::people_card::grouped(km as u64)) } else { format!("{:.0} m", km * 1000.0) };
    let (rect, r) = ui.allocate_exact_size(egui::vec2(WIDEST as f32 + 12.0, 28.0), egui::Sense::hover());
    let p = ui.painter();
    let (left, right, y) = (rect.right() - 4.0 - width, rect.right() - 4.0, rect.bottom() - 6.0);
    p.text(egui::pos2((left + right) / 2.0, y - 4.0), egui::Align2::CENTER_BOTTOM, text, egui::FontId::monospace(11.0), theme::TEXT);
    let line = egui::Stroke::new(1.5, theme::TEXT);
    p.line_segment([egui::pos2(left, y), egui::pos2(right, y)], line);
    for x in [left, right] {
        p.line_segment([egui::pos2(x, y - 4.0), egui::pos2(x, y)], line);
    }
    r.on_hover_text(if app.view == ViewMode::Globe { "In the middle of the view" } else { "From west to east, in the middle of the view" });
}

/// How things are, as a colour.
fn dot(ui: &mut egui::Ui, colour: egui::Color32) {
    let (r, _) = ui.allocate_exact_size(egui::vec2(10.0, 10.0), egui::Sense::hover());
    ui.painter().circle_filled(r.center(), 3.5, colour);
}

/// The line at the bottom: what is going on, and what is under the pointer.
pub fn status(app: &mut RealmApp, ui: &mut egui::Ui) {
    let work = app.work(crate::app::now_s());
    ui.horizontal(|ui| {
        // The first world's progress is shown large, in the middle.
        if let Some(w) = work.as_ref().filter(|_| app.world.is_some()) {
            ui.add(egui::ProgressBar::new(w.share.unwrap_or(0.0)).desired_width(110.0).desired_height(6.0).fill(theme::ACCENT));
            if w.share.is_none() {
                ui.add(egui::Spinner::new().size(12.0).color(theme::ACCENT));
            }
            ui.label(RichText::new(&w.what).small());
            if w.stops && ui.small_button("Stop").on_hover_text("Esc").clicked() {
                app.push(Command::CancelGeneration);
            }
        }
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if let Some(h) = &app.hover {
                ui.label(theme::number(h).color(theme::MUTED));
            }
            if work.is_none() {
                // What is left of the width; hovering shows a text that was cut off.
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    dot(ui, if app.status.starts_with('⚠') { theme::BAD } else { theme::GOOD });
                    ui.add(egui::Label::new(note(&app.status)).truncate());
                });
            }
        });
    });
}

#[cfg(test)]
mod tests {
    use super::round_below;

    #[test]
    fn the_scale_is_a_round_number() {
        assert_eq!([1.0, 1.9, 2.0, 4.9, 7.0, 99.0, 1300.0].map(round_below), [1.0, 1.0, 2.0, 2.0, 5.0, 50.0, 1000.0]);
    }
}
