//! Finished maps in the Map tab: how the map shall look, and the sheet once it is drawn.

use super::widgets::{decode_png, glass, main_button, note, segments};
use super::{icons, theme};
use crate::app::RealmApp;
use crate::commands::Command;
use crate::finished_maps::{one_side, plan, Wishes, MOST_ACROSS, SCREEN};
use egui::{vec2, Sense};
use rg_geo::ProjectionKind;
use rg_pipeline::grid::{Cells, SIZES_KM};
use rg_pipeline::looks::{Extent, MapPlan, Paper};

/// The looks in the order of `Look::built_in()`, and a sample of each: the same coast.
const LOOKS: [(&str, &[u8]); 3] = [
    ("Parchment", include_bytes!("../../assets/looks/parchment.png")),
    ("Atlas", include_bytes!("../../assets/looks/atlas.png")),
    ("Ink", include_bytes!("../../assets/looks/ink.png")),
];

pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    if app.world.is_none() {
        ui.label(note("Make a world first."));
        return;
    }
    if app.shell.looks.is_empty() {
        app.shell.looks = LOOKS.iter().map(|(name, png)| Some(ui.ctx().load_texture(*name, decode_png(png)?, egui::TextureOptions::LINEAR))).collect();
    }
    looks(app, ui);
    let w = &mut app.finished_maps.wishes;
    ui.add(egui::TextEdit::singleline(&mut w.title).hint_text("Title of the map").desired_width(f32::INFINITY));
    segments(ui, &mut w.whole_world, &[(false, "This view", "What you see now, as wide and as high"), (true, "Whole world", "")]);
    if w.whole_world {
        flattened(ui, w);
    }
    segments(ui, &mut w.paper, &[(SCREEN, "Screen", "3840 × 2160 pixels"), (Paper::A4, "A4", "At 300 dots per inch"), (Paper::A3, "A3", "At 300 dots per inch"), (Paper::A2, "A2", "At 300 dots per inch. More names and symbols fit on it")]);
    ui.horizontal_wrapped(|ui| {
        ui.checkbox(&mut w.legend, "Legend");
        ui.checkbox(&mut w.scale, "Scale");
        ui.checkbox(&mut w.compass, "Compass");
        ui.add_enabled(w.paper != SCREEN, egui::Checkbox::new(&mut w.upright, "Upright"));
    });
    if w.paper == SCREEN {
        w.upright = false;
    }
    let wanted = plan(app);
    if !app.finished_maps.wishes.whole_world {
        grid(ui, &mut app.finished_maps.wishes, wanted.as_ref());
    }
    let wanted = plan(app);
    let same = app.finished_maps.drawn.as_ref().is_some_and(|d| Some(&d.plan) == wanted.as_ref());
    let words = if app.finished_maps.drawing() { "Drawing…" } else if app.finished_maps.drawn.is_some() { "Draw again" } else { "Draw the map" };
    let on = wanted.is_some() && !same && !app.finished_maps.drawing();
    if main_button(ui, words, ui.available_width(), on).clicked() {
        app.push(Command::DrawMap);
    }
    if wanted.is_none() {
        ui.label(note("Zoom in first: this shows too much for one flat map. Or take the whole world."));
    }
}

/// Hexes or squares for a tabletop game.
fn grid(ui: &mut egui::Ui, w: &mut Wishes, wanted: Option<&MapPlan>) {
    segments(ui, &mut w.grid, &[(None, "No grid", ""), (Some(Cells::HexFlat), "Hexes", "For tabletop games. Every hex is as wide on the ground as the legend says"), (Some(Cells::Squares), "Squares", "For tabletop games")]);
    if w.grid.is_none() {
        return;
    }
    ui.horizontal(|ui| {
        let wide_km = wanted.and_then(|p| if let Extent::Region { width_km, .. } = p.extent { Some(width_km) } else { None });
        let now = wanted.and_then(|p| p.grid).map(|g| g.size_km);
        let words = match (now, w.cell_km) {
            (Some(km), _) | (None, Some(km)) => format!("{km} km each"),
            (None, None) => "Size that fits".into(),
        };
        egui::ComboBox::from_id_salt("cells").width(150.0).height(400.0).selected_text(words).show_ui(ui, |ui| {
            ui.selectable_value(&mut w.cell_km, None, "Size that fits");
            for km in SIZES_KM.into_iter().filter(|km| wide_km.is_none_or(|wide| (2.0..=MOST_ACROSS).contains(&(wide / km)))) {
                ui.selectable_value(&mut w.cell_km, Some(km), format!("{km} km"));
            }
        });
        ui.checkbox(&mut w.numbers, "Numbers");
    });
}

/// How the round world is laid flat.
fn flattened(ui: &mut egui::Ui, w: &mut Wishes) {
    egui::ComboBox::from_id_salt("projection").width(ui.available_width()).height(400.0).selected_text(w.kind.label()).show_ui(ui, |ui| {
        for kind in ProjectionKind::ALL {
            ui.selectable_value(&mut w.kind, kind, kind.label()).on_hover_text(kind.good_for());
        }
    });
    ui.label(note(w.kind.good_for()));
    if one_side(w.kind) {
        ui.label(note("In the middle: what you are looking at."));
    } else {
        ui.checkbox(&mut w.centred, "What I'm looking at in the middle").on_hover_text("Turns the planet from west to east. Use it when an edge or a cut runs through land.");
    }
}

/// The looks side by side.
fn looks(app: &mut RealmApp, ui: &mut egui::Ui) {
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 8.0;
        let width = (ui.available_width() - 16.0) / 3.0;
        let picture = vec2(width, width * 0.7);
        for (i, (name, _)) in LOOKS.iter().enumerate() {
            let (rect, r) = ui.allocate_exact_size(picture + vec2(0.0, 20.0), Sense::click());
            let r = r.on_hover_cursor(egui::CursorIcon::PointingHand);
            let (chosen, over) = (app.finished_maps.wishes.look == i, r.hovered() || r.has_focus());
            let place = egui::Rect::from_min_size(rect.min, picture);
            if let Some(Some(t)) = app.shell.looks.get(i) {
                egui::Image::new(t).corner_radius(theme::ROUND).paint_at(ui, place);
            }
            let line = if chosen { egui::Stroke::new(2.0, theme::ACCENT) } else { egui::Stroke::new(1.0, if over { theme::MUTED } else { theme::LINE }) };
            ui.painter().rect_stroke(place, theme::ROUND, line, egui::StrokeKind::Outside);
            let ink = if chosen { theme::ACCENT } else { theme::TEXT };
            ui.painter().text(rect.center_bottom(), egui::Align2::CENTER_BOTTOM, name, egui::FontId::proportional(12.5), ink);
            r.widget_info(|| egui::WidgetInfo::selected(egui::Role::RadioButton, true, chosen, *name));
            if r.clicked() {
                app.finished_maps.wishes.look = i;
            }
        }
    });
}

/// The drawn map in place of the planet. Drag and zoom as on the planet.
pub fn sheet(app: &mut RealmApp, ui: &mut egui::Ui) {
    let saving = app.exporting();
    let Some(map) = &mut app.finished_maps.drawn else { return };
    let area = ui.max_rect();
    let mut seen = map.seen;
    let r = egui::Scene::new().zoom_range(0.1..=3.0).scroll_zooms(true).show(ui, &mut seen, |ui| {
        ui.image(egui::load::SizedTexture::from_handle(&map.picture));
    });
    map.seen = if r.response.double_clicked() { egui::Rect::ZERO } else { seen };
    let mut chosen = None;
    egui::Area::new(egui::Id::unique("finished map bar")).fixed_pos(area.center_top() + vec2(0.0, 10.0)).pivot(egui::Align2::CENTER_TOP).show(ui.ctx(), |ui| {
        glass().show(ui, |ui| {
            ui.horizontal(|ui| {
                let back = egui::Button::new(format!("{}  Back to the planet", icons::PLANET)).min_size(vec2(0.0, 34.0));
                if ui.add(back).on_hover_text("Esc").clicked() {
                    chosen = Some(Command::CloseMap);
                }
                let words = if saving { "Saving…" } else { "Save this map" };
                if main_button(ui, words, 130.0, !saving).on_hover_text("Into a folder of its own: PNG, PDF for printing (a large map also on A4 sheets to glue together), and SVG with its fonts for Illustrator").clicked() {
                    chosen = Some(Command::SaveMap);
                }
            });
        });
    });
    if let Some(c) = chosen {
        app.push(c);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The sample that is clicked is the look that is drawn.
    #[test]
    fn the_samples_are_the_looks() {
        let looks = rg_pipeline::looks::Look::built_in();
        assert_eq!(looks.iter().map(|l| l.name.as_str()).collect::<Vec<_>>(), LOOKS.map(|l| l.0));
        assert!(LOOKS.iter().all(|(_, png)| decode_png(png).is_some()));
    }
}
