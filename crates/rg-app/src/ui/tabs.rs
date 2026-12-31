//! The left panel: one tab at a time (`docs/design/ui.md`). **A new panel is one file with
//! `pub fn section(app, ui)` and one line here.**

use super::widgets::{group, note};
use super::{climate, close_ups, coasts, export_tab, mountains, people_card, theme, world_tab};
use crate::app::RealmApp;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Tab {
    #[default]
    World,
    Land,
    Peoples,
    Map,
}

impl Tab {
    pub const ALL: [Tab; 4] = [Tab::World, Tab::Land, Tab::Peoples, Tab::Map];

    pub fn name(self) -> &'static str {
        match self {
            Tab::World => "World",
            Tab::Land => "Land",
            Tab::Peoples => "Peoples",
            Tab::Map => "Map",
        }
    }

    pub fn icon(self) -> &'static str {
        use super::icons::*;
        match self {
            Tab::World => PLANET,
            Tab::Land => MOUNTAINS,
            Tab::Peoples => PEOPLE,
            Tab::Map => MAP,
        }
    }

    pub fn what(self) -> &'static str {
        match self {
            Tab::World => "The planet as a whole: how much land, which mountains, how warm.",
            Tab::Land => "Change the ground by hand: draw coasts, mountains, rivers and climate, bring your own map, work a region out in detail.",
            Tab::Peoples => "Who lives here: towns, states, cultures, roads.",
            Tab::Map => "Take it away: pictures, maps for Illustrator, layers for Blender and After Effects.",
        }
    }
}

/// The tabs, on top of the panel they open. The open one has the panel's colour and a gold edge.
fn strip(app: &mut RealmApp, ui: &mut egui::Ui) {
    const HIGH: f32 = 34.0;
    let frame = egui::Frame::new().fill(theme::BG);
    egui::Panel::top("tabs").frame(frame).show_separator_line(false).show(ui, |ui| {
        ui.spacing_mut().item_spacing.x = 0.0;
        let wide = ui.available_width() / Tab::ALL.len() as f32;
        ui.horizontal(|ui| {
            for (k, tab) in Tab::ALL.into_iter().enumerate() {
                let (r, tap) = ui.allocate_exact_size(egui::vec2(wide, HIGH), egui::Sense::click());
                let on = app.shell.tab == tab;
                let p = ui.painter();
                if on || tap.hovered() {
                    let top = egui::CornerRadius { nw: theme::ROUND_FLOAT, ne: theme::ROUND_FLOAT, sw: 0, se: 0 };
                    p.rect_filled(r, top, if on { theme::PANEL } else { theme::PANEL.gamma_multiply(0.6) });
                }
                if on || tap.has_focus() {
                    p.rect_filled(egui::Rect::from_min_size(r.min, egui::vec2(r.width(), 2.0)), 0.0, theme::ACCENT);
                }
                let ink = if on || tap.hovered() { theme::TEXT } else { theme::MUTED };
                p.text(r.center() + egui::vec2(0.0, 1.0), egui::Align2::CENTER_CENTER, format!("{}  {}", tab.icon(), tab.name()), theme::strong(13.5), ink);
                tap.widget_info(|| egui::WidgetInfo::selected(egui::Role::Tab, true, on, tab.name()));
                if tap.on_hover_text(format!("{} (⌘{})", tab.what(), k + 1)).clicked() && !on {
                    super::top_bar::choose(app, tab);
                    ui.ctx().request_repaint(); // the tabs to its left are drawn already
                }
            }
        });
    });
}

/// The panel, with the main button at its foot.
pub fn panel(app: &mut RealmApp, ui: &mut egui::Ui) {
    strip(app, ui);
    let tab = app.shell.tab;
    if matches!(tab, Tab::World | Tab::Land) {
        egui::Panel::bottom("make").frame(egui::Frame::new().inner_margin(8)).show_separator_line(true).show(ui, |ui| world_tab::make_buttons(app, ui));
    }
    let room = egui::Frame::new().inner_margin(egui::Margin { left: 10, right: 10, top: 0, bottom: 0 });
    egui::ScrollArea::vertical().id_salt(tab.name()).auto_shrink([false, false]).show(ui, |ui| room.show(ui, |ui| {
        ui.add_space(6.0);
        ui.label(egui::RichText::new(tab.what()).color(theme::MUTED));
        ui.add_space(2.0);
        match tab {
            Tab::World => world_tab::section(app, ui),
            Tab::Land => {
                group(ui, "Coasts", |ui| coasts(app, ui));
                group(ui, "Whole landmasses", |ui| super::move_land::section(app, ui));
                group(ui, "Mountains and water", |ui| mountains::section(app, ui));
                group(ui, "Climate here and there", |ui| climate::section(app, ui));
                close_ups::section(app, ui);
            }
            Tab::Peoples => people_card::section(app, ui),
            Tab::Map => export_tab::section(app, ui),
        }
        ui.add_space(12.0);
    }));
}

fn coasts(app: &mut RealmApp, ui: &mut egui::Ui) {
    if app.generating() {
        ui.label(note("Wait until the world is made."));
        return;
    }
    app.coasts.can_step = [false, true].map(|redo| crate::people_edits::next_step(app, redo).is_some());
    coasts::coasts_section(app, ui);
    if let Some(redo) = app.coasts.pending_step.take() {
        crate::people_edits::step(app, redo);
    }
}
