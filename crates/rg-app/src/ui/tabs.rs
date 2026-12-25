//! The left panel: one tab at a time (`docs/design/ui.md`). **A new panel is one file with
//! `pub fn section(app, ui)` and one line here.**

use super::widgets::{group, note};
use super::{close_ups, coasts, export_tab, people_card, theme, world_tab};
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
            Tab::Land => "Change the ground by hand: draw coasts, bring your own map, work a region out in detail.",
            Tab::Peoples => "Who lives here: towns, states, cultures, roads.",
            Tab::Map => "Take it away: pictures, maps for Illustrator, layers for Blender and After Effects.",
        }
    }
}

/// The panel, with the main button at its foot.
pub fn panel(app: &mut RealmApp, ui: &mut egui::Ui) {
    let tab = app.shell.tab;
    if matches!(tab, Tab::World | Tab::Land) {
        egui::Panel::bottom("make").show_separator_line(true).show(ui, |ui| world_tab::make_buttons(app, ui));
    }
    egui::ScrollArea::vertical().id_salt(tab.name()).auto_shrink([false, false]).show(ui, |ui| {
        ui.add_space(6.0);
        ui.label(egui::RichText::new(tab.what()).color(theme::MUTED));
        ui.add_space(2.0);
        match tab {
            Tab::World => world_tab::section(app, ui),
            Tab::Land => {
                group(ui, "Coasts", |ui| coasts(app, ui));
                close_ups::section(app, ui);
            }
            Tab::Peoples => people_card::section(app, ui),
            Tab::Map => export_tab::section(app, ui),
        }
        ui.add_space(12.0);
    });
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
