//! The bar at the top: menus, tabs, the search.

use super::tabs::Tab;
use super::{icons, search, theme};
use crate::app::RealmApp;
use crate::commands::{Command, Open};
use egui::{Align, Button, Layout, RichText};
use rg_pipeline::Layer;

pub fn show(app: &mut RealmApp, ui: &mut egui::Ui) {
    let frame = egui::Frame::new().fill(theme::PANEL).inner_margin(egui::Margin::symmetric(10, 6));
    egui::Panel::top("top").frame(frame).show(ui, |ui| {
        egui::MenuBar::new().ui(ui, |ui| {
            file(app, ui);
            edit(app, ui);
            view(app, ui);
            help(app, ui);
            ui.add_space(6.0);
            if !app.shell.welcome {
                ui.separator();
                ui.add_space(6.0);
                tabs(app, ui);
            }
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                if !app.shell.welcome {
                    search::field(app, ui);
                    ui.add_space(10.0);
                    ui.add(egui::Label::new(super::widgets::note(world_name(app))).truncate());
                }
            });
        });
    });
}

fn tabs(app: &mut RealmApp, ui: &mut egui::Ui) {
    let open = app.show_panel.unwrap_or(true);
    for (k, tab) in Tab::ALL.into_iter().enumerate() {
        let on = open && app.shell.tab == tab;
        let text = RichText::new(format!("{}  {}", tab.icon(), tab.name())).font(theme::strong(13.5)).color(if on { theme::ACCENT } else { theme::MUTED });
        if ui.add(Button::selectable(on, text)).on_hover_text(format!("{} (⌘{})", tab.what(), k + 1)).clicked() {
            choose(app, tab);
            ui.ctx().request_repaint(); // the tabs to its left are drawn already
        }
    }
}

/// Open a tab; the open one again hides the panel.
pub fn choose(app: &mut RealmApp, tab: Tab) {
    let open = app.show_panel.unwrap_or(true);
    app.show_panel = Some(!(open && app.shell.tab == tab));
    app.shell.tab = tab;
}

/// "klerga", or what the world is as long as it has no file.
pub fn world_name(app: &RealmApp) -> String {
    #[cfg(not(target_arch = "wasm32"))]
    if let Some(name) = app.document.path.as_deref().and_then(|p| p.file_stem()) {
        return name.to_string_lossy().into_owned();
    }
    app.world.as_ref().map_or(String::new(), |w| format!("Not saved yet · seed {}", w.params.tectonics.seed))
}

/// A line of a menu, with its key. Returns whether it was chosen.
fn item(ui: &mut egui::Ui, on: bool, name: &str, key: &str) -> bool {
    let r = ui.add_enabled(on, Button::new(name).shortcut_text(key).wrap_mode(egui::TextWrapMode::Extend));
    if r.clicked() {
        ui.close();
    }
    r.clicked()
}

fn file(app: &mut RealmApp, ui: &mut egui::Ui) {
    ui.menu_button("File", |ui| {
        ui.set_min_width(230.0);
        let (world, busy) = (app.world.is_some(), app.generating());
        if item(ui, !busy, "New world…", "⌘N") {
            app.push(Command::Welcome(true));
        }
        if item(ui, !busy, "Open…", "⌘O") {
            app.push(Command::OpenWorld(Open::Ask));
        }
        let recent = app.shell.recent.clone();
        ui.add_enabled_ui(!busy && !recent.is_empty(), |ui| {
            ui.menu_button("Open recent", |ui| {
                for p in recent.iter().take(10) {
                    let name = p.file_stem().map_or(String::new(), |n| n.to_string_lossy().into_owned());
                    if item(ui, true, &name, "") {
                        app.push(Command::OpenWorld(Open::File(p.clone())));
                    }
                }
            });
        });
        ui.separator();
        if item(ui, world, "Save", "⌘S") {
            app.push(Command::SaveWorld);
        }
        if item(ui, world, "Save as…", "⇧⌘S") {
            app.push(Command::SaveWorldAs);
        }
        ui.separator();
        if item(ui, world, "Picture of this view", "F12") {
            app.push(Command::SaveScreenshot);
        }
        if item(ui, world, "Export…", "") {
            (app.shell.tab, app.show_panel) = (Tab::Map, Some(true));
        }
        #[cfg(not(target_arch = "wasm32"))]
        if item(ui, true, "Open the folder of worlds", "") {
            app.push(Command::ShowFolder);
        }
    });
}

fn edit(app: &mut RealmApp, ui: &mut egui::Ui) {
    ui.menu_button("Edit", |ui| {
        ui.set_min_width(200.0);
        for (redo, name, key) in [(false, format!("{}  Undo", icons::UNDO), "⌘Z"), (true, format!("{}  Redo", icons::REDO), "⇧⌘Z")] {
            if item(ui, crate::people_edits::next_step(app, redo).is_some(), &name, key) {
                crate::people_edits::step(app, redo);
            }
        }
        ui.separator();
        if item(ui, app.world.is_some(), &format!("{}  Find a place…", icons::SEARCH), "/") {
            app.shell.search.focus = true;
        }
        if item(ui, app.world.is_some(), &format!("{}  Measure", icons::RULER), "") {
            super::measure::take(app, true);
        }
    });
}

fn view(app: &mut RealmApp, ui: &mut egui::Ui) {
    use rg_render::ViewMode;
    ui.menu_button("View", |ui| {
        ui.set_min_width(230.0);
        let globe = app.view == ViewMode::Globe;
        if item(ui, true, if globe { "Flat map" } else { "Globe" }, "M") {
            app.push(Command::SetView(if globe { ViewMode::Map } else { ViewMode::Globe }));
        }
        ui.menu_button("Colours", |ui| {
            for (k, l) in Layer::ALL.into_iter().enumerate() {
                let key = if k < 8 { format!("{}", k + 1) } else { String::new() };
                if ui.add(Button::selectable(app.layer == l, l.label()).shortcut_text(key).wrap_mode(egui::TextWrapMode::Extend)).clicked() {
                    app.push(Command::SetLayer(l));
                    ui.close();
                }
            }
        });
        if item(ui, true, "The whole planet", "") {
            app.push(Command::ResetCamera);
        }
        ui.separator();
        ui.checkbox(&mut app.people.shown, "Borders, towns and names");
        ui.checkbox(&mut app.display.legend, "Legend");
        ui.checkbox(&mut app.style.graticule, "Latitude and longitude");
        ui.separator();
        if item(ui, true, if app.show_panel.unwrap_or(true) { "Hide the panel" } else { "Show the panel" }, "H") {
            app.push(Command::TogglePanel);
        }
        if item(ui, true, "Developer window", "") {
            app.push(Command::ToggleConsole);
        }
    });
}

fn help(app: &mut RealmApp, ui: &mut egui::Ui) {
    ui.menu_button("Help", |ui| {
        if item(ui, true, "Mouse and keys", "?") {
            app.shell.shortcuts = true;
        }
    });
}

/// The window with everything the mouse and the keys do.
pub fn shortcuts_window(app: &mut RealmApp, ui: &egui::Ui) {
    const ROWS: [(&str, &str); 21] = [
        ("Drag", "Move"),
        ("Scroll, pinch", "Zoom"),
        ("Right-drag, ⇧-drag", "Turn and tilt"),
        ("Click", "What is there: a town, a state, a sea"),
        ("", ""),
        ("/  or  ⌘F", "Find a place by name"),
        ("M", "Globe or flat map"),
        ("1 – 8", "Colours: satellite, height, climate…"),
        ("B", "Borders, towns and names on or off"),
        ("H", "Panel on or off"),
        ("⌘1 – ⌘4", "World, Land, Peoples, Map"),
        ("Esc", "Put the tool down, close the card, stop the work"),
        ("", ""),
        ("G", "Make the world with the current settings"),
        ("R", "Another world"),
        ("⌘Z, ⇧⌘Z", "Undo, redo"),
        ("", ""),
        ("⌘N, ⌘O", "New world, open"),
        ("⌘S, ⇧⌘S", "Save, save as"),
        ("F12", "Picture of the view"),
        ("?", "This list"),
    ];
    let mut open = app.shell.shortcuts;
    egui::Window::new("Mouse and keys").open(&mut open).resizable(false).collapsible(false).anchor(egui::Align2::CENTER_CENTER, egui::Vec2::ZERO).show(ui.ctx(), |ui| {
        egui::Grid::new("keys").num_columns(2).spacing(egui::vec2(28.0, 6.0)).show(ui, |ui| {
            for (key, what) in ROWS {
                ui.label(RichText::new(key).font(theme::strong(13.0)));
                ui.label(what);
                ui.end_row();
            }
        });
    });
    app.shell.shortcuts = open;
}
