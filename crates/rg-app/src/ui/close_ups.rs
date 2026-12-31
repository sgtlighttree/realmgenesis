//! Close-ups in the sidebar and in the view: choosing a place for one, and the list of those the
//! world has (`docs/design/close-ups.md`).

use super::brush::Canvas;
use super::{icons, theme};
use super::widgets::note;
use crate::app::RealmApp;
use crate::close_ups;
use crate::commands::Command;
use egui::{Color32, Rect, RichText};
use glam::DVec3;
use rg_geo::Window;
use rg_pipeline::World;
use rg_pipeline::alive::rg_names::Kind;
use rg_pipeline::close_up::{kept, overlaps, SAMPLES, SIZES_KM};
use rg_render::ViewMode;

/// What the hand and the list are doing.
pub struct CloseUpTool {
    /// Side of the next one, km.
    km: f64,
    /// The next click in the view puts one there.
    pub placing: bool,
    /// "Remove" was clicked once for this one.
    removing: Option<u32>,
    /// The one in the list under the pointer.
    pointed: Option<u32>,
}

impl Default for CloseUpTool {
    fn default() -> Self {
        Self { km: SIZES_KM[1], placing: false, removing: None, pointed: None }
    }
}

/// "Tibukwindi", after the largest town in it, or where it is.
pub(super) fn place_name(world: &World, w: &Window) -> String {
    let near = |d: DVec3| d.angle_between(w.centre) * w.radius_m < 0.5 * w.size_m;
    let town = world.alive.as_ref().and_then(|a| {
        let t = a.society.settlements.iter().filter(|t| near(t.dir)).max_by(|a, b| a.population.cmp(&b.population))?;
        a.name(Kind::Settlement, t.id.0)
    });
    town.map_or_else(|| position(w.centre), |n| n.text.clone())
}

fn position(d: DVec3) -> String {
    let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin().to_degrees(), d.y.atan2(d.x).to_degrees());
    let side = |v: f64, plus, minus| format!("{:.1}°{}", v.abs(), if v >= 0.0 { plus } else { minus });
    format!("{} {}", side(lat, 'N', 'S'), side(lon, 'E', 'W'))
}

/// Pick the tool up, or put it down.
pub fn take(app: &mut RealmApp, placing: bool) {
    if placing {
        super::people_tools::take(app, None);
        app.coasts.brush = None;
        (app.mountains.tool, app.climate.tool) = (None, None);
        app.coasts.placing = false;
    }
    app.close_up_tool.placing = placing;
}

/// The part of the Land tab.
pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    theme::section(ui, "Close-ups");
    ui.label(note("Works a piece of land out in detail: valleys, ridges, lakes, coasts and small rivers."));
    app.close_up_tool.pointed = None;
    let Some(world) = app.world.clone() else {
        ui.label(note("Make a world first."));
        return;
    };
    ui.horizontal(|ui| {
        for km in SIZES_KM {
            let hint = format!("A square of {km:.0} × {km:.0} km, a height every {:.0} m.", km * 1000.0 / SAMPLES as f64);
            ui.selectable_value(&mut app.close_up_tool.km, km, format!("{km:.0} km")).on_hover_text(hint);
        }
    });
    let refused = close_ups::why_not(app, &world);
    if let Some(job) = app.close_ups.job.as_ref().filter(|_| !app.close_ups.passing) {
        let (stage, share) = close_ups::progress(job);
        ui.horizontal(|ui| {
            if ui.button("Stop").clicked() {
                app.push(Command::StopCloseUp);
            }
            ui.add(egui::ProgressBar::new(share).text(stage));
        });
    } else {
        let label = if app.close_up_tool.placing { "Click a place…" } else { "Choose a place" };
        let button = ui.add_enabled(refused.is_none(), egui::Button::new(label).selected(app.close_up_tool.placing));
        let hint = "Takes about a minute. It is saved with the world; a new world starts without.";
        if button.on_hover_text(hint).on_disabled_hover_text(refused.unwrap_or_default()).clicked() {
            let on = !app.close_up_tool.placing;
            take(app, on);
        }
        if let Some(why) = refused {
            ui.label(note(why));
        }
    }
    let hint = "Works out the land in view when you have zoomed in and hold still, half a minute or so. It is only to look at until you keep it.";
    ui.checkbox(&mut app.close_ups.detail.on, "Detail by itself when I zoom in").on_hover_text(hint);
    // One that was removed takes a moment to leave the world.
    let leaving: Vec<u32> = kept(&world).map(|c| c.id).filter(|id| app.close_ups.is_leaving(*id)).collect();
    for c in kept(&world).filter(|c| !leaving.contains(&c.id)) {
        let name = format!("{} · {:.0} km", place_name(&world, &c.window), c.window.size_m / 1000.0);
        // From the right, so that the name gets what is left.
        let size = egui::vec2(ui.available_width(), ui.spacing().interact_size.y);
        let row = ui.allocate_ui_with_layout(size, egui::Layout::right_to_left(egui::Align::Center), |ui| {
            let sure = app.close_up_tool.removing == Some(c.id);
            let button = if sure { egui::Button::new(RichText::new(icons::TRASH).color(Color32::WHITE)).fill(theme::DANGER) } else { egui::Button::new(icons::TRASH) };
            if ui.add(button).on_hover_text(if sure { "Click again to remove it" } else { "Remove it. The detail there is lost; making it again takes about a minute." }).clicked() {
                app.close_up_tool.removing = (!sure).then_some(c.id);
                ui.ctx().request_repaint(); // the colour has changed
                if sure {
                    app.push(Command::RemoveCloseUp(c.id));
                }
            }
            if c.shape != app.params.shape {
                let again = ui.add_enabled(app.close_ups.making().is_none() && !app.close_ups.has_waiting() && !app.generating(), egui::Button::new(icons::REDO));
                if again.on_hover_text("Make it again with the shape of the land as it is set now. Takes about a minute.").clicked() {
                    app.push(Command::RemakeCloseUp(c.id));
                }
            }
            let export = ui.add_enabled(!app.exporting(), egui::Button::new(icons::DOWNLOAD));
            if export.on_hover_text("Export for Blender and After Effects: heights (16-bit PNG and EXR), color, and masks for land, lakes, rivers and fjords. Goes to ~/RealmGenesis/export-<seed>/").clicked() {
                app.push(Command::ExportCloseUp(c.id));
            }
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center).with_main_justify(true).with_main_align(egui::Align::LEFT), |ui| {
                let place = egui::Button::new(name).truncate();
                if ui.add(place).on_hover_text(format!("Go there: {}", position(c.window.centre))).clicked() {
                    look_at(app, &c.window);
                }
            });
        });
        if row.response.contains_pointer() {
            app.close_up_tool.pointed = Some(c.id);
        } else if app.close_up_tool.removing == Some(c.id) {
            app.close_up_tool.removing = None;
        }
    }
    super::terrain_controls::section(app, ui);
}

/// Show the whole square, from above.
fn look_at(app: &mut RealmApp, w: &Window) {
    /// Of the view's height.
    const PART: f64 = 0.85;
    let (lat, lon) = (w.centre.z.clamp(-1.0, 1.0).asin(), w.centre.y.atan2(w.centre.x));
    let camera = &mut app.camera;
    (camera.lat, camera.lon, camera.heading, camera.tilt) = (lat, lon, 0.0, 0.0);
    camera.distance_m = w.size_m / (2.0 * (0.5 * camera.fov_y).tan() * PART);
    let aspect = (app.view_rect.width() / app.view_rect.height().max(1.0)) as f64;
    let size = w.size_m / w.radius_m / PART;
    let width = if app.map.plain().is_some() { size * aspect.max(1.0 / lat.cos().max(0.1)) } else { app.map.width_for(lat, lon, size * aspect.max(1.0)) };
    app.map.look_at(lat, lon, width, aspect);
}

fn window_at(app: &RealmApp, lat: f64, lon: f64) -> Window {
    close_ups::window(lat.to_degrees(), lon.to_degrees(), app.close_up_tool.km, app.style.radius_m)
}

/// Why it can't go there.
fn refused(app: &RealmApp, w: &Window) -> Option<&'static str> {
    app.world.as_ref().is_some_and(|world| overlaps(world, w)).then_some("Overlaps another close-up")
}

/// A click in the view with the tool in hand (radians).
pub fn click(app: &mut RealmApp, lat: f64, lon: f64) {
    let window = window_at(app, lat, lon);
    if refused(app, &window).is_none() {
        app.push(Command::MakeCloseUp(window));
        take(app, false);
    }
}

/// Outlines: the square under the pointer, the one being made, and those that are there while a
/// place is being chosen.
pub fn overlay(app: &RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64, hover: Option<(f64, f64)>) {
    let tool = &app.close_up_tool;
    let canvas = Canvas::new(app, ui, rect, aspect);
    let square = |w: &Window, colour: Color32| {
        const STEPS: usize = 12;
        let last = (w.n - 1) as f64;
        let side = |k: usize| (0..STEPS).map(move |s| (k, last * s as f64 / STEPS as f64));
        let ring: Vec<DVec3> = (0..4)
            .flat_map(side)
            .map(|(k, t)| match k {
                0 => w.dir(t, 0.0),
                1 => w.dir(last, t),
                2 => w.dir(last - t, last),
                _ => w.dir(0.0, last - t),
            })
            .collect();
        canvas.line(&ring, true, 3.5, Color32::from_black_alpha(140));
        canvas.line(&ring, true, 1.8, colour);
    };
    if let Some(world) = &app.world {
        for c in kept(world).filter(|c| tool.placing || tool.pointed == Some(c.id)) {
            square(&c.window, Color32::from_white_alpha(if tool.placing { 130 } else { 230 }));
        }
    }
    if let Some(w) = app.close_ups.making() {
        square(w, theme::ACCENT);
    }
    if tool.placing && let Some((lat, lon)) = hover {
        let w = window_at(app, lat, lon);
        let why = refused(app, &w);
        square(&w, if why.is_some() { theme::DANGER } else { Color32::WHITE });
        if let Some(why) = why {
            canvas.text(w.centre, why);
        }
    }
}

/// Detail that comes by itself, at the bottom of the view: that it is on its way, or the offer to
/// keep it.
fn offer(app: &mut RealmApp, ui: &egui::Ui, view: Rect) {
    let at = view.center_bottom() - egui::vec2(0.0, 10.0);
    if crate::detail::on_its_way(app) {
        egui::Area::new(egui::Id::unique("detail-comes")).pivot(egui::Align2::CENTER_BOTTOM).fixed_pos(at).constrain_to(view).interactable(false).show(ui.ctx(), |ui| {
            super::widgets::glass().show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.add(egui::Spinner::new().size(13.0).color(theme::ACCENT));
                    ui.label(note("Adding detail here"));
                });
            });
        });
        return;
    }
    let Some(c) = crate::detail::shown(app) else { return };
    let (id, km) = (c.id, c.window.size_m / 1000.0);
    let beside_kept = app.world.as_ref().is_some_and(|w| overlaps(w, &c.window));
    egui::Area::new(egui::Id::unique("keep-detail")).pivot(egui::Align2::CENTER_BOTTOM).fixed_pos(at).constrain_to(view).show(ui.ctx(), |ui| {
        super::widgets::glass().show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(note("This detail is only to look at"));
                let hint = format!("Makes this square of {km:.0} km a part of the world: saved with it, and there on maps and in exports.");
                let button = ui.add_enabled(!beside_kept, egui::Button::new("Keep it"));
                if button.on_hover_text(hint).on_disabled_hover_text("It overlaps a close-up that you kept.").clicked() {
                    app.push(Command::KeepCloseUp(id));
                }
            });
        });
    });
}

/// What to do now, at the top of the view.
pub fn bar(app: &mut RealmApp, ui: &egui::Ui, view: Rect) {
    if !app.close_up_tool.placing {
        offer(app, ui, view);
        return;
    }
    let mut done = false;
    let at = view.left_top() + super::TOOL_BAR;
    egui::Area::new(egui::Id::unique("close-up-tool")).fixed_pos(at).constrain_to(view).show(ui.ctx(), |ui| {
        egui::Frame::window(ui.style()).show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(if app.view == ViewMode::Globe { "Click where the close-up goes. Drag to turn the globe" } else { "Click where the close-up goes. Drag to move the map" });
                done = ui.button("Cancel").on_hover_text("Esc").clicked();
            });
        });
    });
    if done {
        take(app, false);
    }
}
