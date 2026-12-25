//! The first screen: kinds of worlds to begin with, and worlds from before.

use super::tabs::Tab;
use super::widgets::note;
use super::{icons, theme};
use crate::app::RealmApp;
use crate::commands::{Command, Open};
use egui::{RichText, Sense, vec2};
use rg_pipeline::WorldParams;
use rg_pipeline::mask::StrokeOp;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    Earthlike,
    Islands,
    OneContinent,
    HighMountains,
    IceAge,
    Desert,
    /// Nothing but water, to draw on.
    Blank,
    /// The coasts come from a picture.
    MyMap,
}

impl Kind {
    pub const ALL: [Kind; 8] = [Kind::Earthlike, Kind::Islands, Kind::OneContinent, Kind::HighMountains, Kind::IceAge, Kind::Desert, Kind::Blank, Kind::MyMap];

    fn words(self) -> (&'static str, &'static str, &'static str) {
        match self {
            Kind::Earthlike => (icons::GLOBE, "Like Earth", "A few continents, all climates"),
            Kind::Islands => (icons::ISLAND, "Islands", "Wide seas, many shores"),
            Kind::OneContinent => (icons::MAP, "One great continent", "Everything on a single landmass"),
            Kind::HighMountains => (icons::MOUNTAINS, "High mountains", "Young, sharp and towering"),
            Kind::IceAge => (icons::SNOW, "Ice age", "Cold, with ice far from the poles"),
            Kind::Desert => (icons::SUN, "Desert world", "Hot and dry, little water"),
            Kind::Blank => (icons::WAVES, "Empty ocean", "Draw the land yourself"),
            Kind::MyMap => (icons::IMAGE, "From my map", "Coasts or heights from a picture"),
        }
    }

    /// The settings, which can all be changed later. The detail stays as it was.
    pub fn set(self, p: &mut WorldParams) {
        let res = p.tectonics.res;
        *p = WorldParams::default();
        p.tectonics.res = res;
        let (t, e, planet) = (&mut p.tectonics, &mut p.erosion, &mut p.planet);
        match self {
            Kind::Earthlike | Kind::MyMap => {}
            Kind::Islands => {
                (t.land_fraction, t.continent_count_hint, t.active_share) = (0.12, 11, 0.45);
            }
            Kind::OneContinent => (t.land_fraction, t.continent_count_hint) = (0.32, 1),
            Kind::HighMountains => {
                (t.mountain_scale, t.active_share, e.ages.quiet_myr) = (1.5, 0.45, 0.0);
            }
            Kind::IceAge => planet.global_temp_offset_c = -8.0,
            Kind::Desert => {
                t.land_fraction = 0.55;
                (planet.global_temp_offset_c, planet.global_precip_mult) = (5.0, 0.4);
            }
            Kind::Blank => {
                let c = &mut t.conditioning;
                (c.strict, c.outside_procedural, c.islands) = (true, false, false);
            }
        }
    }
}

/// Begin with a kind of world.
pub fn begin(app: &mut RealmApp, kind: Kind) {
    app.shell.welcome = false;
    // Edits belong to the world they were made on.
    let mut p = app.params.clone();
    kind.set(&mut p);
    app.params = p;
    app.people_history.clear();
    app.coasts.opened(&app.params.tectonics.conditioning);
    app.show_panel = Some(true);
    app.shell.tab = if matches!(kind, Kind::Blank | Kind::MyMap) { Tab::Land } else { Tab::World };
    if kind == Kind::Blank {
        app.coasts.brush = Some(StrokeOp::Land);
    }
    if kind == Kind::MyMap {
        // Its map comes first. (Without another world in the way.)
        app.world = None;
        app.close_ups.new_world();
        app.people.selected = None;
    } else {
        app.start_generation(Command::RandomizeSeed);
    }
}

pub fn show(app: &mut RealmApp, ui: &mut egui::Ui) {
    let full = ui.available_rect_before_wrap();
    ui.painter().rect_filled(full, 0.0, theme::BG);
    const CARD: egui::Vec2 = vec2(196.0, 118.0);
    const GAP: f32 = 14.0;
    let columns = (((full.width() - 60.0 + GAP) / (CARD.x + GAP)) as usize).clamp(1, 4);
    let width = columns as f32 * (CARD.x + GAP) - GAP;
    egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
        ui.add_space((full.height() * 0.09).max(16.0));
        let side = ((full.width() - width) / 2.0).max(12.0);
        ui.horizontal(|ui| {
            ui.add_space(side);
            ui.vertical(|ui| {
                ui.set_width(width);
                ui.label(RichText::new("RealmGenesis").font(theme::strong(34.0)));
                ui.label(RichText::new("What kind of world?").size(16.0).color(theme::MUTED));
                ui.add_space(16.0);
                let mut chosen = None;
                egui::Grid::new("kinds").spacing(vec2(GAP, GAP)).show(ui, |ui| {
                    for row in Kind::ALL.chunks(columns) {
                        for k in row {
                            if card(ui, *k, CARD) {
                                chosen = Some(*k);
                            }
                        }
                        ui.end_row();
                    }
                });
                ui.add_space(8.0);
                ui.label(note("Each time a different one. It takes about half a minute, and everything can be changed afterwards."));
                if let Some(k) = chosen {
                    app.push(Command::NewWorld(k));
                }
                ui.add_space(22.0);
                before(app, ui);
                if app.world.is_some() {
                    ui.add_space(14.0);
                    if ui.button("Back to the world").on_hover_text("Esc").clicked() {
                        app.push(Command::Welcome(false));
                    }
                }
                ui.add_space(20.0);
            });
        });
    });
}

fn card(ui: &mut egui::Ui, kind: Kind, size: egui::Vec2) -> bool {
    let (icon, name, what) = kind.words();
    let (rect, r) = ui.allocate_exact_size(size, Sense::click());
    let r = r.on_hover_cursor(egui::CursorIcon::PointingHand);
    let over = r.hovered() || r.has_focus();
    let p = ui.painter();
    p.rect(rect, 10.0, if over { theme::SURFACE } else { theme::PANEL }, egui::Stroke::new(1.0, if over { theme::ACCENT } else { theme::LINE }), egui::StrokeKind::Inside);
    let left = rect.min + vec2(16.0, 14.0);
    p.text(left, egui::Align2::LEFT_TOP, icon, egui::FontId::proportional(30.0), theme::ACCENT);
    p.text(left + vec2(0.0, 44.0), egui::Align2::LEFT_TOP, name, theme::strong(15.0), theme::TEXT);
    let words = p.layout(what.into(), egui::FontId::proportional(12.0), theme::MUTED, size.x - 28.0);
    p.galley(left + vec2(0.0, 66.0), words, theme::MUTED);
    r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, name));
    r.clicked()
}

/// Worlds from before.
fn before(app: &mut RealmApp, ui: &mut egui::Ui) {
    #[cfg(target_arch = "wasm32")]
    let _ = (app, ui);
    #[cfg(not(target_arch = "wasm32"))]
    {
        ui.horizontal(|ui| {
            if ui.button(format!("{}  Open a world…", icons::OPEN)).on_hover_text("⌘O. You can also drop the file on the window.").clicked() {
                app.push(Command::OpenWorld(Open::Ask));
            }
        });
        let files: Vec<_> = app.shell.recent.iter().take(6).map(|p| (p.clone(), age(p))).collect();
        // Work from the last time that was never saved.
        let newest_file = files.iter().filter_map(|(p, _)| std::fs::metadata(p).ok()?.modified().ok()).max();
        let newer = |p: &std::path::PathBuf| std::fs::metadata(p).and_then(|m| m.modified()).is_ok_and(|t| newest_file.is_none_or(|n| t > n));
        let copies: Vec<_> = app.shell.copies.iter().filter(|p| newer(p)).take(3).map(|p| (p.clone(), format!("not saved · {}", age(p)))).collect();
        if files.is_empty() && copies.is_empty() {
            return;
        }
        ui.add_space(10.0);
        ui.label(RichText::new("Lately").font(theme::strong(14.0)));
        for (p, when) in copies.into_iter().chain(files) {
            ui.horizontal(|ui| {
                if ui.add(egui::Button::new(crate::autosave::title(&p)).frame(false)).on_hover_text(p.display().to_string()).clicked() {
                    app.push(Command::OpenWorld(Open::File(p.clone())));
                }
                ui.label(note(when));
            });
        }
    }
}

/// "3 hours ago"
#[cfg(not(target_arch = "wasm32"))]
pub fn age(p: &std::path::Path) -> String {
    let Some(s) = std::fs::metadata(p).and_then(|m| m.modified()).ok().and_then(|t| t.elapsed().ok()).map(|d| d.as_secs()) else { return String::new() };
    let many = |n: u64, what: &str| format!("{n} {what}{} ago", if n == 1 { "" } else { "s" });
    match s {
        0..60 => "just now".into(),
        60..3600 => many(s / 60, "minute"),
        3600..86_400 => many(s / 3600, "hour"),
        _ => many(s / 86_400, "day"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_kind_keeps_the_detail_and_drops_the_rest() {
        let mut p = WorldParams::default();
        (p.tectonics.res, p.tectonics.land_fraction) = (1024, 0.6);
        Kind::Earthlike.set(&mut p);
        assert_eq!((p.tectonics.res, p.tectonics.land_fraction), (1024, WorldParams::default().tectonics.land_fraction));
        Kind::Blank.set(&mut p);
        assert!(!p.tectonics.conditioning.outside_procedural);
    }
}
