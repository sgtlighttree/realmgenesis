//! The first screen: kinds of worlds to begin with, and worlds from before.

use super::tabs::Tab;
use super::widgets::note;
use super::{icons, theme};
use crate::app::RealmApp;
use crate::commands::{Command, Open};
use egui::{RichText, Sense, TextureHandle, vec2};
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

const PICTURE: f32 = 150.0;
const TILE: egui::Vec2 = vec2(206.0, 212.0);

impl Kind {
    pub const ALL: [Kind; 8] = [Kind::Earthlike, Kind::Islands, Kind::OneContinent, Kind::HighMountains, Kind::IceAge, Kind::Desert, Kind::Blank, Kind::MyMap];

    fn words(self) -> (&'static str, &'static str) {
        match self {
            Kind::Earthlike => ("Like Earth", "A few continents, all climates"),
            Kind::Islands => ("Islands", "Wide seas, many shores"),
            Kind::OneContinent => ("One great continent", "All the land in one piece"),
            Kind::HighMountains => ("High mountains", "Young, sharp and towering"),
            Kind::IceAge => ("Ice age", "Ice far from the poles"),
            Kind::Desert => ("Desert world", "Hot and dry, little water"),
            Kind::Blank => ("Empty ocean", "Draw the land yourself"),
            Kind::MyMap => ("From my map", "Coasts or heights from a picture"),
        }
    }

    /// Worlds the app made (`assets/kinds/README.md`), as PNG.
    fn picture(self) -> &'static [u8] {
        match self {
            Kind::Earthlike => include_bytes!("../../assets/kinds/earthlike.png"),
            Kind::Islands => include_bytes!("../../assets/kinds/islands.png"),
            Kind::OneContinent => include_bytes!("../../assets/kinds/one-continent.png"),
            Kind::HighMountains => include_bytes!("../../assets/kinds/high-mountains.png"),
            Kind::IceAge => include_bytes!("../../assets/kinds/ice-age.png"),
            Kind::Desert => include_bytes!("../../assets/kinds/desert.png"),
            Kind::Blank => include_bytes!("../../assets/kinds/empty-ocean.png"),
            Kind::MyMap => include_bytes!("../../assets/kinds/my-map.png"),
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
                (t.mountain_scale, t.active_share, e.ages.quiet_myr) = (1.6, 0.5, 0.0);
                (e.ages.belt_width, e.ages.plateaus) = (1.7, 1.6);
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
    const GAP: f32 = 14.0;
    let columns = (((full.width() - 60.0 + GAP) / (TILE.x + GAP)) as usize).clamp(1, 4);
    let width = columns as f32 * (TILE.x + GAP) - GAP;
    // Decoded when the screen is first shown.
    if app.shell.pictures.is_empty() {
        let options = egui::TextureOptions::LINEAR.with_mipmap_mode(Some(egui::TextureFilter::Linear));
        app.shell.pictures = Kind::ALL.iter().map(|k| Some(ui.ctx().load_texture(k.words().0, decode(k.picture())?, options))).collect();
    }
    let pictures = app.shell.pictures.clone();
    egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
        ui.add_space(((full.height() - 700.0) / 2.0).max(16.0));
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
                            if tile(ui, *k, pictures[*k as usize].as_ref()) {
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

/// An RGBA picture of 8 bits.
fn decode(png: &[u8]) -> Option<egui::ColorImage> {
    let mut reader = png::Decoder::new(std::io::Cursor::new(png)).read_info().ok()?;
    let mut pixels = vec![0; reader.output_buffer_size()?];
    let info = reader.next_frame(&mut pixels).ok()?;
    (info.color_type == png::ColorType::Rgba).then(|| egui::ColorImage::from_rgba_unmultiplied([info.width as usize, info.height as usize], &pixels))
}

/// A world to choose: its picture, its name, what it is like.
fn tile(ui: &mut egui::Ui, kind: Kind, picture: Option<&TextureHandle>) -> bool {
    let (name, what) = kind.words();
    let (rect, r) = ui.allocate_exact_size(TILE, Sense::click());
    let r = r.on_hover_cursor(egui::CursorIcon::PointingHand);
    let over = r.hovered() || r.has_focus();
    let place = egui::Rect::from_center_size(rect.center_top() + vec2(0.0, 6.0 + PICTURE / 2.0), egui::Vec2::splat(PICTURE));
    let p = ui.painter();
    if over {
        p.rect(rect, 12.0, theme::PANEL, egui::Stroke::new(1.0, theme::ACCENT), egui::StrokeKind::Inside);
    }
    if let Some(t) = picture {
        egui::Image::new(t).paint_at(ui, place);
    }
    let line = |y: f32, text: &str, font, ink| p.text(egui::pos2(rect.center().x, place.bottom() + y), egui::Align2::CENTER_TOP, text, font, ink);
    line(8.0, name, theme::strong(15.0), if over { theme::ACCENT } else { theme::TEXT });
    line(29.0, what, egui::FontId::proportional(12.0), theme::MUTED);
    r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, format!("{name}: {what}")));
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
    fn every_kind_has_its_picture() {
        for (i, k) in Kind::ALL.into_iter().enumerate() {
            assert_eq!(k as usize, i);
            assert!(decode(k.picture()).is_some_and(|p| p.width() == p.height()), "{k:?}");
        }
    }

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
