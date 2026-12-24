//! Coats of arms: their pictures as textures, and the part of a state's card about them.

use super::theme;
use crate::app::RealmApp;
use crate::commands::Command;
use egui::{Color32, TextureHandle, TextureOptions, Vec2};
use rg_pipeline::alive::Alive;
use rg_pipeline::alive::rg_arms::{Arms, Band, Charge, Charges, Chief, Edge, Field, Ordinary, Partition, Shield, Tincture, blazon, raster};
use rg_pipeline::alive::rg_realms::StateId;
use std::collections::HashMap;

/// Width on the map and on a card, in points.
const ON_MAP: f32 = 26.0;
const ON_CARD: f32 = 92.0;
/// Pictures made per frame: about 2 ms each.
const PER_FRAME: usize = 6;
/// Pictures kept.
const MOST: usize = 600;

#[derive(Default)]
pub struct Shields {
    /// By arms and width in pixels, so that each is sharp at its size.
    made: HashMap<(Arms, u32), TextureHandle>,
}

impl Shields {
    fn get(&mut self, ctx: &egui::Context, arms: &Arms, points: f32) -> &TextureHandle {
        let px = (points * ctx.pixels_per_point()).round().max(1.0) as u32;
        if self.made.len() > MOST {
            self.made.clear();
        }
        self.made.entry((*arms, px)).or_insert_with(|| {
            let (height, rgba) = raster(arms, px as usize);
            ctx.load_texture("arms", egui::ColorImage::from_rgba_unmultiplied([px as usize, height], &rgba), TextureOptions::LINEAR)
        })
    }

    /// The one for the map, if it is ready.
    pub fn on_map(&self, ctx: &egui::Context, arms: &Arms) -> Option<(egui::TextureId, Vec2)> {
        let px = (ON_MAP * ctx.pixels_per_point()).round().max(1.0) as u32;
        let t = self.made.get(&(*arms, px))?;
        Some((t.id(), t.size_vec2() / ctx.pixels_per_point()))
    }

    /// Make some of those that are missing for the map.
    pub fn prepare(&mut self, ctx: &egui::Context, a: &Alive) {
        let missing: Vec<Arms> = a.arms.iter().map(|x| x.shown).filter(|x| self.on_map(ctx, x).is_none()).collect();
        missing.iter().take(PER_FRAME).for_each(|x| {
            self.get(ctx, x, ON_MAP);
        });
        if missing.len() > PER_FRAME {
            ctx.request_repaint();
        }
    }
}

/// What the card of a state says about its arms.
pub struct ArmsCard {
    pub arms: Arms,
    blazon: String,
    meaning: Option<String>,
    by_hand: bool,
}

pub fn card(a: &Alive, state: StateId) -> Option<ArmsCard> {
    let x = a.arms(state)?;
    Some(ArmsCard { arms: x.shown, blazon: blazon(&x.shown), meaning: x.meaning(), by_hand: x.by_hand })
}

pub fn show(app: &mut RealmApp, ui: &mut egui::Ui, state: u32, card: &ArmsCard) {
    ui.horizontal_top(|ui| {
        let t = app.people.shields.get(ui.ctx(), &card.arms, ON_CARD);
        let size = t.size_vec2() / ui.ctx().pixels_per_point();
        ui.add(egui::Image::new((t.id(), size)));
        ui.vertical(|ui| {
            ui.label(egui::RichText::new(&card.blazon).small()).on_hover_text("Its coat of arms in the words of heraldry: or = gold, argent = silver, gules = red, azure = blue, sable = black, vert = green.");
            if let Some(m) = &card.meaning {
                ui.label(egui::RichText::new(m).small().color(theme::MUTED));
            }
        });
    });
    ui.horizontal(|ui| {
        if ui.button("New arms").on_hover_text("Another idea for the same place").clicked() {
            app.push(Command::NewArms(state));
        }
        ui.toggle_value(&mut app.people.edit_arms, "Edit").on_hover_text("Choose every part yourself");
        if ui.button("Save").on_hover_text("As SVG and PNG, into the export folder").clicked() {
            app.push(Command::ExportArms(state));
        }
        if card.by_hand && ui.button("Reset").on_hover_text("Back to the arms drawn for it").clicked() {
            app.push(Command::SetArms { state, arms: None });
        }
    });
    if app.people.edit_arms {
        let mut arms = card.arms;
        editor(ui, &mut arms);
        if arms != card.arms {
            app.push(Command::SetArms { state, arms: Some(arms) });
        }
    }
    ui.add_space(4.0);
}

/// A menu with these choices, each with its words.
fn choice<T: Copy + PartialEq>(ui: &mut egui::Ui, id: &str, now: &mut T, all: &[(T, String)]) {
    let word = all.iter().find(|a| a.0 == *now).map_or("", |a| &a.1);
    egui::ComboBox::from_id_salt(id).selected_text(word).width(66.0).height(320.0).show_ui(ui, |ui| {
        for (t, word) in all {
            ui.selectable_value(now, *t, word);
        }
    });
}

fn tincture(ui: &mut egui::Ui, now: &mut Tincture) {
    let ink = |t: Tincture| Color32::from_rgb(t.colour()[0], t.colour()[1], t.colour()[2]);
    let button = egui::Button::new("").fill(ink(*now)).stroke(egui::Stroke::new(1.0, theme::MUTED)).min_size(egui::vec2(20.0, 18.0));
    egui::containers::menu::MenuButton::from_button(button).ui(ui, |ui| {
        for t in Tincture::ALL {
            ui.horizontal(|ui| {
                let (r, _) = ui.allocate_exact_size(egui::vec2(14.0, 14.0), egui::Sense::hover());
                ui.painter().rect_filled(r, 2.0, ink(t));
                let word = if t.word() == t.plain_word() { t.word().to_string() } else { format!("{} ({})", t.plain_word(), t.word()) };
                if ui.selectable_label(*now == t, word).clicked() {
                    *now = t;
                    ui.close();
                }
            });
        }
    }).0.on_hover_text(now.plain_word());
}

fn capital(word: &str) -> String {
    word.chars().take(1).flat_map(char::to_uppercase).chain(word.chars().skip(1)).collect()
}

/// "Nothing", or one of these.
fn maybe<T: Copy>(all: &[T], word: impl Fn(T) -> &'static str) -> Vec<(Option<T>, String)> {
    std::iter::once((None, "Nothing".to_string())).chain(all.iter().map(|&t| (Some(t), capital(word(t))))).collect()
}

fn editor(ui: &mut egui::Ui, a: &mut Arms) {
    // What shows on this, for a part that is new.
    let on = |t: Tincture| if t.is_metal() { Tincture::Gules } else { Tincture::Or };
    let field = match a.field {
        Field::Plain(t) | Field::Parted(_, t, _) => t,
    };
    let charges = maybe(&Charge::ALL, Charge::word);
    // One charge and its colour.
    let symbol = |ui: &mut egui::Ui, id: &str, now: &mut Option<(Charge, Tincture)>, under: Tincture| {
        let mut charge = now.map(|n| n.0);
        choice(ui, id, &mut charge, &charges);
        *now = charge.map(|c| (c, now.map_or(on(under), |n| n.1)));
        if let Some((_, t)) = now {
            tincture(ui, t);
        }
    };
    egui::Grid::new("arms-editor").num_columns(2).spacing([6.0, 4.0]).show(ui, |ui| {
        ui.weak("Shield");
        choice(ui, "form", &mut a.shield, &Shield::ALL.map(|s| (s, s.word().to_string())));
        ui.end_row();

        ui.weak("Field");
        ui.horizontal(|ui| {
            let (mut parting, mut one, mut two) = match a.field {
                Field::Plain(t) => (None, t, on(t)),
                Field::Parted(p, t, u) => (Some(p), t, u),
            };
            let mut all = maybe(&Partition::ALL, Partition::word);
            all[0].1 = "Plain".into();
            choice(ui, "parting", &mut parting, &all);
            tincture(ui, &mut one);
            if parting.is_some() {
                tincture(ui, &mut two);
            }
            a.field = parting.map_or(Field::Plain(one), |p| Field::Parted(p, one, two));
        });
        ui.end_row();

        ui.weak("Band");
        ui.horizontal(|ui| {
            let mut ordinary = a.band.map(|b| b.ordinary);
            choice(ui, "band", &mut ordinary, &maybe(&Ordinary::ALL, Ordinary::word));
            a.band = ordinary.map(|ordinary| Band { ordinary, ..a.band.unwrap_or(Band { ordinary, edge: Edge::Plain, tincture: on(field), upon: None }) });
            if let Some(b) = &mut a.band {
                tincture(ui, &mut b.tincture);
                if b.ordinary.has_edges() {
                    choice(ui, "edge", &mut b.edge, &Edge::ALL.map(|e| (e, capital(e.word()))));
                }
            }
        });
        ui.end_row();
        if let Some(b) = &mut a.band {
            ui.weak("on it");
            ui.horizontal(|ui| symbol(ui, "upon", &mut b.upon, b.tincture));
            ui.end_row();
        }

        ui.weak(if a.band.is_some() { "beside it" } else { "Symbol" });
        ui.horizontal(|ui| {
            let mut count = a.charges.map_or(1, |c| c.count);
            let mut now = a.charges.map(|c| (c.charge, c.tincture));
            symbol(ui, "charge", &mut now, field);
            if now.is_some() && a.band.is_none() {
                ui.add(egui::DragValue::new(&mut count).range(1..=6).speed(0.05)).on_hover_text("How many");
            }
            a.charges = now.map(|(charge, tincture)| Charges { charge, count, tincture });
        });
        ui.end_row();

        ui.weak("Top");
        ui.horizontal(|ui| {
            let mut is = a.chief.is_some();
            ui.checkbox(&mut is, "");
            a.chief = is.then(|| a.chief.unwrap_or(Chief { tincture: on(field), upon: None }));
            if let Some(c) = &mut a.chief {
                tincture(ui, &mut c.tincture);
                symbol(ui, "chief", &mut c.upon, c.tincture);
            }
        });
        ui.end_row();

        ui.weak("Border");
        ui.horizontal(|ui| {
            let mut is = a.bordure.is_some();
            ui.checkbox(&mut is, "");
            a.bordure = is.then(|| a.bordure.unwrap_or(on(field)));
            if let Some(t) = &mut a.bordure {
                tincture(ui, t);
            }
        });
        ui.end_row();
    });
    if !a.is_clear() {
        ui.label(egui::RichText::new("Heralds avoid gold on silver and one colour on another: from afar they run together.").small().color(theme::MUTED));
    }
}
