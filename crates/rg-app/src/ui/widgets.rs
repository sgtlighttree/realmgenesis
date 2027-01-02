//! The controls that panels are built from, so that they look and behave alike
//! (`docs/design/ui.md`).

use super::theme;
use egui::{Align, Color32, DragValue, Layout, Response, RichText, Slider, Ui};
use std::ops::RangeInclusive;

/// A named slider: the name on the left, the number on the right, the slider below, and what its
/// ends mean.
pub struct Slide<'a> {
    name: &'a str,
    range: RangeInclusive<f64>,
    ends: Option<(&'a str, &'a str)>,
    tip: &'a str,
    suffix: &'a str,
    decimals: usize,
    logarithmic: bool,
    zero: Option<&'a str>,
    snap: f64,
}

/// What happened to a slider in this frame.
#[derive(Clone, Copy, Default)]
pub struct Change {
    pub changed: bool,
    /// The hand let go, or a number was typed to the end. For what takes long to follow.
    pub done: bool,
}

impl<'a> Slide<'a> {
    pub fn new(name: &'a str, range: RangeInclusive<f64>) -> Self {
        Self { name, range, ends: None, tip: "", suffix: "", decimals: 0, logarithmic: false, zero: None, snap: 0.0 }
    }

    /// Words for the left and the right end: "dry", "wet".
    pub fn ends(mut self, low: &'a str, high: &'a str) -> Self {
        self.ends = Some((low, high));
        self
    }

    pub fn tip(mut self, tip: &'a str) -> Self {
        self.tip = tip;
        self
    }

    pub fn suffix(mut self, suffix: &'a str) -> Self {
        self.suffix = suffix;
        self
    }

    pub fn decimals(mut self, decimals: usize) -> Self {
        self.decimals = decimals;
        self
    }

    pub fn logarithmic(mut self) -> Self {
        self.logarithmic = true;
        self
    }

    /// A word to show in place of 0.
    pub fn zero(mut self, word: &'a str) -> Self {
        self.zero = Some(word);
        self
    }

    /// So close to 0 the mouse gets exactly 0. Typed numbers stay as they are.
    pub fn snap(mut self, within: f64) -> Self {
        self.snap = within;
        self
    }

    pub fn show(self, ui: &mut Ui, value: &mut f64) -> Change {
        let mut out = Change::default();
        let mut see = |r: &Response| {
            out.changed |= r.changed();
            out.done |= r.drag_stopped() || (r.changed() && !r.dragged());
        };
        ui.scope(|ui| {
            ui.spacing_mut().item_spacing.y = 0.0;
            ui.spacing_mut().interact_size.y = 18.0;
            ui.spacing_mut().button_padding = egui::vec2(4.0, 1.0);
            ui.horizontal(|ui| {
                let name = ui.label(self.name);
                if !self.tip.is_empty() {
                    name.on_hover_text(self.tip);
                }
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    let (zero, decimals) = (self.zero, self.decimals);
                    // "none", not "none%".
                    let suffix = if zero.is_some() && *value == 0.0 { "" } else { self.suffix };
                    let mut number = DragValue::new(value).range(self.range.clone()).clamp_existing_to_range(false).fixed_decimals(decimals).suffix(suffix).update_while_editing(false);
                    number = number.speed((self.range.end() - self.range.start()) / 400.0);
                    if let Some(word) = zero {
                        number = number.custom_formatter(move |n, _| if n == 0.0 { word.to_string() } else { format!("{n:.decimals$}") });
                    }
                    ui.visuals_mut().widgets.inactive.weak_bg_fill = Color32::TRANSPARENT;
                    ui.visuals_mut().widgets.inactive.bg_stroke = egui::Stroke::NONE;
                    see(&ui.add(number));
                });
            });
            ui.spacing_mut().slider_width = ui.available_width();
            ui.visuals_mut().selection.bg_fill = theme::FILL;
            let mut slider = Slider::new(value, self.range).show_value(false).clamping(egui::SliderClamping::Edits).logarithmic(self.logarithmic);
            if self.decimals == 0 && !self.logarithmic {
                slider = slider.integer();
            }
            let r = ui.add(slider);
            if r.interact_pointer_pos().is_some() && value.abs() < self.snap {
                *value = 0.0;
            }
            see(&if self.tip.is_empty() { r } else { r.on_hover_text(self.tip) });
            if let Some((low, high)) = self.ends {
                ui.horizontal(|ui| {
                    ui.spacing_mut().interact_size.y = 12.0;
                    ui.label(note(low));
                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| ui.label(note(high)));
                });
            }
            ui.add_space(4.0);
        });
        out
    }

    /// The same for the other kinds of numbers, shown `times` as large.
    pub fn show_f32(self, ui: &mut Ui, value: &mut f32, times: f64) -> Change {
        let mut v = *value as f64 * times;
        let c = self.show(ui, &mut v);
        if c.changed {
            *value = (v / times) as f32;
        }
        c
    }

    pub fn show_u32(self, ui: &mut Ui, value: &mut u32) -> Change {
        let mut v = *value as f64;
        let c = self.show(ui, &mut v);
        if c.changed {
            *value = v.round() as u32;
        }
        c
    }
}

/// A line of explanation.
pub fn note(text: impl Into<String>) -> RichText {
    RichText::new(text).small().color(theme::MUTED)
}

/// A group of controls with its heading and a line below it.
pub fn group(ui: &mut Ui, name: &str, add: impl FnOnce(&mut Ui)) {
    theme::section(ui, name);
    ui.push_id(name, add);
    ui.add_space(6.0);
    ui.separator();
}

/// What most people never need.
pub fn more(ui: &mut Ui, add: impl FnOnce(&mut Ui)) {
    egui::CollapsingHeader::new(note("More")).id_salt("more").show_unindented(ui, add);
}

/// The one button of a panel that does the thing.
pub fn main_button(ui: &mut Ui, text: &str, width: f32, on: bool) -> Response {
    let ink = if on { theme::ON_ACCENT } else { theme::MUTED };
    let fill = if on { theme::ACCENT } else { theme::SURFACE };
    let b = egui::Button::new(RichText::new(text).font(theme::strong(14.0)).color(ink)).fill(fill).min_size(egui::vec2(width, 34.0));
    // The text goes where the layout has its things: in the middle, also in a window that has them on the left.
    ui.allocate_ui_with_layout(egui::vec2(width, 34.0), egui::Layout::centered_and_justified(egui::Direction::LeftToRight), |ui| ui.add_enabled(on, b)).inner
}

/// A button over the whole width, with a line that says what comes out.
pub fn action(ui: &mut Ui, enabled: bool, icon: &str, name: &str, what: &str) -> Response {
    let mut text = egui::text::LayoutJob::default();
    let format = |font, color| egui::TextFormat { font_id: font, color, ..Default::default() };
    let ink = if enabled { theme::TEXT } else { theme::MUTED };
    let line = |f: egui::TextFormat, height| egui::TextFormat { line_height: Some(height), ..f };
    text.append(&format!("{icon}  {name}\n"), 0.0, line(format(theme::strong(13.5), ink), 20.0));
    text.append(what, 0.0, line(format(egui::FontId::proportional(11.5), theme::MUTED), 16.0));
    text.wrap.max_width = ui.available_width() - 24.0;
    ui.add_enabled(enabled, egui::Button::new(text).min_size(egui::vec2(ui.available_width(), 0.0)))
}

/// A few exclusive choices in one bar.
pub fn segments<T: PartialEq + Copy>(ui: &mut Ui, value: &mut T, choices: &[(T, &str, &str)]) -> bool {
    let before = *value;
    egui::Frame::new().fill(theme::BG).stroke(egui::Stroke::new(1.0, theme::LINE)).corner_radius(theme::ROUND_FLOAT).inner_margin(2).show(ui, |ui| {
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 2.0;
            for (v, name, tip) in choices {
                let r = ui.selectable_label(*value == *v, *name);
                let r = if tip.is_empty() { r } else { r.on_hover_text(*tip) };
                if r.clicked() {
                    *value = *v;
                }
            }
        });
    });
    before != *value
}

/// The look of what floats over the planet.
pub fn glass() -> egui::Frame {
    egui::Frame::new().fill(theme::PANEL.gamma_multiply(0.93)).stroke(egui::Stroke::new(1.0, theme::EDGE)).corner_radius(theme::ROUND_FLOAT).inner_margin(4)
}

/// A PNG with 8 bits per channel, with or without transparency.
pub fn decode_png(png: &[u8]) -> Option<egui::ColorImage> {
    let mut reader = png::Decoder::new(std::io::Cursor::new(png)).read_info().ok()?;
    let mut pixels = vec![0; reader.output_buffer_size()?];
    let info = reader.next_frame(&mut pixels).ok()?;
    let size = [info.width as usize, info.height as usize];
    match info.color_type {
        png::ColorType::Rgba => Some(egui::ColorImage::from_rgba_unmultiplied(size, &pixels)),
        png::ColorType::Rgb => Some(egui::ColorImage::from_rgb(size, &pixels)),
        _ => None,
    }
}
