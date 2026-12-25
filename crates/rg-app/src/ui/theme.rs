//! Visual theme. Every colour, font and spacing choice lives here, so a redesign starts with
//! this one file.

use egui::{Color32, CornerRadius, FontData, FontDefinitions, FontFamily, FontId, Stroke, TextStyle};
use std::sync::Arc;

pub const BG: Color32 = Color32::from_rgb(12, 15, 19);
pub const PANEL: Color32 = Color32::from_rgb(22, 27, 33);
pub const SURFACE: Color32 = Color32::from_rgb(35, 42, 50);
pub const LINE: Color32 = Color32::from_rgb(46, 54, 63);
pub const TEXT: Color32 = Color32::from_rgb(222, 228, 232);
pub const MUTED: Color32 = Color32::from_rgb(146, 158, 167);
/// Patina green: a nod to old map inks.
pub const ACCENT: Color32 = Color32::from_rgb(112, 192, 160);
/// Writing on [`ACCENT`].
pub const ON_ACCENT: Color32 = Color32::from_rgb(10, 28, 22);
/// Red for what can't be taken back.
pub const DANGER: Color32 = Color32::from_rgb(196, 62, 58);

/// Headings and the main button.
pub fn strong(size: f32) -> FontId {
    FontId::new(size, FontFamily::Name("strong".into()))
}

fn fonts() -> FontDefinitions {
    let mut f = FontDefinitions::default();
    let mut add = |name: &str, bytes: &'static [u8]| f.font_data.insert(name.into(), Arc::new(FontData::from_static(bytes)));
    add("inter", include_bytes!("../../assets/fonts/Inter-Regular.ttf"));
    add("inter-strong", include_bytes!("../../assets/fonts/Inter-SemiBold.ttf"));
    add("icons", include_bytes!("../../assets/fonts/Phosphor.ttf"));
    // Icons sit a little high beside Inter.
    if let Some(icons) = f.font_data.get_mut("icons") {
        Arc::make_mut(icons).tweak.y_offset_factor = 0.12;
    }
    // egui's own fonts stay behind them, for letters Inter doesn't have.
    let old = f.families.get(&FontFamily::Proportional).cloned().unwrap_or_default();
    // Icons first: Inter has letters of its own at some of their numbers. The file has nothing but
    // icons (made with `pyftsubset Phosphor.ttf --unicodes=E000-F8FF --layout-features=''`).
    let with = |first: &str| ["icons", first].iter().map(|s| s.to_string()).chain(old.iter().cloned()).collect::<Vec<_>>();
    f.families.insert(FontFamily::Name("strong".into()), with("inter-strong"));
    f.families.insert(FontFamily::Proportional, with("inter"));
    f
}

pub fn apply(ctx: &egui::Context) {
    ctx.set_fonts(fonts());
    // The palette above is dark-only. egui otherwise follows the OS appearance, and in
    // macOS light mode this style never applied (s02: green status text on light grey).
    ctx.set_theme(egui::Theme::Dark);
    let mut style = (*ctx.global_style()).clone();
    let v = &mut style.visuals;
    *v = egui::Visuals::dark();
    v.panel_fill = PANEL;
    v.window_fill = PANEL;
    v.window_stroke = Stroke::new(1.0, LINE);
    v.window_corner_radius = CornerRadius::same(10);
    v.menu_corner_radius = CornerRadius::same(8);
    v.extreme_bg_color = BG;
    v.faint_bg_color = SURFACE;
    v.override_text_color = Some(TEXT);
    v.selection.bg_fill = ACCENT.linear_multiply(0.32);
    v.selection.stroke = Stroke::new(1.0, ACCENT);
    v.hyperlink_color = ACCENT;
    v.slider_trailing_fill = true;
    v.handle_shape = egui::style::HandleShape::Circle;
    let r = CornerRadius::same(6);
    for w in [
        &mut v.widgets.noninteractive,
        &mut v.widgets.inactive,
        &mut v.widgets.hovered,
        &mut v.widgets.active,
        &mut v.widgets.open,
    ] {
        w.corner_radius = r;
    }
    v.widgets.noninteractive.bg_stroke = Stroke::new(1.0, LINE);
    v.widgets.inactive.bg_fill = SURFACE;
    v.widgets.inactive.weak_bg_fill = SURFACE;
    v.widgets.hovered.weak_bg_fill = Color32::from_rgb(46, 56, 66);
    v.widgets.hovered.bg_stroke = Stroke::new(1.0, ACCENT.linear_multiply(0.6));
    v.widgets.active.bg_stroke = Stroke::new(1.0, ACCENT);

    style.spacing.item_spacing = egui::vec2(8.0, 8.0);
    style.spacing.button_padding = egui::vec2(11.0, 6.0);
    style.spacing.interact_size.y = 24.0;
    style.spacing.slider_width = 150.0;
    style.spacing.slider_rail_height = 5.0;
    style.spacing.menu_margin = egui::Margin::same(8);
    style.text_styles.insert(TextStyle::Heading, strong(18.0));
    style.text_styles.insert(TextStyle::Body, FontId::new(13.5, FontFamily::Proportional));
    style.text_styles.insert(TextStyle::Button, FontId::new(13.5, FontFamily::Proportional));
    style.text_styles.insert(TextStyle::Small, FontId::new(11.5, FontFamily::Proportional));
    style.text_styles.insert(TextStyle::Monospace, FontId::new(12.0, FontFamily::Monospace));
    ctx.set_global_style(style);
}

/// The heading of a group of controls.
pub fn section(ui: &mut egui::Ui, text: &str) {
    ui.add_space(6.0);
    ui.label(egui::RichText::new(text).font(strong(14.0)));
}
