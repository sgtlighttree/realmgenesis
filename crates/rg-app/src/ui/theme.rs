//! Visual theme. Every colour, font and spacing choice lives here, so a redesign starts with
//! this one file.

use egui::{Color32, CornerRadius, FontData, FontDefinitions, FontFamily, FontId, Stroke, TextStyle};
use std::sync::Arc;

// The house style of Matt's programs (first written down for MediaSheet, `docs/design/ui.md` "House
// style"), in this one's own colours: the deep sea around the planet, and one gold.
//
// Gold is for what the author can press next, the open tab, and what is chosen on the map. A switch
// or a slider that is on is only lighter: it says how things are, not where to look.

/// Recessed: the window behind everything, fields, the line at the bottom.
pub const BG: Color32 = Color32::from_rgb(6, 12, 23);
pub const PANEL: Color32 = Color32::from_rgb(13, 25, 43);
/// Buttons.
pub const SURFACE: Color32 = Color32::from_rgb(25, 41, 64);
/// [`SURFACE`] under the pointer.
const HOVER: Color32 = Color32::from_rgb(36, 56, 84);
/// Chosen or switched on, and its border.
pub const ON: Color32 = Color32::from_rgb(52, 76, 109);
pub const ON_EDGE: Color32 = Color32::from_rgb(98, 128, 166);
/// Lines between things.
pub const LINE: Color32 = Color32::from_rgb(28, 44, 67);
/// The border of what can be pressed or typed into.
pub const EDGE: Color32 = Color32::from_rgb(45, 66, 96);
pub const TEXT: Color32 = Color32::from_rgb(230, 234, 240);
pub const MUTED: Color32 = Color32::from_rgb(150, 168, 192);
pub const ACCENT: Color32 = Color32::from_rgb(255, 206, 92);
/// How far a slider is pushed.
pub const FILL: Color32 = Color32::from_rgb(112, 142, 178);
/// A name that leads somewhere.
const LINK: Color32 = Color32::from_rgb(150, 200, 242);
/// Writing on [`ACCENT`].
pub const ON_ACCENT: Color32 = Color32::from_rgb(36, 26, 4);
/// Red for what can't be taken back.
pub const DANGER: Color32 = Color32::from_rgb(196, 62, 58);
/// The dot of the line at the bottom: all is well, at work, something went wrong.
pub const GOOD: Color32 = Color32::from_rgb(72, 190, 150);
pub const BAD: Color32 = Color32::from_rgb(240, 100, 92);

/// Corners: of controls, and of what floats.
pub const ROUND: u8 = 3;
pub const ROUND_FLOAT: u8 = 4;

/// Headings and the main button.
pub fn strong(size: f32) -> FontId {
    FontId::new(size, FontFamily::Name("strong".into()))
}

/// Numbers that change while one looks at them, so that they don't jitter.
pub fn number(text: impl Into<String>) -> egui::RichText {
    egui::RichText::new(text).font(FontId::new(11.5, FontFamily::Monospace))
}

fn fonts() -> FontDefinitions {
    let mut f = FontDefinitions::default();
    let mut add = |name: &str, bytes: &'static [u8]| f.font_data.insert(name.into(), Arc::new(FontData::from_static(bytes)));
    add("atkinson", include_bytes!("../../assets/fonts/AtkinsonHyperlegibleNext-Medium.ttf"));
    add("atkinson-strong", include_bytes!("../../assets/fonts/AtkinsonHyperlegibleNext-SemiBold.ttf"));
    add("jetbrains-mono", include_bytes!("../../assets/fonts/JetBrainsMono-Regular.ttf"));
    add("inter", include_bytes!("../../assets/fonts/Inter-Regular.ttf"));
    add("icons", include_bytes!("../../assets/fonts/Phosphor.ttf"));
    let looks: Vec<(String, &'static [u8])> = rg_pipeline::looks::fonts::all().enumerate().map(|(k, bytes)| (super::pens::family(k), bytes)).collect();
    for (name, bytes) in &looks {
        add(name, bytes);
    }
    // Icons sit a little high beside the letters.
    if let Some(icons) = f.font_data.get_mut("icons") {
        Arc::make_mut(icons).tweak.y_offset_factor = 0.05;
    }
    // Icons first: Inter has letters of its own at some of their numbers. The file has nothing but
    // icons (made with `pyftsubset Phosphor.ttf --unicodes=E000-F8FF --layout-features=''`).
    // Inter and egui's own fonts stay behind the others, for letters those don't have.
    let old = f.families.clone();
    let mut set = |family: FontFamily, first: &str, behind: &FontFamily| {
        let rest = old.get(behind).cloned().unwrap_or_default();
        f.families.insert(family, ["icons", first, "inter"].iter().map(|s| s.to_string()).chain(rest).collect());
    };
    set(FontFamily::Proportional, "atkinson", &FontFamily::Proportional);
    set(FontFamily::Name("strong".into()), "atkinson-strong", &FontFamily::Proportional);
    // Names on the planet. Not the window's font: this one has every letter the languages use.
    set(FontFamily::Name("map".into()), "inter", &FontFamily::Proportional);
    looks.iter().for_each(|(name, _)| set(FontFamily::Name(name.as_str().into()), name, &FontFamily::Proportional));
    set(FontFamily::Monospace, "jetbrains-mono", &FontFamily::Monospace);
    f
}

/// The gold edge along the top of what opened just now. Call last in a popup or a menu.
pub fn popup_edge(ui: &egui::Ui) {
    let r = ui.min_rect().expand(ui.spacing().menu_margin.left as f32);
    ui.ctx().layer_painter(ui.layer_id()).rect_filled(egui::Rect::from_min_size(r.min, egui::vec2(r.width(), 2.0)), 0.0, ACCENT);
}

/// Give egui all fonts there are now.
pub fn take_fonts(ctx: &egui::Context) {
    crate::my_fonts::told(rg_pipeline::looks::fonts::all().count());
    ctx.set_fonts(fonts());
}

pub fn apply(ctx: &egui::Context) {
    take_fonts(ctx);
    // The palette above is dark-only. egui otherwise follows the OS appearance, and in
    // macOS light mode this style never applied (s02: green status text on light grey).
    ctx.set_theme(egui::Theme::Dark);
    // egui drops clicks that last over 0.8 s, and it counts the wait for a slow frame. On a busy
    // computer buttons would then do nothing now and then.
    ctx.options_mut(|o| o.input_options.max_click_duration = f64::INFINITY);
    let mut style = (*ctx.global_style()).clone();
    let v = &mut style.visuals;
    *v = egui::Visuals::dark();
    v.panel_fill = PANEL;
    v.window_fill = PANEL;
    v.window_stroke = Stroke::new(1.0, LINE);
    v.window_corner_radius = CornerRadius::same(ROUND_FLOAT);
    v.menu_corner_radius = CornerRadius::same(ROUND_FLOAT);
    // Only what opens over the rest throws a shadow.
    v.popup_shadow = egui::epaint::Shadow { offset: [0, 8], blur: 24, spread: 0, color: Color32::from_black_alpha(140) };
    v.window_shadow = v.popup_shadow;
    v.extreme_bg_color = BG;
    v.faint_bg_color = SURFACE;
    v.override_text_color = Some(TEXT);
    v.selection.bg_fill = ON;
    v.selection.stroke = Stroke::new(1.0, ON_EDGE);
    v.hyperlink_color = LINK;
    v.slider_trailing_fill = true;
    v.handle_shape = egui::style::HandleShape::Circle;
    let states = [
        (&mut v.widgets.noninteractive, PANEL, LINE),
        (&mut v.widgets.inactive, SURFACE, EDGE),
        (&mut v.widgets.hovered, HOVER, EDGE),
        (&mut v.widgets.active, ON, ON_EDGE),
        (&mut v.widgets.open, HOVER, EDGE),
    ];
    for (w, fill, edge) in states {
        w.corner_radius = CornerRadius::same(ROUND);
        (w.bg_fill, w.weak_bg_fill) = (fill, fill);
        w.bg_stroke = Stroke::new(1.0, edge);
        w.expansion = 0.0;
    }

    style.spacing.item_spacing = egui::vec2(6.0, 7.0);
    style.spacing.button_padding = egui::vec2(9.0, 4.0);
    style.spacing.interact_size.y = 24.0;
    style.spacing.slider_width = 150.0;
    style.spacing.slider_rail_height = 5.0;
    style.spacing.menu_margin = egui::Margin::same(6);
    style.drag_value_text_style = TextStyle::Monospace;
    style.text_styles.insert(TextStyle::Heading, strong(18.0));
    style.text_styles.insert(TextStyle::Body, FontId::new(13.5, FontFamily::Proportional));
    style.text_styles.insert(TextStyle::Button, FontId::new(13.5, FontFamily::Proportional));
    style.text_styles.insert(TextStyle::Small, FontId::new(12.0, FontFamily::Proportional));
    style.text_styles.insert(TextStyle::Monospace, FontId::new(12.0, FontFamily::Monospace));
    ctx.set_global_style(style);
}

/// The heading of a group of controls.
pub fn section(ui: &mut egui::Ui, text: &str) {
    ui.add_space(6.0);
    ui.label(egui::RichText::new(text.to_uppercase()).font(strong(11.5)).extra_letter_spacing(0.7).color(MUTED));
}
