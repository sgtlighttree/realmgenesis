//! Changing a map look of one's own ("Make it mine" under Finished map). The drawn map follows.

use super::widgets::{group, note, segments, Slide};
use super::{icons, theme};
use crate::app::RealmApp;
use crate::commands::Command;
use crate::my_looks;
use egui::{pos2, vec2, Color32, Pos2, Rect};
use rg_pipeline::looks::fonts;
use rg_pipeline::looks::look::{Compass, FrameStyle, Rgb, Towns};
use rg_pipeline::looks::own::{Letters, Part, Stroke, LONGEST_NAME};
use rg_pipeline::looks::Look;

fn ink([r, g, b]: Rgb) -> Color32 {
    Color32::from_rgb(r, g, b)
}

/// The panel of the look that is being changed. False: none is.
pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) -> bool {
    let Some(own) = app.my_looks.open() else { return false };
    let (before, original) = (own.look.clone(), own.original.clone());
    let settled = app.my_looks.settled().unwrap_or(&before).clone();
    let mut look = before.clone();
    let (mut done, mut gone, mut step) = (false, false, None);

    let row = vec2(ui.available_width(), ui.spacing().interact_size.y);
    ui.allocate_ui_with_layout(row, egui::Layout::right_to_left(egui::Align::Center), |ui| {
        done = ui.button(format!("{}  Done", icons::CHECK)).on_hover_text("It is kept already, for every world").clicked();
        ui.add(egui::TextEdit::singleline(&mut look.name).char_limit(LONGEST_NAME).hint_text("Name of your look").desired_width(ui.available_width()));
    });
    ui.horizontal(|ui| {
        for (back, icon, tip) in [(true, icons::UNDO, "Undo the last change of this look (⌘Z)"), (false, icons::REDO, "Redo (⇧⌘Z)")] {
            if ui.add_enabled(app.my_looks.can_step(back), egui::Button::new(icon)).on_hover_text(tip).clicked() {
                step = Some(back);
            }
        }
        let first = Look { name: look.name.clone(), ..original };
        if ui.add_enabled(look != first, egui::Button::new("Back to the original")).on_hover_text("As it was when you made it yours. Undo brings your changes back").clicked() {
            look = first;
        }
    });
    let drawn = app.finished_maps.drawn.is_some();
    if !drawn {
        ui.label(note(if app.finished_maps.drawing() { "The map is being drawn. After that it follows your changes." } else { "Draw a map, and it follows your changes." }));
        let can = !app.finished_maps.drawing() && crate::finished_maps::plan(app).is_some();
        if ui.add_enabled(can, egui::Button::new(format!("{}  Draw the map", icons::MAP))).clicked() {
            app.push(Command::DrawMap);
        }
        if !can && !app.finished_maps.drawing() {
            ui.label(note("Zoom in first: this shows too much for one flat map. Or choose the whole world under Done."));
        }
    }

    group(ui, "Colors", |ui| colors(ui, &settled, &mut look));
    group(ui, "Lettering", |ui| lettering(ui, &mut look));
    group(ui, "Drawings", |ui| drawings(ui, &mut look));
    group(ui, "Borders and roads", |ui| borders(ui, &mut look));
    group(ui, "Coast and frame", |ui| frame(ui, &mut look));
    ui.add_space(4.0);
    gone |= ui.button(format!("{}  Delete this look", icons::TRASH)).on_hover_text("Maps that wear it keep it").clicked();

    if look != before {
        my_looks::set(app, look);
    }
    if let Some(back) = step {
        my_looks::step(app, back);
    }
    if gone {
        my_looks::remove(app);
    } else if done {
        my_looks::close(app);
    }
    true
}

/// A colored button that opens the palette. The color moves from where it was before this change.
fn color(ui: &mut egui::Ui, part: Part, settled: &Look, look: &mut Look) {
    let Some(mut c) = look.color(part) else { return };
    ui.horizontal(|ui| {
        ui.spacing_mut().interact_size = vec2(30.0, 20.0);
        if egui::color_picker::color_edit_button_srgb(ui, &mut c).changed() {
            // Its name may be the one thing that isn't settled.
            *look = Look { name: look.name.clone(), ..settled.with_color(part, c) };
        }
        ui.label(part.label());
    });
}

fn colors(ui: &mut egui::Ui, settled: &Look, look: &mut Look) {
    let parts: Vec<Part> = Part::ALL.into_iter().filter(|&p| look.color(p).is_some()).collect();
    ui.columns(2, |sides| {
        let half = parts.len().div_ceil(2);
        for (k, &part) in parts.iter().enumerate() {
            color(&mut sides[k / half], part, settled, look);
        }
    });
    ui.label(note("Ink is the pen: whatever has its color changes with it."));
    let mut by_height = !look.heights.is_empty();
    if ui.checkbox(&mut by_height, "Colors by height and depth").on_hover_text("Green plains, brown mountains, a darker deep sea, as in a school atlas").changed() {
        look.set_height_colors(by_height);
    }
    percent(ui, "Light and shadow", "Mountains and valleys stand out, as if the sun shone from the upper left", &mut look.shading);
}

/// A share as a slider from none to 100%.
fn percent(ui: &mut egui::Ui, name: &str, tip: &str, share: &mut f64) {
    let mut v = *share * 100.0;
    if Slide::new(name, 0.0..=100.0).suffix("%").zero("none").tip(tip).show(ui, &mut v).changed {
        *share = v / 100.0;
    }
}

/// What a font is like, for people who don't know it by name.
fn font_words(family: &str) -> &str {
    match family {
        fonts::ALEGREYA_SANS => "Plain and clear",
        fonts::FELL => "Old book",
        fonts::FELL_SC => "Old book, small capitals",
        fonts::ALMENDRA => "Written by pen",
        other => other,
    }
}

fn font(ui: &mut egui::Ui, id: &str, now: Option<&str>) -> Option<&'static str> {
    let mut chosen = None;
    egui::ComboBox::from_id_salt(id).width(ui.available_width()).selected_text(now.map_or("Several", font_words)).show_ui(ui, |ui| {
        for family in fonts::families() {
            if ui.selectable_label(now == Some(family), font_words(family)).on_hover_text(family).clicked() {
                chosen = Some(family);
            }
        }
    });
    chosen
}

const SIZES: std::ops::RangeInclusive<f64> = 0.6..=2.0;

fn lettering(ui: &mut egui::Ui, look: &mut Look) {
    let families = Letters::ALL.map(|which| look.letters_of(which).font.family.clone());
    let one = families.iter().all(|f| *f == families[0]).then_some(families[0].as_str());
    ui.label("Letters");
    if let Some(family) = font(ui, "all letters", one) {
        Letters::ALL.into_iter().for_each(|which| look.set_font(which, family));
    }
    Slide::new("Size of all names", SIZES).decimals(2).suffix(" ×").logarithmic().tip("Not the title and the legend. Names that don't fit any more are left out").show(ui, &mut look.names_size);
    egui::CollapsingHeader::new(note("One by one")).id_salt("one by one").show_unindented(ui, |ui| {
        for which in Letters::ALL {
            ui.push_id(which.label(), |ui| {
                ui.horizontal(|ui| {
                    let r = ui.allocate_ui_with_layout(vec2(104.0, ui.spacing().interact_size.y), egui::Layout::left_to_right(egui::Align::Center), |ui| ui.strong(which.label()));
                    r.response.on_hover_text("Their letters and their size");
                    if let Some(family) = font(ui, "font", Some(&look.letters_of(which).font.family)) {
                        look.set_font(which, family);
                    }
                });
                let mut size = look.letters_of(which).size;
                if Slide::new("Size", SIZES).decimals(2).suffix(" ×").logarithmic().show(ui, &mut size).changed {
                    look.set_size(which, size);
                }
            });
        }
    });
}

fn drawings(ui: &mut egui::Ui, look: &mut Look) {
    ui.label("Towns");
    if segments(ui, &mut look.towns, &[(Towns::Marks, "Dots", "Circles, and squares for seats of states"), (Towns::Drawn, "Little houses", "Houses, towers and castles")]) && look.towns == Towns::Drawn {
        look.symbols_to_draw();
    }
    let mut mountains = look.symbols.as_ref().is_some_and(|s| s.heights);
    if ui.checkbox(&mut mountains, "Drawn mountains and hills").on_hover_text("Each stands where the land is high").changed() {
        look.symbols_to_draw().heights = mountains;
    }
    let mut woods = look.symbols.as_ref().map_or(0.0, |s| s.woods);
    let was = woods;
    percent(ui, "Drawn trees", "Woods, grass, marsh and dunes, where the climate has them", &mut woods);
    if woods != was {
        look.symbols_to_draw().woods = woods;
    }
    if let Some(s) = look.symbols.as_mut().filter(|s| s.heights || s.woods > 0.0) {
        Slide::new("Size of mountains and trees", 0.6..=1.8).decimals(2).suffix(" ×").logarithmic().show(ui, &mut s.size);
        Slide::new("Thickness of the pen", 0.2..=1.5).decimals(2).ends("fine", "bold").show(ui, &mut s.pen);
    }
}

fn borders(ui: &mut egui::Ui, look: &mut Look) {
    let kinds = [(Stroke::Full, "Line", ""), (Stroke::Dashes, "Dashes", ""), (Stroke::Dots, "Dots", ""), (Stroke::DashDot, "Dash, dot", "")];
    for (name, line, thinner) in [("Borders", &mut look.state_border, &mut look.province_border), ("Roads", &mut look.road, &mut look.small_road)] {
        ui.push_id(name, |ui| {
            ui.label(name);
            let mut kind = Stroke::of(line);
            if segments(ui, &mut kind, &kinds) {
                kind.put_on(line);
            }
            let before = line.width;
            if Slide::new("Width", 0.2..=3.0).decimals(1).show(ui, &mut line.width).changed {
                // Those of provinces, and small roads.
                thinner.width *= line.width / before.max(0.01);
            }
        });
    }
    percent(ui, "State colors along the borders", "A band inside each border", &mut look.state_edge);
    if look.state_edge > 0.0 && look.state_edge_width == 0.0 {
        look.state_edge_width = 6.0;
    }
    percent(ui, "State colors over the land", "Every state in its own color", &mut look.state_fill);
}

fn frame(ui: &mut egui::Ui, look: &mut Look) {
    let mut lines = look.ripples as f64;
    if Slide::new("Lines in the sea along the coast", 0.0..=10.0).zero("none").show(ui, &mut lines).changed {
        look.ripples = lines.round() as usize;
        if look.ripple_step == 0.0 {
            (look.ripple_step, look.ripple) = (1.8, look.coast.color);
        }
    }
    ui.label("Frame");
    segments(ui, &mut look.frame, &[(FrameStyle::Lines, "Lines", "A thin and a thick one"), (FrameStyle::Degrees, "Degrees", "With latitudes and longitudes, as in an atlas"), (FrameStyle::Ornate, "Ornaments", "With leaves in the corners")]);
    ui.label("Compass");
    segments(ui, &mut look.compass, &[(Compass::Plain, "Arrow", ""), (Compass::Rose, "Star", "")]);
    let mut net = look.degrees.is_some();
    if ui.checkbox(&mut net, "Lines of latitude and longitude").changed() {
        let model = Look::atlas().degrees.expect("the atlas has them");
        look.degrees = net.then_some(rg_pipeline::looks::look::Line { color: look.river.color, ..model });
    }
    percent(ui, "Old paper", "Stains, fibers and brown edges", &mut look.age);
}

/// A small sample of a look, painted from its colors: a coast with a mountain, a border and a town.
pub fn sample(ui: &egui::Ui, place: Rect, look: &Look) {
    let p = ui.painter().with_clip_rect(place.intersect(ui.clip_rect()));
    let at = |x: f32, y: f32| place.min + vec2(x, y) * place.size();
    let round = egui::CornerRadius::same(theme::ROUND);
    p.rect_filled(place, round, ink(look.sea));
    let coast: Vec<Pos2> = [(0.40, -0.05), (0.33, 0.12), (0.42, 0.25), (0.30, 0.40), (0.36, 0.55), (0.24, 0.70), (0.33, 0.86), (0.28, 1.05)].map(|(x, y)| at(x, y)).to_vec();
    // One slanted strip after another: the painter fills only simple shapes.
    for (color, off) in [Some((look.color(Part::Land).unwrap_or(look.land), 0.0)), look.color(Part::HighLand).map(|c| (c, 0.42))].into_iter().flatten() {
        let off = off * place.width();
        for w in coast.windows(2) {
            let strip = vec![w[0] + vec2(off, 0.0), pos2(place.max.x + 1.0, w[0].y), pos2(place.max.x + 1.0, w[1].y), w[1] + vec2(off, 0.0)];
            p.add(egui::Shape::convex_polygon(strip, ink(color), egui::Stroke::NONE));
        }
    }
    for k in 1..=look.ripples.min(3) {
        let line = coast.iter().map(|&c| c - vec2(3.0 * k as f32, 0.0)).collect();
        p.add(egui::Shape::line(line, egui::Stroke::new(0.6, ink(look.ripple).gamma_multiply(0.7 / k as f32))));
    }
    p.add(egui::Shape::line(coast, egui::Stroke::new(1.0 + look.coast.width as f32 * 0.4, ink(look.coast.color))));
    let river = vec![at(1.0, 0.62), at(0.8, 0.66), at(0.6, 0.6), at(0.36, 0.56)];
    p.add(egui::Shape::line(river, egui::Stroke::new(1.0, ink(look.river.color))));
    let border = [at(0.7, 1.0), at(0.62, 0.6)];
    if look.state_border.dash.is_empty() {
        p.line_segment(border, egui::Stroke::new(1.2, ink(look.state_border.color)));
    } else {
        p.extend(egui::Shape::dashed_line(&border, egui::Stroke::new(1.2, ink(look.state_border.color)), 3.0, 2.0));
    }
    if let Some(s) = look.symbols.as_ref().filter(|s| s.heights) {
        for (x, y) in [(0.62, 0.34), (0.76, 0.40)] {
            let (top, left, right) = (at(x, y - 0.24), at(x - 0.1, y), at(x + 0.1, y));
            p.add(egui::Shape::convex_polygon(vec![top, right, left], ink(s.mountain), egui::Stroke::new(1.0, ink(s.ink))));
        }
    }
    if let Some(s) = look.symbols.as_ref().filter(|s| s.woods > 0.0) {
        for (x, y) in [(0.86, 0.82), (0.93, 0.87), (0.80, 0.88)] {
            p.circle(at(x, y), 3.4, ink(s.tree), egui::Stroke::new(0.8, ink(s.tree_ink)));
        }
    }
    p.circle(at(0.44, 0.76), 2.4, Color32::WHITE, egui::Stroke::new(1.0, ink(look.town_ink)));
}

/// Keys while a look is being changed: undo. Before all other keys.
pub fn keys(app: &mut RealmApp, ui: &mut egui::Ui) {
    use egui::{Key, Modifiers};
    if app.my_looks.open().is_none() || app.shell.tab != super::tabs::Tab::Map || ui.ctx().egui_wants_keyboard_input() {
        return;
    }
    let (redo, undo) = ui.input_mut(|i| (i.consume_key(Modifiers::COMMAND | Modifiers::SHIFT, Key::Z), i.consume_key(Modifiers::COMMAND, Key::Z)));
    if undo || redo {
        my_looks::step(app, undo);
    }
}
