//! Finished maps in the Map tab: how the map shall look, and the sheet once it is drawn.

use super::widgets::{decode_png, glass, main_button, note, segments, Slide};
use super::{icons, own_look, theme};
use crate::app::RealmApp;
use crate::commands::Command;
use crate::finished_maps::{one_side, plan, Drawn, FinishedMaps, Shows, Wishes, MOST_ACROSS, SCREEN};
use crate::{my_looks, my_maps};
use egui::{vec2, Sense};
use rg_geo::ProjectionKind;
use rg_pipeline::grid::{Cells, SIZES_KM};
use glam::DVec2;
use rg_pipeline::looks::by_hand::{Change, NameId, Style, MOST_BEND_DEG, SIZES};
use rg_pipeline::looks::{Extent, Look, MapPlan, Paper};

/// The looks in the order of `Look::built_in()`, and a sample of each: the same coast.
const LOOKS: [(&str, &[u8]); 7] = [
    ("Parchment", include_bytes!("../../assets/looks/parchment.png")),
    ("Atlas", include_bytes!("../../assets/looks/atlas.png")),
    ("Ink", include_bytes!("../../assets/looks/ink.png")),
    ("Storybook", include_bytes!("../../assets/looks/storybook.png")),
    ("Watercolor", include_bytes!("../../assets/looks/watercolor.png")),
    ("Sea Chart", include_bytes!("../../assets/looks/sea-chart.png")),
    ("Midnight", include_bytes!("../../assets/looks/midnight.png")),
];

/// From the look of the view to a finished map in the same look: names and symbols find better
/// places there, and it has a title, a frame and a legend.
pub fn finish_view(app: &mut RealmApp) {
    let Some(look) = app.map_look.clone() else { return };
    app.shell.tab = super::tabs::Tab::Map;
    app.show_panel = Some(true);
    // From far away, the whole world.
    let shows = if app.shown_region().is_some() { Shows::View } else { Shows::World };
    let w = &mut app.finished_maps.wishes;
    (w.look, w.shows) = (look, shows);
    app.push(Command::DrawMap);
}

pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    if app.world.is_none() {
        ui.label(note("Make a world first."));
        return;
    }
    if app.shell.looks.is_empty() {
        app.shell.looks = LOOKS.iter().map(|(name, png)| Some(ui.ctx().load_texture(*name, decode_png(png)?, egui::TextureOptions::LINEAR))).collect();
    }
    my_looks::load(app);
    if own_look::section(app, ui) {
        return;
    }
    kept(app, ui);
    looks(app, ui);
    let hint = plan(app).map_or("Title of the map".into(), |p| p.title);
    let w = &mut app.finished_maps.wishes;
    ui.add(egui::TextEdit::singleline(&mut w.title).hint_text(hint).desired_width(f32::INFINITY)).on_hover_text("Title of the map. Left empty, it is named after what it shows most of.");
    let mut choices = vec![(Shows::View, "This view", "What you see now, as wide and as high"), (Shows::World, "Whole world", "")];
    if let Shows::Place { .. } = w.shows {
        choices.insert(0, (w.shows, "Its place", "The map keeps showing the same place, wherever you look"));
    }
    segments(ui, &mut w.shows, &choices);
    if w.shows == Shows::World {
        flattened(ui, w);
    }
    segments(ui, &mut w.paper, &[(SCREEN, "Screen", "3840 × 2160 pixels"), (Paper::A4, "A4", "At 300 dots per inch"), (Paper::A3, "A3", "At 300 dots per inch"), (Paper::A2, "A2", "At 300 dots per inch. More names and symbols fit on it")]);
    ui.horizontal_wrapped(|ui| {
        ui.checkbox(&mut w.legend, "Legend");
        ui.checkbox(&mut w.scale, "Scale");
        ui.checkbox(&mut w.compass, "Compass");
        ui.add_enabled(w.paper != SCREEN, egui::Checkbox::new(&mut w.upright, "Upright"));
    });
    if w.paper == SCREEN {
        w.upright = false;
    }
    let wanted = plan(app);
    if app.finished_maps.wishes.shows != Shows::World {
        grid(ui, &mut app.finished_maps.wishes, wanted.as_ref());
    }
    let wanted = plan(app);
    let same = app.finished_maps.drawn.as_ref().is_some_and(|d| Some(&d.plan) == wanted.as_ref());
    let words = if app.finished_maps.drawing() { "Drawing…" } else if app.finished_maps.drawn.is_some() { "Draw again" } else { "Draw the map" };
    let on = wanted.is_some() && !same && !app.finished_maps.drawing();
    if main_button(ui, words, ui.available_width(), on).clicked() {
        app.push(Command::DrawMap);
    }
    let names = &app.finished_maps.wishes.names;
    if !names.is_empty() {
        let own = names.changes.iter().filter(|c| matches!(c.0, NameId::Own(_)) && !c.1.hidden).count();
        let moved = names.changes.iter().filter(|c| !matches!(c.0, NameId::Own(_))).count();
        ui.horizontal(|ui| {
            ui.label(note(format!("By hand: {moved} {}, {own} {}", if moved == 1 { "name" } else { "names" }, if own == 1 { "text" } else { "texts" })));
            if ui.small_button("Forget them").on_hover_text("All names where the map puts them, and no words of yours. Undo brings them back").clicked() {
                app.finished_maps.forget_names(ui.ctx());
            }
        });
    }
    if wanted.is_none() {
        ui.label(note("Zoom in first: this shows too much for one flat map. Or take the whole world."));
    }
}

/// The maps that stay with this world.
fn kept(app: &mut RealmApp, ui: &mut egui::Ui) {
    let all: Vec<(u32, String, String)> = my_maps::of_this_world(app).map(|m| (m.id, m.plan.title.clone(), format!("{}, {}", m.plan.look.name, if m.plan.extent == Extent::World { "whole world" } else { "a region" }))).collect();
    let open = app.finished_maps.kept;
    if all.is_empty() && app.finished_maps.removed.is_none() {
        return;
    }
    let (mut show, mut gone) = (None, None);
    for (id, title, what) in all {
        let size = vec2(ui.available_width(), ui.spacing().interact_size.y);
        ui.allocate_ui_with_layout(size, egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.button(icons::TRASH).on_hover_text("Take this map out of the world. Pictures you saved stay").clicked() {
                gone = Some(id);
            }
            ui.label(note(what));
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                let row = egui::Button::selectable(open == Some(id), title).truncate();
                if ui.add_enabled(!app.finished_maps.drawing(), row).on_hover_text("Show this map").clicked() {
                    show = Some(id);
                }
            });
        });
    }
    let removed = app.finished_maps.removed.as_ref().map(|m| m.plan.title.clone());
    let buttons = |ui: &mut egui::Ui| {
        if open.is_some() && ui.button(format!("{}  Another map", icons::PLUS)).on_hover_text("Leave this one as it is, and make a new one").clicked() {
            my_maps::begin_another(app);
        }
        if let Some(title) = &removed
            && ui.button(format!("{}  Bring back", icons::UNDO)).on_hover_text(title).clicked()
        {
            my_maps::bring_back(app);
        }
    };
    if open.is_some() || removed.is_some() {
        ui.horizontal(buttons);
    }
    ui.add_space(4.0);
    if let Some(id) = gone {
        my_maps::remove(app, id);
    }
    if let Some(id) = show {
        let told = my_maps::open(app, id);
        app.tell(told);
    }
}

/// Hexes or squares for a tabletop game.
fn grid(ui: &mut egui::Ui, w: &mut Wishes, wanted: Option<&MapPlan>) {
    segments(ui, &mut w.grid, &[(None, "No grid", ""), (Some(Cells::HexFlat), "Hexes", "For tabletop games. Every hex is as wide on the ground as the legend says"), (Some(Cells::Squares), "Squares", "For tabletop games")]);
    if w.grid.is_none() {
        return;
    }
    ui.horizontal(|ui| {
        let wide_km = wanted.and_then(|p| if let Extent::Region { width_km, .. } = p.extent { Some(width_km) } else { None });
        let now = wanted.and_then(|p| p.grid).map(|g| g.size_km);
        let words = match (now, w.cell_km) {
            (Some(km), _) | (None, Some(km)) => format!("{km} km each"),
            (None, None) => "Size that fits".into(),
        };
        egui::ComboBox::from_id_salt("cells").width(150.0).height(400.0).selected_text(words).show_ui(ui, |ui| {
            ui.selectable_value(&mut w.cell_km, None, "Size that fits");
            for km in SIZES_KM.into_iter().filter(|km| wide_km.is_none_or(|wide| (2.0..=MOST_ACROSS).contains(&(wide / km)))) {
                ui.selectable_value(&mut w.cell_km, Some(km), format!("{km} km"));
            }
        });
        ui.checkbox(&mut w.numbers, "Numbers");
    });
}

/// How the round world is laid flat.
fn flattened(ui: &mut egui::Ui, w: &mut Wishes) {
    let before = w.kind;
    egui::ComboBox::from_id_salt("projection").width(ui.available_width()).height(400.0).selected_text(w.kind.label()).show_ui(ui, |ui| {
        for kind in ProjectionKind::ALL {
            ui.selectable_value(&mut w.kind, kind, kind.label()).on_hover_text(kind.good_for());
        }
    });
    if one_side(w.kind) != one_side(before) {
        w.middle_deg = None; // a side of the planet has another middle than all of it
    }
    ui.label(note(w.kind.good_for()));
    if w.middle_deg.is_some() {
        ui.horizontal(|ui| {
            ui.label(note("Its middle stays where it was."));
            if ui.small_button("Take my view").on_hover_text("What you are looking at goes into the middle").clicked() {
                (w.middle_deg, w.centred) = (None, true);
            }
        });
    } else if one_side(w.kind) {
        ui.label(note("In the middle: what you are looking at."));
    } else {
        ui.checkbox(&mut w.centred, "What I'm looking at in the middle").on_hover_text("Turns the planet from west to east. Use it when an edge or a cut runs through land.");
    }
}

/// The looks side by side, and the author's own below them.
fn looks(app: &mut RealmApp, ui: &mut egui::Ui) {
    let now = app.finished_maps.wishes.look.clone();
    let built_in = Look::built_in();
    let mut own: Vec<Look> = app.my_looks.all().cloned().collect();
    let theirs = own.contains(&now);
    // A kept map may wear a look that was changed or deleted since, or comes from another computer.
    let only_here = !theirs && !built_in.contains(&now);
    if only_here {
        own.push(now.clone());
    }
    let count = own.len();
    let all: Vec<(Look, Option<usize>, &str)> = built_in.into_iter().enumerate().map(|(k, l)| (l, Some(k), "")).chain(own.into_iter().enumerate().map(|(k, l)| (l, None, if only_here && k + 1 == count { "Only this map has it" } else { "Your own look" }))).collect();
    let width = (ui.available_width() - 16.0) / 3.0;
    let picture = vec2(width, width * 0.7);
    for row in all.chunks(3) {
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 8.0;
            for (look, k, tip) in row {
                let (rect, r) = ui.allocate_exact_size(picture + vec2(0.0, 20.0), Sense::click());
                let r = r.on_hover_cursor(egui::CursorIcon::PointingHand);
                let r = if tip.is_empty() { r } else { r.on_hover_text(format!("{}\n{tip}", look.name)) };
                let (chosen, over) = (*look == now, r.hovered() || r.has_focus());
                let place = egui::Rect::from_min_size(rect.min, picture);
                match k {
                    Some(k) => {
                        if let Some(Some(t)) = app.shell.looks.get(*k) {
                            egui::Image::new(t).corner_radius(theme::ROUND).paint_at(ui, place);
                        }
                    }
                    None => own_look::sample(ui, place, look),
                }
                let line = if chosen { egui::Stroke::new(2.0, theme::ACCENT) } else { egui::Stroke::new(1.0, if over { theme::MUTED } else { theme::LINE }) };
                ui.painter().rect_stroke(place, theme::ROUND, line, egui::StrokeKind::Outside);
                let ink = if chosen { theme::ACCENT } else { theme::TEXT };
                let mut name = egui::text::LayoutJob::simple_singleline(look.name.clone(), egui::FontId::proportional(12.5), ink);
                name.wrap = egui::text::TextWrapping::truncate_at_width(width);
                let name = ui.painter().layout_job(name);
                ui.painter().galley(egui::pos2(rect.center().x - name.size().x * 0.5, rect.max.y - name.size().y), name, ink);
                r.widget_info(|| egui::WidgetInfo::selected(egui::Role::RadioButton, true, chosen, look.name.as_str()));
                if r.clicked() {
                    app.finished_maps.wishes.look = look.clone();
                }
            }
        });
    }
    ui.horizontal(|ui| {
        if theirs {
            if ui.button(format!("{}  Change it", icons::PALETTE)).on_hover_text("Colors, letters, drawings, borders and frame").clicked() {
                my_looks::change(app, &now.name);
            }
            if ui.button("Copy").on_hover_text("Another look of your own that begins like this one").clicked() {
                my_looks::make_mine(app);
            }
        } else if ui.button(format!("{}  Make it mine", icons::PALETTE)).on_hover_text("A copy with its own name. Give it other colors, letters, drawings, borders and another frame, and use it in every world").clicked() {
            my_looks::make_mine(app);
        }
        if let Some(name) = app.my_looks.removed().map(str::to_owned)
            && ui.button(format!("{}  Bring back", icons::UNDO)).on_hover_text(name).clicked()
        {
            my_looks::bring_back(app);
        }
    });
    ui.add_space(4.0);
}

/// The drawn map in place of the planet. Drag and zoom as on the planet; the names can be moved.
pub fn sheet(app: &mut RealmApp, ui: &mut egui::Ui) {
    let saving = app.exporting();
    let area = ui.max_rect();
    let maps = &mut app.finished_maps;
    let Some(map) = &maps.drawn else { return };
    let mut seen = map.seen;
    // Screen points for a pixel of the picture.
    let zoom = if seen.is_positive() { area.width() / seen.width() } else { 1.0 };
    let mut hand = None;
    let r = egui::Scene::new().zoom_range(0.1..=3.0).scroll_zooms(true).show(ui, &mut seen, |ui| {
        let picture = ui.image(egui::load::SizedTexture::new(map.picture.id(), map.size()));
        hand = names(ui, map, &picture, zoom, maps.chosen, maps.under, maps.held);
    });
    let hand = hand.unwrap_or_default();
    maps.under = hand.under;
    if let Some(map) = &mut maps.drawn {
        map.seen = if r.response.double_clicked() { egui::Rect::ZERO } else { seen };
    }
    if r.response.clicked() {
        maps.chosen = None;
    }
    if let Some((id, by)) = hand.held {
        maps.held = Some((id, by));
        maps.chosen = Some(id);
    }
    maps.chosen = hand.clicked.or(maps.chosen);
    let mut told = None;
    if hand.let_go
        && let Some((id, by)) = maps.held.take()
        && let Some(map) = &maps.drawn
        && let Some((name, _)) = map.names.iter().find(|n| n.0.id == id)
    {
        match map.sheet.degrees(name.middle + by) {
            Some(at) => maps.change(id, Change { at_deg: Some(at), ..maps.wishes.names.of(id) }, true, ui.ctx()),
            None => told = Some("That is beside the map: the name went back.".to_string()),
        }
    }
    let mut chosen = None;
    egui::Area::new(egui::Id::unique("finished map bar")).fixed_pos(area.center_top() + vec2(0.0, 10.0)).pivot(egui::Align2::CENTER_TOP).show(ui.ctx(), |ui| {
        glass().show(ui, |ui| {
            ui.horizontal(|ui| {
                let button = |icon: &str, words: &str| egui::Button::new(format!("{icon}  {words}")).min_size(vec2(0.0, 34.0));
                if ui.add(button(icons::PLANET, "Back to the planet")).on_hover_text("Esc").clicked() {
                    chosen = Some(Command::CloseMap);
                }
                if ui.add(button(icons::TEXT, "Add words")).on_hover_text("Your own text on the map. Names that are there: click one to change it, or drag it").clicked()
                    && let Err(e) = maps.write(ui.ctx())
                {
                    told = Some(e);
                }
                for (back, icon, tip) in [(true, icons::UNDO, "Undo the last change of a name (⌘Z)"), (false, icons::REDO, "Redo (⇧⌘Z)")] {
                    if maps.can_step(true) || maps.can_step(false) {
                        let b = egui::Button::new(icon).min_size(vec2(34.0, 34.0));
                        if ui.add_enabled(maps.can_step(back), b).on_hover_text(tip).clicked() {
                            maps.step(back, ui.ctx());
                        }
                    }
                }
                let words = if saving { "Saving…" } else { "Save this map" };
                if main_button(ui, words, 130.0, !saving).on_hover_text("Into a folder of its own: PNG, PDF for printing (a large map also on A4 sheets to glue together), and SVG with its fonts for Illustrator").clicked() {
                    chosen = Some(Command::SaveMap);
                }
            });
        });
    });
    if let Some(id) = maps.chosen {
        egui::Area::new(egui::Id::unique("name on the map")).fixed_pos(area.right_top() + vec2(-12.0, 66.0)).pivot(egui::Align2::RIGHT_TOP).show(ui.ctx(), |ui| {
            glass().show(ui, |ui| {
                ui.set_width(236.0);
                name_card(maps, id, ui);
            });
        });
    }
    if let Some(t) = told {
        app.tell(Err(t));
    }
    if let Some(c) = chosen {
        app.push(c);
    }
}

/// What the hand did to the names in this frame.
#[derive(Default)]
struct Hand {
    under: Option<NameId>,
    clicked: Option<NameId>,
    /// In points of the page, since it was taken.
    held: Option<(NameId, DVec2)>,
    let_go: bool,
}

/// Draws the names on the map and lets the hand take them.
fn names(ui: &mut egui::Ui, map: &Drawn, picture: &egui::Response, zoom: f32, chosen: Option<NameId>, before: Option<NameId>, held: Option<(NameId, DVec2)>) -> Option<Hand> {
    let at = picture.rect;
    let scale = at.width() / map.sheet.page.size.x as f32;
    let on_screen = |p: DVec2| at.min + vec2(p.x as f32, p.y as f32) * scale;
    let mut out = Hand::default();
    let pointer = ui.input(|i| i.pointer.hover_pos()).map(|p| ui.ctx().layer_transform_from_global(ui.layer_id()).map_or(p, |t| t * p));
    let over = pointer.filter(|_| picture.contains_pointer()).and_then(|p| {
        let p = (p - at.min) / scale;
        let near = 4.0 / (zoom * scale) as f64;
        map.names.iter().rev().find(|n| n.0.meets(DVec2::new(p.x as f64, p.y as f64), near)).map(|n| n.0.id)
    });
    // egui doesn't tell what is under the pointer while a button is down.
    let over = if ui.input(|i| i.pointer.any_down()) { before } else { over };
    out.under = over;
    // Only the name under the hand can be taken. A bent one lies in a large box, which would cover others.
    let taken = held.map(|h| h.0).or(over);
    if let Some((name, _)) = map.names.iter().find(|n| Some(n.0.id) == taken) {
        let rect = egui::Rect::from_min_size(on_screen(name.from), vec2(name.size.x as f32, name.size.y as f32) * scale);
        let r = ui.interact(rect, ui.scope_id().with(name.id), Sense::click_and_drag());
        ui.ctx().set_cursor_icon(if held.is_some() { egui::CursorIcon::Grabbing } else { egui::CursorIcon::Grab });
        if r.clicked() {
            out.clicked = Some(name.id);
        }
        if r.dragged()
            && let Some(by) = r.total_drag_delta()
        {
            let by = by / scale;
            out.held = Some((name.id, DVec2::new(by.x as f64, by.y as f64)));
        }
        out.let_go = r.drag_stopped();
    } else if held.is_some() {
        out.let_go = true; // it is gone
    }
    let whole = egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0));
    for (name, picture) in &map.names {
        let by = held.filter(|h| h.0 == name.id).map_or(DVec2::ZERO, |h| h.1);
        let rect = egui::Rect::from_min_size(on_screen(name.from + by), vec2(name.size.x as f32, name.size.y as f32) * scale);
        ui.painter().image(picture.id(), rect, whole, egui::Color32::WHITE);
        let strong = chosen == Some(name.id);
        if strong || over == Some(name.id) && held.is_none() {
            // Along the tops of the letters and back below them.
            let tops = name.letters.iter().flat_map(|c| [c[0], c[1]]);
            let round: Vec<egui::Pos2> = tops.chain(name.letters.iter().rev().flat_map(|c| [c[2], c[3]])).map(|p| on_screen(p + by)).collect();
            let color = if strong { theme::DANGER } else { theme::DANGER.gamma_multiply(0.5) };
            ui.painter().add(egui::Shape::closed_line(round, egui::Stroke::new(1.5 / zoom, color)));
        }
    }
    Some(out)
}

/// The card of a name: its size and shape, and the text of own words.
fn name_card(maps: &mut FinishedMaps, id: NameId, ui: &mut egui::Ui) {
    let Some(name) = maps.drawn.as_ref().and_then(|d| d.names.iter().find(|n| n.0.id == id)).map(|n| (n.0.text.clone(), n.0.turn_and_bend_deg)) else {
        // Own words without a letter can still get some.
        if !matches!(id, NameId::Own(_)) {
            maps.chosen = None;
            return;
        }
        own_words(maps, id, ui);
        return;
    };
    let (text, found) = name;
    if matches!(id, NameId::Own(_)) {
        own_words(maps, id, ui);
    } else {
        ui.label(egui::RichText::new(text).heading());
        ui.add_space(4.0);
    }
    let before = maps.wishes.names.of(id);
    let mut change = before;
    let mut done = false;
    let mut size = change.size.unwrap_or(1.0);
    let c = Slide::new("Size", SIZES).decimals(2).suffix(" ×").logarithmic().show(ui, &mut size);
    if c.changed {
        change.size = Some(size);
    }
    done |= c.done;
    let [mut turn, mut bend] = change.turn_and_bend_deg.unwrap_or(found);
    let a = Slide::new("Turn", -180.0..=180.0).suffix("°").show(ui, &mut turn);
    let b = Slide::new("Bend", -MOST_BEND_DEG..=MOST_BEND_DEG).suffix("°").show(ui, &mut bend);
    if a.changed || b.changed {
        change.turn_and_bend_deg = Some([turn, bend]);
    }
    done |= a.done || b.done;
    let own = matches!(id, NameId::Own(_));
    ui.horizontal(|ui| {
        let (words, tip) = if own { ("Delete", "Take these words off the map") } else { ("Hide", "Take this name off the map") };
        if ui.button(format!("{}  {words}", icons::TRASH)).on_hover_text(tip).clicked() {
            change.hidden = true;
            done = true;
        }
        if !own && ui.add_enabled(before != Change::default(), egui::Button::new(format!("{}  As it was", icons::UNDO))).on_hover_text("Its own place, size and shape again").clicked() {
            change = Change::default();
            done = true;
        }
    });
    if change != before || done {
        maps.change(id, change, done, ui.ctx());
    }
    if change.hidden {
        maps.chosen = None;
    }
}

fn own_words(maps: &mut FinishedMaps, id: NameId, ui: &mut egui::Ui) {
    let NameId::Own(k) = id else { return };
    let Some(words) = maps.wishes.names.words.get_mut(k as usize) else { return };
    let mut field = egui::TextEdit::singleline(&mut words.text).hint_text("Your words").desired_width(f32::INFINITY).show(ui);
    if std::mem::take(&mut maps.new_words) {
        let all = egui::text::CCursorRange::two(egui::text::CCursor::new(0), egui::text::CCursor::new(words.text.chars().count()));
        field.state.cursor.set_char_range(Some(all));
        field.state.store(ui.ctx(), field.response.id);
        field.response.request_focus();
    }
    let r = field.response.response;
    let mut done = r.lost_focus();
    let mut changed = r.changed();
    ui.horizontal_wrapped(|ui| {
        for (style, word) in Style::ALL {
            if ui.selectable_value(&mut words.style, style, word).on_hover_text("Lettering, as for the map's own names").changed() {
                (changed, done) = (true, true);
            }
        }
    });
    ui.add_space(4.0);
    if changed || done {
        maps.follow(&[id], done, ui.ctx());
    }
}

/// Keys for the names on a finished map: undo, let go (Esc), delete. Before all other keys.
pub fn keys(app: &mut RealmApp, ui: &mut egui::Ui) {
    use egui::{Key, Modifiers};
    let maps = &mut app.finished_maps;
    if maps.drawn.is_none() || ui.ctx().egui_wants_keyboard_input() {
        return;
    }
    let (redo, undo) = ui.input_mut(|i| (i.consume_key(Modifiers::COMMAND | Modifiers::SHIFT, Key::Z), i.consume_key(Modifiers::COMMAND, Key::Z)));
    if undo || redo {
        maps.step(undo, ui.ctx());
    }
    let Some(id) = maps.chosen else { return };
    if ui.input_mut(|i| i.consume_key(Modifiers::NONE, Key::Escape)) {
        maps.chosen = None;
    } else if ui.input_mut(|i| i.consume_key(Modifiers::NONE, Key::Delete) || i.consume_key(Modifiers::NONE, Key::Backspace)) {
        maps.change(id, Change { hidden: true, ..maps.wishes.names.of(id) }, true, ui.ctx());
        maps.chosen = None;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The sample that is clicked is the look that is drawn.
    #[test]
    fn the_samples_are_the_looks() {
        let looks = Look::built_in();
        assert_eq!(looks.iter().map(|l| l.name.as_str()).collect::<Vec<_>>(), LOOKS.map(|l| l.0));
        assert!(LOOKS.iter().all(|(_, png)| decode_png(png).is_some()));
    }
}
