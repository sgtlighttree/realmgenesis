//! The egui front end. It reads `RealmApp` state and pushes `Command`s; it never runs
//! generation itself.

pub mod armies;
pub mod arms;
pub mod brush;
pub mod climate;
pub mod close_ups;
pub mod coasts;
mod developer;
mod export_tab;
pub mod layers;
pub mod mountains;
pub mod move_land;
mod finished_map;
mod own_look;
pub mod game;
pub mod geojson_in;
pub mod ores;
pub mod icons;
pub mod measure;
pub mod nature;
pub mod pens;
pub mod symbols;
pub mod people;
pub mod people_card;
pub mod people_tools;
pub mod search;
pub mod shell;
pub mod tabs;
mod terrain_controls;
pub mod theme;
mod top_bar;
pub mod view_bar;
pub mod ways;
pub mod welcome;
pub mod widgets;
mod world_tab;

use crate::app::RealmApp;
use crate::commands::{Command, Open};
use rg_pipeline::Layer;
use rg_pipeline::legend::Legend;
use rg_render::ViewMode;

/// Where the bar of a tool goes: below the one at the top left of the view.
pub const TOOL_BAR: egui::Vec2 = egui::vec2(10.0, 60.0);

pub fn draw(app: &mut RealmApp, ui: &mut egui::Ui, rs: &egui_wgpu::RenderState) {
    own_look::keys(app, ui);
    finished_map::keys(app, ui);
    shortcuts(app, ui);
    top_bar::show(app, ui);
    if app.shell.shortcuts && ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Escape)) {
        app.shell.shortcuts = false;
    }
    if app.shell.welcome {
        let frame = egui::Frame::NONE.fill(theme::BG);
        egui::CentralPanel::default().frame(frame).show(ui, |ui| welcome::show(app, ui));
    } else {
        let show = *app.show_panel.get_or_insert_with(|| ui.ctx().content_rect().width() >= 700.0);
        if show {
            egui::Panel::left("controls").frame(egui::Frame::new().fill(theme::PANEL)).resizable(true).default_size(336.0).size_range(290.0..=460.0).show(ui, |ui| tabs::panel(app, ui));
        }
        egui::Panel::bottom("status").frame(egui::Frame::new().fill(theme::BG).inner_margin(egui::Margin::symmetric(8, 3))).show(ui, |ui| view_bar::status(app, ui));
        egui::CentralPanel::default().frame(egui::Frame::NONE.fill(theme::BG)).show(ui, |ui| {
            if app.finished_maps.drawn.is_some() {
                finished_map::sheet(app, ui);
            } else {
                viewport(app, ui, rs);
            }
        });
    }
    top_bar::shortcuts_window(app, ui);
    developer::window(app, ui);
    geojson_in::window(app, ui);
}

fn shortcuts(app: &mut RealmApp, ui: &mut egui::Ui) {
    #[cfg(not(target_arch = "wasm32"))]
    if app.document.asks() {
        return;
    }
    // These always work, also while a slider or a text field has the keyboard.
    let file = ui.input_mut(|i| {
        use egui::{Key, Modifiers};
        // ⇧⌘S first: ⌘S would take it too.
        if i.consume_key(Modifiers::COMMAND | Modifiers::SHIFT, Key::S) {
            Some(Command::SaveWorldAs)
        } else if i.consume_key(Modifiers::COMMAND, Key::S) {
            Some(Command::SaveWorld)
        } else if i.consume_key(Modifiers::COMMAND, Key::N) {
            Some(Command::Welcome(true))
        } else {
            i.consume_key(Modifiers::COMMAND, Key::O).then_some(Command::OpenWorld(Open::Ask))
        }
    });
    if app.shell.welcome {
        if app.world.is_some() && ui.input(|i| i.key_pressed(egui::Key::Escape)) {
            app.push(Command::Welcome(false));
        }
        if let Some(c) = file {
            app.push(c);
        }
        return;
    }
    let (tab, find) = ui.input_mut(|i| {
        use egui::{Key, Modifiers};
        let keys = [Key::Num1, Key::Num2, Key::Num3, Key::Num4];
        let tab = keys.iter().zip(tabs::Tab::ALL).find_map(|(k, t)| i.consume_key(Modifiers::COMMAND, *k).then_some(t));
        (tab, i.consume_key(Modifiers::COMMAND, Key::F))
    });
    if let Some(t) = tab {
        top_bar::choose(app, t);
    }
    app.shell.search.focus |= find;
    if let Some(c) = file {
        app.push(c);
    }
    if ui.ctx().egui_wants_keyboard_input() {
        return;
    }
    let (view, selected, tool) = (app.view, app.people.selected.is_some(), app.people.tool.is_some() || app.close_up_tool.placing || app.coasts.brush.is_some() || app.mountains.tool.is_some() || app.climate.tool.is_some() || app.shell.measure.is_some());
    // The / itself must not end up in the field.
    let slash = |e: &egui::Event| matches!(e, egui::Event::Text(t) if t == "/");
    if ui.input_mut(|i| { let there = i.events.iter().any(slash); i.events.retain(|e| !slash(e)); there }) {
        app.shell.search.focus = true;
        return; // what was typed right after it is for the search, not a key
    }
    if ui.input(|i| i.events.iter().any(|e| matches!(e, egui::Event::Text(t) if t == "?"))) {
        app.shell.shortcuts = !app.shell.shortcuts;
    }
    // Escape closes an open list or palette, and nothing else.
    let popup = egui::Popup::is_any_open(ui.ctx());
    let keys = ui.input(|i| {
        let mut v = Vec::new();
        // Of the press itself: in a slow frame the ⌘ of ⌘R can be up again by now.
        let pressed = |key: egui::Key| i.events.iter().any(|e| matches!(e, egui::Event::Key { key: k, pressed: true, modifiers, .. } if *k == key && !modifiers.command && !modifiers.ctrl));
        if pressed(egui::Key::G) {
            v.push(Command::Regenerate);
        }
        if pressed(egui::Key::R) {
            v.push(Command::RandomizeSeed);
        }
        if pressed(egui::Key::Escape) && !tool && !popup {
            // First the tool in hand (`people_tools::keys`), then the open card, then the work in the background.
            v.push(if app.finished_maps.drawn.is_some() { Command::CloseMap } else if selected { Command::Select(None) } else { Command::CancelGeneration });
        }
        if pressed(egui::Key::B) {
            v.push(Command::TogglePeople);
        }
        if pressed(egui::Key::H) {
            v.push(Command::TogglePanel);
        }
        if pressed(egui::Key::F12) {
            v.push(Command::SaveScreenshot);
        }
        if pressed(egui::Key::M) {
            v.push(Command::SetView(if view == ViewMode::Globe { ViewMode::Map } else { ViewMode::Globe }));
        }
        let nums = [
            egui::Key::Num1,
            egui::Key::Num2,
            egui::Key::Num3,
            egui::Key::Num4,
            egui::Key::Num5,
            egui::Key::Num6,
            egui::Key::Num7,
            egui::Key::Num8,
        ];
        for (k, l) in nums.iter().zip(layers::KEYS) {
            if pressed(*k) {
                v.push(Command::SetLayer(l.at(app.layers.when)));
            }
        }
        v
    });
    for c in keys {
        app.push(c);
    }
}

fn viewport(app: &mut RealmApp, ui: &mut egui::Ui, rs: &egui_wgpu::RenderState) {
    let rect = ui.available_rect_before_wrap();
    let response = ui.allocate_rect(rect, egui::Sense::click_and_drag());
    // The first world is being made: nothing to look at or to move yet.
    if app.world.is_none() && app.generating() {
        ui.painter().rect_filled(rect, 0.0, egui::Color32::from_rgb(4, 5, 9));
        making_first_world(app, ui, rect);
        return;
    }
    if app.world.is_none() {
        empty_view(app, ui, rect);
        coasts::handle_drops(app, ui, rect);
        coasts::handle_keys(app, ui.ctx());
        app.view_rect = rect;
        return;
    }
    app.fly(crate::app::now_s());
    let aspect = (rect.width() / rect.height().max(1.0)) as f64;
    let multi = ui.input(|i| i.multi_touch());
    let touching = multi.is_some();
    // Of the view: 0..1 from its left and top edge.
    let share = |p: egui::Pos2| [((p.x - rect.left()) / rect.width()) as f64, ((p.y - rect.top()) / rect.height()) as f64];
    // R3.3 brush: with a brush active, a primary drag paints instead of panning.
    let lat_lon_at = |app: &RealmApp, p: egui::Pos2| -> Option<(f64, f64)> {
        let [fx, fy] = share(p);
        match app.view {
            ViewMode::Globe => app.camera.pick(fx, fy, aspect),
            ViewMode::Map => app.map.on(aspect).ground([fx, fy]).map(|d| (d.z.clamp(-1.0, 1.0).asin(), d.y.atan2(d.x))),
        }
    };
    let primary = response.dragged_by(egui::PointerButton::Primary) && !ui.input(|i| i.modifiers.shift);
    let brush_at = response.interact_pointer_pos().and_then(|p| lat_lon_at(app, p));
    // ⌘ held at the start of a drag: it moves the view, not the patch (s07, Matt: preview
    // the patch on the globe without leaving Move patch).
    let view_key = ui.input(|i| i.modifiers.command) && !app.coasts.dragging_patch();
    let placing = !view_key && coasts::place_drag(
        app,
        response.drag_started_by(egui::PointerButton::Primary),
        primary,
        response.drag_stopped(),
        response.interact_pointer_pos(),
        brush_at,
        rect,
        aspect,
    );
    if app.coasts.brush.is_some() || app.coasts.placing {
        app.people.tool = None; // one tool at a time
        app.close_up_tool.placing = false;
        app.shell.measure = None;
        (app.mountains.tool, app.climate.tool) = (None, None);
    }
    // A drag is one only after a few points of way: where the button went down.
    let press_at = ui.input(|i| i.pointer.press_origin()).filter(|p| rect.contains(*p)).and_then(|p| lat_lon_at(app, p));
    let clicked = response.clicked_by(egui::PointerButton::Primary);
    let painting = placing
        || mountains::paint(app, primary, response.drag_stopped() || clicked, clicked, press_at, brush_at)
        || climate::paint(app, primary, response.drag_stopped() || clicked, clicked, press_at, brush_at)
        || coasts::paint(app, primary, response.drag_stopped(), brush_at)
        || people_tools::drag(app, primary, response.drag_stopped(), brush_at);
    if painting {
        // The brush owns this drag.
    } else if let (ViewMode::Globe, Some(mt)) = (app.view, multi) {
        // Two fingers: twist to turn, slide up/down to tilt (pinch zoom is handled below).
        app.camera.orbit(-mt.rotation_delta as f64, -mt.translation_delta.y as f64 * 0.005);
    } else if response.dragged() {
        app.flight = None;
        let d = response.drag_delta();
        let rotate = response.dragged_by(egui::PointerButton::Secondary)
            || response.dragged_by(egui::PointerButton::Middle)
            || ui.input(|i| i.modifiers.shift);
        match app.view {
            ViewMode::Globe if rotate => app.camera.orbit(d.x as f64 * 0.006, -d.y as f64 * 0.006),
            ViewMode::Globe => app.camera.pan(d.x as f64, d.y as f64, rect.height() as f64),
            ViewMode::Map => {
                let at = response.interact_pointer_pos().unwrap_or(rect.center());
                app.map.drag(share(at - d), share(at), aspect);
            }
        }
    }
    if response.hovered() {
        let (mut scroll, zoom, alt) = ui.input(|i| (i.smooth_scroll_delta.y, i.zoom_delta(), i.modifiers.alt));
        // ⌥ + scroll scales an imported patch in "Move patch" mode instead of zooming.
        if coasts::place_scroll(app, scroll, alt) {
            scroll = 0.0;
        }
        let mut factor = 1.0;
        if scroll != 0.0 {
            factor *= (-scroll as f64 * 0.0025).exp();
        }
        if zoom != 1.0 {
            factor /= zoom as f64;
        }
        if factor != 1.0 {
            app.flight = None;
            match app.view {
                ViewMode::Globe => {
                    // No nearer than it may come: the ground would go on moving to the pointer.
                    let factor = factor.max((app.zoom_floor_m / app.camera.distance_m).min(1.0));
                    app.camera.zoom_at(factor, share(response.hover_pos().unwrap_or(rect.center())), aspect);
                }
                ViewMode::Map => app.map.zoom(factor, share(response.hover_pos().unwrap_or(rect.center())), aspect),
            }
        }
    }
    app.hover = response.hover_pos().and_then(|p| lat_lon_at(app, p)).and_then(|(lat, lon)| app.describe(lat, lon));

    app.view_rect = rect;
    let ppp = ui.ctx().pixels_per_point();
    let size_px = [(rect.width() * ppp).round() as u32, (rect.height() * ppp).round() as u32];
    if let Some(id) = app.planet_texture(rs, size_px) {
        ui.painter().image(
            id,
            rect,
            egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)),
            egui::Color32::WHITE,
        );
    }
    let degrees = if app.style.graticule { degree_labels(app, ui, rect, size_px) } else { Vec::new() };
    let mut covered: Vec<egui::Rect> = degrees.iter().map(|(at, text)| egui::Rect::from_min_size(*at, text.size())).collect();
    // The legend's place is last frame's: it is drawn later, over everything.
    covered.extend(app.legend_rect);
    covered.append(&mut app.shell.over_view);
    // Before drawing, so that the map and the card change in the same frame.
    coasts::handle_keys(app, ui.ctx());
    if response.clicked()
        && app.coasts.brush.is_none()
        && !app.coasts.placing
        && app.mountains.tool.is_none()
        && app.climate.tool.is_none()
        && let Some((lat, lon)) = brush_at
    {
        if app.shell.measure.is_some() {
            measure::click(app, lat, lon);
        } else if app.close_up_tool.placing {
            close_ups::click(app, lat, lon);
        } else if app.people.tool.is_some() {
            people_tools::click(app, lat, lon, response.double_clicked());
        } else {
            people::click(app, response.interact_pointer_pos(), lat, lon);
        }
    }
    let hover_ll = response.hover_pos().or(response.interact_pointer_pos()).and_then(|p| lat_lon_at(app, p));
    // Ground, so borders and names lie on it.
    if app.shell.tab == tabs::Tab::Land || app.mountains.tool.is_some() {
        mountains::overlay(app, ui, rect, aspect, hover_ll);
    }
    if app.shell.tab == tabs::Tab::Land || app.climate.tool.is_some() {
        climate::overlay(app, ui, rect, aspect, hover_ll);
    }
    layers::lines(app, ui, rect, aspect);
    ores::draw(app, ui, rect, aspect, &covered);
    people::draw(app, ui, rect, aspect, covered);
    let painter = ui.painter().with_clip_rect(rect);
    let (ink, halo) = match &app.map_look {
        Some(l) => (rgb(l.letters.small.color), rgb(l.halo.0)),
        None => (egui::Color32::WHITE, egui::Color32::from_black_alpha(190)),
    };
    for (at, text) in degrees {
        painter.galley_with_override_text_color(at + egui::vec2(1.0, 1.0), text.clone(), halo);
        painter.galley_with_override_text_color(at, text, ink);
    }
    // s06: the imported mask (tint + patch outline) before Generate.
    coasts::ensure_preview(app, ui.ctx());
    coasts::mask_overlay(app, ui, rect, aspect);
    if response.hovered() || response.dragged() {
        coasts::place_cursor(app, ui, rect, aspect, response.hover_pos(), response.dragged());
    }
    // R3.3: strokes, the stroke in progress and the circle cursor while a brush is active.
    if hover_ll.is_some() && (app.coasts.brush.is_some() || app.mountains.tool.is_some() || app.climate.tool.is_some() || app.people.tool.is_some() || app.close_up_tool.placing || app.shell.measure.is_some()) {
        ui.ctx().set_cursor_icon(egui::CursorIcon::Crosshair);
    }
    people_tools::overlay(app, ui, rect, aspect, hover_ll);
    if !app.bare_view {
        close_ups::overlay(app, ui, rect, aspect, hover_ll);
        measure::overlay(app, ui, rect, aspect, hover_ll);
    }
    if app.coasts.brush.is_some() {
        coasts::overlay(app, ui, rect, aspect, hover_ll);
    }
    coasts::handle_drops(app, ui, rect);
    // F12 with people on it: the planet with its names, without the buttons and the legend.
    if app.bare_view {
        app.legend_rect = None;
        return;
    }
    people_card::show(app, ui, rect);
    people_tools::bar(app, ui, rect);
    close_ups::bar(app, ui, rect);
    app.legend_rect = app.display.legend.then(|| legend(app, ui, rect));
    let places = [Some(view_bar::top(app, ui, rect)), Some(view_bar::corner(app, ui, rect)), measure::panel(app, ui, rect)];
    app.shell.over_view = places.into_iter().flatten().collect();
    if let Some(msg) = app.busy {
        let r = egui::Rect::from_center_size(rect.center(), egui::vec2(260.0, 48.0));
        ui.painter().rect_filled(r, theme::ROUND_FLOAT, theme::PANEL.gamma_multiply(0.92));
        ui.painter().text(r.center(), egui::Align2::CENTER_CENTER, msg, egui::FontId::proportional(15.0), theme::TEXT);
    }
    // Repaint for real input only: hovering alone used to keep a 60 fps loop running.
    let input_moving = response.hovered()
        && ui.input(|i| i.pointer.is_moving() || i.smooth_scroll_delta != egui::Vec2::ZERO || i.zoom_delta() != 1.0);
    let now = crate::app::now_s();
    // Hovering alone moves nothing.
    let view_moves = (response.dragged() && ui.input(|i| i.pointer.delta() != egui::Vec2::ZERO)) || touching || app.flight.is_some()
        || (response.hovered() && ui.input(|i| i.smooth_scroll_delta != egui::Vec2::ZERO || i.zoom_delta() != 1.0));
    if view_moves {
        app.sharpness.moved(now);
    }
    if app.sharpness.moving(now) {
        // One more frame, as sharp as can be, when it rests.
        ui.ctx().request_repaint_after(std::time::Duration::from_secs_f64(crate::sharpness::REST_S * 1.1));
    }
    if response.dragged() || input_moving || touching || app.settling || app.flight.is_some() || app.busy.is_some() || app.streaming {
        ui.ctx().request_repaint();
    }
}

/// How far the world is, in the middle of the empty view.
fn making_first_world(app: &mut RealmApp, ui: &egui::Ui, rect: egui::Rect) {
    let Some(work) = app.work(crate::app::now_s()) else { return };
    egui::Area::new(egui::Id::unique("making")).pivot(egui::Align2::CENTER_CENTER).fixed_pos(rect.center()).show(ui.ctx(), |ui| {
        ui.set_width(340.0);
        ui.vertical_centered(|ui| {
            ui.label(egui::RichText::new("Making a world").font(theme::strong(22.0)));
            ui.label(egui::RichText::new(&work.what).color(theme::MUTED));
            ui.add_space(8.0);
            ui.add(egui::ProgressBar::new(work.share.unwrap_or(0.0)).desired_width(340.0).desired_height(8.0).fill(theme::ACCENT));
            ui.add_space(10.0);
            if work.stops && ui.button("Stop").on_hover_text("Esc").clicked() {
                app.push(Command::CancelGeneration);
            }
        });
    });
}

/// What to do when there is nothing to look at yet.
fn empty_view(app: &mut RealmApp, ui: &egui::Ui, rect: egui::Rect) {
    egui::Area::new(egui::Id::unique("empty")).pivot(egui::Align2::CENTER_CENTER).fixed_pos(rect.center()).show(ui.ctx(), |ui| {
        ui.set_width(380.0);
        ui.vertical_centered(|ui| {
            ui.label(egui::RichText::new(icons::PLANET).size(44.0).color(theme::MUTED));
            let map = !app.params.tectonics.conditioning.masks.is_empty();
            ui.label(egui::RichText::new(if map { "Your map is in" } else { "No world yet" }).font(theme::strong(20.0)));
            ui.label(egui::RichText::new(if map { "Say on the left what it shows, then make the world." } else { "Drop a map here (PNG, JPG, SVG), or choose one on the left. Or begin with another kind of world." }).color(theme::MUTED));
            ui.add_space(8.0);
            if ui.button("Kinds of worlds").clicked() {
                app.push(Command::Welcome(true));
            }
        });
    });
}

/// Degree labels for the lat/lon grid and where they go. `size_px` is the planet texture's
/// size, which the lines' spacing was chosen for.
fn degree_labels(app: &RealmApp, ui: &egui::Ui, rect: egui::Rect, size_px: [u32; 2]) -> Vec<(egui::Pos2, std::sync::Arc<egui::Galley>)> {
    use rg_render::graticule::{LabelKind, labels};
    let font = egui::FontId::proportional(11.0);
    let mut out = Vec::new();
    // Labels whose anchor is within this many points of an earlier one are skipped.
    let min_gap = 34.0;
    let mut placed: Vec<egui::Pos2> = Vec::new();
    for l in labels(app.view, &app.camera, &app.map, size_px) {
        let at = egui::pos2(rect.left() + l.fx as f32 * rect.width(), rect.top() + l.fy as f32 * rect.height());
        if placed.iter().any(|p| p.distance(at) < min_gap) {
            continue;
        }
        placed.push(at);
        let (pos, align) = match (app.view, l.kind) {
            (ViewMode::Map, LabelKind::Parallel) => (egui::pos2(at.x + 5.0, at.y - 1.0), egui::Align2::LEFT_BOTTOM),
            (ViewMode::Map, LabelKind::Meridian) => (egui::pos2(at.x + 3.0, at.y - 4.0), egui::Align2::LEFT_BOTTOM),
            (_, LabelKind::Parallel) => (at + egui::vec2(4.0, -2.0), egui::Align2::LEFT_BOTTOM),
            (_, LabelKind::Meridian) => (at + egui::vec2(3.0, 3.0), egui::Align2::LEFT_TOP),
        };
        let text = ui.painter().layout_no_wrap(l.text.clone(), font.clone(), egui::Color32::from_white_alpha(225));
        out.push((align.anchor_size(pos, text.size()).min, text));
    }
    out
}

/// The legend, or only its button. A click folds it and opens it. Returns the place it takes.
fn legend(app: &mut RealmApp, ui: &egui::Ui, rect: egui::Rect) -> egui::Rect {
    let Some(meaning) = meaning(app) else { return egui::Rect::NOTHING };
    let which = usize::from(app.layer != Layer::Satellite);
    let open = app.shell.legend_open[which];
    if open {
        let r = legend_panel(&meaning, ui, rect);
        if ui.interact(r, egui::Id::unique("legend"), egui::Sense::click()).on_hover_text("Click to fold it").clicked() {
            app.shell.legend_open[which] = false;
        }
        return r;
    }
    let at = rect.left_bottom() + egui::vec2(10.0, -10.0);
    let r = egui::Area::new(egui::Id::unique("legend-button")).pivot(egui::Align2::LEFT_BOTTOM).fixed_pos(at).constrain_to(rect).show(ui.ctx(), |ui| {
        widgets::glass().show(ui, |ui| {
            if ui.add(egui::Button::new(format!("{}  Legend", icons::INFO)).frame_when_inactive(false)).on_hover_text("What the colors mean").clicked() {
                app.shell.legend_open[which] = true;
            }
        });
    });
    r.response.rect
}

fn rgb(c: [u8; 3]) -> egui::Color32 {
    egui::Color32::from_rgb(c[0], c[1], c[2])
}

/// What the colors mean. `None`: nothing that isn't clear from the map itself.
fn meaning(app: &RealmApp) -> Option<Legend> {
    let Some(look) = &app.map_look else { return Some(rg_pipeline::legend::legend(app.layer)) };
    let from = |(h, c): &(f64, [u8; 3])| (*c, if *h == 0.0 { "sea level".to_string() } else { format!("from {h:.0} m") });
    let items: Vec<_> = look.heights.iter().rev().map(from).collect();
    (!items.is_empty()).then_some(Legend::Swatches { title: "Height of the land", items })
}

/// Colour key for the active layer: a compact translucent panel, bottom-left of the view.
/// Returns the place it takes.
fn legend_panel(of: &Legend, ui: &egui::Ui, rect: egui::Rect) -> egui::Rect {
    let painter = ui.painter().with_clip_rect(rect);
    let font = egui::FontId::proportional(11.0);
    let title_font = theme::strong(12.0);
    let pad = 10.0;
    let line = 15.0;
    let measure = |text: &str, f: &egui::FontId| {
        painter.layout_no_wrap(text.to_string(), f.clone(), theme::TEXT).size()
    };
    let draw_panel = |size: egui::Vec2| {
        let r = egui::Rect::from_min_size(egui::pos2(rect.left() + 10.0, rect.bottom() - 10.0 - size.y), size);
        painter.rect(r, 9.0, theme::PANEL.gamma_multiply(0.88), egui::Stroke::new(1.0, theme::LINE), egui::StrokeKind::Inside);
        r
    };
    match of {
        Legend::Ramp { title, unit, min, max, ticks, colour_at } => {
            let (bar_w, bar_h) = (14.0, 190.0);
            let labels: Vec<String> = ticks.iter().map(|t| format!("{t:.0}")).collect();
            let label_w = labels.iter().map(|l| measure(l, &font).x).fold(0.0, f32::max);
            let title_text = format!("{title} ({unit})");
            let w = (bar_w + 6.0 + label_w).max(measure(&title_text, &title_font).x) + 2.0 * pad;
            let r = draw_panel(egui::vec2(w, bar_h + line + 2.0 * pad + 4.0));
            painter.text(r.min + egui::vec2(pad, pad), egui::Align2::LEFT_TOP, &title_text, title_font.clone(), theme::TEXT);
            let bar_top = r.top() + pad + line + 4.0;
            let steps = bar_h as usize;
            let (min, max) = (*min, *max);
            let y_of = |v: f32| bar_top + (1.0 - (v - min) / (max - min)) * bar_h;
            for i in 0..steps {
                let v = max - (i as f32 + 0.5) / steps as f32 * (max - min);
                let y = bar_top + i as f32;
                let bar = egui::Rect::from_min_size(egui::pos2(r.left() + pad, y), egui::vec2(bar_w, 1.0));
                painter.rect_filled(bar, 0.0, rgb(colour_at(v)));
            }
            for (t, text) in ticks.iter().zip(&labels) {
                let y = y_of(*t);
                let x = r.left() + pad + bar_w;
                painter.line_segment([egui::pos2(x - 3.0, y), egui::pos2(x + 2.0, y)], (1.0, theme::TEXT));
                painter.text(egui::pos2(x + 5.0, y), egui::Align2::LEFT_CENTER, text, font.clone(), theme::TEXT);
            }
            r
        }
        Legend::Swatches { title, items } => {
            // Two columns when the list is long.
            let cols = if items.len() > 16 { 2 } else { 1 };
            let rows = items.len().div_ceil(cols);
            let col_w: Vec<f32> =
                items.chunks(rows).map(|c| c.iter().map(|(_, l)| measure(l, &font).x).fold(0.0, f32::max) + 20.0).collect();
            let w = (col_w.iter().sum::<f32>() + 8.0 * (cols as f32 - 1.0)).max(measure(title, &title_font).x) + 2.0 * pad;
            let r = draw_panel(egui::vec2(w, line * (rows as f32 + 1.0) + 2.0 * pad + 2.0));
            painter.text(r.min + egui::vec2(pad, pad), egui::Align2::LEFT_TOP, title, title_font.clone(), theme::TEXT);
            let mut x = r.left() + pad;
            for (chunk, cw) in items.chunks(rows).zip(&col_w) {
                for (n, (c, text)) in chunk.iter().enumerate() {
                    let y = r.top() + pad + line + 2.0 + n as f32 * line;
                    let sw = egui::Rect::from_min_size(egui::pos2(x, y + 2.0), egui::vec2(12.0, 11.0));
                    painter.rect_filled(sw, 2.0, rgb(*c));
                    painter.rect_stroke(sw, 2.0, (1.0, egui::Color32::from_white_alpha(60)), egui::StrokeKind::Inside);
                    painter.text(egui::pos2(x + 17.0, y + line / 2.0), egui::Align2::LEFT_CENTER, text, font.clone(), theme::TEXT);
                }
                x += cw + 8.0;
            }
            r
        }
        Legend::Caption(text) => {
            let galley = painter.layout(text.to_string(), font.clone(), theme::TEXT, 230.0);
            let r = draw_panel(galley.size() + egui::vec2(2.0 * pad, 2.0 * pad));
            painter.galley(r.min + egui::vec2(pad, pad), galley, theme::TEXT);
            r
        }
    }
}
