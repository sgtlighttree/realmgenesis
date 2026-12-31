//! "Advanced: shape of the land", below the close-ups on the Land tab
//! (`docs/design/terrain-controls.md`). Folded away: most people never need it.

use super::theme;
use super::widgets::{note, Slide};
use crate::app::RealmApp;
use crate::land_shape::{self, Wait};
use rg_pipeline::terrain_controls::PRESETS;
use rg_pipeline::{close_up, LandShape};

/// A slider: its name, what its ends mean, whether it goes below natural, and what it is about.
struct Control {
    name: &'static str,
    ends: (&'static str, &'static str),
    less: bool,
    tip: &'static str,
    of: fn(&mut LandShape) -> &mut i8,
}

const CONTROLS: [Control; 8] = [
    Control { name: "Slopes", ends: ("gentle, rounded", "steep, sharp"), less: true, tip: "How steeply the land rises from the valleys to the crests.", of: |s| &mut s.slopes },
    Control { name: "Side valleys", ends: ("few", "countless"), less: true, tip: "Into how many small valleys the slopes are cut.", of: |s| &mut s.valleys },
    Control { name: "Valley floors", ends: ("natural", "wide and flat"), less: false, tip: "Flat ground along the rivers, for fields and towns.", of: |s| &mut s.floors },
    Control { name: "Rock layers", ends: ("even rock", "long ridges"), less: true, tip: "Hard and soft rock side by side: the soft wears down to long valleys, the hard stays as ridges.", of: |s| &mut s.layers },
    Control { name: "Cliffs and ledges", ends: ("natural", "table mountains"), less: false, tip: "Flat layers of hard rock, which end in cliffs.", of: |s| &mut s.steps },
    Control { name: "Uplifted blocks", ends: ("one upland", "separate mountains"), less: true, tip: "Whether the ground was pushed up as a whole, or in blocks with low ground between.", of: |s| &mut s.blocks },
    Control { name: "Ice ages", ends: ("never any ice", "deep valleys, lakes"), less: true, tip: "How much glaciers have dug, where it was cold enough for them.", of: |s| &mut s.ice },
    Control { name: "Lowlands", ends: ("flat", "hilly"), less: true, tip: "Hills and valleys in plains. Mountains stay as they are.", of: |s| &mut s.lowlands },
];

/// Close to the middle a dragged slider stays in it.
const SNAPS: f64 = 4.0;

pub fn section(app: &mut RealmApp, ui: &mut egui::Ui) {
    let Some(world) = app.world.clone().filter(|w| !cfg!(target_arch = "wasm32") && close_up::can_have(w)) else { return };
    let changed = if app.params.shape.is_natural() { "" } else { " · changed" };
    let title = format!("Advanced: shape of the land{changed}");
    egui::CollapsingHeader::new(note(title)).id_salt("land-shape").show_unindented(ui, |ui| {
        ui.label(note("For the land that is worked out when you zoom in. The middle of each slider is natural. Coasts, large rivers and how high the country lies stay as they are."));
        picture(app, ui);
        ui.horizontal_wrapped(|ui| {
            for p in &PRESETS[1..] {
                if ui.selectable_label(app.params.shape == p.shape, p.name).on_hover_text(p.hint).clicked() {
                    app.params.shape = p.shape;
                }
            }
        });
        ui.add_space(4.0);
        for c in &CONTROLS {
            let value = (c.of)(&mut app.params.shape);
            let mut v = *value as f64;
            let low = if c.less { -100.0 } else { 0.0 };
            let change = Slide::new(c.name, low..=100.0).ends(c.ends.0, c.ends.1).tip(c.tip).zero("natural").show(ui, &mut v);
            if change.changed {
                if c.less && !change.done && v.abs() < SNAPS {
                    v = 0.0;
                }
                *value = v.round() as i8;
            }
        }
        if ui.add_enabled(!app.params.shape.is_natural(), egui::Button::new("Back to natural")).clicked() {
            app.params.shape = LandShape::default();
        }
        let others = close_up::kept(&world).filter(|c| c.shape != app.params.shape).count();
        if others > 0 {
            let which = if others == 1 { "A close-up that you kept has".to_string() } else { format!("{others} close-ups that you kept have") };
            ui.label(note(format!("{which} another shape. {} in the list makes one again.", super::icons::REDO)));
        }
    });
}

/// The preview, or why there is none.
fn picture(app: &mut RealmApp, ui: &mut egui::Ui) {
    let wait = land_shape::preview(app, ui.ctx());
    let side = ui.available_width().min(280.0);
    let (rect, response) = ui.allocate_exact_size(egui::Vec2::splat(side), egui::Sense::hover());
    let hint = format!("The {:.0} km in the middle of the view, roughly. The real thing has finer detail.", land_shape::PREVIEW_KM);
    response.on_hover_text(hint);
    let panel = ui.clip_rect();
    if panel.intersect(rect).height() > 0.6 * side {
        return paint(app, ui, rect, wait);
    }
    // Scrolled away: the lower sliders need it as much, so it goes beside the panel, below the tools.
    let at = egui::pos2(panel.right() + 12.0, panel.top() + 28.0);
    egui::Area::new(egui::Id::new("land-shape-preview")).fixed_pos(at).interactable(false).show(ui.ctx(), |ui| {
        let (rect, _) = ui.allocate_exact_size(egui::Vec2::splat(side), egui::Sense::hover());
        paint(app, ui, rect, wait);
        ui.painter().rect_stroke(rect, theme::ROUND_FLOAT, egui::Stroke::new(1.0, theme::EDGE), egui::StrokeKind::Outside);
    });
}

fn paint(app: &RealmApp, ui: &mut egui::Ui, rect: egui::Rect, wait: Wait) {
    ui.painter().rect_filled(rect, theme::ROUND_FLOAT, theme::BG);
    let preview = &app.close_ups.preview;
    let there = preview.picture.as_ref().filter(|_| !matches!(wait, Wait::Sea));
    if let Some(p) = there {
        let all = egui::Rect::from_min_max(egui::Pos2::ZERO, egui::pos2(1.0, 1.0));
        ui.painter().image(p.id(), rect, all, egui::Color32::WHITE);
    }
    let text = match wait {
        Wait::Sea => "Move the view to land for a preview.",
        Wait::Busy if there.is_none() => "The preview comes when the work at hand is done.",
        Wait::History => "Reading the land's history first. This takes a while once.",
        _ => "",
    };
    if !text.is_empty() && there.is_none() {
        let line = ui.painter().layout(text.into(), egui::FontId::proportional(12.0), theme::MUTED, rect.width() - 30.0);
        ui.painter().galley(rect.center() - 0.5 * line.size(), line, theme::MUTED);
    }
    if preview.busy() {
        let at = egui::Rect::from_center_size(rect.right_top() + egui::vec2(-14.0, 14.0), egui::Vec2::splat(14.0));
        ui.put(at, egui::Spinner::new().size(14.0).color(theme::ACCENT));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_trait_has_a_slider() {
        let mut s = LandShape::default();
        for c in &CONTROLS {
            assert_eq!(*(c.of)(&mut s), 0, "{} moves what another one does", c.name);
            *(c.of)(&mut s) = if c.less { -100 } else { 100 };
        }
        assert_eq!(s, s.sound());
        assert_eq!(s, LandShape { layers: -100, blocks: -100, steps: 100, slopes: -100, valleys: -100, floors: 100, ice: -100, lowlands: -100 });
    }
}
