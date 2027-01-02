//! Armies: their flags on the map, and the part of a state's card about them.

use super::people::{Spot, thousands};
use super::people_tools::Tool;
use crate::app::RealmApp;
use crate::commands::Command;
use crate::people_edits::ArmyEdit;
use egui::{Align2, Color32, FontId, Painter, Pos2, Rect, Stroke, Vec2};
use rg_pipeline::World;
use rg_pipeline::alive::rg_names::Kind;
use rg_pipeline::alive::rg_realms::StateId;
use rg_pipeline::alive::{Alive, Army, ArmyOf, colour_of};
use rg_terrain::TerrainSampler;

/// The zoom (km per point) from which on armies are shown. Garrisons: as soon as their towns are.
pub const ARMY_KM: f64 = 24.0;
pub const FLAG: Vec2 = Vec2::new(30.0, 17.0);
const POLE: f32 = 9.0;

/// An army in the field, or soldiers in a town.
pub struct ArmyMark {
    pub state: u32,
    pub at: Spot,
    pub men: u32,
    /// The town they guard.
    pub garrison: Option<u32>,
    colour: Color32,
}

pub fn marks(a: &Alive, terrain: &TerrainSampler) -> Vec<ArmyMark> {
    let mut out = Vec::new();
    for s in &a.armies {
        let [r, g, b] = colour_of(a, Kind::State, s.state.0).unwrap_or([128; 3]);
        // Dark enough for white numbers.
        let colour = Color32::from_rgb((r as f32 * 0.6) as u8, (g as f32 * 0.6) as u8, (b as f32 * 0.6) as u8);
        let mut add = |at, men, garrison| out.push(ArmyMark { state: s.state.0, at: Spot::on(terrain, at), men, garrison, colour });
        s.field.iter().filter_map(|f| Some((a.army_at(f)?, f.men))).for_each(|(at, men)| add(at, men, None));
        for g in &s.garrisons {
            if let Some(t) = a.society.settlements.iter().find(|t| t.id == g.town) {
                add(t.dir, g.men, Some(t.id.0));
            }
        }
    }
    out
}

/// "12k", "3.4k", "700".
fn short(men: u32) -> String {
    match men {
        0..1000 => men.to_string(),
        1000..10_000 => format!("{:.1}k", men as f64 / 1000.0),
        _ => format!("{:.0}k", men as f64 / 1000.0),
    }
}

/// Where the flag of an army at `p` can hang: on a pole to one side, or higher.
pub fn places(p: Pos2) -> [Pos2; 4] {
    let up = Vec2::new(FLAG.x * 0.5, -POLE - FLAG.y * 0.5);
    [p + up, p + up * Vec2::new(-1.0, 1.0), p + up * Vec2::new(1.0, -1.0), p + up * Vec2::new(-1.0, -1.0)]
}

pub fn draw_flag(painter: &Painter, m: &ArmyMark, p: Pos2, centre: Pos2, strength: f32, line: Color32) {
    let flag = Rect::from_center_size(centre, FLAG);
    let foot = Pos2::new(p.x, if centre.y < p.y { flag.top() } else { flag.bottom() });
    let ink = |c: Color32| c.gamma_multiply(strength);
    painter.line_segment([p, foot], Stroke::new(3.2, ink(Color32::from_black_alpha(170))));
    painter.line_segment([p, foot], Stroke::new(1.4, ink(line)));
    painter.rect(flag, 1.5, ink(m.colour), Stroke::new(1.2, ink(line)), egui::StrokeKind::Outside);
    painter.text(centre, Align2::CENTER_CENTER, short(m.men), FontId::proportional(11.5), ink(Color32::WHITE));
}

/// Crossed swords at the lower left of the town, larger for more men.
pub fn draw_garrison(painter: &Painter, m: &ArmyMark, p: Pos2, strength: f32) {
    let half = match m.men {
        0..500 => 2.8,
        500..2000 => 3.6,
        _ => 4.6,
    };
    let c = p + Vec2::new(-8.5, 6.5);
    for (width, ink) in [(3.4, Color32::from_black_alpha(190)), (1.4, Color32::from_rgb(255, 236, 200))] {
        for side in [-1.0, 1.0] {
            let blade = Vec2::new(side * half, -half);
            // The guard, a third of the way up from the hilt.
            let (guard, across) = (c - blade * 0.45, Vec2::new(side, 1.0) * half * 0.35);
            let stroke = Stroke::new(width, ink.gamma_multiply(strength));
            painter.line_segment([c - blade, c + blade], stroke);
            painter.line_segment([guard - across, guard + across], stroke);
        }
    }
}

pub struct ArmyCard {
    line: String,
    garrisons: String,
    /// The army, what it does, and the men in the field for typing.
    field: Vec<(Army, String, u32)>,
    by_hand: bool,
}

pub fn card(w: &World, a: &Alive, state: StateId) -> Option<ArmyCard> {
    let x = a.army(state)?;
    let k = a.realms.states.iter().position(|s| s.id == state)?;
    let vassals = a.realms.states.iter().filter(|s| s.overlord == Some(k as u16)).filter_map(|s| a.army(s.id));
    let of_vassals: u32 = vassals.map(|v| v.soldiers()).fold(0, u32::saturating_add);
    let mut line = format!("{} soldiers", thousands(x.soldiers() as f64));
    if of_vassals > 0 {
        line += &format!(", {} with its vassals", thousands(x.soldiers() as f64 + of_vassals as f64));
    }
    let town = |id: u32| a.name(Kind::Settlement, id).map_or("", |n| n.text.as_str());
    let mut garrisons: Vec<String> = x.garrisons.iter().map(|g| format!("{}: {} men, {}", town(g.town.0), thousands(g.men as f64), a.garrison_words(g.reason))).collect();
    if x.posts > 0 {
        garrisons.push(format!("In small posts: {}", thousands(x.posts as f64)));
    }
    let words = |f: &Army| match f.of {
        ArmyOf::New(_) => "army".to_string(),
        _ => a.army_words(f),
    };
    Some(ArmyCard { line, garrisons: garrisons.join("\n"), field: x.field.iter().map(|f| (*f, words(f), f.men)).collect(), by_hand: w.params.alive.edits.has_armies(w, state) })
}

pub fn show(app: &mut RealmApp, ui: &mut egui::Ui, state: u32, card: &mut ArmyCard) {
    ui.add_space(4.0);
    let tip = if card.garrisons.is_empty() { "All year round. No garrison worth the name.".to_string() } else { format!("All year round. In garrisons:\n{}", card.garrisons) };
    ui.label(&card.line).on_hover_text(tip);
    for (army, words, men) in &mut card.field {
        ui.horizontal(|ui| {
            let r = ui.add(egui::DragValue::new(men).range(0..=5_000_000).speed(army.men as f64 * 0.01 + 1.0).update_while_editing(false));
            if (r.drag_stopped() || r.changed() && !r.dragged()) && *men != army.men {
                app.push(Command::EditArmy(ArmyEdit::Change { state, of: army.of, at: None, men: Some(*men) }));
            }
            r.on_hover_text("Men in this army");
            ui.label(words.as_str());
            if ui.small_button("Move").on_hover_text("Then click where it should stand").clicked() {
                app.push(Command::TakeTool(Some(Tool::Army { state, moving: Some(army.of) })));
            }
            if ui.small_button("×").on_hover_text("Take it away. Undo with ⌘Z.").clicked() {
                app.push(Command::EditArmy(ArmyEdit::Change { state, of: army.of, at: None, men: Some(0) }));
            }
        });
    }
    ui.horizontal(|ui| {
        if ui.button("New army").on_hover_text("Then click where it should stand").clicked() {
            app.push(Command::TakeTool(Some(Tool::Army { state, moving: None })));
        }
        if card.by_hand && ui.button("Reset armies").on_hover_text("As they would be without you").clicked() {
            app.push(Command::EditArmy(ArmyEdit::Reset(state)));
        }
    });
}

#[cfg(test)]
mod tests {
    #[test]
    fn numbers_fit_on_a_flag() {
        assert_eq!([700, 3400, 12_400, 130_000].map(super::short), ["700", "3.4k", "12k", "130k"]);
    }
}
