//! What lies in the ground (`rg_pipeline::rocks`): marks on the planet, and why each is there.
//! They follow from the world, so nothing is stored; they are worked out when somebody wants to see them.

use super::brush::Canvas;
use super::theme;
use super::widgets::note;
use crate::app::RealmApp;
use egui::{Color32, Rect, RichText};
use rg_pipeline::rocks::finds::{find, Deposit, Ore, Size};
use rg_pipeline::rocks::Rocks;

#[derive(Default)]
pub struct Ores {
    pub shown: bool,
    /// Those that the user doesn't want to see.
    hidden: Vec<Ore>,
    found: Option<Vec<Deposit>>,
    #[cfg(not(target_arch = "wasm32"))]
    job: Option<crate::worldgen::Job<Vec<Deposit>>>,
}

impl Ores {
    /// The ground or its climate is another one now.
    pub fn forget(&mut self) {
        *self = Self { shown: self.shown, hidden: std::mem::take(&mut self.hidden), ..Default::default() };
    }
}

fn colour(o: Ore) -> Color32 {
    let [r, g, b] = o.colour();
    Color32::from_rgb(r, g, b)
}

/// In the menu "Show": the switch, and which ones.
pub fn switch(app: &mut RealmApp, ui: &mut egui::Ui) {
    ui.checkbox(&mut app.ores.shown, "Ores and stone").on_hover_text("What can be dug, and why it is there: from the rocks, old mountain belts and rivers. Rest the pointer on a mark.");
    if !app.ores.shown {
        return;
    }
    let hidden = &mut app.ores.hidden;
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 2.0;
        for o in Ore::ALL {
            let on = !hidden.contains(&o);
            let words = RichText::new(o.label()).color(if on { theme::TEXT } else { theme::MUTED });
            // Room for the mark before the word.
            let r = ui.add(egui::Button::selectable(false, words).left_text("     "));
            let at = r.rect.left_center() + egui::vec2(13.0, 0.0);
            ui.painter().circle(at, 4.5, if on { colour(o) } else { theme::LINE }, egui::Stroke::new(1.0, Color32::BLACK));
            if r.on_hover_text(if on { "Hide" } else { "Show" }).clicked() {
                if on { hidden.push(o) } else { hidden.retain(|h| *h != o) }
            }
        }
    });
}

/// Work them out if they are needed.
fn ready(app: &mut RealmApp, ctx: &egui::Context) -> bool {
    if app.ores.found.is_some() {
        return true;
    }
    let Some(world) = app.world.clone().filter(|_| !app.generating()) else { return false };
    let search = move || find(&Rocks::of(&world));
    #[cfg(target_arch = "wasm32")]
    {
        let _ = ctx;
        app.ores.found = Some(search());
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        use crate::worldgen::{Job, Poll};
        match app.ores.job.as_mut().map(|j| j.poll().1) {
            None => app.ores.job = Job::spawn("ores", crate::app::now_s(), move |_| Some(search())).ok(),
            Some(Poll::Working) => {}
            Some(Poll::Done(found)) => (app.ores.job, app.ores.found) = (None, Some(*found)),
            Some(Poll::Cancelled | Poll::Failed(_)) => {
                // Not again and again.
                (app.ores.job, app.ores.found) = (None, Some(Vec::new()));
                app.tell(Err("Finding the ores failed. That is a bug.".into()));
            }
        }
        ctx.request_repaint_after(std::time::Duration::from_millis(100));
    }
    app.ores.found.is_some()
}

/// The marks. `covered`: places of the view with something over them.
pub fn draw(app: &mut RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64, covered: &[Rect]) {
    if !app.ores.shown || !ready(app, ui.ctx()) {
        return;
    }
    let Some(found) = &app.ores.found else { return };
    let canvas = Canvas::new(app, ui, rect, aspect);
    let pointer = ui.input(|i| i.pointer.hover_pos()).filter(|p| ui.ui_contains_pointer() && rect.contains(*p) && !covered.iter().any(|c| c.contains(*p)));
    let mut under = None;
    for d in found.iter().filter(|d| !app.ores.hidden.contains(&d.ore)) {
        let Some(at) = canvas.at(d.at).filter(|p| rect.contains(*p)) else { continue };
        let radius = match d.size {
            Size::Small => 3.5,
            Size::Large => 5.0,
            Size::Great => 7.0,
        };
        canvas.dot(d.at, radius + 1.5, Color32::from_black_alpha(200));
        canvas.dot(d.at, radius, colour(d.ore));
        if let Some(p) = pointer {
            let far = p.distance(at);
            if far < radius + 4.0 && under.is_none_or(|(f, _)| far < f) {
                under = Some((far, d));
            }
        }
    }
    if let Some((_, d)) = under {
        egui::Tooltip::always_open(ui.ctx().clone(), ui.layer_id(), egui::Id::unique("ore"), egui::PopupAnchor::Pointer).show(|ui| {
            ui.set_max_width(260.0);
            ui.label(RichText::new(d.ore.label()).strong());
            ui.label(note(format!("{} find · {}", match d.size { Size::Small => "A small", Size::Large => "A large", Size::Great => "A great" }, d.rock.label())));
            ui.label(d.why);
        });
    }
}
