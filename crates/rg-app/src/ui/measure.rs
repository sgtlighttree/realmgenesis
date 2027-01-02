//! The ruler: click points on the planet. A line gives its length, how much of it is over water
//! and how long travellers take; closed onto its first point it gives the area.

use super::brush::Canvas;
use super::people_card::grouped;
use super::widgets::{glass, note};
use super::{icons, theme};
use crate::app::RealmApp;
use egui::{Color32, Rect, RichText};
use glam::DVec3;
use rg_pipeline::alive::rg_routes::travel::{HORSE_KM, WALK_KM};
use std::f64::consts::PI;

/// Ships of the open sea with fair wind, km a day: 4 to 5 knots, day and night, less what the wind
/// takes. Rough on purpose: a town's card has the times of the real routes.
const SHIP_KM: f64 = 150.0;

#[derive(Default)]
pub struct Measure {
    points: Vec<DVec3>,
    closed: bool,
    /// Worked out when a point is added.
    km: f64,
    water_km: f64,
    area_km2: f64,
}

/// Take the ruler, or put it down.
pub fn take(app: &mut RealmApp, on: bool) {
    if on {
        super::people_tools::take(app, None);
        super::close_ups::take(app, false);
        (app.coasts.brush, app.coasts.placing, app.mountains.tool, app.climate.tool) = (None, false, None, None);
    }
    app.shell.measure = on.then(Measure::default);
}

/// Points along the shortest way, `step` radians apart at most, with both ends.
fn way(p: DVec3, q: DVec3, step: f64) -> impl Iterator<Item = DVec3> {
    let angle = p.angle_between(q);
    let n = (angle / step).ceil().clamp(1.0, 4000.0) as usize;
    let side = (q - p * p.dot(q)).normalize_or_zero();
    (0..=n).map(move |k| {
        let a = angle * k as f64 / n as f64;
        p * a.cos() + side * a.sin()
    })
}

/// Of the sphere inside the ring, in steradians: the smaller side.
fn area(ring: &[DVec3]) -> f64 {
    let fan = ring.windows(2).skip(1).map(|w| {
        let (a, b, c) = (ring[0], w[0], w[1]);
        2.0 * a.dot(b.cross(c)).atan2(1.0 + a.dot(b) + b.dot(c) + c.dot(a))
    });
    let all = fan.sum::<f64>().abs() % (4.0 * PI);
    all.min(4.0 * PI - all)
}

/// A click in the view.
pub fn click(app: &mut RealmApp, lat: f64, lon: f64) {
    let radius_km = app.style.radius_m / 1000.0;
    let near = 9.0 * super::view_bar::km_per_point(app) / radius_km;
    let at = rg_pipeline::layers::dir(lat, lon);
    let Some(m) = &mut app.shell.measure else { return };
    if m.closed {
        *m = Measure::default();
    }
    if m.points.len() >= 3 && m.points[0].angle_between(at) < near {
        m.closed = true;
        m.area_km2 = area(&m.points) * radius_km * radius_km;
    }
    let next = if m.closed { m.points[0] } else { at };
    if let Some(&last) = m.points.last() {
        let km = last.angle_between(next) * radius_km;
        m.km += km;
        if let Some(t) = &app.terrain {
            let t = t.bare();
            let (wet, all) = way(last, next, 8.0 / radius_km).fold((0, 0), |(w, n), d| (w + usize::from(t.macro_height(d) < 0.0), n + 1));
            m.water_km += km * wet as f64 / all as f64;
        }
    }
    if !m.closed {
        m.points.push(at);
    }
}

/// Esc first clears the line, then puts the ruler down.
pub fn escape(app: &mut RealmApp) {
    match &mut app.shell.measure {
        Some(m) if !m.points.is_empty() => *m = Measure::default(),
        _ => take(app, false),
    }
}

pub fn overlay(app: &RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64, hover: Option<(f64, f64)>) {
    let Some(m) = &app.shell.measure else { return };
    let canvas = Canvas::new(app, ui, rect, aspect);
    let mut points = m.points.clone();
    if m.closed {
        points.extend(m.points.first());
    } else if !points.is_empty() {
        points.extend(hover.map(|(lat, lon)| rg_pipeline::layers::dir(lat, lon)));
    }
    let line: Vec<DVec3> = points.windows(2).flat_map(|w| way(w[0], w[1], 0.01)).collect();
    canvas.line(&line, false, 4.0, Color32::from_black_alpha(150));
    canvas.line(&line, false, 2.0, theme::ACCENT);
    for (k, &p) in m.points.iter().enumerate() {
        canvas.dot(p, 5.0, Color32::from_black_alpha(170));
        canvas.dot(p, if k == 0 { 4.0 } else { 3.0 }, Color32::WHITE);
    }
}

fn days(d: f64) -> String {
    match d {
        d if d < 0.75 => format!("{:.0} hours", (d * 24.0).max(1.0)),
        d if d < 1.5 => "1 day".into(),
        d => format!("{d:.0} days"),
    }
}

/// What it says, under the bar at the top of the view.
pub fn panel(app: &mut RealmApp, ui: &egui::Ui, view: Rect) -> Option<Rect> {
    let m = app.shell.measure.as_ref()?;
    let km = |v: f64| if v < 10.0 { format!("{v:.1} km") } else { format!("{} km", grouped(v.round() as u64)) };
    let (land, water) = (m.km - m.water_km, m.water_km);
    let mut close = false;
    let at = view.left_top() + super::TOOL_BAR;
    let r = egui::Area::new(egui::Id::unique("measure")).fixed_pos(at).constrain_to(view).show(ui.ctx(), |ui| {
        glass().inner_margin(10).show(ui, |ui| {
            ui.set_max_width(270.0);
            ui.horizontal(|ui| {
                let title = match (m.points.len(), m.closed) {
                    (0, _) => "Click the first point".into(),
                    (1, _) => "Click the next point".into(),
                    (_, true) => format!("{} km²", grouped(m.area_km2.round() as u64)),
                    _ => km(m.km),
                };
                ui.label(RichText::new(title).font(theme::strong(16.0)));
                close = ui.small_button(icons::CLOSE).on_hover_text("Esc").clicked();
            });
            if m.closed {
                ui.label(format!("{} around", km(m.km)));
                return;
            }
            if m.points.len() < 2 {
                return;
            }
            if water > 0.5 && land > 0.5 {
                ui.label(format!("{} over land, {} over water", km(land), km(water)));
            }
            if land > 0.5 {
                ui.label(format!("{} on foot, {} on horseback{}", days(land / WALK_KM), days(land / HORSE_KM), if water > 0.5 { " over the land" } else { "" }));
            }
            if water > 0.5 {
                ui.label(format!("{} by ship", days(water / SHIP_KM)));
            }
            let more = if m.points.len() >= 3 { "Click the first point again for the area. " } else { "" };
            ui.label(note(format!("{more}In a straight line on flat ground. A town's card has real journeys.")));
        });
    });
    if close {
        take(app, false);
    }
    Some(r.response.rect)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_eighth_of_the_sphere() {
        let ring = [DVec3::X, DVec3::Y, DVec3::Z];
        assert!((area(&ring) - PI / 2.0).abs() < 1e-12);
        // Drawn the other way round it is the same area.
        assert!((area(&[DVec3::Z, DVec3::Y, DVec3::X]) - PI / 2.0).abs() < 1e-12);
    }

    #[test]
    fn a_way_ends_where_it_should() {
        let q = DVec3::new(0.3, -0.5, 0.2).normalize();
        let points: Vec<_> = way(DVec3::X, q, 0.01).collect();
        assert!(points[0].distance(DVec3::X) < 1e-12 && points.last().unwrap().distance(q) < 1e-12);
    }
}
