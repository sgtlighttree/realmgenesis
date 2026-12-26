//! Painting on the planet: what a stroke covers on the sphere, and how it is drawn over the view.
//! Used by the coast brush and by the tools for borders and towns.

use crate::app::RealmApp;
use egui::{Color32, Painter, Pos2, Rect};
use glam::DVec3;
use rg_render::ViewMode;

/// Add a point to a stroke if it is far enough from the last one: a fifth of the brush.
pub fn extend(path: &mut Vec<DVec3>, d: DVec3, radius_rad: f64) {
    if path.last().is_none_or(|q| q.angle_between(d) > 0.2 * radius_rad) {
        path.push(d);
    }
}

/// Ground to draw over the planet: places, their colours, and the cells between them.
#[derive(Default)]
pub struct Patchwork {
    pub dirs: Vec<DVec3>,
    pub colours: Vec<Color32>,
    pub cells: Vec<[u32; 4]>,
}

/// Draws shapes of the sphere over the view.
pub struct Canvas<'a> {
    painter: Painter,
    project: Box<dyn Fn(DVec3) -> Option<Pos2> + 'a>,
    /// On the map, an edge longer than this wraps around the antimeridian.
    max_jump: f32,
}

impl<'a> Canvas<'a> {
    pub fn new(app: &'a RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64) -> Self {
        Self { painter: ui.painter().with_clip_rect(rect), project: Box::new(projector(app, rect, aspect)), max_jump: rect.width() * 0.25 }
    }

    fn ok(&self, p: Pos2, q: Pos2) -> bool {
        (p.x - q.x).abs() < self.max_jump && (p.y - q.y).abs() < self.max_jump
    }

    /// A brush stroke, `radius_rad` wide on each side.
    pub fn band(&self, path: &[DVec3], radius_rad: f64, [r, g, b]: [u8; 3], strength: u8) {
        if path.is_empty() {
            return;
        }
        let fill = Color32::from_rgba_unmultiplied(r, g, b, strength);
        let band = band(path, radius_rad);
        let mut mesh = egui::Mesh::default();
        for t in &band.tris {
            let (Some(p0), Some(p1), Some(p2)) = ((self.project)(t[0]), (self.project)(t[1]), (self.project)(t[2])) else { continue };
            if !(self.ok(p0, p1) && self.ok(p1, p2) && self.ok(p0, p2)) {
                continue;
            }
            let i = mesh.vertices.len() as u32;
            for p in [p0, p1, p2] {
                mesh.colored_vertex(p, fill);
            }
            mesh.add_triangle(i, i + 1, i + 2);
        }
        self.painter.add(egui::Shape::mesh(mesh));
        self.line(&band.ring, true, 1.2, Color32::from_rgba_unmultiplied(r, g, b, 220));
    }

    /// A line that ends in an arrow head, `size_rad` long.
    pub fn arrow(&self, path: &[DVec3], size_rad: f64, [r, g, b]: [u8; 3]) {
        let colour = Color32::from_rgb(r, g, b);
        self.line(path, false, 2.5, colour);
        let Some(&tip) = path.last() else { return };
        // Where it comes from: a little way back, or the hand's last tremble would turn the head.
        let Some(from) = path.iter().rev().find(|p| p.angle_between(tip) > 0.5 * size_rad).or(path.first().filter(|p| **p != tip)) else { return };
        let back = (*from - tip * tip.dot(*from)).normalize_or_zero();
        let side = tip.cross(back);
        let wing = |s: f64| (tip + (back + side * s) * 0.7 * size_rad).normalize();
        self.line(&[wing(0.7), tip, wing(-0.7)], false, 2.5, colour);
    }

    /// Points joined by straight pieces on the screen.
    pub fn line(&self, points: &[DVec3], closed: bool, width: f32, colour: Color32) {
        let at: Vec<Option<Pos2>> = points.iter().map(|&d| (self.project)(d)).collect();
        for k in 0..at.len().saturating_sub(usize::from(!closed)) {
            if let (Some(p), Some(q)) = (at[k], at[(k + 1) % at.len()])
                && self.ok(p, q)
            {
                self.painter.line_segment([p, q], (width, colour));
            }
        }
    }

    /// A few words beside a place.
    pub fn text(&self, at: DVec3, text: &str) {
        if let Some(p) = (self.project)(at) {
            let galley = self.painter.layout_no_wrap(text.to_string(), egui::FontId::proportional(13.0), Color32::WHITE);
            let p = p + egui::vec2(14.0, -8.0 - galley.size().y);
            self.painter.rect_filled(Rect::from_min_size(p, galley.size()).expand(4.0), 3.0, Color32::from_black_alpha(190));
            self.painter.galley(p, galley, Color32::WHITE);
        }
    }

    pub fn dot(&self, at: DVec3, radius: f32, colour: Color32) {
        if let Some(p) = (self.project)(at) {
            self.painter.circle_filled(p, radius, colour);
        }
    }

    /// Coloured cells of ground.
    pub fn patchwork(&self, p: &Patchwork) {
        let at: Vec<Option<Pos2>> = p.dirs.iter().map(|&d| (self.project)(d)).collect();
        let mut mesh = egui::Mesh::default();
        for cell in &p.cells {
            let [Some(a), Some(b), Some(c), Some(d)] = cell.map(|k| at[k as usize]) else { continue };
            if !(self.ok(a, c) && self.ok(b, d)) {
                continue;
            }
            let i = mesh.vertices.len() as u32;
            for (corner, k) in [a, b, c, d].into_iter().zip(cell) {
                mesh.colored_vertex(corner, p.colours[*k as usize]);
            }
            mesh.add_triangle(i, i + 1, i + 2);
            mesh.add_triangle(i, i + 2, i + 3);
        }
        self.painter.add(egui::Shape::mesh(mesh));
    }

    /// The circle under the pointer.
    pub fn cursor(&self, centre: DVec3, radius_rad: f64, [r, g, b]: [u8; 3]) {
        let ring = band(&[centre], radius_rad).ring;
        self.line(&ring, true, 3.0, Color32::from_black_alpha(140));
        self.line(&ring, true, 1.5, Color32::from_rgb(r, g, b));
        self.dot(centre, 2.0, Color32::WHITE);
    }
}

/// Screen position of a direction in the current view (globe or map), `None` when hidden.
pub fn projector(app: &RealmApp, rect: Rect, aspect: f64) -> impl Fn(DVec3) -> Option<Pos2> + '_ {
    let to_screen = move |fx: f64, fy: f64| egui::pos2(rect.left() + fx as f32 * rect.width(), rect.top() + fy as f32 * rect.height());
    move |d: DVec3| {
        let lat = d.z.clamp(-1.0, 1.0).asin();
        let lon = d.y.atan2(d.x);
        match app.view {
            ViewMode::Globe => rg_render::graticule::project_globe(&app.camera, aspect, lat, lon).map(|[fx, fy]| to_screen(fx, fy)),
            ViewMode::Map => {
                use std::f64::consts::{PI, TAU};
                let m = &app.map;
                let dlon = (lon - m.center_lon + PI).rem_euclid(TAU) - PI;
                Some(to_screen(0.5 + dlon / m.width_rad, 0.5 - (lat - m.center_lat) / (m.width_rad / aspect)))
            }
        }
    }
}

/// Point at angular distance `a` from `c` in the direction `t` (unit, tangent at `c`).
fn offset(c: DVec3, t: DVec3, a: f64) -> DVec3 {
    c * a.cos() + t * a.sin()
}

/// Some unit vector perpendicular to `c`.
fn any_tangent(c: DVec3) -> DVec3 {
    let helper = if c.z.abs() < 0.9 { DVec3::Z } else { DVec3::X };
    c.cross(helper).normalize()
}

/// A stroke's footprint on the sphere: a band `a` radians wide on each side of the path,
/// with round caps, as triangles to fill and a ring to outline.
struct Band {
    /// Triangles on the sphere (three points each).
    tris: Vec<[DVec3; 3]>,
    /// The closed outline.
    ring: Vec<DVec3>,
}

fn band(path: &[DVec3], a: f64) -> Band {
    const CAP: usize = 12;
    let mut tris = Vec::new();
    if path.len() == 1 {
        let c = path[0];
        let e1 = any_tangent(c);
        let e2 = c.cross(e1);
        let ring: Vec<DVec3> = (0..CAP * 2)
            .map(|k| {
                let th = k as f64 / (CAP * 2) as f64 * std::f64::consts::TAU;
                offset(c, e1 * th.cos() + e2 * th.sin(), a)
            })
            .collect();
        for k in 0..ring.len() {
            tris.push([c, ring[k], ring[(k + 1) % ring.len()]]);
        }
        return Band { tris, ring };
    }
    // Per-point forward tangent and left normal.
    let n = path.len();
    let frames: Vec<(DVec3, DVec3)> = (0..n)
        .map(|i| {
            let d = path[i];
            let raw = path[(i + 1).min(n - 1)] - path[i.saturating_sub(1)];
            let t = raw - d * d.dot(raw);
            let t = if t.length_squared() > 1e-24 { t.normalize() } else { any_tangent(d) };
            (t, d.cross(t))
        })
        .collect();
    let left: Vec<DVec3> = (0..n).map(|i| offset(path[i], frames[i].1, a)).collect();
    let right: Vec<DVec3> = (0..n).map(|i| offset(path[i], -frames[i].1, a)).collect();
    for i in 0..n - 1 {
        tris.push([left[i], right[i], right[i + 1]]);
        tris.push([left[i], right[i + 1], left[i + 1]]);
    }
    // Half-disc caps, so they don't overlap the band (overlaps would read darker).
    let cap = |c: DVec3, t: DVec3, nrm: DVec3| -> Vec<DVec3> {
        (0..=CAP)
            .map(|k| {
                let th = k as f64 / CAP as f64 * std::f64::consts::PI;
                offset(c, nrm * th.cos() + t * th.sin(), a)
            })
            .collect()
    };
    let end = cap(path[n - 1], frames[n - 1].0, frames[n - 1].1); // left → forward → right
    let start = cap(path[0], -frames[0].0, -frames[0].1); // right → backward → left
    for w in end.windows(2) {
        tris.push([path[n - 1], w[0], w[1]]);
    }
    for w in start.windows(2) {
        tris.push([path[0], w[0], w[1]]);
    }
    let mut ring = left;
    ring.extend(end);
    ring.extend(right.into_iter().rev());
    ring.extend(start);
    Band { tris, ring }
}
