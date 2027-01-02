//! Painting on the planet: what a stroke covers on the sphere, and how it is drawn over the view.
//! Used by the coast brush and by the tools for borders and towns.

use crate::app::RealmApp;
use egui::{Color32, Painter, Pos2, Rect};
use glam::DVec3;
use rg_render::{FlatView, ViewMode};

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
    rect: Rect,
    /// On a flat map, which has gaps and edges.
    flat: Option<FlatView<'a>>,
}

/// Corner of a shape: the place, and its share of the corners the shape was given with.
type Corner = (DVec3, [f32; 4]);

impl<'a> Canvas<'a> {
    pub fn new(app: &'a RealmApp, ui: &egui::Ui, rect: Rect, aspect: f64) -> Self {
        let flat = (app.view == ViewMode::Map).then(|| app.map.on(aspect));
        Self { painter: ui.painter().with_clip_rect(rect), project: Box::new(projector(app, rect, aspect)), rect, flat }
    }

    /// Where a place is on screen.
    pub fn at(&self, d: DVec3) -> Option<Pos2> {
        (self.project)(d)
    }

    /// May something be drawn straight from one to the other?
    fn joined(&self, a: (DVec3, Pos2), b: (DVec3, Pos2)) -> bool {
        match &self.flat {
            Some(view) => !view.parted(a.0, b.0),
            None => (a.1.x - b.1.x).abs() < 0.25 * self.rect.width() && (a.1.y - b.1.y).abs() < 0.25 * self.rect.width(),
        }
    }

    /// Give `emit` the corners of a triangle on screen. Where the map is cut through it, it goes into
    /// smaller ones, and only the smallest at the cut are left out.
    fn triangle(&self, t: [Corner; 3], finer: u32, emit: &mut dyn FnMut(Pos2, [f32; 4])) {
        let at = t.map(|c| self.at(c.0));
        if let [Some(p), Some(q), Some(r)] = at {
            let [a, b, c] = [(t[0].0, p), (t[1].0, q), (t[2].0, r)];
            if self.joined(a, b) && self.joined(b, c) && self.joined(a, c) {
                return [0, 1, 2].into_iter().for_each(|k| emit([p, q, r][k], t[k].1));
            }
        }
        if self.flat.is_none() || finer == 0 || at == [None; 3] {
            return;
        }
        let half = |a: Corner, b: Corner| ((a.0 + b.0).normalize(), std::array::from_fn(|k| 0.5 * (a.1[k] + b.1[k])));
        let [a, b, c] = t;
        let [ab, bc, ca] = [half(a, b), half(b, c), half(c, a)];
        for t in [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]] {
            self.triangle(t, finer - 1, emit);
        }
    }

    /// The same for a shape of four corners, whose places on screen are known.
    pub fn cell(&self, corners: [(DVec3, Option<Pos2>); 4], emit: &mut dyn FnMut(Pos2, [f32; 4])) {
        let share = |k: usize| std::array::from_fn(|i| if i == k { 1.0 } else { 0.0 });
        let halves = [[0, 1, 2], [0, 2, 3]];
        if let [(a, Some(p)), (b, Some(q)), (c, Some(r)), (d, Some(s))] = corners
            && self.joined((a, p), (c, r))
            && self.joined((b, q), (d, s))
        {
            return halves.into_iter().flatten().for_each(|k| emit([p, q, r, s][k], share(k)));
        }
        for t in halves {
            self.triangle(t.map(|k| (corners[k].0, share(k))), 4, emit);
        }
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
            self.triangle(t.map(|d| (d, [0.0; 4])), 4, &mut |p, _| {
                mesh.indices.push(mesh.vertices.len() as u32);
                mesh.colored_vertex(p, fill);
            });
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
        if let Some(view) = &self.flat {
            let again = points.first().filter(|_| closed);
            for run in view.line(points.iter().chain(again).copied(), 0.1) {
                let run = run.into_iter().map(|p| self.rect.min + egui::vec2(p[0] as f32, p[1] as f32) * self.rect.size()).collect();
                self.painter.add(egui::Shape::line(run, egui::Stroke::new(width, colour)));
            }
            return;
        }
        let at: Vec<Option<Pos2>> = points.iter().map(|&d| self.at(d)).collect();
        for k in 0..at.len().saturating_sub(usize::from(!closed)) {
            let next = (k + 1) % at.len();
            if let (Some(p), Some(q)) = (at[k], at[next])
                && self.joined((points[k], p), (points[next], q))
            {
                self.painter.line_segment([p, q], (width, colour));
            }
        }
    }

    /// A few words beside a place.
    pub fn text(&self, at: DVec3, text: &str) {
        if let Some(p) = self.at(at) {
            let galley = self.painter.layout_no_wrap(text.to_string(), egui::FontId::proportional(13.0), Color32::WHITE);
            let p = p + egui::vec2(14.0, -8.0 - galley.size().y);
            self.painter.rect_filled(Rect::from_min_size(p, galley.size()).expand(4.0), 3.0, Color32::from_black_alpha(190));
            self.painter.galley(p, galley, Color32::WHITE);
        }
    }

    pub fn dot(&self, at: DVec3, radius: f32, colour: Color32) {
        if let Some(p) = self.at(at) {
            self.painter.circle_filled(p, radius, colour);
        }
    }

    /// Coloured cells of ground.
    pub fn patchwork(&self, p: &Patchwork) {
        let at: Vec<Option<Pos2>> = p.dirs.iter().map(|&d| self.at(d)).collect();
        let mut mesh = egui::Mesh::default();
        for cell in &p.cells {
            let colours = cell.map(|k| p.colours[k as usize]);
            self.cell(cell.map(|k| (p.dirs[k as usize], at[k as usize])), &mut |pos, share| {
                let mix = |c: usize| (0..4).map(|k| share[k] * colours[k][c] as f32).sum::<f32>().round() as u8;
                mesh.indices.push(mesh.vertices.len() as u32);
                mesh.colored_vertex(pos, Color32::from_rgba_premultiplied(mix(0), mix(1), mix(2), mix(3)));
            });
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
        match app.view {
            ViewMode::Globe => {
                let (lat, lon) = (d.z.clamp(-1.0, 1.0).asin(), d.y.atan2(d.x));
                rg_render::graticule::project_globe(&app.camera, aspect, lat, lon).map(|[fx, fy]| to_screen(fx, fy))
            }
            ViewMode::Map => app.map.on(aspect).at(d).map(|[fx, fy]| to_screen(fx, fy)),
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
