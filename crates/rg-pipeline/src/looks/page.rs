//! The page: how large it is, where the map lies on it, and where a place of the world is on the map.

use crate::World;
use crate::vector::extract::Region;
use crate::vector::project::Projection;
use crate::vector::svg_out::Sheet;
use glam::{DVec2, DVec3};
use rg_geo::{DetMath, MapProjection, ProjectionKind};
use serde::{Deserialize, Serialize};

/// Points in a millimetre.
pub const MM: f64 = 72.0 / 25.4;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Paper {
    A4,
    A3,
    A2,
    /// A picture for the screen. Lettering and symbols are as large in it as on an A3 page.
    Pixels { width: u32, height: u32 },
}

impl Paper {
    /// Width and height in points.
    pub fn size(self, upright: bool) -> DVec2 {
        let [short, long] = match self {
            Paper::A4 => [210.0, 297.0].map(|v| v * MM),
            Paper::A3 => [297.0, 420.0].map(|v| v * MM),
            Paper::A2 => [420.0, 594.0].map(|v| v * MM),
            Paper::Pixels { width, height } => {
                let [w, h] = [width, height].map(|v| v.max(16) as f64);
                return DVec2::new(w, h) * (420.0 * MM / w.max(h));
            }
        };
        if upright { DVec2::new(short, long) } else { DVec2::new(long, short) }
    }

    /// Pixels per point at a number of pixels per inch. A picture has its own size.
    pub fn pixels_per_point(self, per_inch: f64) -> f64 {
        match self {
            Paper::Pixels { width, height } => width.max(height) as f64 / (420.0 * MM),
            _ => per_inch / 72.0,
        }
    }
}

/// What the map shows.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum Extent {
    World,
    /// The place in the middle (latitude, longitude, degrees) and the width in km. The height
    /// follows from the page.
    Region { middle_deg: [f64; 2], width_km: f64 },
}

/// Small bends that a map needs and the world's cells don't have: a course line of 31 km cells
/// looks like a chain of arcs when printed large. Everything on the map is moved by the same few
/// kilometres, so rivers still end at the coast and towns stand where they stood. Nothing moves
/// inside a close-up, which has its own detail.
#[derive(Clone)]
struct Bends {
    seed: u32,
    /// Waves per radian and how far they move a place, radians.
    waves: Vec<(f64, f64)>,
    windows: Vec<rg_geo::Window>,
}

impl Bends {
    fn new(world: &World, km_per_pt: f64) -> Self {
        let radius_km = world.params.tectonics.radius_m / 1000.0;
        let cell_km = std::f64::consts::FRAC_PI_2 * radius_km / world.tectonics.height_m.res as f64;
        let mut waves = Vec::new();
        let mut long = 2.4 * cell_km;
        while long > 3.2 * km_per_pt && waves.len() < 7 {
            // Finer waves are gentler. All as steep as the first, they would fold the map.
            let steep = 0.15 * 0.7f64.powi_det(waves.len() as i32);
            waves.push((radius_km / long, steep * long / radius_km));
            long *= 0.52;
        }
        Self { seed: rg_noise::salt(world.params.tectonics.seed, 0xBE4D), waves, windows: world.close_ups.iter().map(|c| c.window).collect() }
    }

    fn by(&self, d: DVec3) -> DVec3 {
        if self.waves.is_empty() {
            return DVec3::ZERO;
        }
        let mut weight = 1.0f64;
        for w in &self.windows {
            if let Some((x, y)) = w.place(d) {
                let last = (w.n - 1) as f64;
                // Over 12 samples outside the window's edge, from nothing to all of it.
                let out = [-x, -y, x - last, y - last].into_iter().fold(f64::MIN, f64::max);
                weight = weight.min((out / 12.0).clamp(0.0, 1.0));
            }
        }
        if weight == 0.0 {
            return DVec3::ZERO;
        }
        let mut sum = DVec3::ZERO;
        for (k, &(often, far)) in self.waves.iter().enumerate() {
            let p = d * often;
            let v = |axis: u32| rg_noise::gradient3(p, self.seed.wrapping_add(8 * k as u32 + axis));
            sum += DVec3::new(v(0), v(1), v(2)) * far;
        }
        sum * weight
    }
}

#[derive(Clone)]
pub struct Page {
    /// Width and height in points.
    pub size: DVec2,
    /// The map on it: upper left and lower right corner.
    pub map: [DVec2; 2],
    pub sheet: Sheet,
    /// The line around a map of the whole world that isn't a rectangle, in points on the page.
    pub edge: Option<Vec<DVec2>>,
    pub km_per_pt: f64,
    radius_km: f64,
    bends: Bends,
}

impl Page {
    pub fn new(world: &World, paper: Paper, upright: bool, extent: Extent, whole: MapProjection) -> Result<Self, String> {
        let size = paper.size(upright);
        let radius_km = world.params.tectonics.radius_m / 1000.0;
        let margin = size.min_element() * 0.052;
        let mut map = [DVec2::splat(margin), size - margin];
        let mut room = map[1] - map[0];
        let projection = match extent {
            Extent::World => {
                // Between the title above and the scale and legend below.
                let projection = Projection::world(whole);
                let (lo, hi) = projection.frame();
                let shape = (hi - lo).x / (hi - lo).y;
                // A round map reaches up to the title in the middle, where the title is.
                let title = if projection == Projection::Equirect { 58.0 } else { 70.0 };
                const LEGEND: f64 = 122.0;
                let wide = room.x.min((size.y - title - LEGEND).max(size.y * 0.5) * shape);
                let high = wide / shape;
                let corner = DVec2::new((size.x - wide) * 0.5, title + (size.y - title - LEGEND - high).max(0.0) * 0.42);
                map = [corner, corner + DVec2::new(wide, high)];
                room = map[1] - map[0];
                projection
            }
            Extent::Region { middle_deg, width_km } => Projection::Regional { centre_deg: middle_deg, size_km: [width_km, width_km * room.y / room.x], radius_km },
        };
        projection.check()?;
        let sheet = Sheet { projection, long_side: room.max_element(), ocean: None, line: 1.0, halo: None };
        let km_per_pt = sheet.km_per_unit(radius_km);
        let edge = sheet.projection.outline().map(|line| line.into_iter().map(|p| sheet.flat(p) + map[0]).collect());
        Ok(Self { size, map, sheet, edge, km_per_pt, radius_km, bends: Bends::new(world, km_per_pt) })
    }

    pub fn is_world(&self) -> bool {
        self.sheet.projection.is_world()
    }

    /// Whether north is up everywhere, so that a compass tells the truth.
    pub fn north_is_up(&self) -> bool {
        let Projection::World(m) = &self.sheet.projection else { return true };
        let what = m.projector.what;
        matches!(what.kind, ProjectionKind::PlateCarree | ProjectionKind::Mercator) && what.middle_deg[0] == 0.0 && what.turn_deg == 0.0
    }

    /// The nearest place that is on the map, for a point beside it.
    fn nearest(&self, p: DVec2) -> DVec3 {
        let Some(edge) = &self.edge else { return DVec3::X };
        let mut best = (f64::INFINITY, DVec2::ZERO);
        for (k, &a) in edge.iter().enumerate() {
            let b = edge[(k + 1) % edge.len()];
            let t = ((p - a).dot(b - a) / (b - a).length_squared().max(1e-12)).clamp(0.0, 1.0);
            let q = a.lerp(b, t);
            if q.distance_squared(p) < best.0 {
                best = (q.distance_squared(p), q);
            }
        }
        let inwards = (best.1 - p).normalize_or(DVec2::Y);
        [0.02, 0.1, 0.4, 1.5].iter().find_map(|by| self.sheet.unplace(best.1 + inwards * *by - self.map[0])).unwrap_or(DVec3::X)
    }

    /// Whether a line on the page runs over a gap in the map.
    pub fn over_a_gap(&self, line: &[DVec2]) -> bool {
        let Some(edge) = &self.edge else { return false };
        let (lo, hi) = line.iter().fold((DVec2::INFINITY, DVec2::NEG_INFINITY), |(lo, hi), &p| (lo.min(p), hi.max(p)));
        let side = |a: DVec2, b: DVec2, p: DVec2| (b - a).perp_dot(p - a) > 0.0;
        (0..edge.len()).any(|k| {
            let (a, b) = (edge[k], edge[(k + 1) % edge.len()]);
            let near = a.min(b).cmple(hi).all() && a.max(b).cmpge(lo).all();
            near && line.windows(2).any(|l| side(a, b, l[0]) != side(a, b, l[1]) && side(l[0], l[1], a) != side(l[0], l[1], b))
        })
    }

    pub fn interrupted(&self) -> bool {
        matches!(&self.sheet.projection, Projection::World(m) if m.projector.what.kind == ProjectionKind::Goode)
    }

    /// Where on a map of the whole world the scale bar is right.
    pub fn scale_holds(&self) -> &'static str {
        match &self.sheet.projection {
            Projection::World(m) if m.projector.what.middle_deg[0] != 0.0 || !matches!(m.projector.what.kind, ProjectionKind::PlateCarree | ProjectionKind::Mercator | ProjectionKind::Sinusoidal | ProjectionKind::Goode) => "in the middle of the map",
            _ => "at the equator",
        }
    }

    /// The place drawn at a point of the page, without the bends: for degrees.
    pub fn unbent(&self, p: DVec2) -> DVec3 {
        self.sheet.unplace(p - self.map[0]).unwrap_or_else(|| self.nearest(p))
    }

    fn bent(&self, d: DVec3) -> DVec3 {
        (d + self.bends.by(d)).normalize()
    }

    /// Where a place of the world is drawn; it can be outside the map.
    pub fn place(&self, d: DVec3) -> Option<DVec2> {
        self.sheet.place(self.bent(d)).map(|p| p + self.map[0])
    }

    /// The place of the world that is drawn there. Beside a round map: the nearest one that is, so
    /// that the land runs on under the margin instead of getting a coast at the edge.
    pub fn unplace(&self, p: DVec2) -> DVec3 {
        let seen = self.sheet.unplace(p - self.map[0]).unwrap_or_else(|| self.nearest(p));
        let mut d = seen;
        // The bends are gentle: a few steps find what was moved to here, to a tenth of a point.
        let near = 0.1 * self.km_per_pt / self.radius_km;
        for _ in 0..if self.bends.waves.is_empty() { 0 } else { 20 } {
            let next = (seen - self.bends.by(d)).normalize();
            let moved = next.distance(d);
            d = next;
            if moved < near {
                break;
            }
        }
        d
    }

    pub fn on_map(&self, p: DVec2) -> bool {
        p.cmpge(self.map[0]).all() && p.cmple(self.map[1]).all() && (self.edge.is_none() || self.sheet.unplace(p - self.map[0]).is_some())
    }

    /// Points close enough together to show the bends.
    fn fine(&self, points: &[DVec3], closed: bool) -> Vec<DVec3> {
        let step = if self.bends.waves.is_empty() { f64::INFINITY } else { self.km_per_pt * 1.6 / self.bends_radius() };
        let mut out = Vec::with_capacity(points.len());
        let n = points.len();
        for k in 0..n {
            out.push(self.bent(points[k]));
            if k + 1 < n || closed {
                let next = points[(k + 1) % n];
                let pieces = (points[k].distance(next) / step).ceil().clamp(1.0, 400.0) as usize;
                out.extend((1..pieces).map(|i| self.bent(points[k].lerp(next, i as f64 / pieces as f64).normalize())));
            }
        }
        out
    }

    fn bends_radius(&self) -> f64 {
        match self.sheet.projection {
            Projection::Regional { radius_km, .. } => radius_km,
            _ => 6371.0,
        }
    }

    fn flat(&self, p: DVec2) -> DVec2 {
        self.sheet.flat(p) + self.map[0]
    }

    /// The parts of a line that are on the map.
    pub fn line(&self, points: &[DVec3], closed: bool) -> Vec<Vec<DVec2>> {
        let (rings, pieces) = self.sheet.projection.line(&self.fine(points, closed), closed);
        let close = |mut r: Vec<DVec2>| {
            r.push(r[0]);
            r
        };
        rings.into_iter().map(close).chain(pieces).map(|l| l.into_iter().map(|p| self.flat(p)).collect()).collect()
    }

    /// The outlines of an area on the map, to be filled even-odd.
    pub fn area(&self, region: &Region) -> Vec<Vec<DVec2>> {
        let bent = Region { rings: region.rings.iter().map(|r| self.fine(r, true)).collect() };
        self.sheet.projection.region(&bent).into_iter().flat_map(|p| std::iter::once(p.outer).chain(p.holes)).map(|r| r.into_iter().map(|p| self.flat(p)).collect()).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vector::tests::eroded_world;

    #[test]
    fn a_place_and_back() {
        let w = eroded_world();
        let extent = Extent::Region { middle_deg: [20.0, 30.0], width_km: 1500.0 };
        let page = Page::new(w, Paper::A3, false, extent, MapProjection::default()).unwrap();
        assert!((page.size - DVec2::new(1190.55, 841.89)).length() < 0.01 && !page.bends.waves.is_empty());
        let mut moved: f64 = 0.0;
        for k in 0..400 {
            let p = page.map[0] + DVec2::new((k % 20) as f64 * 50.0, (k / 20) as f64 * 35.0);
            let back = page.place(page.unplace(p)).unwrap();
            assert!(back.distance(p) < 0.3, "{p} {back}");
            moved = moved.max(page.sheet.place(page.unplace(p)).unwrap().distance(p - page.map[0]) * page.km_per_pt);
        }
        println!("moved by up to {moved:.1} km");
        let cell_km = 40030.0 / 4.0 / w.tectonics.height_m.res as f64;
        assert!(moved > 0.05 * cell_km && moved < 0.35 * cell_km, "{moved} of {cell_km}");
        let world = Page::new(w, Paper::Pixels { width: 1000, height: 500 }, false, Extent::World, MapProjection::default()).unwrap();
        let m = world.map[1] - world.map[0];
        assert!((m.x / m.y - 2.0).abs() < 1e-9 && world.is_world());
        assert!(Page::new(w, Paper::A4, true, Extent::Region { middle_deg: [0.0, 0.0], width_km: 0.0 }, MapProjection::default()).is_err());
    }
}
