//! From the sphere to a flat map: projecting outlines and cutting them at the map's edge.
//!
//! A land area over the 180° meridian or a pole isn't a closed ring on a flat map. Its outline is
//! cut into pieces where it leaves the map, and the pieces are joined along the map's edge. The
//! inside is on the left of every piece, so the joint always runs **counter-clockwise** along the
//! edge, from where a piece leaves to where the next one enters. Poles need no extra rule.

use rg_geo::DetMath;
use super::extract::Region;
use super::MapLayer;
use glam::{DVec2, DVec3};
use i_overlay::core::{fill_rule::FillRule, overlay::{IntOverlayOptions, Overlay}, overlay_rule::OverlayRule};
use i_overlay::i_float::int::point::IntPoint;
use rg_geo::{MapProjection, ProjectionKind, Projector};
use std::sync::Arc;

/// A flat map. Coordinates have y pointing **up** (north).
#[derive(Clone, Debug, PartialEq)]
pub enum Projection {
    /// The whole world as longitude and latitude in degrees (plate carrée), cut at 180°.
    Equirect,
    /// A rectangle around a place, in km from its middle: Lambert azimuthal equal-area, so
    /// areas are true everywhere on the map and shapes are nearly true up to continent size.
    Regional { centre_deg: [f64; 2], size_km: [f64; 2], radius_km: f64 },
    /// The whole world in any other projection, in planet radii.
    World(Arc<WholeMap>),
}

/// A map of the whole world, ready for work.
#[derive(Debug)]
pub struct WholeMap {
    pub projector: Projector,
    /// Lower left and upper right corner, with room for the line around the map.
    frame: (DVec2, DVec2),
}

impl PartialEq for WholeMap {
    fn eq(&self, other: &Self) -> bool {
        self.projector.what == other.projector.what
    }
}

/// A closed ring on a flat map (first point not repeated), or an open line.
pub type FlatLine = Vec<DVec2>;

/// One area on a flat map: `outer` runs counter-clockwise (y up), `holes` clockwise.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FlatPolygon {
    pub outer: FlatLine,
    pub holes: Vec<FlatLine>,
}

/// Longest piece of outline that is drawn as one straight line, radians.
const MAX_STEP: f64 = 0.0175;

impl Projection {
    /// A map of the whole world. The usual plate carrée map keeps its own older path (`Equirect`,
    /// in degrees), so its files stay what they are.
    pub fn world(what: MapProjection) -> Self {
        if what == MapProjection::new(ProjectionKind::PlateCarree) {
            return Projection::Equirect;
        }
        let projector = what.projector();
        let (lo, hi) = projector.bounds();
        let room = DVec2::splat((hi - lo).max_element() * 0.003);
        Projection::World(Arc::new(WholeMap { frame: (lo - room, hi + room), projector }))
    }

    /// Of the whole world, in any projection?
    pub fn is_world(&self) -> bool {
        !matches!(self, Projection::Regional { .. })
    }

    /// The line around the map, anticlockwise, if it isn't simply the frame.
    pub fn outline(&self) -> Option<FlatLine> {
        if let Projection::World(m) = self { Some(m.projector.outline()) } else { None }
    }

    /// The regional map needs an antipode well outside its frame.
    pub fn check(&self) -> Result<(), String> {
        if let Projection::Regional { size_km: [w, h], radius_km, .. } = *self {
            let positive = w > 0.0 && h > 0.0 && radius_km > 0.0;
            if !positive || w.hypot_det(h) / 2.0 > 1.6 * radius_km {
                return Err(format!("a regional map of {w} x {h} km doesn't fit a planet of radius {radius_km} km"));
            }
        }
        Ok(())
    }

    /// The map's lower left and upper right corners.
    pub fn frame(&self) -> (DVec2, DVec2) {
        let half = match self {
            Projection::World(m) => return m.frame,
            Projection::Equirect => DVec2::new(180.0, 90.0),
            Projection::Regional { size_km: [w, h], .. } => DVec2::new(*w, *h) / 2.0,
        };
        (-half, half)
    }

    /// The point's place on the map. A point on the 180° meridian counts as 180° east.
    /// For the regional map: `None` more than 120° away. For a world map: `None` where it doesn't
    /// show the place (the far side of the planet, or beyond 85° on Mercator).
    pub fn project(&self, d: DVec3) -> Option<DVec2> {
        match *self {
            Projection::World(ref m) => m.projector.forward(d),
            Projection::Equirect => {
                let y = if d.y == 0.0 { 0.0 } else { d.y }; // −0 would turn 180° E into W
                Some(DVec2::new(y.atan2_det(d.x), d.z.atan2_det(d.x.hypot_det(d.y))) * 180.0 / std::f64::consts::PI)
            }
            Projection::Regional { centre_deg: [lat, lon], radius_km, .. } => {
                let (slat, clat) = lat.to_radians().sin_cos_det();
                let (slon, clon) = lon.to_radians().sin_cos_det();
                let up = DVec3::new(clat * clon, clat * slon, slat);
                let east = DVec3::new(-slon, clon, 0.0);
                let cos = d.dot(up);
                let scale = radius_km * (2.0 / (1.0 + cos)).sqrt();
                (cos > -0.5).then(|| DVec2::new(d.dot(east), d.dot(up.cross(east))) * scale)
            }
        }
    }

    /// A line on the map, in one or more pieces. `closed` lines come back as rings when they
    /// weren't cut.
    pub fn line(&self, points: &[DVec3], closed: bool) -> (Vec<FlatLine>, Vec<FlatLine>) {
        if let Projection::World(m) = self {
            let flat = m.projector.line(points, closed);
            return (flat.rings, flat.pieces);
        }
        let mut cutter = Cutter { map: self, frame: self.frame(), done: Vec::new(), current: Vec::new(), cuts: 0 };
        let count = if closed { points.len() } else { points.len().saturating_sub(1) };
        if let (Some(&first), true) = (points.first(), count > 0) {
            cutter.begin(first);
            for k in 0..count {
                cutter.step(points[k], points[(k + 1) % points.len()], 0);
            }
        }
        let Cutter { mut done, mut current, cuts, .. } = cutter;
        if closed && cuts == 0 {
            current.pop(); // the first point again
            return (if current.len() >= 3 { vec![current] } else { Vec::new() }, Vec::new());
        }
        if !current.is_empty() {
            match done.first_mut() {
                // The ring's start lies inside a piece: that piece is the last one plus the first.
                Some(first) if closed && first[0] == *current.last().unwrap() => {
                    current.extend_from_slice(&first[1..]);
                    *first = current;
                }
                _ => done.push(current),
            }
        }
        (Vec::new(), done)
    }

    /// An area on the map. It can fall apart into several polygons.
    pub fn region(&self, region: &Region) -> Vec<FlatPolygon> {
        if let Projection::World(m) = self {
            return group(m.projector.area(&region.rings, &|d| region.contains(d)));
        }
        let (mut rings, mut open) = (Vec::new(), Vec::new());
        for ring in &region.rings {
            let (r, o) = self.line(ring, true);
            rings.extend(r);
            open.extend(o);
        }
        let (lo, hi) = self.frame();
        if open.is_empty() {
            // The map's edge is all inside or all outside. Ask at one point of it.
            let edge = match self {
                Projection::Equirect => DVec3::new(-0.98, 0.0, 0.17).normalize(),
                _ => self.unproject(lo).expect("a corner of a regional map is a place"),
            };
            if region.contains(edge) {
                rings.push(vec![lo, DVec2::new(hi.x, lo.y), hi, DVec2::new(lo.x, hi.y)]);
            }
        } else {
            rings.extend(join_along_edge(open, lo, hi));
        }
        group(rings)
    }

    /// The direction of a point on the map; `None` beside a world map.
    pub fn unproject(&self, p: DVec2) -> Option<DVec3> {
        Some(match *self {
            Projection::World(ref m) => return m.projector.inverse(p),
            Projection::Equirect => crate::layers::dir(p.y.to_radians(), p.x.to_radians()),
            Projection::Regional { centre_deg: [lat, lon], radius_km, .. } => {
                let up = crate::layers::dir(lat.to_radians(), lon.to_radians());
                let east = DVec3::new(-lon.to_radians().sin_det(), lon.to_radians().cos_det(), 0.0);
                let q = p / radius_km;
                let cos = 1.0 - q.length_squared() / 2.0;
                let scale = ((1.0 + cos) / 2.0).sqrt();
                (up * cos + (east * q.x + up.cross(east) * q.y) * scale).normalize()
            }
        })
    }
}

/// Follows a line over the map and cuts it at the edge.
struct Cutter<'a> {
    map: &'a Projection,
    frame: (DVec2, DVec2),
    done: Vec<FlatLine>,
    /// The piece being drawn; empty while the line is off the map.
    current: FlatLine,
    cuts: usize,
}

impl Cutter<'_> {
    fn on_map(&self, p: DVec2) -> bool {
        let (lo, hi) = self.frame;
        p.cmpge(lo).all() && p.cmple(hi).all()
    }

    fn begin(&mut self, first: DVec3) {
        match self.map.project(first).filter(|&p| self.on_map(p)) {
            Some(p) => self.current.push(p),
            None => self.cuts += 1, // starts off the map: never a whole ring
        }
    }

    fn cut(&mut self) {
        self.cuts += 1;
        self.done.push(std::mem::take(&mut self.current));
    }

    /// Draw from `a` to `b`. Long steps are halved first: a great circle isn't straight here.
    fn step(&mut self, a: DVec3, b: DVec3, depth: u32) {
        let long = a.distance(b) > MAX_STEP;
        let turning = *self.map == Projection::Equirect && {
            // Near a pole a short step can be a wide turn.
            let (p, q) = (DVec2::new(a.x, a.y), DVec2::new(b.x, b.y));
            p.angle_to(q).abs() > MAX_STEP
        };
        if (long || turning) && depth < 24 {
            let middle = (a + b).normalize();
            self.step(a, middle, depth + 1);
            self.step(middle, b, depth + 1);
            return;
        }
        match self.map {
            Projection::Equirect => self.step_equirect(a, b),
            _ => self.step_regional(a, b),
        }
    }

    fn step_equirect(&mut self, a: DVec3, b: DVec3) {
        let is_east = |d: DVec3| d.y >= 0.0;
        if is_east(a) != is_east(b) {
            // Where the step meets the plane of the 0° and 180° meridians.
            let t = a.y / (a.y - b.y);
            let at = if a.y == 0.0 { a } else if b.y == 0.0 { b } else { a.lerp(b, t) };
            if at.x < 0.0 {
                let lat = at.z.atan2_det(-at.x).to_degrees();
                let side = if is_east(a) { 180.0 } else { -180.0 };
                self.current.push(DVec2::new(side, lat));
                self.cut();
                self.current.push(DVec2::new(-side, lat));
            }
        }
        self.current.extend(self.map.project(b));
    }

    fn step_regional(&mut self, a: DVec3, b: DVec3) {
        let (Some(a), Some(b)) = (self.map.project(a), self.map.project(b)) else {
            return; // far outside (see `check`)
        };
        let (a_in, b_in) = (self.on_map(a), self.on_map(b));
        if a_in && b_in {
            self.current.push(b);
            return;
        }
        // The stretch t0..t1 of the step that is on the map (Liang-Barsky clipping).
        let (lo, hi) = self.frame;
        let d = b - a;
        let (mut t0, mut t1) = (0.0f64, 1.0f64);
        for axis in 0..2 {
            if d[axis] == 0.0 {
                if a[axis] < lo[axis] || a[axis] > hi[axis] {
                    return;
                }
                continue;
            }
            let (u, v) = ((lo[axis] - a[axis]) / d[axis], (hi[axis] - a[axis]) / d[axis]);
            t0 = t0.max(u.min(v));
            t1 = t1.min(u.max(v));
        }
        if !a_in && !b_in && t0 >= t1 {
            return;
        }
        if !a_in {
            self.current.push((a + d * t0).clamp(lo, hi));
        }
        if b_in {
            self.current.push(b);
        } else {
            self.current.push((a + d * t1).clamp(lo, hi));
            self.cut();
        }
    }
}

/// Join pieces that start and end on the map's edge into rings.
fn join_along_edge(mut open: Vec<FlatLine>, lo: DVec2, hi: DVec2) -> Vec<FlatLine> {
    let size = hi - lo;
    let around = 2.0 * (size.x + size.y);
    // Distance along the edge, counter-clockwise from the lower left corner.
    let place = |p: DVec2| {
        let sides = [
            (p.y - lo.y, p.x - lo.x),
            (hi.x - p.x, size.x + p.y - lo.y),
            (hi.y - p.y, size.x + size.y + hi.x - p.x),
            (p.x - lo.x, 2.0 * size.x + size.y + hi.y - p.y),
        ];
        sides.into_iter().min_by(|a, b| a.0.abs().total_cmp(&b.0.abs())).unwrap().1
    };
    let corners = [
        (size.x, DVec2::new(hi.x, lo.y)),
        (size.x + size.y, hi),
        (2.0 * size.x + size.y, DVec2::new(lo.x, hi.y)),
        (around, lo),
    ];
    let ahead = |from: f64, to: f64| {
        let d = (to - from).rem_euclid(around);
        if d > around - 1e-9 { 0.0 } else { d }
    };
    let starts: Vec<f64> = open.iter().map(|l| place(l[0])).collect();
    let mut used = vec![false; open.len()];
    let mut rings = Vec::new();
    for first in 0..open.len() {
        if used[first] {
            continue;
        }
        used[first] = true;
        let mut ring = std::mem::take(&mut open[first]);
        loop {
            let end = place(*ring.last().unwrap());
            let next = (0..open.len())
                .filter(|&k| k == first || !used[k])
                .min_by(|&a, &b| ahead(end, starts[a]).total_cmp(&ahead(end, starts[b])))
                .unwrap();
            let gap = ahead(end, starts[next]);
            let mut passed: Vec<(f64, DVec2)> = corners.iter().map(|&(s, c)| (ahead(end, s), c)).filter(|c| c.0 > 0.0 && c.0 < gap).collect();
            passed.sort_by(|a, b| a.0.total_cmp(&b.0));
            ring.extend(passed.into_iter().map(|c| c.1));
            if next == first {
                break;
            }
            used[next] = true;
            ring.append(&mut open[next]);
        }
        rings.push(ring);
    }
    rings
}

/// What the areas of a layer are cut to on one map (`MapLayer::within`).
///
/// The cut is worked out in whole numbers of the finest step that the files write. Rounded
/// afterwards, corners could move across a line next to them, and the outline would cross itself.
pub struct Within {
    contours: Option<Vec<Vec<IntPoint<i32>>>>,
    /// Steps per unit of the map.
    scale: f64,
}

impl Within {
    pub fn new(layer: &MapLayer, on: &Projection) -> Self {
        let scale = match on {
            Projection::Equirect => DEGREE_STEPS,
            Projection::Regional { .. } => 1000.0, // metres
            Projection::World(_) => 1e6,           // about six metres
        };
        let contours = layer.within.as_ref().map(|all| all.iter().flat_map(|r| whole(on.region(r), scale)).collect());
        Self { contours, scale }
    }

    pub fn cut(&self, polygons: Vec<FlatPolygon>) -> Vec<FlatPolygon> {
        let Some(edge) = &self.contours else { return polygons };
        let area = whole(polygons, self.scale);
        let shapes = Overlay::from_subj_and_clip_custom(&area, edge, IntOverlayOptions::ogc(), Default::default()).overlay(OverlayRule::Intersect, FillRule::EvenOdd);
        let ring = |r: Vec<IntPoint<i32>>| -> FlatLine { r.iter().map(|p| DVec2::new(p.x as f64, p.y as f64) / self.scale).collect() };
        // Shapes: first the outer ring, counter-clockwise, then the holes, clockwise.
        shapes.into_iter().map(|rings| {
            let mut rings = rings.into_iter().map(ring);
            FlatPolygon { outer: rings.next().unwrap_or_default(), holes: rings.collect() }
        }).collect()
    }
}

/// Five decimals of a degree: about a metre.
pub const DEGREE_STEPS: f64 = 1e5;

fn whole(polygons: Vec<FlatPolygon>, scale: f64) -> Vec<Vec<IntPoint<i32>>> {
    let ring = |r: FlatLine| r.iter().map(|p| (*p * scale).round()).map(|p| IntPoint::new(p.x as i32, p.y as i32)).collect();
    polygons.into_iter().flat_map(|p| std::iter::once(p.outer).chain(p.holes)).map(ring).collect()
}

/// Twice the signed area, positive for counter-clockwise rings.
pub fn signed_area2(ring: &[DVec2]) -> f64 {
    let Some(&o) = ring.first() else { return 0.0 };
    (0..ring.len()).map(|k| (ring[k] - o).perp_dot(ring[(k + 1) % ring.len()] - o)).sum()
}

/// Is `p` inside the ring? (Even-odd rule.)
fn ring_contains(ring: &[DVec2], p: DVec2) -> bool {
    let mut inside = false;
    for k in 0..ring.len() {
        let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
        if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
            inside = !inside;
        }
    }
    inside
}

/// Sort rings into outer ones and the holes in them.
fn group(rings: Vec<FlatLine>) -> Vec<FlatPolygon> {
    let mut out: Vec<(f64, FlatPolygon)> = Vec::new();
    let mut holes = Vec::new();
    for ring in rings {
        let area = signed_area2(&ring);
        if area > 0.0 {
            out.push((area, FlatPolygon { outer: ring, holes: Vec::new() }));
        } else if area < 0.0 {
            holes.push(ring);
        }
    }
    for hole in holes {
        let home = (0..out.len()).filter(|&k| ring_contains(&out[k].1.outer, hole[0])).min_by(|&a, &b| out[a].0.total_cmp(&out[b].0));
        if let Some(k) = home {
            out[k].1.holes.push(hole);
        }
    }
    out.into_iter().map(|(_, p)| p).collect()
}

#[cfg(test)]
pub(crate) mod tests {
    use super::super::extract::{regions, sample_lattice};
    use super::*;
    use std::f64::consts::PI;

    /// Do any two pieces of these rings cross? Sorted by x to keep it quick.
    pub fn crossings(rings: &[&FlatLine]) -> usize {
        let mut pieces: Vec<(DVec2, DVec2)> = Vec::new();
        for r in rings {
            pieces.extend((0..r.len()).map(|k| (r[k], r[(k + 1) % r.len()])));
        }
        pieces.sort_by(|a, b| a.0.x.min(a.1.x).total_cmp(&b.0.x.min(b.1.x)));
        let side = |a: DVec2, b: DVec2, p: DVec2| (b - a).perp_dot(p - a);
        let mut found = 0;
        for (k, &(a, b)) in pieces.iter().enumerate() {
            let right = a.x.max(b.x);
            for &(c, d) in pieces[k + 1..].iter().take_while(|s| s.0.x.min(s.1.x) <= right) {
                if side(a, b, c) * side(a, b, d) < 0.0 && side(c, d, a) * side(c, d, b) < 0.0 {
                    found += 1;
                }
            }
        }
        found
    }

    /// Area on the unit sphere of polygons on the world map.
    pub fn area_on_sphere(polys: &[FlatPolygon]) -> f64 {
        let ring = |r: &FlatLine| -> f64 {
            // Green's theorem with the area element cos(lat): exact for straight map lines.
            (0..r.len())
                .map(|k| {
                    let (a, b) = (r[k] * PI / 180.0, r[(k + 1) % r.len()] * PI / 180.0);
                    let dy = b.y - a.y;
                    let mean_sin = if dy.abs() < 1e-9 { ((a.y + b.y) / 2.0).sin_det() } else { (a.y.cos_det() - b.y.cos_det()) / dy };
                    -(b.x - a.x) * mean_sin
                })
                .sum()
        };
        polys.iter().map(|p| ring(&p.outer) + p.holes.iter().map(ring).sum::<f64>()).sum()
    }

    pub fn all_rings(polys: &[FlatPolygon]) -> Vec<&FlatLine> {
        polys.iter().flat_map(|p| std::iter::once(&p.outer).chain(&p.holes)).collect()
    }

    fn cap(c: DVec3, r: f64) -> Region {
        let c = c.normalize();
        let f = |d: DVec3| d.dot(c) - r.cos_det();
        regions(&sample_lattice(64, f), &f, 0.0).remove(0)
    }

    #[test]
    fn world_map_cuts_at_the_antimeridian_and_the_poles() {
        for (c, r, parts) in [
            (DVec3::X, 0.5, 1),
            (DVec3::new(-1.0, 0.0, 0.2), 0.5, 2), // over 180°
            (DVec3::Z, 0.6, 1),                    // around the north pole
            (-DVec3::Z, 0.6, 1),
            (DVec3::new(-0.3, 0.05, 1.0), 0.6, 1), // pole and 180°, off centre
            (DVec3::X, 2.8, 1),                    // everything but a sea at 180°
            (-DVec3::X, 2.8, 1),                   // everything but a sea at 0°: the edge is inside
        ] {
            let region = cap(c, r);
            let polys = Projection::Equirect.region(&region);
            assert_eq!(polys.len(), parts, "{c} {r}");
            let rings = all_rings(&polys);
            assert_eq!(crossings(&rings), 0, "{c} {r}");
            assert!((area_on_sphere(&polys) - region.area()).abs() < 1e-3 * region.area(), "{c} {r}: {} {}", area_on_sphere(&polys), region.area());
            for p in rings.iter().flat_map(|r| r.iter()) {
                assert!(p.x.abs() <= 180.0 && p.y.abs() <= 90.0);
            }
        }
    }

    #[test]
    fn regional_map_keeps_areas_and_clips_at_its_frame() {
        let map = |lat, lon, w, h| Projection::Regional { centre_deg: [lat, lon], size_km: [w, h], radius_km: 1000.0 };
        let flat = |polys: &[FlatPolygon]| all_rings(polys).iter().map(|r| signed_area2(r) / 2.0).sum::<f64>();
        let region = cap(DVec3::new(-1.0, 0.0, 0.3), 0.3);
        // Whole: true area.
        let whole = map(17.0, 180.0, 1500.0, 1500.0).region(&region);
        assert!((flat(&whole) / (region.area() * 1e6) - 1.0).abs() < 1e-3);
        // Frame inside the area: the frame itself. Frame far away: nothing.
        assert_eq!(flat(&map(17.0, -179.0, 100.0, 80.0).region(&region)), 8000.0);
        assert!(map(-60.0, 10.0, 300.0, 300.0).region(&region).is_empty());
        // Cut by the frame: count points of the map that are inside.
        let m = map(25.0, 165.0, 500.0, 400.0);
        let points = (0..200 * 160).map(|k| DVec2::new((k % 200) as f64 - 99.5, (k / 200) as f64 - 79.5) * 2.5);
        let counted = points.filter(|&p| region.contains(m.unproject(p).unwrap())).count() as f64 * 6.25;
        assert!(counted > 20_000.0 && counted < 180_000.0, "{counted}");
        assert!((flat(&m.region(&region)) / counted - 1.0).abs() < 2e-3, "{} {counted}", flat(&m.region(&region)));
        for (x, y) in [(0.0, 0.0), (300.0, -200.0), (-700.0, 650.0)] {
            let m = map(70.0, -40.0, 1500.0, 1500.0);
            let p = DVec2::new(x, y);
            assert!(m.project(m.unproject(p).unwrap()).unwrap().distance(p) < 1e-6);
        }
    }

    #[test]
    fn open_lines_split_where_they_leave_the_map() {
        let at = |lat: f64, lon: f64| crate::layers::dir(lat.to_radians(), lon.to_radians());
        let (rings, pieces) = Projection::Equirect.line(&[at(10.0, 170.0), at(12.0, -170.0), at(0.0, -160.0)], false);
        assert!(rings.is_empty() && pieces.len() == 2);
        assert_eq!((pieces[0].last().unwrap().x, pieces[1][0].x), (180.0, -180.0));
        assert_eq!(pieces[0].last().unwrap().y, pieces[1][0].y);
    }
}
