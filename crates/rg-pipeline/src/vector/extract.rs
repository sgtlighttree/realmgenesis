//! Outlines from a field on the sphere: "marching squares" on the cube-sphere.
//!
//! The lattice covers the whole sphere without a border: points on a cube edge or corner belong
//! to several faces but get **one** identity ([`owner`]), so every lattice edge has exactly two
//! cells. That is why outlines always close, over face edges, the 180° meridian and the poles
//! alike, with no special cases. Cutting for flat maps happens later (`project.rs`).

use rg_geo::DetMath;
use crate::layers::par_rows;
use glam::DVec3;
use rg_geo::{CubeFace, CubeField};
use std::collections::{BTreeMap, HashMap};
use std::f64::consts::{FRAC_PI_4, PI};

/// A closed line on the sphere, unit directions. The first point is not repeated at the end.
pub type Ring = Vec<DVec3>;

/// One connected area and all its outlines. **The inside is on the left** when walking along a
/// ring, seen from above. On a sphere no ring is "the outer one": which one that is depends on
/// how the map is cut.
#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    pub rings: Vec<Ring>,
}

/// A lattice point of a cube with edges `2n` long centred at 0, `n` cells per face edge. Exact
/// integers, so the faces agree about the points they share.
fn cube_point(face: CubeFace, i: u32, j: u32, n: u32) -> DVec3 {
    let (normal, eu, ev) = face.frame();
    normal * n as f64 + eu * (2.0 * i as f64 - n as f64) + ev * (2.0 * j as f64 - n as f64)
}

/// The direction of a point on that cube: `CubeFace::uv_to_dir` without having to name a face.
fn direction(p: DVec3, n: u32) -> DVec3 {
    let warp = |c: f64| if c.abs() == n as f64 { c.signum() } else { (c / n as f64 * FRAC_PI_4).tan_det() };
    DVec3::new(warp(p.x), warp(p.y), warp(p.z)).normalize()
}

/// The index that stands for sample (face, i, j): its own, or for a point on a cube edge the
/// one on the first face that has it.
fn owner(field: &CubeField<f32>, face: CubeFace, i: u32, j: u32) -> u32 {
    let n = field.res;
    if i > 0 && j > 0 && i < n && j < n {
        return field.index(face, i, j) as u32;
    }
    let p = cube_point(face, i, j, n);
    for f in CubeFace::ALL {
        let (normal, eu, ev) = f.frame();
        if p.dot(normal) == n as f64 {
            let on = |axis: DVec3| ((p.dot(axis) + n as f64) / 2.0) as u32;
            return field.index(f, on(eu), on(ev)) as u32;
        }
    }
    unreachable!("a cube point lies on a face")
}

/// Sample `f` on a lattice of `n` cells per face edge, for [`regions`] and [`contours`].
/// Shared points get one value even if `f` differs a little between the faces.
pub fn sample_lattice(n: u32, f: impl Fn(DVec3) -> f64 + Sync) -> CubeField<f32> {
    let mut field = CubeField::<f32>::new(n);
    let per_row = n as usize + 1;
    par_rows(&mut field.data, per_row, |row, out| {
        let (face, j) = (CubeFace::ALL[row / per_row], (row % per_row) as u32);
        for (i, v) in out.iter_mut().enumerate() {
            *v = f(direction(cube_point(face, i as u32, j, n), n)) as f32;
        }
    });
    for face in CubeFace::ALL {
        for k in 0..=n {
            for (i, j) in [(k, 0), (k, n), (0, k), (n, k)] {
                let own = field.index(face, i, j);
                field.data[own] = field.data[owner(&field, face, i, j) as usize];
            }
        }
    }
    field
}

/// A lattice edge: its two points (as [`owner`] indices), the smaller first.
type Edge = (u32, u32);

/// The outline crosses the lattice cell by cell. One step enters at an edge and leaves at another.
struct Steps {
    /// In lattice order, so results never depend on hash order.
    starts: Vec<Edge>,
    next: HashMap<Edge, Edge>,
}

/// Go through all cells. `join` is called for lattice points that are inside and connected.
fn march(field: &CubeField<f32>, level: f32, mut join: impl FnMut(u32, u32)) -> Steps {
    let n = field.res;
    let mut steps = Steps { starts: Vec::new(), next: HashMap::new() };
    for face in CubeFace::ALL {
        for j in 0..n {
            for i in 0..n {
                // Counter-clockwise seen from above.
                let corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
                let value = corners.map(|(i, j)| field.data[field.index(face, i, j)]);
                let inside = value.map(|v| v > level);
                if inside == [false; 4] {
                    continue;
                }
                let id = corners.map(|(i, j)| owner(field, face, i, j));
                for k in 0..4 {
                    if inside[k] && inside[(k + 1) % 4] {
                        join(id[k], id[(k + 1) % 4]);
                    }
                }
                // With two opposite corners inside, the middle decides whether they connect.
                let middle = value.iter().sum::<f32>() / 4.0 > level;
                if middle && inside[0] == inside[2] && inside[1] == inside[3] && inside[0] != inside[1] {
                    let k = if inside[0] { 0 } else { 1 };
                    join(id[k], id[k + 2]);
                }
                let saddle = inside[0] == inside[2] && inside[1] == inside[3];
                let edge = |k: usize| {
                    let (a, b) = (id[k % 4], id[(k + 1) % 4]);
                    (a.min(b), a.max(b))
                };
                for k in 0..4 {
                    // Walking around the cell, side k leaves the inside. The outline starts
                    // there and ends where the walk comes back in; that keeps the inside left.
                    if inside[k] && !inside[(k + 1) % 4] {
                        let end = if saddle {
                            if middle { k + 1 } else { k + 3 }
                        } else {
                            (1..4).map(|s| k + s).find(|s| !inside[s % 4] && inside[(s + 1) % 4]).unwrap()
                        };
                        steps.starts.push(edge(k));
                        steps.next.insert(edge(k), edge(end));
                    }
                }
            }
        }
    }
    steps
}

/// Where `f` passes `level` on a lattice edge.
///
/// Searched for by halving, not interpolated: the ground is much steeper on the sea side of a
/// coast than on the land side, so interpolating put every coast a little offshore (0.6% more
/// land on a small world).
fn crossing(field: &CubeField<f32>, f: &dyn Fn(DVec3) -> f64, level: f32, edge: Edge) -> DVec3 {
    let per_row = field.samples_per_edge();
    let point = |id: u32| {
        let face = CubeFace::ALL[(id / (per_row * per_row)) as usize];
        cube_point(face, id % per_row, id / per_row % per_row, field.res)
    };
    let (a, b) = (point(edge.0), point(edge.1));
    let at = |t: f64| direction(a.lerp(b, t), field.res);
    let starts_inside = field.data[edge.0 as usize] > level;
    // Never exactly on a lattice point: up to four edges meet there, and outlines would touch.
    let (mut lo, mut hi) = (0.001, 0.999);
    for _ in 0..10 {
        let mid = 0.5 * (lo + hi);
        if (f(at(mid)) as f32 > level) == starts_inside { lo = mid } else { hi = mid }
    }
    at(0.5 * (lo + hi))
}

/// Follow the steps into closed rings. With each comes the edge it starts at.
fn rings(field: &CubeField<f32>, f: &dyn Fn(DVec3) -> f64, level: f32, mut steps: Steps) -> Vec<(Edge, Ring)> {
    let mut out = Vec::new();
    for &start in &steps.starts {
        let mut ring = Vec::new();
        let mut at = start;
        while let Some(to) = steps.next.remove(&at) {
            ring.push(crossing(field, f, level, at));
            at = to;
        }
        if !ring.is_empty() {
            debug_assert_eq!(at, start, "an outline must close");
            out.push((start, ring));
        }
    }
    out
}

/// The connected areas where `f > level`, largest first; `field` is `f` on a lattice
/// ([`sample_lattice`]), which decides how finely it is looked at. An area that covers the whole
/// sphere has no outline and is left out.
pub fn regions(field: &CubeField<f32>, f: &dyn Fn(DVec3) -> f64, level: f32) -> Vec<Region> {
    // Union-find over the lattice points: `parent` leads to the point that stands for an area.
    let mut parent: Vec<u32> = (0..field.data.len() as u32).collect();
    fn find(parent: &mut [u32], mut a: u32) -> u32 {
        while parent[a as usize] != a {
            parent[a as usize] = parent[parent[a as usize] as usize];
            a = parent[a as usize];
        }
        a
    }
    let steps = march(field, level, |a, b| {
        let (a, b) = (find(&mut parent, a), find(&mut parent, b));
        parent[a.max(b) as usize] = a.min(b);
    });
    let mut areas: BTreeMap<u32, Region> = BTreeMap::new();
    for (start, ring) in rings(field, f, level, steps) {
        let inside = if field.data[start.0 as usize] > level { start.0 } else { start.1 };
        let area = find(&mut parent, inside);
        areas.entry(area).or_insert_with(|| Region { rings: Vec::new() }).rings.push(ring);
    }
    let mut out: Vec<(f64, Region)> = areas.into_values().map(|r| (r.area(), r)).collect();
    out.sort_by(|a, b| b.0.total_cmp(&a.0));
    out.into_iter().map(|(_, r)| r).collect()
}

/// The closed lines where `f` passes `level`, higher ground on the left (`field` as in
/// [`regions`]).
pub fn contours(field: &CubeField<f32>, f: &dyn Fn(DVec3) -> f64, level: f32) -> Vec<Ring> {
    rings(field, f, level, march(field, level, |_, _| {})).into_iter().map(|(_, r)| r).collect()
}

/// A closed outline at `level` of `f` with more points, for a map of a small part of the world: every
/// piece that touches `within` is halved `times` times, and each new point is moved sideways onto
/// the real outline, if that is near.
pub fn finer(ring: &[DVec3], f: &dyn Fn(DVec3) -> f64, level: f64, within: &dyn Fn(DVec3) -> bool, times: u32) -> Ring {
    let mut out = ring.to_vec();
    for _ in 0..times {
        let mut next = Vec::with_capacity(2 * out.len());
        for (a, b) in pieces(&out) {
            next.push(a);
            // Pieces are up to 12 km long, more than a small map is wide.
            if (0..=8).any(|k| within(a.lerp(b, k as f64 / 8.0).normalize())) {
                next.push(between(a, b, f, level));
            }
        }
        out = next;
    }
    out
}

fn between(a: DVec3, b: DVec3, f: &dyn Fn(DVec3) -> f64, level: f64) -> DVec3 {
    let middle = (a + b).normalize();
    // No further than this, or the new pieces would often cross the next one's. (At sharp corners they
    // still can: about once in 50,000 pieces.)
    let side = middle.cross(b - a) * 0.35;
    let at = |t: f64| (middle + side * t).normalize();
    let inside = |t: f64| f(at(t)) > level;
    // The nearest crossing, on the side where the middle doesn't belong.
    let middle_inside = inside(0.0);
    let towards = if middle_inside { -1.0 } else { 1.0 };
    let Some(end) = [0.25, 0.5, 1.0].map(|t| t * towards).into_iter().find(|&t| inside(t) != middle_inside) else { return middle };
    let (mut lo, mut hi) = (0.0, end);
    for _ in 0..10 {
        let mid = 0.5 * (lo + hi);
        if inside(mid) == middle_inside { lo = mid } else { hi = mid }
    }
    at(0.5 * (lo + hi))
}

impl Region {
    /// Area on the unit sphere (whole sphere = 4π).
    pub fn area(&self) -> f64 {
        // Signed triangles from one fixed point to every piece of outline. An arbitrary point,
        // so that no piece runs exactly opposite it.
        let from = DVec3::new(0.351, -0.482, 0.803).normalize();
        let total: f64 = self.rings.iter().map(|ring| pieces(ring).map(|(a, b)| triangle(from, a, b)).sum::<f64>()).sum();
        total.rem_euclid(4.0 * PI)
    }

    /// Is `p` inside? Asked in several directions, because state borders can have a tiny loop where
    /// two lines meet, and there one answer alone can be wrong.
    pub fn contains(&self, p: DVec3) -> bool {
        const LOOKS: usize = 7;
        let all: Vec<_> = self.rings.iter().flat_map(|r| pieces(r)).filter(|(a, _)| a.dot(p) > -0.99).collect();
        let inside = (0..LOOKS.min(all.len())).filter(|&k| self.inside_towards(p, all[k * all.len() / LOOKS.min(all.len())]));
        2 * inside.count() > LOOKS.min(all.len())
    }

    /// Goes from `p` towards a piece of the outline, and looks at which side of the first line met
    /// it is on.
    fn inside_towards(&self, p: DVec3, (a, b): (DVec3, DVec3)) -> bool {
        let goal = (a + b).normalize();
        let plane = p.cross(goal).normalize_or_zero();
        let ahead = plane.cross(p);
        let along = |x: DVec3| x.dot(ahead).atan2_det(x.dot(p));
        let far = along(goal) + 1e-9;
        let mut first = (f64::MAX, false);
        for (a, b) in self.rings.iter().flat_map(|r| pieces(r)) {
            let (sa, sb) = (a.dot(plane), b.dot(plane));
            if (sa >= 0.0) != (sb >= 0.0) {
                let s = along(a * sb.abs() + b * sa.abs());
                if s >= 0.0 && s <= far && s < first.0 {
                    first = (s, p.dot(a.cross(b)) > 0.0);
                }
            }
        }
        first.1
    }
}

/// The straight pieces of a ring, the closing one included.
fn pieces(ring: &[DVec3]) -> impl Iterator<Item = (DVec3, DVec3)> + '_ {
    (0..ring.len()).map(|k| (ring[k], ring[(k + 1) % ring.len()]))
}

/// Signed area of a triangle on the unit sphere (Van Oosterom & Strackee), positive when
/// counter-clockwise from above.
fn triangle(a: DVec3, b: DVec3, c: DVec3) -> f64 {
    2.0 * a.dot(b.cross(c)).atan2_det(1.0 + a.dot(b) + b.dot(c) + c.dot(a))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_tiny_loop_in_an_outline_does_not_turn_it_inside_out() {
        let at = |lat: f64, lon: f64| crate::layers::dir(lat.to_radians(), lon.to_radians());
        // The first point is a little too far along: the outline crosses itself there.
        let ring = vec![at(0.0, 0.1), at(0.05, -0.05), at(-0.05, 0.0), at(0.0, 10.0), at(10.0, 10.0), at(10.0, 0.0)];
        let r = Region { rings: vec![ring] };
        for lon in (15..150).step_by(5) {
            assert!(!r.contains(at(-30.0, lon as f64)), "{lon}");
        }
        assert!(r.contains(at(5.0, 5.0)));
    }

    /// A cap of angular radius `r` around `c`: value > 0 inside.
    fn cap(c: DVec3, r: f64) -> impl Fn(DVec3) -> f64 {
        let c = c.normalize();
        move |d| d.dot(c) - r.cos_det()
    }

    #[test]
    fn caps_anywhere_give_one_ring_with_the_right_area() {
        // Face middle, cube edge, cube corner, both poles, the 180° meridian.
        for c in [DVec3::X, DVec3::new(1.0, 1.0, 0.1), DVec3::ONE, DVec3::Z, -DVec3::Z, DVec3::new(-1.0, 0.0, 0.3)] {
            for r in [0.05, 0.3, 1.2, 2.5] {
                let f = cap(c, r);
                let found = regions(&sample_lattice(96, &f), &f, 0.0);
                assert_eq!((found.len(), found[0].rings.len()), (1, 1), "{c} {r}");
                let exact = 2.0 * PI * (1.0 - r.cos_det());
                // The lattice step is 0.016, so small caps lose a little to straight lines.
                assert!((found[0].area() / exact - 1.0).abs() < 0.002 / r + 0.001, "{c} {r}: {} / {exact}", found[0].area());
                assert!(found[0].contains(c.normalize()) && !found[0].contains(-c.normalize()), "{c} {r}");
            }
        }
    }

    #[test]
    fn holes_belong_to_their_region_and_islands_in_them_do_not() {
        // A continent over the pole with a lake, and an island in the lake.
        let ground = |d: DVec3| {
            let angle = d.z.acos_det();
            if angle < 0.1 { 0.1 - angle } else if angle < 0.4 { (0.1 - angle).max(angle - 0.4) } else { (angle - 0.4).min(0.9 - angle) }
        };
        let found = regions(&sample_lattice(96, ground), &ground, 0.0);
        assert_eq!(found.iter().map(|r| r.rings.len()).collect::<Vec<_>>(), [2, 1]);
        let ring_area = 2.0 * PI * (0.4f64.cos_det() - 0.9f64.cos_det());
        assert!((found[0].area() / ring_area - 1.0).abs() < 0.01);
        assert!(!found[0].contains(DVec3::Z) && found[1].contains(DVec3::Z));
        // The sea is the rest of the sphere.
        let sea = |d: DVec3| -ground(d);
        let total: f64 = found.iter().chain(&regions(&sample_lattice(96, sea), &sea, 0.0)).map(Region::area).sum();
        assert!((total - 4.0 * PI).abs() < 1e-6);
    }

    #[test]
    fn noisy_fields_close_too() {
        // A checkerboard-like field: saddles everywhere, exact zeros included.
        let bumps = |d: DVec3| ((d.x * 40.0).sin_det() * (d.y * 37.0).sin_det() + (d.z * 31.0).cos_det() * 0.5).max(-0.2) * 4.0;
        let f = sample_lattice(24, bumps);
        let found = regions(&f, &bumps, 0.0);
        assert!(found.len() > 20);
        for ring in found.iter().flat_map(|r| &r.rings) {
            assert!(ring.len() >= 3);
            assert!(pieces(ring).all(|(a, b)| a.distance(b) < 0.2 && a != b));
        }
        assert_eq!(contours(&f, &bumps, 0.0).len(), found.iter().map(|r| r.rings.len()).sum::<usize>());
    }

    /// A coarse outline of a wavy coast, made finer in one half of the world.
    #[test]
    fn finer_outlines_lie_on_the_coast() {
        let f = |d: DVec3| d.z + 0.02 * (d.y.atan2_det(d.x) * 40.0).sin_det();
        let ring = contours(&sample_lattice(24, f), &f, 0.0).remove(0);
        let better = finer(&ring, &f, 0.0, &|d| d.x > 0.0, 3);
        assert!(ring.iter().all(|p| better.contains(p)));
        let east = |r: &[DVec3]| r.iter().filter(|d| d.x > 0.1).count();
        assert!(east(&better).abs_diff(8 * east(&ring)) <= 16); // one piece at each end of the half
        assert_eq!(better.iter().filter(|d| d.x < -0.1).count(), ring.iter().filter(|d| d.x < -0.1).count());
        let off = better.iter().filter(|d| d.x > 0.1 && f(**d).abs() > 1e-3).count();
        assert!(off * 50 < east(&better), "{off} of {} points aren't on the coast", east(&better));
    }
}
