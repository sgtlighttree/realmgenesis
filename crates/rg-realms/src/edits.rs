//! Hand edits: shapes on the sphere that say who owns what. They are **committed data**, kept
//! apart from the generated result, and hold no cell numbers except the ids of their owners.
//! So they survive a rerun, changed terrain and another grid resolution.

use crate::flood::FREE;
use crate::ground::Ground;
use crate::{CultureId, StateId, Town, NOBODY};
use glam::DVec3;
use rg_tectonics::util::par_map;

/// An area. All points are unit vectors.
#[derive(Clone, Debug, PartialEq)]
pub enum Shape {
    /// A closed ring, in either direction (the last point joins the first). Must fit within a
    /// hemisphere: on a sphere both sides of a ring are finite, and the smaller one is meant.
    Polygon(Vec<DVec3>),
    /// Everything within `radius_rad` of a path.
    Brush { path: Vec<DVec3>, radius_rad: f64 },
}

impl Shape {
    pub fn contains(&self, d: DVec3) -> bool {
        match self {
            Shape::Polygon(ring) => {
                if ring.len() < 3 || ring.iter().sum::<DVec3>().dot(d) <= 0.0 {
                    return false;
                }
                // Looking down from `d`, the ring's corners turn once around an inside point
                // and not at all around an outside one.
                let flat = |p: DVec3| p - d * p.dot(d);
                let turn: f64 = (0..ring.len())
                    .map(|k| {
                        let (p, q) = (flat(ring[k]), flat(ring[(k + 1) % ring.len()]));
                        p.cross(q).dot(d).atan2(p.dot(q))
                    })
                    .sum();
                turn.abs() > std::f64::consts::PI
            }
            Shape::Brush { path, radius_rad } => {
                let near = |p: DVec3| p.angle_between(d) <= *radius_rad;
                match path[..] {
                    [p] => near(p),
                    _ => path.windows(2).any(|w| near(nearest_on(w[0], w[1], d))),
                }
            }
        }
    }
}

/// The point of the short segment `p`–`q` closest to `d` (chord geometry: exact enough for
/// brush strokes and river pieces, which are short against the planet).
pub(crate) fn nearest_on(p: DVec3, q: DVec3, d: DVec3) -> DVec3 {
    let along = q - p;
    let t = if along.length_squared() > 0.0 { ((d - p).dot(along) / along.length_squared()).clamp(0.0, 1.0) } else { 0.0 };
    (p + along * t).normalize()
}

/// "This area belongs to …"; `None` = to nobody.
#[derive(Clone, Debug, PartialEq)]
pub struct Paint<Id> {
    pub area: Shape,
    pub owner: Option<Id>,
}

/// A state's claim. Where claims overlap, the nearest settlement of a claimant decides.
#[derive(Clone, Debug, PartialEq)]
pub struct Claim {
    pub area: Shape,
    pub state: StateId,
}

/// Strongest first: paint (the last stroke wins), claims, what the generator does.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Edits {
    pub culture_paint: Vec<Paint<CultureId>>,
    pub state_paint: Vec<Paint<StateId>>,
    pub claims: Vec<Claim>,
}

/// Paint as locks: per cell [`FREE`], [`NOBODY`] or an owner's index.
pub fn paint_locks<Id: Copy + Sync>(ground: &Ground, paint: &[Paint<Id>], index: impl Fn(Id) -> u16 + Sync) -> Vec<u16> {
    if paint.is_empty() {
        return vec![FREE; ground.grid.n];
    }
    par_map(ground.grid.n, |a| {
        let d = ground.grid.dir[a];
        match paint.iter().rev().find(|p| p.area.contains(d)) {
            Some(p) => p.owner.map_or(NOBODY, &index),
            None => FREE,
        }
    })
}

/// Put the claims into the cells that no paint decides.
pub fn add_claims(ground: &Ground, claims: &[Claim], towns: &[Town], seat: impl Fn(u16) -> DVec3 + Sync, index: impl Fn(StateId) -> u16 + Sync, locks: &mut [u16]) {
    if claims.is_empty() {
        return;
    }
    let claimants = |d: DVec3| {
        let mut v: Vec<u16> = claims.iter().filter(|c| c.area.contains(d)).map(|c| index(c.state)).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    // A town that a single state claims is that state's; so is every claimant's own seat.
    let mut towns_of: Vec<(u16, DVec3)> = claims.iter().map(|c| index(c.state)).map(|s| (s, seat(s))).collect();
    towns_of.extend(towns.iter().filter_map(|t| match claimants(t.dir)[..] {
        [only] => Some((only, t.dir)),
        _ => None,
    }));
    let decided = par_map(ground.grid.n, |a| {
        let d = ground.grid.dir[a];
        let who = claimants(d);
        let distance = |s: u16| towns_of.iter().filter(|t| t.0 == s).map(|t| t.1.distance(d)).fold(f64::MAX, f64::min);
        who.iter().copied().min_by(|&p, &q| distance(p).total_cmp(&distance(q)).then(p.cmp(&q))).unwrap_or(FREE)
    });
    for (lock, claim) in locks.iter_mut().zip(decided) {
        if *lock == FREE {
            *lock = claim;
        }
    }
}
