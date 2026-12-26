//! Hand edits: shapes on the sphere that say who owns what. They are **committed data**, kept
//! apart from the generated result, and hold no cell numbers except the ids of their owners.
//! So they survive a rerun, changed terrain and another grid resolution.

use rg_geo::DetMath;
use crate::flood::FREE;
use crate::ground::Ground;
use crate::{CultureId, ProvinceId, StateId, Town, NOBODY};
use glam::DVec3;
use rg_tectonics::util::par_map;

/// An area. All points are unit vectors.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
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
                        p.cross(q).dot(d).atan2_det(p.dot(q))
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

/// Whom a painted area goes to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum To<Id> {
    Owner(Id),
    /// Free land, whatever is around it.
    Nobody,
    /// Takes earlier paint away: claims and the generator decide again.
    Generated,
}

impl<Id> To<Id> {
    pub fn owner(self) -> Option<Id> {
        if let To::Owner(id) = self { Some(id) } else { None }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Paint<Id> {
    pub area: Shape,
    pub to: To<Id>,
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
    /// Counts only inside the province's own state. Paint of a province that doesn't exist founds it
    /// around that town; paint over a province's seat, also with `Nobody`, ends it.
    pub province_paint: Vec<Paint<ProvinceId>>,
    /// States that exist although the generator didn't think of them. The id is the seat.
    pub founded: Vec<StateId>,
    /// States that don't exist although it did. Their land goes to whoever can reach it.
    pub dissolved: Vec<StateId>,
}

impl Edits {
    /// Is this state in the world because an edit says so?
    pub(crate) fn names(&self, id: StateId) -> bool {
        self.named_states().any(|s| s == id)
    }

    pub(crate) fn named_states(&self) -> impl Iterator<Item = StateId> {
        let painted = self.state_paint.iter().filter_map(|p| p.to.owner());
        painted.chain(self.claims.iter().map(|c| c.state)).chain(self.founded.iter().copied())
    }
}

/// A circle around a shape, to skip most cells quickly.
struct Near {
    centre: DVec3,
    cos: f64,
}

impl Near {
    fn new(shape: &Shape) -> Near {
        let (points, more) = match shape {
            Shape::Polygon(ring) => (ring, 0.0),
            Shape::Brush { path, radius_rad } => (path, *radius_rad),
        };
        let centre = points.iter().sum::<DVec3>().normalize_or(DVec3::X);
        let reach = points.iter().map(|p| p.angle_between(centre)).fold(0.0, f64::max) + more;
        // Half a turn or more reaches everywhere. The small extra is for rounding.
        Near { centre, cos: if reach < 3.0 { (reach + 1e-6).cos_det() } else { -2.0 } }
    }

    fn has(&self, d: DVec3) -> bool {
        self.centre.dot(d) >= self.cos
    }
}

/// Where `owner` spreads from: `start` or, if paint gave that away, the closest land still open.
pub fn open_start(ground: &Ground, locks: &[u16], owner: u16, start: usize) -> usize {
    let open = |a: usize| locks[a] == FREE || locks[a] == owner;
    if open(start) {
        return start;
    }
    let far = |a: usize| ground.grid.dir[a].distance_squared(ground.grid.dir[start]);
    (0..ground.grid.n).filter(|&a| open(a) && ground.cells[a].is_land).min_by(|&p, &q| far(p).total_cmp(&far(q))).unwrap_or(start)
}

/// Paint as locks: per cell [`FREE`], [`NOBODY`] or an owner's index.
pub fn paint_locks<Id: Copy + Send + Sync>(ground: &Ground, paint: &[Paint<Id>], index: impl Fn(Id) -> u16 + Sync) -> Vec<u16> {
    let lock = |to| match to {
        Some(To::Owner(id)) => index(id),
        Some(To::Nobody) => NOBODY,
        Some(To::Generated) | None => FREE,
    };
    painted(&ground.grid.dir, paint).into_iter().map(lock).collect()
}

/// What the last paint over each of these places says; `None` where there is none.
pub fn painted<Id: Copy + Send + Sync>(places: &[DVec3], paint: &[Paint<Id>]) -> Vec<Option<To<Id>>> {
    if paint.is_empty() {
        return vec![None; places.len()];
    }
    let near: Vec<Near> = paint.iter().map(|p| Near::new(&p.area)).collect();
    par_map(places.len(), |a| {
        let d = places[a];
        paint.iter().zip(&near).rev().find(|(p, near)| near.has(d) && p.area.contains(d)).map(|(p, _)| p.to)
    })
}

/// Put the claims into the cells that no paint decides.
pub fn add_claims(ground: &Ground, claims: &[Claim], towns: &[Town], seat: impl Fn(u16) -> DVec3 + Sync, index: impl Fn(StateId) -> u16 + Sync, locks: &mut [u16]) {
    if claims.is_empty() {
        return;
    }
    let near: Vec<Near> = claims.iter().map(|c| Near::new(&c.area)).collect();
    let claimants = |d: DVec3| {
        let mut v: Vec<u16> = claims.iter().zip(&near).filter(|(c, near)| near.has(d) && c.area.contains(d)).map(|(c, _)| index(c.state)).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    // A town that a single state claims is that state's; so is every claimant's own seat.
    let mut towns_of: Vec<(u16, DVec3)> = claims.iter().map(|c| index(c.state)).map(|s| (s, seat(s))).collect();
    towns_of.extend(towns.iter().filter(|t| !t.gone).filter_map(|t| match claimants(t.dir)[..] {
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
