//! Map projections: from the planet to a flat map and back.
//!
//! A [`MapProjection`] is what the author picks: a kind, the place in the middle and a turn. A
//! [`Projector`] is the same, ready for work. Lines and areas, which have to be cut where the map
//! is, are in [`crate::flatten`].
//!
//! How each works:
//! 1. The planet is turned so that the middle lies at latitude 0, longitude 0 and what should be
//!    on top points to +Z. (The conic keeps the planet's axis: it lives from straight meridians.)
//! 2. The map consists of one or more *pieces* of the sphere, each drawn without a break. Where two
//!    pieces meet, they are either joined on paper or apart: there runs a *cut*, always along a
//!    great circle. Some maps also leave out a *cap*, a round part of the sphere.
//!
//! Map coordinates are in planet radii, x to the right, y **up**, (0, 0) for the middle.
//!
//! Formulas: Snyder, *Map Projections: A Working Manual* (USGS Professional Paper 1395, 1987), and
//! Snyder and Voxland, *An Album of Map Projections* (USGS Professional Paper 1453, 1989). Numbers
//! in brackets are theirs. Design: `docs/design/projections.md`.

use crate::DetMath;
use glam::{DMat3, DVec2, DVec3};
use serde::{Deserialize, Serialize};
use std::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};
use std::sync::{Arc, OnceLock};

/// The kinds of map. Files hold them as their [`ProjectionKind::key`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum ProjectionKind {
    /// Longitude and latitude as x and y.
    #[default]
    #[serde(rename = "equirectangular")]
    PlateCarree,
    Mercator,
    Mollweide,
    WinkelTripel,
    Sinusoidal,
    /// Goode's homolosine, interrupted: six lobes, cut open in the oceans of the Earth.
    Goode,
    Orthographic,
    /// Lambert's azimuthal equal-area.
    AzimuthalEqualArea,
    /// Lambert's conformal conic, with standard parallels 15° on each side of the middle.
    ConformalConic,
    /// The net of a die with 20 sides, each side as seen from the planet's centre (gnomonic).
    Icosahedron,
}

use ProjectionKind::*;

impl ProjectionKind {
    pub const ALL: [ProjectionKind; 10] =
        [PlateCarree, Mercator, WinkelTripel, Mollweide, Sinusoidal, Goode, Orthographic, AzimuthalEqualArea, ConformalConic, Icosahedron];

    /// A short name for files. Never change one: worlds and exports hold them.
    pub fn key(self) -> &'static str {
        match self {
            PlateCarree => "equirectangular",
            Mercator => "mercator",
            Mollweide => "mollweide",
            WinkelTripel => "winkel-tripel",
            Sinusoidal => "sinusoidal",
            Goode => "goode",
            Orthographic => "orthographic",
            AzimuthalEqualArea => "azimuthal-equal-area",
            ConformalConic => "conformal-conic",
            Icosahedron => "icosahedron",
        }
    }

    pub fn from_key(key: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|k| k.key() == key)
    }

    /// The name on screen.
    pub fn label(self) -> &'static str {
        match self {
            PlateCarree => "Plain grid",
            Mercator => "Mercator",
            Mollweide => "Mollweide",
            WinkelTripel => "Winkel Tripel",
            Sinusoidal => "Sinusoidal",
            Goode => "Goode (six lobes)",
            Orthographic => "Globe on paper",
            AzimuthalEqualArea => "Round, true areas",
            ConformalConic => "Cone",
            Icosahedron => "Unfolded die (20 sides)",
        }
    }

    /// What it is good for, in a sentence.
    pub fn good_for(self) -> &'static str {
        match self {
            PlateCarree => "Textures for globes and games. Stretches lands near the poles sideways.",
            Mercator => "Sea charts: every compass course is a straight line. Lands near the poles look huge, and the poles are missing.",
            Mollweide => "World maps for comparing sizes: every land has its true area.",
            WinkelTripel => "World maps for the wall: sizes and shapes are both nearly right.",
            Sinusoidal => "True areas and evenly spaced parallels. Shapes lean near the edges.",
            Goode => "True areas and good shapes, at the price of cuts. Turn it so that the cuts run through the sea.",
            Orthographic => "One half of the planet as seen from far away.",
            AzimuthalEqualArea => "One half of the planet, or a continent, with true areas.",
            ConformalConic => "Lands that are wide from west to east, away from the equator. Shapes and compass directions are right.",
            Icosahedron => "To print, cut out and fold into a globe. Little is out of shape, but the seas are cut up.",
        }
    }

    /// Every area has its true size.
    pub fn true_areas(self) -> bool {
        matches!(self, Mollweide | Sinusoidal | Goode | AzimuthalEqualArea)
    }

    /// Small shapes and all angles are right.
    pub fn true_angles(self) -> bool {
        matches!(self, Mercator | ConformalConic)
    }
}

/// A map projection as the author chose it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct MapProjection {
    pub kind: ProjectionKind,
    /// Latitude and longitude of the place in the middle, degrees. With latitude 0 the equator is
    /// a level line, as on most maps.
    pub middle_deg: [f64; 2],
    /// Which way is up at the middle: 0 north, 90 east.
    pub turn_deg: f64,
}

impl MapProjection {
    pub fn new(kind: ProjectionKind) -> Self {
        // A cone around the equator would be a Mercator map.
        let lat = if kind == ConformalConic { 40.0 } else { 0.0 };
        Self { kind, middle_deg: [lat, 0.0], turn_deg: 0.0 }
    }

    pub fn projector(&self) -> Projector {
        Projector::new(*self)
    }
}

/// The part of the sphere at an axis that a map leaves out.
#[derive(Clone, Debug)]
pub(crate) struct Cap {
    pub axis: DVec3,
    /// Directions right and up around the axis as seen from outside.
    pub side: [DVec3; 2],
    /// Left out is what has more than this along the axis.
    pub from: f64,
}

/// Where a cut ends.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum End {
    /// At a point, where other cuts may end too.
    Point(DVec3),
    /// At the rim of a cap.
    Cap(usize),
}

/// A cut from `from` to `to`, the short way.
#[derive(Clone, Debug)]
pub(crate) struct Cut {
    pub from: DVec3,
    pub to: DVec3,
    pub ends: [End; 2],
    /// Points to the left side.
    pub normal: DVec3,
    /// The pieces on the left and on the right.
    pub pieces: [usize; 2],
    /// Of cuts along a meridian: the longitude for the left and the right piece. At the poles
    /// a direction has none.
    pub lon: Option<[f64; 2]>,
}

/// A piece of the map that is a rectangle or triangle of a pair of numbers (u, v): for drawing it
/// as a mesh. See [`Projector::patch_point`].
#[derive(Clone, Copy, Debug)]
pub struct Patch {
    pub piece: usize,
    pub u: [f64; 2],
    pub v: [f64; 2],
    /// Only the half below the diagonal from (u0, v1) to (u1, v0).
    pub triangle: bool,
    /// Into how many cells to divide u and v so that neighbouring patches fit together.
    pub cells: [u32; 2],
}

/// The die's sides: corners on the sphere and on paper.
#[derive(Debug)]
struct Die {
    /// From a direction to its share of each corner.
    shares: Vec<DMat3>,
    corners: Vec<[DVec3; 3]>,
    flat: Vec<[DVec2; 3]>,
}

/// A projection ready for work: cheap to make, but keep it for many points.
#[derive(Clone, Debug)]
pub struct Projector {
    pub what: MapProjection,
    /// Rows: the axes of the turned planet.
    axes: [DVec3; 3],
    /// Sine and cosine of the turn on paper (conic only).
    turn: [f64; 2],
    cone: Cone,
    pub(crate) caps: Vec<Cap>,
    pub(crate) cuts: Vec<Cut>,
    /// Shared by the copies: it doesn't depend on where the planet is turned to.
    pub(crate) edge: OnceLock<Arc<crate::flatten::MapEdge>>,
}

/// Everything else follows from the projection.
impl PartialEq for Projector {
    fn eq(&self, other: &Self) -> bool {
        self.what == other.what
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct Cone {
    n: f64,
    /// n times the radius on paper of the middle's parallel.
    a: f64,
    /// `rise` of the middle.
    q0: f64,
    /// The sines of the southern and northern end.
    ends: [f64; 2],
}

/// Longitude and latitude in the turned planet, with sine and cosine of the latitude.
#[derive(Clone, Copy)]
pub(crate) struct Place {
    lon: f64,
    lat: f64,
    sin: f64,
    cos: f64,
}

/// Goode's lobes: from, to, central meridian (degrees). The first two are in the north.
const LOBES: [[f64; 3]; 6] =
    [[-180.0, -40.0, -100.0], [-40.0, 180.0, 30.0], [-180.0, -100.0, -160.0], [-100.0, -20.0, -60.0], [-20.0, 80.0, 20.0], [80.0, 180.0, 140.0]];
/// Where Goode's map changes from sinusoidal to Mollweide: the latitude at which both are equally
/// wide (40°44'), and how far Mollweide's part has to move towards the equator there (51).
const GOODE_LAT: f64 = 0.7109888814838439;
const GOODE_SHIFT: f64 = 0.05280352736854077;

/// The round map with true areas leaves out this much around the point opposite its middle, which
/// would be a circle: 2 km on the Earth.
const ROUND_REST: f64 = 3e-4;

/// Half the width of the cone's band between its standard parallels, and how far the map reaches
/// from the middle.
const CONE_BAND_DEG: f64 = 15.0;
const CONE_REACH_DEG: f64 = 70.0;

/// Mollweide's width: (31-1).
const MOLL_X: f64 = 2.0 * SQRT_2 / PI;

fn unit(lat: f64, lon: f64) -> DVec3 {
    let (sin_lat, cos_lat) = lat.sin_cos_det();
    let (sin_lon, cos_lon) = lon.sin_cos_det();
    DVec3::new(cos_lat * cos_lon, cos_lat * sin_lon, sin_lat)
}

/// Mercator's y for a latitude: the tangent form of (7-2), exact near the equator and both poles.
fn rise(sin: f64, cos: f64) -> f64 {
    libm::asinh(sin / cos.max(1e-300))
}

/// x - sin x, also exact for small x.
fn x_less_sine(x: f64) -> f64 {
    if x.abs() > 0.6 {
        return x - x.sin_det();
    }
    let x2 = x * x;
    let mut term = x * x2 / 6.0;
    let mut sum = 0.0;
    for k in 2..12 {
        sum += term;
        term *= -x2 / ((2 * k) * (2 * k + 1)) as f64;
    }
    sum
}

/// Mollweide's helping angle θ for a latitude, as its cosine and sine. (31-3), but solved for
/// 2 (90° - θ): Newton's way as in (31-4) is slow and inexact at the poles.
fn mollweide(sin: f64, cos: f64) -> [f64; 2] {
    // 1 - sin φ
    let rest = cos * cos / (1.0 + sin.abs());
    let want = PI * rest;
    let mut x = libm::cbrt(6.0 * want).min(PI);
    for _ in 0..12 {
        let slope = 2.0 * (0.5 * x).sin_det().powi_det(2);
        if slope <= 0.0 {
            break;
        }
        let step = (x_less_sine(x) - want) / slope;
        x -= step;
        if step.abs() <= 1e-16 * x {
            break;
        }
    }
    let (s, c) = (0.5 * x).sin_cos_det();
    [s, c.copysign(sin)]
}

/// The other way: sine and cosine of the latitude from sin θ, |sin θ| <= 1. (31-7)
fn from_mollweide(sin_t: f64) -> [f64; 2] {
    let cos_t = ((1.0 - sin_t) * (1.0 + sin_t)).max(0.0).sqrt();
    let x = 2.0 * cos_t.atan2_det(sin_t.abs());
    let rest = x_less_sine(x) / PI;
    [(1.0 - rest).copysign(sin_t), (rest * (2.0 - rest)).max(0.0).sqrt()]
}

/// Winkel's x and y (178, 179; Aitoff's part is 166-169) and how they change with longitude and
/// latitude: [x, y, x by lon, x by lat, y by lon, y by lat]. The standard parallels of the plain
/// half are 50°28', whose cosine is 2/π.
fn winkel(lon: f64, lat: f64) -> [f64; 6] {
    let (sin, cos) = lat.sin_cos_det();
    let (s, c) = (0.5 * lon).sin_cos_det();
    let sin_a = (sin * sin + cos * cos * s * s).sqrt();
    let a = sin_a.atan2_det(cos * c);
    // a / sin a, and its slope by a, divided by sin a.
    let (g, h) = if sin_a < 1e-3 && a < 1.0 {
        (1.0 + a * a / 6.0, 1.0 / 3.0 + 2.0 * a * a / 15.0)
    } else {
        (a / sin_a, (sin_a - a * cos * c) / (sin_a * sin_a * sin_a))
    };
    let (g_lon, g_lat) = (0.5 * h * cos * s, h * sin * c);
    [
        lon / PI + cos * s * g,
        0.5 * (lat + sin * g),
        1.0 / PI + 0.5 * cos * c * g + cos * s * g_lon,
        -sin * s * g + cos * s * g_lat,
        0.5 * sin * g_lon,
        0.5 * (1.0 + cos * g + sin * g_lat),
    ]
}

impl Projector {
    pub fn new(what: MapProjection) -> Self {
        let [lat, lon] = what.middle_deg.map(f64::to_radians);
        let (sin_turn, cos_turn) = what.turn_deg.to_radians().sin_cos_det();
        let mut p = Projector {
            what,
            axes: [DVec3::X, DVec3::Y, DVec3::Z],
            turn: [0.0, 1.0],
            cone: Cone::default(),
            caps: Vec::new(),
            cuts: Vec::new(),
            edge: OnceLock::new(),
        };
        let east = DVec3::new(-lon.sin_det(), lon.cos_det(), 0.0);
        if what.kind == ConformalConic {
            p.axes = [unit(0.0, lon), east, DVec3::Z];
            p.turn = [sin_turn, cos_turn];
            p.cone = Cone::new(what.middle_deg[0]);
        } else {
            let out = unit(lat, lon);
            let north = out.cross(east);
            p.axes = [out, east * cos_turn - north * sin_turn, north * cos_turn + east * sin_turn];
        }
        let pole_cap = |axis: DVec3, from: f64| Cap { axis, side: [DVec3::X, DVec3::Y * axis.z], from };
        let far_cap = |from: f64| Cap { axis: DVec3::NEG_X, side: [DVec3::Y, DVec3::NEG_Z], from };
        match what.kind {
            Mercator => p.caps = [DVec3::NEG_Z, DVec3::Z].map(|a| pole_cap(a, PI.tanh_det())).to_vec(),
            Orthographic => p.caps = vec![far_cap(0.0)],
            AzimuthalEqualArea => p.caps = vec![far_cap(ROUND_REST.cos_det())],
            ConformalConic => {
                let [south, north] = p.cone.ends;
                if south > -1.0 {
                    p.caps.push(pole_cap(DVec3::NEG_Z, -south));
                }
                if north < 1.0 {
                    p.caps.push(pole_cap(DVec3::Z, north));
                }
            }
            _ => {}
        }
        match what.kind {
            Orthographic | AzimuthalEqualArea => {}
            Icosahedron => p.cuts = die().cuts(),
            Goode => {
                for (north, lobes) in [(true, 0..2), (false, 2..6)] {
                    for left in lobes.clone() {
                        // The cut at the lobe's eastern end.
                        let right = if left + 1 == lobes.end { lobes.start } else { left + 1 };
                        let lon = [LOBES[left][1], LOBES[right][0]].map(f64::to_radians);
                        p.cuts.push(meridian(lon, [left, right], north, None));
                    }
                }
            }
            _ => {
                let half = |north: bool| {
                    let cap = p.caps.iter().position(|c| (c.axis.z > 0.0) == north);
                    meridian([PI, -PI], [1, 0], north, cap.map(|k| (k, p.caps[k].from)))
                };
                p.cuts = vec![half(false), half(true)];
            }
        }
        p
    }

    /// The same map with another place in the middle. Quicker than a new one if lines were cut on
    /// this one: the map's edge is taken over.
    pub fn moved(&self, middle_deg: [f64; 2]) -> Self {
        let mut p = Self::new(MapProjection { middle_deg, ..self.what });
        // The cone's shape depends on the latitude of its middle.
        if self.what.kind != ConformalConic || middle_deg[0] == self.what.middle_deg[0] {
            p.edge = self.edge.clone();
        }
        p
    }

    /// Into the turned planet.
    pub(crate) fn turned(&self, d: DVec3) -> DVec3 {
        DVec3::new(d.dot(self.axes[0]), d.dot(self.axes[1]), d.dot(self.axes[2]))
    }

    /// And back.
    pub(crate) fn turned_back(&self, q: DVec3) -> DVec3 {
        self.axes[0] * q.x + self.axes[1] * q.y + self.axes[2] * q.z
    }

    /// The place of a direction (length 1) on the map, or `None` if the map leaves it out.
    pub fn forward(&self, d: DVec3) -> Option<DVec2> {
        let q = self.turned(d);
        self.shows(q).then(|| self.on_piece(self.piece_of(q), q))
    }

    pub(crate) fn shows(&self, q: DVec3) -> bool {
        self.caps.iter().all(|c| q.dot(c.axis) <= c.from)
    }

    /// The piece a direction (of the turned planet) lies on.
    pub(crate) fn piece_of(&self, q: DVec3) -> usize {
        match self.what.kind {
            Orthographic | AzimuthalEqualArea => 0,
            Icosahedron => die().side(q),
            Goode => {
                let lon = q.y.atan2_det(q.x).to_degrees();
                let lobes = if q.z >= 0.0 { 0..2 } else { 2..6 };
                lobes.clone().find(|&k| lon < LOBES[k][1]).unwrap_or(lobes.end - 1)
            }
            _ => (q.y >= 0.0) as usize,
        }
    }

    /// Where a direction (of the turned planet) lies if it is drawn on this piece, which it must
    /// touch.
    pub(crate) fn on_piece(&self, piece: usize, q: DVec3) -> DVec2 {
        match self.what.kind {
            Orthographic => DVec2::new(q.y, q.z),
            AzimuthalEqualArea => {
                // (24-2); 1 + cos c from the sine on the far side, where the sum loses its digits.
                let s2 = q.y * q.y + q.z * q.z;
                let one_and_cos = if q.x > 0.0 { 1.0 + q.x } else { s2 / (1.0 - q.x) };
                DVec2::new(q.y, q.z) * (2.0 / one_and_cos.max(1e-300)).sqrt()
            }
            Icosahedron => die().flat_of(piece, q),
            _ => {
                let cos = q.x.hypot_det(q.y);
                let middle = self.piece_middle(piece);
                let mut lon = if cos > 0.0 { q.y.atan2_det(q.x) } else { middle };
                if lon - middle > PI {
                    lon -= TAU;
                } else if lon - middle < -PI {
                    lon += TAU;
                }
                self.on_paper(piece, Place { lon, lat: q.z.atan2_det(cos), sin: q.z, cos })
            }
        }
    }

    /// The same at a cut along a meridian, whose longitude is `lon` on this piece.
    pub(crate) fn on_edge(&self, piece: usize, lon: Option<f64>, q: DVec3) -> DVec2 {
        match lon {
            None => self.on_piece(piece, q),
            Some(lon) => {
                let cos = q.x.hypot_det(q.y);
                self.on_paper(piece, Place { lon, lat: q.z.atan2_det(cos), sin: q.z, cos })
            }
        }
    }

    /// A longitude inside a piece, for telling 180° east from 180° west.
    fn piece_middle(&self, piece: usize) -> f64 {
        match self.what.kind {
            Goode => (0.5 * (LOBES[piece][0] + LOBES[piece][1])).to_radians(),
            _ => if piece == 0 { -FRAC_PI_2 } else { FRAC_PI_2 },
        }
    }

    fn on_paper(&self, piece: usize, p: Place) -> DVec2 {
        match self.what.kind {
            PlateCarree => DVec2::new(p.lon, p.lat),
            Mercator => DVec2::new(p.lon, rise(p.sin, p.cos)),
            // (30-1), (30-2)
            Sinusoidal => DVec2::new(p.lon * p.cos, p.lat),
            Mollweide => {
                let [cos_t, sin_t] = mollweide(p.sin, p.cos);
                DVec2::new(MOLL_X * p.lon * cos_t, SQRT_2 * sin_t)
            }
            Goode => {
                let middle = LOBES[piece][2].to_radians();
                let (width, y) = if p.lat.abs() <= GOODE_LAT {
                    (p.cos, p.lat)
                } else {
                    let [cos_t, sin_t] = mollweide(p.sin, p.cos);
                    (MOLL_X * cos_t, SQRT_2 * sin_t - GOODE_SHIFT.copysign(p.lat))
                };
                DVec2::new(middle + (p.lon - middle) * width, y)
            }
            WinkelTripel => {
                let [x, y, ..] = winkel(p.lon, p.lat);
                DVec2::new(x, y)
            }
            ConformalConic => self.turned_on_paper(self.cone.forward(p.lon, rise(p.sin, p.cos))),
            Orthographic | AzimuthalEqualArea | Icosahedron => unreachable!("these don't use longitudes"),
        }
    }

    /// Anticlockwise by the turn, so that the compass direction `turn_deg` points up.
    fn turned_on_paper(&self, p: DVec2) -> DVec2 {
        let [s, c] = self.turn;
        DVec2::new(p.x * c - p.y * s, p.x * s + p.y * c)
    }

    /// The direction of a point on the map, or `None` beside it.
    pub fn inverse(&self, p: DVec2) -> Option<DVec3> {
        /// Room for rounding at the edge.
        const ROOM: f64 = 1e-12;
        let lonlat = |lon: f64, sin: f64, cos: f64| {
            (lon.abs() <= PI + ROOM).then(|| {
                let (s, c) = lon.clamp(-PI, PI).sin_cos_det();
                DVec3::new(cos * c, cos * s, sin)
            })
        };
        let q = match self.what.kind {
            PlateCarree => {
                let (sin, cos) = p.y.sin_cos_det();
                if p.y.abs() > FRAC_PI_2 + ROOM {
                    return None;
                }
                lonlat(p.x, sin, cos.max(0.0))?
            }
            Mercator => {
                if p.y.abs() > PI + ROOM {
                    return None;
                }
                lonlat(p.x, p.y.tanh_det(), 1.0 / libm::cosh(p.y))?
            }
            Sinusoidal => {
                if p.y.abs() > FRAC_PI_2 {
                    return None;
                }
                let (sin, cos) = p.y.sin_cos_det();
                lonlat(p.x / cos.max(1e-300), sin, cos)?
            }
            Mollweide => {
                let sin_t = p.y / SQRT_2;
                if sin_t.abs() > 1.0 {
                    return None;
                }
                let cos_t = ((1.0 - sin_t) * (1.0 + sin_t)).sqrt();
                let [sin, cos] = from_mollweide(sin_t);
                lonlat(p.x / (MOLL_X * cos_t).max(1e-300), sin, cos)?
            }
            Goode => {
                let (width, sin, cos) = if p.y.abs() <= GOODE_LAT {
                    let (sin, cos) = p.y.sin_cos_det();
                    (cos, sin, cos)
                } else {
                    let sin_t = (p.y + GOODE_SHIFT.copysign(p.y)) / SQRT_2;
                    if sin_t.abs() > 1.0 {
                        return None;
                    }
                    let [sin, cos] = from_mollweide(sin_t);
                    (MOLL_X * ((1.0 - sin_t) * (1.0 + sin_t)).sqrt(), sin, cos)
                };
                let lobes = if p.y >= 0.0 { &LOBES[..2] } else { &LOBES[2..] };
                let lon = lobes.iter().find_map(|l| {
                    let [from, to, middle] = l.map(f64::to_radians);
                    let lon = middle + (p.x - middle) / width.max(1e-300);
                    (lon >= from - ROOM && lon <= to + ROOM).then(|| lon.clamp(from, to))
                })?;
                lonlat(lon, sin, cos)?
            }
            WinkelTripel => {
                let [lon, lat] = winkel_back(p)?;
                let (sin, cos) = lat.sin_cos_det();
                lonlat(lon, sin, cos)?
            }
            Orthographic => {
                let x2 = 1.0 - p.length_squared();
                if x2 < 0.0 {
                    return None;
                }
                DVec3::new(x2.sqrt(), p.x, p.y)
            }
            AzimuthalEqualArea => {
                // (24-29) and (20-14), without the angles.
                let r2 = 0.25 * p.length_squared();
                if r2 > 1.0 {
                    return None;
                }
                let side = p * (1.0 - r2).sqrt();
                DVec3::new(1.0 - 2.0 * r2, side.x, side.y)
            }
            ConformalConic => {
                let [s, c] = self.turn;
                let [lon, q] = self.cone.inverse(DVec2::new(p.x * c + p.y * s, p.y * c - p.x * s));
                let sin = q.tanh_det();
                lonlat(lon, sin, 1.0 / libm::cosh(q).min(1e300))?
            }
            Icosahedron => die().round(p)?,
        };
        self.shows(q).then(|| self.turned_back(q).normalize())
    }

    /// By how much lengths grow on the map around a place, on average over all directions: 1 where
    /// the map is true to scale. For scale bars.
    pub fn stretch(&self, d: DVec3) -> Option<f64> {
        const STEP: f64 = 1e-5;
        let q = self.turned(d);
        let piece = self.piece_of(q);
        let right = q.any_orthonormal_vector();
        let up = q.cross(right);
        let at = |v: DVec3| self.on_piece(piece, (q + v * STEP).normalize());
        let along = (at(right) - at(-right)) / (2.0 * STEP);
        let across = (at(up) - at(-up)) / (2.0 * STEP);
        self.shows(q).then(|| along.perp_dot(across).abs().sqrt())
    }

    /// Where a step on the planet leads on paper, per radian: a step to the east and one to the north.
    /// `None` where the map leaves the place out.
    pub fn slopes(&self, d: DVec3) -> Option<[DVec2; 2]> {
        const STEP: f64 = 1e-5;
        let piece = self.piece_of(self.turned(d));
        let east = DVec3::Z.cross(d).try_normalize().unwrap_or(DVec3::Y);
        let north = d.cross(east);
        let at = |v: DVec3| self.on_piece(piece, self.turned((d + v * STEP).normalize()));
        self.shows(self.turned(d)).then(|| [east, north].map(|v| (at(v) - at(-v)) / (2.0 * STEP)))
    }

    /// About where on paper the ground within `radius` radians of a place is: the lower left and upper
    /// right corners of what a few of its points span, for each piece of the map it lies on.
    pub fn boxes(&self, centre: DVec3, radius: f64) -> Vec<(DVec2, DVec2)> {
        let q = self.turned(centre);
        let right = q.any_orthonormal_vector();
        let up = q.cross(right);
        // The middle, six points half-way out and twelve around the edge.
        let around = |n: usize, r: f64| {
            let (sin, cos) = r.min(PI).sin_cos_det();
            (0..n).map(move |k| {
                let (y, x) = (TAU * k as f64 / n as f64).sin_cos_det();
                q * cos + (right * x + up * y) * sin
            })
        };
        let points: Vec<DVec3> = std::iter::once(q).chain(around(6, 0.5 * radius)).chain(around(12, radius)).collect();
        if !points.iter().any(|p| self.shows(*p)) {
            return Vec::new();
        }
        let mut pieces: Vec<usize> = points.iter().map(|p| self.piece_of(*p)).collect();
        pieces.sort_unstable();
        pieces.dedup();
        let span = |piece: usize| {
            let on = points.iter().map(|p| self.on_piece(piece, *p));
            on.fold((DVec2::INFINITY, DVec2::NEG_INFINITY), |(lo, hi), p| (lo.min(p), hi.max(p)))
        };
        pieces.into_iter().map(span).collect()
    }

    /// The map as patches to draw as a mesh. Together they cover it.
    pub fn patches(&self) -> Vec<Patch> {
        let whole = |v: [f64; 2], cells: u32| vec![Patch { piece: 0, u: [-PI, 0.0], v, triangle: false, cells: [cells, cells] }, Patch { piece: 1, u: [0.0, PI], v, triangle: false, cells: [cells, cells] }];
        match self.what.kind {
            PlateCarree | Sinusoidal | WinkelTripel => whole([-FRAC_PI_2, FRAC_PI_2], 4),
            Mercator => whole([-PI, PI], 4),
            Mollweide => whole([-SQRT_2, SQRT_2], 4),
            Goode => {
                let top = SQRT_2 - GOODE_SHIFT;
                let lobe = |(k, l): (usize, &[f64; 3])| {
                    let u = [l[0].to_radians(), l[1].to_radians()];
                    // Two for each lobe: its outline has a bend where the formulas change.
                    let v = if k < 2 { [[0.0, GOODE_LAT], [GOODE_LAT, top]] } else { [[-GOODE_LAT, 0.0], [-top, -GOODE_LAT]] };
                    v.map(|v| Patch { piece: k, u, v, triangle: false, cells: [((l[1] - l[0]) / 20.0) as u32, 2] })
                };
                LOBES.iter().enumerate().flat_map(lobe).collect()
            }
            Orthographic | AzimuthalEqualArea => {
                let far = if self.what.kind == Orthographic { 1.0 } else { 2.0 * (0.5 * ROUND_REST).cos_det() };
                vec![Patch { piece: 0, u: [0.0, TAU], v: [0.0, far], triangle: false, cells: [16, 4] }]
            }
            ConformalConic => {
                let [south, north] = self.cone.ends.map(|sin| {
                    if sin.abs() >= 1.0 { 1.0 / self.cone.n } else { self.cone.height(rise(sin, ((1.0 - sin) * (1.0 + sin)).sqrt())) }
                });
                whole([south, north], 4)
            }
            Icosahedron => (0..20).map(|piece| Patch { piece, u: [0.0, 1.0], v: [0.0, 1.0], triangle: true, cells: [2, 2] }).collect(),
        }
    }

    /// As [`Self::patch_point`], by the shares `s` and `t` (0..1) of the way through u and v. Even
    /// steps in them make cells that bend little, also at a rim and at poles, where u and v
    /// themselves crowd together.
    pub fn patch_share(&self, patch: &Patch, s: f64, t: f64) -> (DVec3, DVec2) {
        let [u, v] = [(patch.u, s), (patch.v, t)].map(|([a, b], t)| a + (b - a) * t);
        let [from, to] = patch.v;
        let quarter = |t: f64| (FRAC_PI_2 * t).sin_det();
        let v = match self.what.kind {
            _ if t <= 0.0 => from,
            _ if t >= 1.0 => to,
            Orthographic | AzimuthalEqualArea => to * quarter(t),
            Mollweide => to * quarter(2.0 * t - 1.0),
            Goode if from >= GOODE_LAT => from + (to - from) * quarter(t),
            Goode if to <= -GOODE_LAT => to + (from - to) * quarter(1.0 - t),
            _ => v,
        };
        self.patch_point(patch, u, v)
    }

    /// The direction and the place on the map of a point (u, v) of a patch.
    pub fn patch_point(&self, patch: &Patch, u: f64, v: f64) -> (DVec3, DVec2) {
        let round = |lon: f64, sin: f64, cos: f64| {
            let (s, c) = lon.sin_cos_det();
            DVec3::new(cos * c, cos * s, sin)
        };
        let (q, p) = match self.what.kind {
            PlateCarree | Sinusoidal | WinkelTripel => {
                let (sin, cos) = v.sin_cos_det();
                (round(u, sin, cos), self.on_paper(patch.piece, Place { lon: u, lat: v, sin, cos }))
            }
            Mercator => (round(u, v.tanh_det(), 1.0 / libm::cosh(v)), DVec2::new(u, v)),
            Mollweide => {
                let sin_t = (v / SQRT_2).clamp(-1.0, 1.0);
                let [sin, cos] = from_mollweide(sin_t);
                (round(u, sin, cos), DVec2::new(MOLL_X * u * ((1.0 - sin_t) * (1.0 + sin_t)).sqrt(), v))
            }
            Goode => {
                let middle = LOBES[patch.piece][2].to_radians();
                let (width, sin, cos) = if v.abs() <= GOODE_LAT {
                    let (sin, cos) = v.sin_cos_det();
                    (cos, sin, cos)
                } else {
                    let sin_t = ((v + GOODE_SHIFT.copysign(v)) / SQRT_2).clamp(-1.0, 1.0);
                    let [sin, cos] = from_mollweide(sin_t);
                    (MOLL_X * ((1.0 - sin_t) * (1.0 + sin_t)).sqrt(), sin, cos)
                };
                (round(u, sin, cos), DVec2::new(middle + (u - middle) * width, v))
            }
            Orthographic | AzimuthalEqualArea => {
                let (s, c) = u.sin_cos_det();
                let p = DVec2::new(c, s) * v;
                let (x, side) = if self.what.kind == Orthographic { ((1.0 - v * v).max(0.0).sqrt(), 1.0) } else { (1.0 - 0.5 * v * v, (1.0 - 0.25 * v * v).max(0.0).sqrt()) };
                (DVec3::new(x, p.x * side, p.y * side), p)
            }
            ConformalConic => {
                // v is the height above the middle's parallel at the central meridian.
                let q = self.cone.rise_at(v);
                (round(u, q.tanh_det(), 1.0 / libm::cosh(q).min(1e300)), self.turned_on_paper(self.cone.forward(u, q)))
            }
            Icosahedron => {
                let (corners, flat) = (&die().corners[patch.piece], &die().flat[patch.piece]);
                let w = 1.0 - u - v;
                ((corners[0] * w + corners[1] * u + corners[2] * v).normalize(), flat[0] * w + flat[1] * u + flat[2] * v)
            }
        };
        (self.turned_back(q), p)
    }
}

impl Cone {
    fn new(middle_deg: f64) -> Self {
        let limit = |deg: f64, most: f64| deg.clamp(-most, most).to_radians();
        // Not quite at the pole, whose `rise` is endless.
        let lat0 = limit(middle_deg, 89.999_999_9);
        let [lat1, lat2] = [middle_deg - CONE_BAND_DEG, middle_deg + CONE_BAND_DEG].map(|deg| limit(deg, 89.0));
        let rise_of = |lat: f64| rise(lat.sin_det(), lat.cos_det());
        let (q0, q1, q2) = (rise_of(lat0), rise_of(lat1), rise_of(lat2));
        // (15-3), written with `rise`: ln tan(45° + φ/2) is the same.
        let mut n = (lat1.cos_det() / lat2.cos_det()).ln_det() / (q2 - q1);
        // Around the equator the cone becomes a cylinder. This is as good as one, and saves a
        // second set of formulas.
        if n.abs() < 1e-9 {
            n = 1e-9;
        }
        let end = |deg: f64| if deg.abs() >= 90.0 { 1f64.copysign(deg) } else { deg.to_radians().sin_det() };
        Self { n, a: lat1.cos_det() * (n * (q1 - q0)).exp_det(), q0, ends: [end(middle_deg - CONE_REACH_DEG), end(middle_deg + CONE_REACH_DEG)] }
    }

    /// (14-1), (14-2) with (15-1): written so that it stays exact as n goes to 0, where the
    /// radii become endless. y counts from the middle's parallel.
    fn forward(&self, lon: f64, q: f64) -> DVec2 {
        let far = libm::expm1(-self.n * (q - self.q0)); // the radius, 0 at the middle's parallel
        let a = self.n * lon;
        let half = (0.5 * a).sin_det();
        DVec2::new((1.0 + far) * a.sin_det(), (1.0 + far) * 2.0 * half * half - far) * (self.a / self.n)
    }

    /// y at the central meridian, without the factor `a`.
    fn height(&self, q: f64) -> f64 {
        -libm::expm1(-self.n * (q - self.q0)) / self.n
    }

    /// The other way.
    fn rise_at(&self, height: f64) -> f64 {
        self.q0 - libm::log1p((-height * self.n).max(-1.0)) / self.n
    }

    /// Longitude and `rise`.
    fn inverse(&self, p: DVec2) -> [f64; 2] {
        let (x, y) = (p.x * self.n / self.a, p.y * self.n / self.a);
        let more = x * x + y * y - 2.0 * y; // the radius squared, less 1
        [x.atan2_det(1.0 - y) / self.n, self.q0 - 0.5 * libm::log1p(more.max(-1.0)) / self.n]
    }
}

/// Newton's way back from Winkel's map: longitude and latitude.
fn winkel_back(p: DVec2) -> Option<[f64; 2]> {
    if p.y.abs() > FRAC_PI_2 || p.x.abs() > 1.0 + FRAC_PI_2 {
        return None;
    }
    let (mut lon, mut lat) = (p.x / (1.0 / PI + 0.5), p.y);
    for _ in 0..30 {
        let [x, y, x_lon, x_lat, y_lon, y_lat] = winkel(lon, lat);
        let miss = p - DVec2::new(x, y);
        let det = x_lon * y_lat - x_lat * y_lon;
        let (d_lon, d_lat) = ((miss.x * y_lat - miss.y * x_lat) / det, (miss.y * x_lon - miss.x * y_lon) / det);
        // Not far out of the map, where the formulas go astray.
        lon = (lon + d_lon).clamp(-1.1 * PI, 1.1 * PI);
        lat = (lat + d_lat).clamp(-0.55 * PI, 0.55 * PI);
        if d_lon.abs() + d_lat.abs() < 1e-14 {
            break;
        }
    }
    let [x, y, ..] = winkel(lon, lat);
    let found = DVec2::new(x, y).distance(p) < 1e-12;
    (found && lon.abs() <= PI + 1e-12 && lat.abs() <= FRAC_PI_2 + 1e-12).then_some([lon, lat.clamp(-FRAC_PI_2, FRAC_PI_2)])
}

/// Half a meridian from the equator to a pole, as a cut, from south to north. `lon`: for the pieces
/// on the left (west) and right of it. `cap`: which one it ends at, and its `from`.
fn meridian(lon: [f64; 2], pieces: [usize; 2], north: bool, cap: Option<(usize, f64)>) -> Cut {
    let level = unit(0.0, lon[0]);
    let level = DVec3::new(level.x, if lon[0] == PI { 0.0 } else { level.y }, 0.0);
    let (tip, end) = match cap {
        None => (DVec3::Z, End::Point(if north { DVec3::Z } else { DVec3::NEG_Z })),
        Some((k, from)) => (level * ((1.0 - from) * (1.0 + from)).sqrt() + DVec3::Z * from, End::Cap(k)),
    };
    let point = End::Point(level);
    let normal = level.cross(DVec3::Z);
    if north {
        Cut { from: level, to: tip, ends: [point, end], normal, pieces, lon: Some(lon) }
    } else {
        Cut { from: DVec3::new(tip.x, tip.y, -tip.z), to: level, ends: [end, point], normal, pieces, lon: Some(lon) }
    }
}

fn die() -> &'static Die {
    static DIE: OnceLock<Die> = OnceLock::new();
    DIE.get_or_init(Die::new)
}

/// The net: five sides around each pole on top and at the bottom, ten between them in a row.
/// `k` counts from west to east; corners go around once: number 5 is number 0 again.
impl Die {
    /// Edge length on paper: the 20 triangles together are as large as the sphere.
    fn edge() -> f64 {
        (4.0 * PI / (5.0 * 3f64.sqrt())).sqrt()
    }

    /// Corners of the upper ring (`up`) or the lower one, which lies half a side further east.
    fn ring(up: bool, k: usize) -> DVec3 {
        let lat = if up { 0.5f64 } else { -0.5 }.atan_det();
        // The middle of the net is at longitude 0.
        unit(lat, (162.0 + 72.0 * (k % 5) as f64 + if up { 0.0 } else { 36.0 }).to_radians())
    }

    fn new() -> Self {
        let edge = Self::edge();
        let high = edge * 3f64.sqrt() / 2.0;
        let on = |x: f64, row: f64| DVec2::new((x - 2.75) * edge, row * high);
        let mut corners = Vec::new();
        let mut flat = Vec::new();
        for k in 0..5 {
            let x = k as f64;
            let upper = [k, k + 1].map(|k| Self::ring(true, k));
            let lower = [k, k + 1].map(|k| Self::ring(false, k));
            let (above, below) = ([on(x, 0.5), on(x + 1.0, 0.5)], [on(x + 0.5, -0.5), on(x + 1.5, -0.5)]);
            // Corners anticlockwise. `cuts` relies on this order.
            corners.push([DVec3::Z, upper[0], upper[1]]);
            flat.push([on(x + 0.5, 1.5), above[0], above[1]]);
            corners.push([upper[0], lower[0], upper[1]]);
            flat.push([above[0], below[0], above[1]]);
            corners.push([lower[0], lower[1], upper[1]]);
            flat.push([below[0], below[1], above[1]]);
            corners.push([lower[0], DVec3::NEG_Z, lower[1]]);
            flat.push([below[0], on(x + 1.0, -1.5), below[1]]);
        }
        let shares = corners.iter().map(|c| DMat3::from_cols(c[0], c[1], c[2]).inverse()).collect();
        Self { shares, corners, flat }
    }

    fn cuts(&self) -> Vec<Cut> {
        let mut out = Vec::new();
        let mut cut = |from: DVec3, to: DVec3, left: usize, right: usize| {
            out.push(Cut { from, to, ends: [End::Point(from), End::Point(to)], normal: from.cross(to).normalize(), pieces: [left, right], lon: None });
        };
        for k in 0..5 {
            let west = (k + 4) % 5;
            // From south to north, so the west is on the left.
            cut(Self::ring(true, k), DVec3::Z, 4 * west, 4 * k);
            cut(DVec3::NEG_Z, Self::ring(false, k), 4 * west + 3, 4 * k + 3);
        }
        cut(Self::ring(false, 0), Self::ring(true, 0), 4 * 4 + 2, 1);
        out
    }

    /// The side a direction meets: the one that looks at it most squarely.
    fn side(&self, q: DVec3) -> usize {
        let facing = |k: &usize| (self.corners[*k][0] + self.corners[*k][1] + self.corners[*k][2]).dot(q);
        (0..20).max_by(|a, b| facing(a).total_cmp(&facing(b))).unwrap_or(0)
    }

    fn flat_of(&self, side: usize, q: DVec3) -> DVec2 {
        let w = self.shares[side] * q;
        let [a, b, c] = self.flat[side];
        (a * w.x + b * w.y + c * w.z) / (w.x + w.y + w.z)
    }

    fn round(&self, p: DVec2) -> Option<DVec3> {
        const ROOM: f64 = 1e-12;
        (0..20).find_map(|k| {
            let [a, b, c] = self.flat[k];
            let all = (b - a).perp_dot(c - a);
            let w = DVec3::new((c - b).perp_dot(p - b), (a - c).perp_dot(p - c), (b - a).perp_dot(p - a)) / all;
            (w.min_element() >= -ROOM).then(|| {
                let w = w.max(DVec3::ZERO);
                (self.corners[k][0] * w.x + self.corners[k][1] * w.y + self.corners[k][2] * w.z).normalize()
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Evenly spread places, a little off everything special.
    fn places(n: usize) -> impl Iterator<Item = DVec3> {
        (0..n).map(move |k| {
            let z = 1.0 - 2.0 * (k as f64 + 0.31) / n as f64;
            unit((z / (1.0 - z * z).sqrt()).atan_det(), 2.399963 * k as f64)
        })
    }

    fn maps() -> impl Iterator<Item = MapProjection> {
        ProjectionKind::ALL.into_iter().flat_map(|kind| {
            [(None, 0.0), (Some([0.0, 0.0]), 0.0), (Some([-23.0, 140.0]), 0.0), (Some([61.0, -75.0]), -120.0), (Some([90.0, 0.0]), 10.0)].map(|(middle, turn_deg)| {
                let plain = MapProjection::new(kind);
                MapProjection { middle_deg: middle.unwrap_or(plain.middle_deg), turn_deg, ..plain }
            })
        })
    }

    #[test]
    fn there_and_back() {
        for map in maps() {
            let p = map.projector();
            let mut seen = 0;
            for d in places(20_000) {
                let Some(at) = p.forward(d) else { continue };
                // The rim of the globe on paper is seen edge on: no picture could tell places there.
                if map.kind == Orthographic && at.length() > 1.0 - 1e-9 {
                    continue;
                }
                seen += 1;
                let back = p.inverse(at).unwrap_or_else(|| panic!("{map:?}: {d} at {at} has no way back"));
                let room = if map.kind == Orthographic { 1e-9 / (1.0 - at.length()).sqrt() } else { 1e-9 };
                assert!(back.distance(d) < room, "{map:?}: {d} at {at} came back {} off", back.distance(d));
            }
            let least = match map.kind {
                Orthographic => 9_900,
                // Everything north of 70° south of the middle, or the other way around.
                ConformalConic => 6_500,
                _ => 19_900,
            };
            assert!(seen >= least, "{map:?}: only {seen}");
        }
    }

    #[test]
    fn the_middle_is_in_the_middle_and_the_turn_is_on_top() {
        for map in maps().filter(|m| m.kind != Icosahedron) {
            let p = map.projector();
            let [lat, lon] = map.middle_deg.map(f64::to_radians);
            let out = unit(lat, lon);
            let at = p.forward(out).unwrap();
            assert!(at.length() < 1e-8, "{map:?}: {at}");
            if map.middle_deg[0] == 90.0 {
                continue; // no north there
            }
            let east = DVec3::new(-lon.sin_det(), lon.cos_det(), 0.0);
            let (s, c) = map.turn_deg.to_radians().sin_cos_det();
            let top = p.forward((out + (out.cross(east) * c + east * s) * 1e-6).normalize()).unwrap();
            assert!(top.y > 0.0 && top.x.abs() < 1e-4 * top.y, "{map:?}: {top}");
        }
    }

    /// How the map stretches along two directions at right angles, and the angle between them.
    fn stretching(p: &Projector, d: DVec3) -> (DVec2, DVec2) {
        let (q, h) = (p.turned(d), 1e-6);
        let (right, piece) = (q.any_orthonormal_vector(), p.piece_of(q));
        let at = |v: DVec3| (p.on_piece(piece, (q + v * h).normalize()) - p.on_piece(piece, (q - v * h).normalize())) / (2.0 * h);
        (at(right), at(q.cross(right)))
    }

    #[test]
    fn areas_and_angles_are_what_they_promise() {
        for map in maps() {
            let p = map.projector();
            for d in places(2_000) {
                let at = p.forward(d);
                if at.is_none() || p.turned(d).z.abs() > 0.9999 || (map.kind == Orthographic && at.unwrap().length() > 0.99) {
                    continue;
                }
                let (a, b) = stretching(&p, d);
                assert!(a.perp_dot(b) > 0.0, "{map:?} mirrors {d}");
                // Next to an edge of the die the two steps lie on different sides.
                if map.kind.true_areas() && p.turned(d).x > -0.999 {
                    assert!((a.perp_dot(b) - 1.0).abs() < 1e-3, "{map:?} at {d}: {}", a.perp_dot(b));
                }
                if map.kind.true_angles() {
                    assert!((a.length() / b.length() - 1.0).abs() < 1e-5 && a.dot(b).abs() < 1e-5 * a.length() * b.length(), "{map:?} at {d}");
                }
                if map.kind != Icosahedron {
                    assert!((p.stretch(d).unwrap() - a.perp_dot(b).sqrt()).abs() < 1e-3 * p.stretch(d).unwrap());
                }
            }
        }
    }

    /// Numbers from the books: Mollweide (table 42, there for a radius of 1/√2), sinusoidal,
    /// Mercator (table 11), Winkel's edge at the equator, Lambert's conic (page 295: 23° N 96° W,
    /// standard parallels 33° and 45°, at 35° N 75° W with radius 1).
    #[test]
    fn known_numbers() {
        let at = |kind, lat: f64, lon: f64| MapProjection { kind, ..Default::default() }.projector().forward(unit(lat.to_radians(), lon.to_radians())).unwrap();
        let near = |a: DVec2, x: f64, y: f64| assert!(a.distance(DVec2::new(x, y)) < 6e-6, "{a} is not {x}, {y}");
        near(at(Mollweide, 45.0, 90.0) / SQRT_2, 0.80591, 0.59204);
        near(at(Sinusoidal, 60.0, 100.0), 100f64.to_radians() * 0.5, 60f64.to_radians());
        near(at(Mercator, 35.0, 0.0), 0.0, 0.65284);
        near(at(WinkelTripel, 0.0, 179.9999999), 1.0 + FRAC_PI_2, 0.0);
        near(at(WinkelTripel, 90.0, 0.0), 0.0, FRAC_PI_2);
        near(at(PlateCarree, -30.0, -120.0), -120f64.to_radians(), -30f64.to_radians());
        let rise_of = |lat: f64| rise(lat.to_radians().sin_det(), lat.to_radians().cos_det());
        let n = (33f64.to_radians().cos_det() / 45f64.to_radians().cos_det()).ln_det() / (rise_of(45.0) - rise_of(33.0));
        let cone = Cone { n, a: 33f64.to_radians().cos_det() * (n * (rise_of(33.0) - rise_of(23.0))).exp_det(), q0: rise_of(23.0), ends: [-1.0, 1.0] };
        near(cone.forward(21f64.to_radians(), rise_of(35.0)), 0.2966785, 0.2462112);
    }

    /// The patches of a map put every place where the formulas do, and cover it.
    #[test]
    fn patches_are_the_map() {
        for map in maps() {
            let p = map.projector();
            let mut area = 0.0;
            for patch in p.patches() {
                let n = 40;
                let uv = |i: usize, j: usize| {
                    let share = |r: [f64; 2], k: usize| r[0] + (r[1] - r[0]) * k as f64 / n as f64;
                    p.patch_point(&patch, share(patch.u, i), share(patch.v, j))
                };
                for i in 0..n {
                    for j in 0..n {
                        if patch.triangle && i + j >= n {
                            continue;
                        }
                        let [a, b, c, d] = [uv(i, j).1, uv(i + 1, j).1, uv(i + 1, j + 1).1, uv(i, j + 1).1];
                        area += 0.5 * (b - a).perp_dot(d - a).abs();
                        if !patch.triangle || i + j + 1 < n {
                            area += 0.5 * (c - b).perp_dot(d - b).abs();
                        }
                        let inner = if patch.triangle { [0.3, 0.3] } else { [0.5, 0.5] };
                        let (dir, at) = p.patch_point(&patch, patch.u[0] + (patch.u[1] - patch.u[0]) * (i as f64 + inner[0]) / n as f64, patch.v[0] + (patch.v[1] - patch.v[0]) * (j as f64 + inner[1]) / n as f64);
                        let there = p.forward(dir).unwrap_or_else(|| panic!("{map:?} {patch:?} {dir}"));
                        let room = if map.kind == Orthographic { 1e-7 } else { 1e-9 };
                        assert!(there.distance(at) < room, "{map:?} {patch:?}: {there} {at}");
                    }
                }
            }
            let edge = p.outline();
            let want = 0.5 * (0..edge.len()).map(|k| edge[k].perp_dot(edge[(k + 1) % edge.len()])).sum::<f64>();
            assert!((area / want - 1.0).abs() < 5e-3, "{map:?}: {area} {want}");
        }
    }

    #[test]
    fn keys_are_unique() {
        for k in ProjectionKind::ALL {
            assert_eq!(ProjectionKind::from_key(k.key()), Some(k));
        }
    }
}
