//! The flat map on screen, in any projection: which part of it the view shows, from the planet to
//! the screen and back, moving and zooming, and the mesh the GPU draws it with.
//!
//! [`FlatMap`] is the state; [`FlatMap::on`] gives it a view of a certain shape, and that answers
//! everything the app asks. Positions on screen are viewport fractions: 0..1, y down.
//!
//! The plain grid is a case of its own, as it was before there were others: its shader works out
//! longitude and latitude for every pixel, it goes on beyond 180° in both directions, and its cut
//! is always opposite the middle of the view. The other maps are drawn as a mesh
//! (`docs/design/projections.md`).

use crate::earth_camera::dir;
use crate::MapView;
use bytemuck::{Pod, Zeroable};
use glam::{DVec2, DVec3};
use rg_geo::{MapProjection, Patch, ProjectionKind, Projector};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// Closest view: this much of the map from left to right, in planet radii.
const NEAREST: f64 = 0.002;
/// Around a whole map stays this much free, as a share of it.
const ROOM: f64 = 0.05;

/// How the view of a map moves.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Moves {
    /// The plain grid: over the paper, without end from west to east.
    Endless,
    /// From west to east the planet turns, and the view stays on the middle meridian, where north
    /// is up. From south to north the view moves over the paper.
    Turns,
    /// The planet turns any way: the middle of the view is the middle of the map.
    Rolls,
    /// Maps with gaps: the planet turns while the whole map is in view; closer the view moves over
    /// the paper, as the middle meridian runs through gaps.
    Slides,
}

/// Which map, and what the view shows of it.
#[derive(Clone, Debug, PartialEq)]
pub struct FlatMap {
    map: Projector,
    /// Place on paper in the middle of the view, planet radii. On the plain grid longitude and
    /// latitude.
    centre: DVec2,
    /// From the left to the right edge of the view, planet radii on paper.
    width: f64,
    /// Show the whole map, whatever shape the view has. Until the author zooms.
    whole: bool,
}

impl Default for FlatMap {
    fn default() -> Self {
        MapView::default().into()
    }
}

impl From<MapView> for FlatMap {
    fn from(v: MapView) -> Self {
        let map = MapProjection::new(ProjectionKind::PlateCarree).projector();
        Self { map, centre: DVec2::new(v.center_lon, v.center_lat), width: v.width_rad, whole: false }
    }
}

impl From<&MapView> for FlatMap {
    fn from(v: &MapView) -> Self {
        (*v).into()
    }
}

impl From<&FlatMap> for FlatMap {
    fn from(m: &FlatMap) -> Self {
        m.clone()
    }
}

impl FlatMap {
    /// The whole world in this projection.
    pub fn new(kind: ProjectionKind) -> Self {
        if kind == ProjectionKind::PlateCarree {
            return Self::default();
        }
        Self::of(MapProjection::new(kind))
    }

    /// The whole of this map. The plain grid only knows the longitude of its middle.
    pub fn of(what: MapProjection) -> Self {
        if what.kind == ProjectionKind::PlateCarree {
            return MapView { center_lon: what.middle_deg[1].to_radians(), ..Default::default() }.into();
        }
        Self { map: what.projector(), centre: DVec2::ZERO, width: TAU, whole: true }
    }

    pub fn kind(&self) -> ProjectionKind {
        self.map.what.kind
    }

    /// The plain grid's view; `None` for the other maps.
    pub fn plain(&self) -> Option<MapView> {
        (self.moves() == Moves::Endless).then_some(MapView { center_lon: self.centre.x, center_lat: self.centre.y, width_rad: self.width })
    }

    pub(crate) fn projector(&self) -> &Projector {
        &self.map
    }

    fn moves(&self) -> Moves {
        use ProjectionKind::*;
        match self.kind() {
            PlateCarree => Moves::Endless,
            Mercator | WinkelTripel | Mollweide | Sinusoidal | ConformalConic => Moves::Turns,
            Orthographic | AzimuthalEqualArea => Moves::Rolls,
            Goode | Icosahedron => Moves::Slides,
        }
    }

    /// In a view of this shape (width / height).
    pub fn on(&self, aspect: f64) -> FlatView<'_> {
        FlatView { map: self, half: DVec2::new(0.5, 0.5 / aspect.max(1e-3)) * self.width }
    }

    /// From the left to the right edge of the view, planet radii on paper.
    pub fn width_rad(&self) -> f64 {
        self.width
    }

    /// The width at which the whole map is in view.
    fn whole_width(&self, aspect: f64) -> f64 {
        if self.moves() == Moves::Endless {
            // Once around and no more: lines and names are drawn only once.
            return TAU;
        }
        let (lo, hi) = self.map.bounds();
        (hi.x - lo.x).max((hi.y - lo.y) * aspect) * (1.0 + ROOM)
    }

    fn widest(&self, aspect: f64) -> f64 {
        self.whole_width(aspect) * 1.2 / (1.0 + ROOM)
    }

    /// Once per frame: a map that is shown whole stays so when the window changes.
    pub fn fit(&mut self, aspect: f64) {
        if self.whole {
            self.width = self.whole_width(aspect);
            let (lo, hi) = self.map.bounds();
            self.centre = 0.5 * (lo + hi);
        }
    }

    /// Another kind of map of what is in view now.
    pub fn change(&mut self, kind: ProjectionKind, aspect: f64) {
        if kind == self.kind() {
            return;
        }
        let place = self.on(aspect).middle();
        let (lat, lon) = lat_lon(place);
        let far = self.width > 0.8 * self.whole_width(aspect);
        let ground = self.width / self.scale_at(place);
        *self = Self::of(MapProjection { middle_deg: [MapProjection::new(kind).middle_deg[0], lon.to_degrees()], ..MapProjection::new(kind) });
        if !far {
            self.look_at(lat, lon, 1.0, aspect);
            self.look_at(lat, lon, ground * self.scale_at(place), aspect);
        }
        self.fit(aspect);
    }

    /// By how much the map is larger around a place than its scale says, 1 where it leaves the
    /// place out. On the plain grid from west to east.
    pub fn scale_at(&self, place: DVec3) -> f64 {
        match self.moves() {
            Moves::Endless => 1.0 / place.z.clamp(-1.0, 1.0).asin().cos().max(0.1),
            _ => self.map.stretch(place).unwrap_or(1.0).clamp(0.05, 20.0),
        }
    }

    /// The width with which the view shows `across` radians of ground around a place.
    pub fn width_for(&self, lat: f64, lon: f64, across: f64) -> f64 {
        let mut there = self.clone();
        there.look_at(lat, lon, 1.0, 1.0);
        across * there.scale_at(dir(lat, lon))
    }

    /// Bring a place to the middle, with this `width_rad`.
    pub fn look_at(&mut self, lat: f64, lon: f64, width: f64, aspect: f64) {
        let widest = if self.moves() == Moves::Endless { TAU } else { self.whole_width(aspect) };
        self.width = width.clamp(NEAREST, widest);
        self.whole = false;
        let middle = self.map.what.middle_deg;
        match self.moves() {
            Moves::Endless => self.centre = DVec2::new(lon, lat.clamp(-1.5, 1.5)),
            Moves::Rolls => (self.map, self.centre) = (self.map.moved([lat.to_degrees(), lon.to_degrees()]), DVec2::ZERO),
            Moves::Turns => {
                self.map = self.map.moved([middle[0], lon.to_degrees()]);
                if self.kind() == ProjectionKind::ConformalConic && self.map.forward(dir(lat, lon)).is_none() {
                    // It is on the other hemisphere's cone.
                    self.map = self.map.moved([middle[0].abs().copysign(lat), lon.to_degrees()]);
                }
                // Mercator's map ends before the poles.
                let on_map = |deg: f64| self.map.forward(dir(lat.clamp(-deg.to_radians(), deg.to_radians()), lon));
                self.centre = DVec2::new(0.0, [90.0, 85.0, 70.0].into_iter().find_map(on_map).map_or(0.0, |p| p.y));
            }
            Moves::Slides => self.centre = self.map.forward(dir(lat, lon)).unwrap_or(DVec2::ZERO),
        }
        self.keep_in_view(aspect);
    }

    /// Not off the paper: with the whole map in view it stays in the middle, closer its edge can come
    /// up to a quarter into the view.
    fn keep_in_view(&mut self, aspect: f64) {
        if matches!(self.moves(), Moves::Endless | Moves::Rolls) {
            return;
        }
        let view = DVec2::new(self.width, self.width / aspect);
        let (lo, hi) = self.map.bounds();
        let more = |map: f64, view: f64| (0.5 * (map - view)).max(0.0) + 0.25 * view * ((map - view) / (0.2 * map)).clamp(0.0, 1.0);
        let (size, middle) = (hi - lo, 0.5 * (lo + hi));
        let room = DVec2::new(more(size.x, view.x), more(size.y, view.y));
        self.centre = self.centre.clamp(middle - room, middle + room);
        if self.moves() == Moves::Turns {
            self.centre.x = 0.0;
        }
    }

    /// Drag what is under one point of the view to another.
    pub fn drag(&mut self, from: [f64; 2], to: [f64; 2], aspect: f64) {
        let by = (DVec2::from(to) - DVec2::from(from)) * DVec2::new(self.width, -self.width / aspect);
        match self.moves() {
            Moves::Endless => {
                self.centre.x = (self.centre.x - by.x + PI).rem_euclid(TAU) - PI;
                self.centre.y = (self.centre.y - by.y).clamp(-1.5, 1.5);
            }
            Moves::Slides if self.width < 0.98 * self.whole_width(aspect) => {
                self.centre -= by;
                self.keep_in_view(aspect);
            }
            Moves::Slides => self.turn(-by.x),
            Moves::Turns | Moves::Rolls => match self.on(aspect).ground(from) {
                Some(place) => self.bring(place, to, aspect),
                None if self.moves() == Moves::Turns => {
                    self.turn(-by.x);
                    self.centre.y -= by.y;
                    self.keep_in_view(aspect);
                }
                None => self.roll(-by),
            },
        }
    }

    /// Closer (`factor` below 1) or farther. What is under `at` stays there.
    pub fn zoom(&mut self, factor: f64, at: [f64; 2], aspect: f64) {
        let place = self.on(aspect).ground(at);
        let before = self.width;
        let widest = if self.moves() == Moves::Endless { TAU } else { self.widest(aspect) };
        self.width = (self.width * factor).clamp(NEAREST, widest);
        self.whole = false;
        let off = DVec2::new(at[0] - 0.5, (0.5 - at[1]) / aspect);
        match self.moves() {
            Moves::Endless => {
                self.centre += off * (before - self.width);
                self.centre.x = (self.centre.x + PI).rem_euclid(TAU) - PI;
                self.centre.y = self.centre.y.clamp(-1.5, 1.5);
            }
            Moves::Slides => {
                self.centre += off * (before - self.width);
                self.keep_in_view(aspect);
            }
            Moves::Turns | Moves::Rolls => match place {
                Some(place) => self.bring(place, at, aspect),
                None => self.keep_in_view(aspect),
            },
        }
    }

    /// Turn the planet so that what is `by` radians east of the middle comes there.
    fn turn(&mut self, by: f64) {
        let [lat, lon] = self.map.what.middle_deg;
        self.map = self.map.moved([lat, wrap(lon.to_radians() + by).to_degrees()]);
    }

    /// Turn the planet so that what is at `p` on paper comes to the middle, north up.
    fn roll(&mut self, p: DVec2) {
        // Not from too near the rim: there a step on paper is a leap on the planet.
        let reach = self.map.bounds().1.x * 0.7;
        if let Some((lat, lon)) = self.map.inverse(p.clamp_length_max(reach)).map(lat_lon) {
            self.map = self.map.moved([lat.to_degrees().clamp(-90.0, 90.0), lon.to_degrees()]);
        }
    }

    /// Turn the planet and move the view so that a place comes to `at`, or as near as it can.
    fn bring(&mut self, place: DVec3, at: [f64; 2], aspect: f64) {
        let off = DVec2::new(at[0] - 0.5, (0.5 - at[1]) / aspect) * self.width;
        if self.moves() == Moves::Rolls {
            // Around the middle, paper and planet move alike, so what is left soon gets small.
            for _ in 0..40 {
                let Some(p) = self.map.forward(place) else { return };
                let left = p - off;
                if left.length() < 1e-7 * self.width {
                    break;
                }
                self.roll(left);
            }
            return;
        }
        let (lat, lon) = lat_lon(place);
        let middle = self.map.what.middle_deg[1].to_radians();
        let paper = |east: f64| self.map.forward(dir(lat, middle + east));
        // How far east of the middle the place has to lie. Further east is further right (on the cone
        // only until the meridians run level).
        let far = if self.kind() == ProjectionKind::ConformalConic { 2.2 } else { PI - 1e-9 };
        let (mut west, mut east) = (-far, far);
        for _ in 0..50 {
            let half = 0.5 * (west + east);
            let Some(p) = paper(half) else { return };
            if p.x < off.x { west = half } else { east = half }
        }
        let Some(p) = paper(west) else { return };
        self.centre.y = p.y - off.y;
        self.turn(lon - middle - west);
        self.keep_in_view(aspect);
    }
}

/// A [`FlatMap`] in a view of a certain shape.
#[derive(Clone, Copy)]
pub struct FlatView<'a> {
    map: &'a FlatMap,
    /// Half the view's size on paper.
    half: DVec2,
}

impl FlatView<'_> {
    fn on_screen(&self, p: DVec2) -> [f64; 2] {
        let p = (p - self.map.centre) / self.half;
        [0.5 + 0.5 * p.x, 0.5 - 0.5 * p.y]
    }

    /// Where a direction (length 1) is on screen, also outside the view. `None`: not on this map.
    pub fn at(&self, d: DVec3) -> Option<[f64; 2]> {
        let p = if self.map.moves() == Moves::Endless {
            let (lat, lon) = lat_lon(d);
            DVec2::new(self.map.centre.x + wrap(lon - self.map.centre.x), lat)
        } else {
            self.map.map.forward(d)?
        };
        Some(self.on_screen(p))
    }

    /// The direction under a point of the view, or `None` beside the map.
    pub fn ground(&self, [fx, fy]: [f64; 2]) -> Option<DVec3> {
        let p = self.map.centre + DVec2::new(2.0 * fx - 1.0, 1.0 - 2.0 * fy) * self.half;
        if self.map.moves() == Moves::Endless {
            return (p.y.abs() <= FRAC_PI_2).then(|| dir(p.y, p.x));
        }
        self.map.map.inverse(p)
    }

    /// Does a rectangle on the screen (its corners one after the other) lie on the map with all of it?
    /// Else it would stick out beside the paper or lie across a gap.
    pub fn holds(&self, corners: [[f64; 2]; 4]) -> bool {
        use ProjectionKind::*;
        if corners.iter().any(|c| self.ground(*c).is_none()) {
            return false;
        }
        if !matches!(self.map.kind(), Goode | Icosahedron | Sinusoidal | ConformalConic) {
            return true; // no map of these goes inwards anywhere, so the corners are enough
        }
        // The paper goes in between the corners: a look every hundredth of the view along the sides.
        let sides = (0..4).map(|k| (DVec2::from(corners[k]), DVec2::from(corners[(k + 1) % 4])));
        sides.into_iter().all(|(a, b)| {
            let n = (a.distance(b) / 0.01).ceil().clamp(1.0, 200.0);
            (1..n as u32).all(|k| self.ground(a.lerp(b, k as f64 / n).to_array()).is_some())
        })
    }

    /// Which way north is on the screen at a place on the map, of length 1, y up.
    ///
    /// Where the map shears the ground, east and north aren't at right angles. Then it is the turn
    /// that suits both best, so that light from the upper left looks right on slopes of any direction.
    pub fn north(&self, d: DVec3) -> DVec2 {
        if self.map.moves() == Moves::Endless {
            return DVec2::Y;
        }
        let Some([right, up]) = self.map.map.slopes(d) else { return DVec2::Y };
        // Steps on paper to the east and the north. How east and north grow with a step on paper is the
        // other way round: the inverse matrix, whose best turn has the same angle.
        DVec2::new(up.x - right.y, up.y + right.x).normalize_or(DVec2::Y)
    }

    /// One of the maps seen from one side, with a rim instead of cuts?
    pub(crate) fn is_round(&self) -> bool {
        self.map.moves() == Moves::Rolls
    }

    /// On how many pieces of the map does the ground within `radius` radians of `centre` lie? 0 if none
    /// of it is in view. It can say too many, not too few (but for slivers).
    pub(crate) fn pieces_shown(&self, centre: DVec3, radius: f64) -> usize {
        let boxes = self.map.map.boxes(centre, radius);
        let shows = boxes.iter().any(|(lo, hi)| {
            let room = 0.3 * (*hi - *lo).max_element(); // for sides that bulge between the points
            (*lo - room - self.map.centre).cmple(self.half).all() && (*hi + room - self.map.centre).cmpge(-self.half).all()
        });
        if shows { boxes.len() } else { 0 }
    }

    /// Is a short line out of view? For lines on one piece of the map, by three of their points.
    pub(crate) fn hides(&self, points: [DVec3; 3]) -> bool {
        let at = points.map(|d| self.at(d));
        let [Some(a), Some(b), Some(c)] = at else { return false };
        (0..2).any(|k| {
            let (lo, hi) = (a[k].min(b[k]).min(c[k]), a[k].max(b[k]).max(c[k]));
            let room = 0.02 + (0..2).map(|k| (a[k] - b[k]).abs() + (b[k] - c[k]).abs()).sum::<f64>();
            lo - room > 1.0 || hi + room < 0.0
        })
    }

    /// Is there a gap on the map between two places next to each other? Nothing may be drawn from
    /// one to the other then.
    pub fn parted(&self, a: DVec3, b: DVec3) -> bool {
        if self.map.moves() == Moves::Endless {
            let [a, b] = [a, b].map(|d| wrap(d.y.atan2(d.x) - self.map.centre.x));
            return (a - b).abs() > PI;
        }
        if self.map.moves() != Moves::Turns {
            // Around the point opposite the middle of the round map a short way is a long one along the
            // rim, which a straight line would cut off. And a way through a corner of the die's net,
            // where several cuts end, may miss them all.
            let far = |p: DVec2, q: DVec2| p.distance(q) > (4.0 * a.distance(b)).max(0.02);
            if self.map.map.forward(a).zip(self.map.map.forward(b)).is_some_and(|(p, q)| far(p, q)) {
                return true;
            }
        }
        self.map.map.parted(a, b)
    }

    /// A line through places near each other, in parts: it ends at gaps and at the edge of the map.
    /// Left out is what is further than `margin` (viewport fractions) out of view.
    pub fn line(&self, points: impl IntoIterator<Item = DVec3>, margin: f64) -> Vec<Vec<[f64; 2]>> {
        let near = |a: [f64; 2], b: [f64; 2]| (0..2).all(|k| a[k].max(b[k]) > -margin && a[k].min(b[k]) < 1.0 + margin);
        let mut out: Vec<Vec<[f64; 2]>> = Vec::new();
        let mut run: Vec<[f64; 2]> = Vec::new();
        let mut lift = |run: &mut Vec<[f64; 2]>| {
            if run.len() > 1 {
                out.push(std::mem::take(run));
            }
            run.clear();
        };
        // A place exactly on a cut can be drawn on either side of it: is the pen on the other one?
        let elsewhere = |run: &[[f64; 2]], p: [f64; 2]| run.last().is_some_and(|q| (q[0] - p[0]).abs().max((q[1] - p[1]).abs()) * self.map.width > 1e-6);
        let mut last: Option<(DVec3, Option<[f64; 2]>)> = None;
        for d in points {
            let p = self.at(d);
            let Some((from, before)) = last.replace((d, p)) else { continue };
            let Some(shown) = before.or(p) else { continue };
            if !near(before.unwrap_or(shown), p.unwrap_or(shown)) {
                // On the plain grid a line across its seam is far out on both sides: never `near` alone.
                if !self.parted(from, d) {
                    lift(&mut run);
                    continue;
                }
            }
            if let (Some(a), Some(b)) = (before, p)
                && !self.parted(from, d)
            {
                if elsewhere(&run, a) {
                    lift(&mut run);
                }
                if run.is_empty() {
                    run.push(a);
                }
                run.push(b);
                continue;
            }
            if self.map.moves() == Moves::Endless {
                lift(&mut run);
                continue;
            }
            // Up to the edge, and on from there on the other side.
            let pieces = self.map.map.line(&[from, d], false).pieces;
            let count = pieces.len();
            for (k, mut piece) in pieces.into_iter().enumerate() {
                // (Such a way through a corner.)
                let jump = piece.windows(2).position(|w| w[0].distance(w[1]) > 0.1);
                piece.truncate(jump.map_or(usize::MAX, |k| k + 1));
                if k > 0 || before.is_none() {
                    lift(&mut run);
                }
                if elsewhere(&run, self.on_screen(piece[0])) {
                    lift(&mut run);
                }
                let skip = usize::from(!run.is_empty()); // the run ends where the piece starts
                run.extend(piece.into_iter().skip(skip).map(|q| self.on_screen(q)));
                if k + 1 < count || p.is_none() {
                    lift(&mut run);
                }
            }
        }
        lift(&mut run);
        out
    }

    /// What lies in the middle of the view, or nearest to it.
    pub fn middle(&self) -> DVec3 {
        if let Some(d) = self.ground([0.5, 0.5]) {
            return d;
        }
        let far = |p: &[f64; 2]| (p[0] - 0.5).powi(2) + (p[1] - 0.5).powi(2);
        let mut all: Vec<[f64; 2]> = (0..289).map(|k| [(k % 17) as f64 / 16.0, (k / 17) as f64 / 16.0]).collect();
        all.sort_by(|a, b| far(a).total_cmp(&far(b)));
        let [lat, lon] = self.map.map.what.middle_deg;
        all.into_iter().find_map(|p| self.ground(p)).unwrap_or(dir(lat.to_radians(), lon.to_radians()))
    }

    /// Everything in view is at most this far from [`Self::middle`], radians.
    pub fn reach(&self) -> f64 {
        if self.map.moves() == Moves::Endless {
            return self.map.width;
        }
        let middle = self.middle();
        let mut most = 0f64;
        for k in 0..81 {
            match self.ground([(k % 9) as f64 / 8.0, (k / 9) as f64 / 8.0]) {
                Some(d) => most = most.max(d.angle_between(middle)),
                None => return PI, // an edge is in view, and what is behind it can be anywhere
            }
        }
        (1.15 * most).min(PI)
    }

    /// Ground from the left to the right edge of the view if all of it were as in the middle,
    /// radians: from west to east.
    pub fn ground_across(&self) -> f64 {
        const STEP: f64 = 0.01;
        match (self.ground([0.5 - STEP, 0.5]), self.ground([0.5 + STEP, 0.5])) {
            (Some(a), Some(b)) if !self.parted(a, b) => a.angle_between(b) / (2.0 * STEP),
            _ => self.map.width,
        }
    }

    /// How strongly to write there: on the globe on paper, names fade out towards the rim, where
    /// the ground turns away.
    pub fn strength(&self, d: DVec3) -> f64 {
        if self.map.kind() != ProjectionKind::Orthographic {
            return 1.0;
        }
        let [lat, lon] = self.map.map.what.middle_deg.map(f64::to_radians);
        ((75.0 - d.angle_between(dir(lat, lon)).to_degrees()) / 10.0).clamp(0.0, 1.0)
    }
}

pub(crate) fn lat_lon(d: DVec3) -> (f64, f64) {
    (d.z.clamp(-1.0, 1.0).asin(), d.y.atan2(d.x))
}

fn wrap(a: f64) -> f64 {
    (a + PI).rem_euclid(TAU) - PI
}

// ---------------------------------------------------------------- the mesh

/// The mesh is drawn in blocks of so many cells a side, all with the same indices.
pub(crate) const BLOCK: u32 = 8;

#[repr(C)]
#[derive(Clone, Copy, Debug, Pod, Zeroable)]
pub(crate) struct FlatVertex {
    /// In the view: -1..1, y up.
    at: [f32; 2],
    up: [f32; 3],
}

#[derive(Default)]
pub(crate) struct FlatMesh {
    pub vertices: Vec<FlatVertex>,
    /// For each block of `(BLOCK + 1)²` vertices: is it only the half below its diagonal?
    pub halves: Vec<bool>,
}

/// Two triangles a cell, and for blocks on a triangle's long side only the cells below the diagonal.
pub(crate) fn block_indices(half: bool) -> Vec<u16> {
    let row = BLOCK as u16 + 1;
    let mut out = Vec::new();
    for j in 0..BLOCK as u16 {
        for i in 0..BLOCK as u16 {
            let a = j * row + i;
            if !half || i + j < BLOCK as u16 {
                out.extend([a, a + 1, a + row]);
            }
            if !half || i + j + 1 < BLOCK as u16 {
                out.extend([a + 1, a + row + 1, a + row]);
            }
        }
    }
    out
}

/// The part of the map in view, `wide_px` pixels wide. All cells are of one level, so that there
/// are no cracks between them.
///
/// Inside a cell the place is interpolated. A straight step of h on a ball is off by h²/8, so cells
/// may cover more pixels the closer the view is.
pub(crate) fn mesh(view: &FlatView, wide_px: f64) -> FlatMesh {
    let (map, centre) = (view.map.projector(), view.map.centre);
    let px_per_rad = wide_px / view.map.width;
    let cell_px = (1.6 * px_per_rad).sqrt().clamp(8.0, 64.0);
    let mut out = FlatMesh::default();
    let mut put = |d: DVec3, q: DVec2| out.vertices.push(FlatVertex { at: ((q - centre) / view.half).as_vec2().to_array(), up: d.as_vec3().to_array() });
    if view.map.moves() == Moves::Rolls && view.half.length() < 0.8 * map.bounds().1.x {
        // Without the rim: the view itself in squares. The patch of these maps is a disk around the
        // middle, whose cells get ever thinner towards it.
        let n = (view.half * 2.0 * px_per_rad / cell_px / BLOCK as f64).ceil().as_uvec2();
        for block in 0..n.x * n.y {
            for k in 0..(BLOCK + 1) * (BLOCK + 1) {
                let cell = BLOCK * glam::UVec2::new(block % n.x, block / n.x) + glam::UVec2::new(k % (BLOCK + 1), k / (BLOCK + 1));
                let p = centre + view.half * (2.0 * cell.as_dvec2() / (BLOCK * n).as_dvec2() - 1.0);
                put(map.inverse(p).unwrap_or(DVec3::ZERO), p);
            }
        }
        out.halves = vec![false; (n.x * n.y) as usize];
        return out;
    }
    let mut halves = Vec::new();
    let patches = map.patches();
    let sides_of = |p: &Patch| {
        let [nu, nv] = p.cells;
        let at = |i: u32, j: u32| map.patch_share(p, i as f64 / nu as f64, j as f64 / nv as f64).1;
        let sides = (0..nu).flat_map(|i| (0..nv).map(move |j| (i, j))).filter(|(i, j)| !p.triangle || i + j < nu);
        sides.flat_map(|(i, j)| [at(i, j).distance(at(i + 1, j)), at(i, j).distance(at(i, j + 1))]).collect::<Vec<f64>>()
    };
    let sides: Vec<f64> = patches.iter().flat_map(sides_of).collect();
    let side = 1.2 * (sides.iter().map(|s| s * s).sum::<f64>() / sides.len() as f64).sqrt();
    let level = (side * px_per_rad / cell_px).log2().ceil().clamp(BLOCK.ilog2() as f64, 26.0) as u32;
    for p in &patches {
        let n = p.cells.map(|c| c << level);
        let point = |i: u32, j: u32| map.patch_share(p, i as f64 / n[0] as f64, j as f64 / n[1] as f64);
        // Squares of cells: the lower left one, and how many a side.
        let mut open: Vec<[u32; 3]> = (0..p.cells[0]).flat_map(|i| (0..p.cells[1]).map(move |j| [i << level, j << level, 1 << level])).collect();
        while let Some([i, j, size]) = open.pop() {
            if p.triangle && i + j >= n[0] {
                continue;
            }
            let (mut lo, mut hi) = (DVec2::INFINITY, DVec2::NEG_INFINITY);
            for k in 0..9 {
                let q = point(i + k % 3 * size / 2, j + k / 3 * size / 2).1;
                (lo, hi) = (lo.min(q), hi.max(q));
            }
            // Room for sides that bulge between these points.
            let room = 0.3 * (hi - lo).max_element();
            if (lo - room - centre).cmpgt(view.half).any() || (hi + room - centre).cmplt(-view.half).any() {
                continue;
            }
            if size > BLOCK {
                let half = size / 2;
                open.extend([[i, j, half], [i + half, j, half], [i, j + half, half], [i + half, j + half, half]]);
                continue;
            }
            for b in 0..=BLOCK {
                for a in 0..=BLOCK {
                    let (d, q) = point(i + a, j + b);
                    put(d, q);
                }
            }
            halves.push(p.triangle && i + j + BLOCK >= n[0]);
        }
    }
    out.halves = halves;
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const ASPECT: f64 = 1.6;

    /// Every kind, whole and closer, in several places.
    fn maps() -> Vec<FlatMap> {
        let mut out = Vec::new();
        for kind in ProjectionKind::ALL {
            let mut m = FlatMap::new(kind);
            m.fit(ASPECT);
            out.push(m.clone());
            for (lat, lon, width) in [(0.7, 2.0, 1.2), (-0.4, -3.1, 0.2), (0.2, 0.5, 0.003)] {
                m.look_at(lat, lon, width, ASPECT);
                out.push(m.clone());
            }
        }
        out
    }

    fn off(a: [f64; 2], b: [f64; 2]) -> f64 {
        (a[0] - b[0]).hypot((a[1] - b[1]) / ASPECT)
    }

    #[test]
    fn from_the_screen_to_the_planet_and_back() {
        for m in maps() {
            let v = m.on(ASPECT);
            let mut found = 0;
            for k in 0..900 {
                let p = [(k % 30) as f64 / 29.0, (k / 30) as f64 / 29.0];
                if let Some(d) = v.ground(p) {
                    found += 1;
                    let q = v.at(d).unwrap();
                    // The plain grid goes on after a whole turn.
                    let turns = if m.plain().is_some() { ((p[0] - q[0]) * m.width / TAU).round() * TAU / m.width } else { 0.0 };
                    // A billionth of the planet's radius is 6 mm.
                    assert!(off(p, [q[0] + turns, q[1]]) * m.width < 1e-9, "{:?} {p:?} {q:?}", m.map.what);
                }
            }
            assert!(found > 300, "{:?} at {:?}, {} wide: {found}", m.map.what, m.centre, m.width);
        }
    }

    #[test]
    fn a_place_looked_at_is_in_the_middle() {
        for kind in ProjectionKind::ALL {
            for (lat, lon) in [(0.7, 2.0), (-0.9, -3.1), (0.1, 0.0)] {
                let mut m = FlatMap::new(kind);
                m.look_at(lat, lon, 0.3, ASPECT);
                let p = m.on(ASPECT).at(dir(lat, lon)).unwrap();
                // Near an edge the maps with gaps don't centre it.
                let most = if m.moves() == Moves::Slides { 0.5 } else { 1e-9 };
                assert!(off(p, [0.5, 0.5]) <= most, "{kind:?} {lat} {lon}: {p:?}");
            }
        }
    }

    #[test]
    fn zooming_keeps_what_is_under_the_pointer() {
        for kind in ProjectionKind::ALL {
            let mut m = FlatMap::new(kind);
            m.fit(ASPECT);
            // Past the zoom at which the map stops being held in the middle of the view.
            m.zoom(0.45, [0.5, 0.5], ASPECT);
            for at in [[0.55, 0.45], [0.35, 0.6]] {
                let mut m = m.clone();
                let place = m.on(ASPECT).ground(at).unwrap();
                for _ in 0..30 {
                    m.zoom(0.85, at, ASPECT);
                    let p = m.on(ASPECT).at(place).unwrap();
                    assert!(off(p, at) < 2e-4, "{kind:?} at {at:?}, {} wide: {p:?}", m.width);
                }
            }
        }
    }

    #[test]
    fn dragging_moves_what_was_grabbed() {
        for kind in ProjectionKind::ALL {
            let mut m = FlatMap::new(kind);
            m.fit(ASPECT);
            m.zoom(0.3, [0.5, 0.5], ASPECT);
            let place = m.on(ASPECT).ground([0.4, 0.5]).unwrap();
            for k in 0..10 {
                let x = 0.4 + 0.02 * k as f64;
                m.drag([x, 0.5], [x + 0.02, 0.5], ASPECT);
            }
            let p = m.on(ASPECT).at(place).unwrap();
            assert!(off(p, [0.6, 0.5]) < 2e-3, "{kind:?}: {p:?}");
        }
    }

    #[test]
    fn dragging_the_whole_map_turns_the_planet() {
        for kind in ProjectionKind::ALL {
            let mut m = FlatMap::new(kind);
            m.fit(ASPECT);
            let before = m.on(ASPECT).middle();
            m.drag([0.5, 0.5], [0.4, 0.5], ASPECT);
            let (_, lon) = lat_lon(m.on(ASPECT).middle());
            assert!(m.on(ASPECT).middle().angle_between(before) > 0.2 && lon > 0.2, "{kind:?}: {lon}");
        }
    }

    /// No part of a line runs across a gap: neighbouring points stay near each other on the planet.
    #[test]
    fn lines_break_at_the_edge() {
        for m in maps() {
            let v = m.on(ASPECT);
            for tilt in [0.0, 0.4, 1.1] {
                let ring = (0..=720).map(|k| {
                    let (s, c) = (k as f64 * TAU / 720.0).sin_cos();
                    DVec3::new(c, s * f64::cos(tilt), s * f64::sin(tilt))
                });
                for run in v.line(ring, 0.1) {
                    for w in run.windows(2) {
                        let long = off(w[0], w[1]) * m.width;
                        assert!(long < 0.12, "{:?}: {long}", m.map.what);
                        // Its middle is on the map, unless it runs along the edge.
                        let half = [0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])];
                        let near = [(0.0, 0.0), (0.01, 0.0), (-0.01, 0.0), (0.0, 0.01), (0.0, -0.01)];
                        assert!(near.iter().any(|n| v.ground([half[0] + n.0 / m.width, half[1] + n.1 / m.width]).is_some()), "{:?}", m.map.what);
                    }
                }
            }
        }
    }

    /// The mesh covers the map, and says of every point the place that `ground` says.
    #[test]
    fn the_mesh_is_the_map() {
        const WIDE: f64 = 1600.0;
        for m in maps().into_iter().filter(|m| m.plain().is_none()) {
            let v = m.on(ASPECT);
            let mesh = mesh(&v, WIDE);
            let row = BLOCK as usize + 1;
            let (mut worst, mut spot) = (0f64, (0.0, 0.0));
            for (b, half) in mesh.halves.iter().enumerate() {
                let block = &mesh.vertices[b * row * row..][..row * row];
                for t in block_indices(*half).chunks(3) {
                    let [p, q, r] = [0, 1, 2].map(|k| block[t[k] as usize]);
                    let mean = |f: &dyn Fn(&FlatVertex) -> f64| (f(&p) + f(&q) + f(&r)) / 3.0;
                    let at = [0.5 + 0.5 * mean(&|v| v.at[0] as f64), 0.5 - 0.5 * mean(&|v| v.at[1] as f64)];
                    let up = DVec3::new(mean(&|v| v.up[0] as f64), mean(&|v| v.up[1] as f64), mean(&|v| v.up[2] as f64)).normalize();
                    // (The land opposite the middle of the whole-planet disk is two pixels wide
                    // around its rim: what is where in there can't be seen.)
                    let rim = m.kind() == ProjectionKind::AzimuthalEqualArea && up.dot(v.middle()) < -0.98;
                    if at.iter().all(|a| (0.0..=1.0).contains(a)) && v.ground(at).is_some() && !rim {
                        // On the screen, or on the ground if that is less: a pole may be a line on the
                        // map, but is one place, and at the rim of a globe a pixel is a long way.
                        // In the last cells there it may be 2 pixels, on Mollweide's ellipse,
                        // and near that rim.
                        let most = if up.z.abs() > 0.98 || up.dot(v.middle()) < -0.9 { 2.0 } else { 0.8 };
                        let there = up.angle_between(v.ground(at).unwrap()) / m.width;
                        let miss = v.at(up).map_or(there, |p| off(p, at).min(there)) * WIDE / most;
                        if miss > worst {
                            (worst, spot) = (miss, lat_lon(up));
                        }
                    }
                }
            }
            assert!(worst < 1.0, "{:?} {} wide: off at {spot:?}, {worst} times what may be", m.map.what, m.width);
            assert!(mesh.halves.len() < 1200, "{:?} {} wide: {} blocks", m.map.what, m.width, mesh.halves.len());
            // Every place in view is in some triangle.
            let inside = |at: [f64; 2]| {
                let p = DVec2::new(2.0 * at[0] - 1.0, 1.0 - 2.0 * at[1]);
                mesh.halves.iter().enumerate().any(|(b, half)| {
                    let block = &mesh.vertices[b * row * row..][..row * row];
                    block_indices(*half).chunks(3).any(|t| {
                        let [a, b, c] = [0, 1, 2].map(|k| glam::Vec2::from(block[t[k] as usize].at).as_dvec2());
                        let s = [(a, b), (b, c), (c, a)].map(|(a, b)| (b - a).perp_dot(p - a));
                        s.iter().all(|s| *s >= -1e-9) || s.iter().all(|s| *s <= 1e-9)
                    })
                })
            };
            for k in 0..120 {
                let at = [(k % 12) as f64 / 11.0, (k / 12) as f64 / 9.0];
                // A pixel inside the edge.
                let on = [(0.0, 0.0), (1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)].iter().all(|n| v.ground([at[0] + n.0 / WIDE, at[1] + n.1 / WIDE]).is_some());
                assert!(!on || inside(at), "{:?} {} wide: a hole at {at:?}", m.map.what, m.width);
            }
        }
    }

    /// Places all over the planet.
    fn everywhere(n: usize) -> impl Iterator<Item = DVec3> {
        (0..n).map(move |k| dir((1.0 - 2.0 * (k as f64 + 0.5) / n as f64).asin(), wrap(k as f64 * 2.4)))
    }

    #[test]
    fn north_is_where_the_map_climbs() {
        for m in maps() {
            let v = m.on(ASPECT);
            for d in everywhere(300) {
                let (lat, lon) = lat_lon(d);
                let up = dir(lat + 1e-4, lon);
                let (Some(a), Some(b)) = (v.at(d), v.at(up)) else { continue };
                if lat.abs() > 1.4 || v.parted(d, up) {
                    continue;
                }
                let climb = DVec2::new((b[0] - a[0]) * ASPECT, a[1] - b[1]).normalize();
                // The same on maps with true angles; up to half the shear off on the others.
                let most = if matches!(m.kind(), ProjectionKind::Mercator | ProjectionKind::ConformalConic) { 1e-3 } else { 0.6 };
                let rim = m.map.stretch(d).is_none_or(|s| s < 0.5) || d.dot(v.middle()) < 0.6 && m.moves() == Moves::Rolls;
                assert!(rim || v.north(d).angle_to(climb).abs() < most, "{:?} at {lat} {lon}: {} instead of {climb}", m.map.what, v.north(d));
            }
        }
    }

    #[test]
    fn what_is_in_view_may_show() {
        for m in maps().into_iter().filter(|m| m.plain().is_none()) {
            let v = m.on(ASPECT);
            let mut hidden = 0;
            for middle in everywhere(400) {
                let shows = v.pieces_shown(middle, 0.12) > 0;
                hidden += usize::from(!shows);
                let side = middle.any_orthonormal_vector();
                for k in 0..40 {
                    let turn = glam::DQuat::from_axis_angle(middle, k as f64 * 2.4) * side;
                    let r = 0.115 * ((k as f64 + 0.5) / 40.0).sqrt();
                    let d = middle * r.cos() + turn * r.sin();
                    let seen = v.at(d).is_some_and(|p| p.iter().all(|a| (0.0..=1.0).contains(a)));
                    assert!(shows || !seen, "{:?} {} wide: {d} is in view", m.map.what, m.width);
                }
            }
            if m.width < 0.5 {
                assert!(hidden > 300, "{:?} {} wide: only {hidden} left out", m.map.what, m.width);
            }
        }
    }

    #[test]
    fn a_name_across_a_gap_is_not_on_the_map() {
        let mut m = FlatMap::new(ProjectionKind::Goode);
        m.fit(ASPECT);
        let v = m.on(ASPECT);
        // Around 40° S the ground west and east of the gap at 100° W.
        let [west, east] = [-115f64, -85.0].map(|lon| v.at(dir(-40f64.to_radians(), lon.to_radians())).unwrap());
        let name = |a: [f64; 2], b: [f64; 2]| v.holds([a, b, [b[0], b[1] + 0.01], [a[0], a[1] + 0.01]]);
        assert!(!name(west, east));
        assert!(name(west, [west[0] - 0.02, west[1]]));
    }
}
