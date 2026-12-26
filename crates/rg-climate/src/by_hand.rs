//! Climate by hand: what an author changes in it (`docs/design/layers-and-climate-by-hand.md`).
//!
//! Two kinds, which work at different moments:
//! - **Paint** ("5 °C warmer here, a third less rain") is laid over the finished climate. It gives
//!   exactly what was asked for, there and nowhere else.
//! - **Causes** (a warm or cold current) go into the physics. The wind then decides how far the
//!   warmth reaches, and what it does to the rain.
//!
//! An edit is stored as what the author drew, never as the climate it led to, so it survives a
//! new "Generate" and can be taken back.

use crate::grid::LatLonGrid;
use crate::koppen::Koppen;
use crate::physics::{climate_pushed, Push};
use crate::types::{ClimateFields, ClimateInput, Months, PlanetParams};
use glam::DVec3;
use rg_geo::DetMath;
use rg_noise::{salt, Fbm};
use serde::{Deserialize, Serialize};
use std::f64::consts::{PI, TAU};

/// All an author has changed, in the order it was done.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ClimateEdits {
    pub edits: Vec<ClimateEdit>,
    /// Rivers and erosion feel them too, the next time the world is generated. Off: the land
    /// stays the same, and only its climate, its plants and its people change.
    pub shapes_land: bool,
}

/// One stroke. Bound to its seed and switched on and off like those of mountains
/// (`rg_tectonics::by_hand::Edit`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ClimateEdit {
    /// Its number in this world; never used twice.
    pub id: u32,
    /// The seed it was made on: it applies only there. None = on every seed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seed: Option<u64>,
    /// Switched off in the list: kept but not applied.
    #[serde(default = "yes")]
    pub enabled: bool,
    /// Places on the globe (unit vectors). One alone makes a round patch.
    pub path: Vec<DVec3>,
    /// From one side to the other, km. The change is full in about the middle half and fades out to
    /// the sides, along an edge that wanders a little.
    pub width_km: f64,
    pub change: Change,
}

fn yes() -> bool {
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Change {
    /// So many °C warmer (below 0: colder), and `rain` times as much rain and snow.
    Paint { warmer_c: f32, rain: f32, season: Season },
    /// A current in the sea from the first to the last point of the line, about so much warmer
    /// than the water there was (below 0: colder).
    Current { warmer_c: f32 },
}

/// When painted changes count: each place's own summer and winter.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Season {
    #[default]
    AllYear,
    Summer,
    Winter,
}

impl Season {
    /// How much of the change a month gets, 0 to 1: all of it in the middle of the season, none
    /// in the middle of the other one.
    fn weight(self, month: usize, north: bool) -> f32 {
        // Middle of July, or of January.
        let summer = (0.5 + 0.5 * ((month as f64 - if north { 6.0 } else { 0.0 }) / 12.0 * TAU).cos_det()) as f32;
        match self {
            Season::AllYear => 1.0,
            Season::Summer => summer,
            Season::Winter => 1.0 - summer,
        }
    }
}

/// The least and the most an edit may ask for. More makes no climate.
pub const WARMER_C: [f32; 2] = [-30.0, 30.0];
pub const RAIN_TIMES: [f32; 2] = [0.0, 8.0];
/// The climate's cells are about 110 km wide: a narrower stroke gets less than was asked for.
pub const WIDTH_KM: [f64; 2] = [100.0, 10_000.0];

impl ClimateEdit {
    /// Does it apply to a world with this seed?
    pub fn applies(&self, seed: u64) -> bool {
        self.enabled && self.seed.is_none_or(|s| s == seed)
    }

    /// Paint is laid over the finished climate; anything else goes into the physics.
    pub fn is_paint(&self) -> bool {
        matches!(self.change, Change::Paint { .. })
    }

    /// What is wrong with it, in words for the author. Damaged files and agents can bring anything.
    pub fn check(&self) -> Result<(), String> {
        if self.path.is_empty() || self.path.len() > 20_000 {
            return Err("The stroke needs between 1 and 20,000 points.".into());
        }
        if self.path.iter().any(|p| !p.is_finite() || (p.length() - 1.0).abs() > 1e-3) {
            return Err("The stroke has a point that isn't on the globe.".into());
        }
        if !(WIDTH_KM[0]..=WIDTH_KM[1]).contains(&self.width_km) {
            return Err(format!("The width has to be between {} and {} km.", WIDTH_KM[0], WIDTH_KM[1]));
        }
        let (warmer_c, rain) = match self.change {
            Change::Paint { warmer_c, rain, .. } => (warmer_c, rain),
            Change::Current { .. } if self.path.len() < 2 => return Err("A current needs a line, not a dot.".into()),
            Change::Current { warmer_c } => (warmer_c, 1.0),
        };
        if !(WARMER_C[0]..=WARMER_C[1]).contains(&warmer_c) {
            return Err(format!("It can get at most {} °C warmer or colder.", WARMER_C[1]));
        }
        if !(RAIN_TIMES[0]..=RAIN_TIMES[1]).contains(&rain) {
            return Err(format!("Rain can be from {} to {} times what it was.", RAIN_TIMES[0], RAIN_TIMES[1]));
        }
        Ok(())
    }
}

impl ClimateEdits {
    pub fn is_empty(&self) -> bool {
        self.edits.is_empty()
    }

    /// The edits that count on this world. Broken ones are left out.
    pub fn on(&self, seed: u64) -> impl Iterator<Item = &ClimateEdit> {
        self.edits.iter().filter(move |e| e.applies(seed) && e.check().is_ok())
    }

    /// Whether anything is different on this world because of them.
    pub fn any_on(&self, seed: u64) -> bool {
        self.on(seed).next().is_some()
    }

    /// Adds a stroke for this seed and returns its number, or what is wrong with it.
    pub fn add(&mut self, path: Vec<DVec3>, width_km: f64, change: Change, seed: u64) -> Result<u32, String> {
        let last = self.edits.iter().map(|e| e.id).max().unwrap_or(0);
        let id = last.checked_add(1).ok_or("This world's strokes have run out of numbers.")?;
        let edit = ClimateEdit { id, seed: Some(seed), enabled: true, path: thinned(path, width_km / 16.0), width_km, change };
        edit.check()?;
        self.edits.push(edit);
        Ok(id)
    }

    pub fn remove(&mut self, id: u32) {
        self.edits.retain(|e| e.id != id);
    }

    fn painted(&self, seed: u64) -> impl Iterator<Item = (&ClimateEdit, f32, f32, Season)> {
        self.on(seed).filter_map(|e| match e.change {
            Change::Paint { warmer_c, rain, season } => Some((e, warmer_c, rain, season)),
            _ => None,
        })
    }

    /// Those that go into the physics. If only paint changed, [`repaint`] is enough, and that
    /// takes no time.
    pub fn causes(&self, seed: u64) -> Vec<&ClimateEdit> {
        self.on(seed).filter(|e| !e.is_paint()).collect()
    }

    /// What shapes the land, if that is asked for: the edits, or none.
    pub fn for_land(&self) -> ClimateEdits {
        if self.shapes_land && !self.is_empty() { self.clone() } else { Default::default() }
    }
}

/// A freehand stroke has points every few pixels; the climate's cells are 100 km wide.
fn thinned(path: Vec<DVec3>, step_km: f64) -> Vec<DVec3> {
    let far = step_km.max(5.0) / 6371.0;
    let mut out: Vec<DVec3> = Vec::new();
    let last = path.last().copied();
    for p in path {
        if out.last().is_none_or(|&q| p.distance(q) >= far) {
            out.push(p);
        }
    }
    if let (Some(end), Some(kept)) = (last, out.last().copied())
        && kept != end
    {
        if out.len() > 1 { *out.last_mut().expect("not empty") = end } else { out.push(end) }
    }
    out
}

/// The place at a latitude and longitude in degrees.
pub fn dir_of([lat, lon]: [f64; 2]) -> DVec3 {
    let ((sa, ca), (so, co)) = (lat.to_radians().sin_cos_det(), lon.to_radians().sin_cos_det());
    DVec3::new(ca * co, ca * so, sa)
}

/// Where the edge lies furthest out it is the radius divided by this; furthest in, by as much
/// above 1.
const NEAREST_EDGE: f64 = 0.82;
/// Noise stream for the edges of strokes.
const STREAM_EDGE: u32 = 0xED6E;

/// An edit's stroke, ready to be asked about places.
pub struct Brush {
    points: Vec<DVec3>,
    radius: f64,
    /// Its edge wanders: a circle of ice in the sea looks drawn.
    edge: Fbm,
    salt: u32,
    /// A circle around all of it, to be quick about places far away.
    middle: DVec3,
    reach: f64,
    cos_reach: f64,
}

impl Brush {
    pub fn new(edit: &ClimateEdit, planet_radius_m: f64) -> Self {
        let points: Vec<DVec3> = edit.path.iter().map(|p| p.normalize()).collect();
        let radius = 0.5 * edit.width_km * 1000.0 / planet_radius_m;
        let middle = points.iter().sum::<DVec3>().normalize_or(points[0]);
        let farthest = points.iter().map(|p| p.angle_between(middle)).fold(0.0, f64::max);
        // A segment can bulge out of the circle around its ends, by less than half its length.
        let bulge = points.windows(2).map(|w| w[0].angle_between(w[1])).fold(0.0, f64::max) / 2.0;
        let reach = (farthest + bulge + radius / NEAREST_EDGE).min(PI);
        let edge = Fbm { octaves: 4, frequency: 1.3 / radius, lacunarity: 2.0, gain: 0.5 };
        Self { points, radius, edge, salt: salt(edit.id as u64, STREAM_EDGE), middle, reach, cos_reach: reach.cos_det() }
    }

    /// False: nothing within `more` (radians) of the place gets any of it.
    fn may_touch(&self, d: DVec3, more: f64) -> bool {
        d.dot(self.middle) >= (self.reach + more).min(PI).cos_det()
    }

    /// How much of the change a place gets, 0 to 1, and which way the stroke runs there.
    pub fn at(&self, d: DVec3) -> (f32, DVec3) {
        if d.dot(self.middle) < self.cos_reach {
            return (0.0, DVec3::ZERO);
        }
        let mut best = (d.angle_between(self.points[0]), DVec3::ZERO);
        for w in self.points.windows(2) {
            let near = nearest_between(w[0], w[1], d);
            let angle = near.angle_between(d);
            if angle < best.0 || best.1 == DVec3::ZERO {
                best = (angle.min(best.0), (w[1] - w[0]).normalize_or_zero());
            }
        }
        // Full up to about half of the radius, then evenly down.
        let wander = NEAREST_EDGE + (2.0 - 2.0 * NEAREST_EDGE) * (0.5 + 0.7 * self.edge.sample(d, self.salt)).clamp(0.0, 1.0);
        let t = (2.0 * (1.0 - wander * best.0 / self.radius)).clamp(0.0, 1.0);
        ((t * t * (3.0 - 2.0 * t)) as f32, best.1)
    }
}

/// The place on the great circle from `a` to `b` that is nearest to `d`.
fn nearest_between(a: DVec3, b: DVec3, d: DVec3) -> DVec3 {
    let n = a.cross(b);
    if n.length_squared() < 1e-18 {
        return a;
    }
    let n = n.normalize();
    let p = (d - n * d.dot(n)).normalize_or(a);
    // Between the two if it is past `a` and before `b`.
    if n.dot(a.cross(p)) >= 0.0 && n.dot(p.cross(b)) >= 0.0 {
        p
    } else if d.dot(a) > d.dot(b) {
        a
    } else {
        b
    }
}

/// What a stroke gives each cell of a grid: the mean over the cell, and the stroke's direction.
/// Cells it doesn't touch are left out.
pub fn cover(edit: &ClimateEdit, planet_radius_m: f64, w: usize, h: usize) -> Vec<(usize, f32, DVec3)> {
    let brush = Brush::new(edit, planet_radius_m);
    // From a cell's middle to its corner, and a little more.
    let corner = 0.51 * (180.0 / h as f64).hypot_det(360.0 / w as f64).to_radians();
    let mut out = Vec::new();
    for y in 0..h {
        for x in 0..w {
            if !brush.may_touch(dir_of([90.0 - (y as f64 + 0.5) * 180.0 / h as f64, (x as f64 + 0.5) * 360.0 / w as f64 - 180.0]), corner) {
                continue;
            }
            let (mut sum, mut along) = (0.0f32, DVec3::ZERO);
            // Three by three places in the cell: a stroke can be narrower than one.
            for k in 0..9 {
                let (a, b) = ((k % 3) as f64 / 3.0 + 1.0 / 6.0, (k / 3) as f64 / 3.0 + 1.0 / 6.0);
                let (weight, way) = brush.at(dir_of([90.0 - (y as f64 + b) * 180.0 / h as f64, (x as f64 + a) * 360.0 / w as f64 - 180.0]));
                sum += weight / 9.0;
                along += way;
            }
            if sum > 0.0 {
                out.push((y * w + x, sum, along.normalize_or_zero()));
            }
        }
    }
    out
}

/// Heat that makes the sea about 1 °C warmer under a stroke, W/m²: measured with
/// `a_warm_current_warms_its_coast`.
const HEAT_PER_C: f32 = 25.0;
/// How fast a drawn current shows, m/s: like the model's strongest, which are means of the sea's
/// upper 500 m.
const DRAWN_CURRENT: f32 = 0.04;

/// The edits as the physics takes them. None: nothing for it to do.
pub fn push(edits: &ClimateEdits, seed: u64, planet_radius_m: f64, height_m: &LatLonGrid<f32>) -> Option<Push> {
    let causes = edits.causes(seed);
    if causes.is_empty() {
        return None;
    }
    let (w, h) = (height_m.width as usize, height_m.height as usize);
    let mut push = Push { heat: vec![0.0; w * h] };
    for e in causes {
        match e.change {
            Change::Current { warmer_c } => cover(e, planet_radius_m, w, h).into_iter().for_each(|(i, c, _)| push.heat[i] += c * warmer_c * HEAT_PER_C),
            Change::Paint { .. } => {}
        }
    }
    Some(push)
}

/// The climate of a planet with this relief and what its author wants of it.
pub fn climate_by_hand(planet: &PlanetParams, input: &ClimateInput, edits: &ClimateEdits, seed: u64) -> ClimateFields {
    let push = push(edits, seed, planet.radius_m, &input.height_m);
    let mut out = climate_pushed(planet, input, push.as_ref());
    show_currents(&mut out, edits, seed, planet.radius_m, &input.height_m);
    repaint(&mut out, edits, seed, planet.radius_m);
    out
}

/// Drawn currents join those of the model, for maps. Their heat was in the physics.
fn show_currents(fields: &mut ClimateFields, edits: &ClimateEdits, seed: u64, planet_radius_m: f64, height_m: &LatLonGrid<f32>) {
    let (w, h) = (fields.width as usize, fields.height as usize);
    for e in edits.causes(seed).into_iter().filter(|e| matches!(e.change, Change::Current { .. })) {
        for (i, c, along) in cover(e, planet_radius_m, w, h) {
            if height_m.data[i] >= 0.0 {
                continue;
            }
            let ((sa, ca), (so, co)) = (height_m.lat_of_row((i / w) as u32).sin_cos_det(), height_m.lon_of_col((i % w) as u32).sin_cos_det());
            let (east, north) = (DVec3::new(-so, co, 0.0), DVec3::new(-sa * co, -sa * so, ca));
            for (v, axis) in [(&mut fields.current_u[i], east), (&mut fields.current_v[i], north)] {
                *v = *v * (1.0 - c) + DRAWN_CURRENT * c * along.dot(axis) as f32;
            }
        }
    }
}

/// Lay the painted edits over a climate, instead of those that were on it. Takes milliseconds.
pub fn repaint(fields: &mut ClimateFields, edits: &ClimateEdits, seed: u64, planet_radius_m: f64) {
    if let Some(before) = fields.before_paint.take() {
        fields.temp_c = before.temp_c;
        fields.precip_mm = before.precip_mm;
    } else if edits.painted(seed).next().is_none() {
        return;
    }
    let (w, h) = (fields.width as usize, fields.height as usize);
    let north = |i: usize| i / w < h / 2;
    if edits.painted(seed).next().is_some() {
        fields.before_paint = Some(Box::new(Months { temp_c: fields.temp_c.clone(), precip_mm: fields.precip_mm.clone() }));
        for (e, warmer_c, rain, season) in edits.painted(seed) {
            for (i, c, _) in cover(e, planet_radius_m, w, h) {
                for m in 0..12 {
                    let c = c * season.weight(m, north(i));
                    fields.temp_c[i][m] += c * warmer_c;
                    fields.precip_mm[i][m] *= 1.0 + c * (rain - 1.0);
                }
            }
        }
    }
    for i in 0..w * h {
        if fields.koppen.data[i] != 0 {
            fields.koppen.data[i] = Koppen::classify(&fields.temp_c[i], &fields.precip_mm[i], north(i)) as u8;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::synthetic::earth_like_height;

    const R: f64 = 6_371_000.0;

    const SEED: u64 = 5;

    fn stroke(line: &[[f64; 2]], radius_km: f64, change: Change) -> ClimateEdits {
        let mut e = ClimateEdits::default();
        e.add(line.iter().map(|&p| dir_of(p)).collect(), 2.0 * radius_km, change, SEED).unwrap();
        e
    }

    #[test]
    fn only_strokes_that_make_sense_are_taken() {
        let paint = |warmer_c| Change::Paint { warmer_c, rain: 1.0, season: Season::AllYear };
        let at = dir_of([10.0, 20.0]);
        let mut e = ClimateEdits::default();
        assert!(e.add(vec![], 500.0, paint(3.0), SEED).is_err());
        assert!(e.add(vec![at * 2.0], 500.0, paint(3.0), SEED).is_err());
        assert!(e.add(vec![at], f64::NAN, paint(3.0), SEED).is_err());
        assert!(e.add(vec![at], 500.0, paint(f32::NAN), SEED).is_err());
        assert!(e.add(vec![at], 500.0, Change::Current { warmer_c: 5.0 }, SEED).is_err());
        assert!(e.is_empty());
        assert_eq!((e.add(vec![at], 500.0, paint(3.0), SEED), e.add(vec![at], 500.0, paint(4.0), SEED)), (Ok(1), Ok(2)));
        assert!(e.any_on(SEED) && !e.any_on(SEED + 1));
        // A damaged file: kept, but it does nothing.
        e.edits[0].width_km = -4.0;
        assert_eq!(e.on(SEED).count(), 1);
    }

    #[test]
    fn a_brush_is_full_in_the_middle_and_ends_near_its_radius() {
        let e = stroke(&[[10.0, 170.0], [10.0, -170.0]], 1000.0, Change::Paint { warmer_c: 5.0, rain: 1.0, season: Season::AllYear });
        let b = Brush::new(&e.edits[0], R);
        let km = |km: f64| dir_of([10.0 + km / 111.2, 170.0]);
        assert_eq!(b.at(km(0.0)).0, 1.0);
        assert_eq!(b.at(km(420.0)).0, 1.0);
        assert!((0.1..0.9).contains(&b.at(km(750.0)).0), "{:?}", b.at(km(750.0)));
        assert_eq!(b.at(km(1230.0)).0, 0.0);
        // The edge wanders, but the stroke is as wide as asked, on average.
        let half_way = |lon: f64| (0..130).find(|k| b.at(dir_of([10.0 + *k as f64 / 11.12, lon])).0 < 0.5).unwrap() as f64 * 10.0;
        let edges: Vec<f64> = (0..20).map(|k| half_way(170.0 + k as f64)).collect();
        let (mean, spread) = (edges.iter().sum::<f64>() / 20.0, edges.iter().copied().fold(0.0, f64::max) - edges.iter().copied().fold(9e9, f64::min));
        assert!((mean - 750.0).abs() < 90.0 && spread > 40.0, "{edges:?}");
        // Across the date line, and it runs east.
        let (c, along) = b.at(dir_of([10.0, 180.0]));
        assert!(c == 1.0 && along.dot(DVec3::new(0.0, -1.0, 0.0)) > 0.98, "{along}");
        assert_eq!(b.at(dir_of([-10.0, 0.0])).0, 0.0);
    }

    #[test]
    fn paint_gives_what_was_asked_for_and_comes_off_again() {
        let input = ClimateInput { height_m: earth_like_height(90, 45), crest_m: None };
        let planet = PlanetParams::default();
        let plain = crate::climate(&planet, &input);
        let edits = stroke(&[[50.0, 20.0]], 2000.0, Change::Paint { warmer_c: 6.0, rain: 0.5, season: Season::AllYear });
        let mut f = climate_by_hand(&planet, &input, &edits, SEED);
        let here = 10 * 90 + 50; // 48 N, 22 E
        assert!((f.temp_c[here][3] - plain.temp_c[here][3] - 6.0).abs() < 0.01);
        assert!((f.precip_mm[here][7] / plain.precip_mm[here][7] - 0.5).abs() < 0.01);
        let far = 30 * 90 + 10;
        assert_eq!(f.temp_c[far], plain.temp_c[far]);
        // In summer only.
        let summer = stroke(&[[50.0, 20.0]], 2000.0, Change::Paint { warmer_c: 6.0, rain: 1.0, season: Season::Summer });
        repaint(&mut f, &summer, SEED, R);
        assert!((f.temp_c[here][6] - plain.temp_c[here][6] - 6.0).abs() < 0.01 && (f.temp_c[here][0] - plain.temp_c[here][0]).abs() < 0.01);
        // And off.
        repaint(&mut f, &ClimateEdits::default(), SEED, R);
        assert!(f.temp_c == plain.temp_c && f.precip_mm == plain.precip_mm && f.koppen == plain.koppen && f.before_paint.is_none());
    }

    /// The mean of a field over the cells whose latitude and longitude (degrees) are in a box.
    fn mean(v: &[[f32; 12]], w: usize, lat: [f64; 2], lon: [f64; 2]) -> f32 {
        let h = v.len() / w;
        let of = |i: &usize| {
            let (la, lo) = (90.0 - (*i as f64 / w as f64).floor() * 180.0 / h as f64, (i % w) as f64 * 360.0 / w as f64 - 180.0);
            (lat[0]..lat[1]).contains(&la) && (lon[0]..lon[1]).contains(&lo)
        };
        let cells: Vec<usize> = (0..v.len()).filter(of).collect();
        cells.iter().map(|&i| v[i].iter().sum::<f32>()).sum::<f32>() / cells.len() as f32
    }

    /// Land from 0 to 60 E, 30 to 65 N, with sea to the west, where the wind comes from.
    fn plain_land() -> ClimateInput {
        let height_m = LatLonGrid::from_fn(180, 90, |lat, lon| {
            let (lat, lon) = (lat.to_degrees(), lon.to_degrees());
            if (30.0..65.0).contains(&lat) && (0.0..60.0).contains(&lon) { 200.0 } else { -3000.0 }
        });
        ClimateInput { height_m, crest_m: None }
    }

    #[test]
    fn a_warm_current_warms_its_coast() {
        let (planet, input) = (PlanetParams::default(), plain_land());
        let plain = climate_by_hand(&planet, &input, &Default::default(), SEED);
        let line = [[35.0, -40.0], [45.0, -20.0], [55.0, -8.0], [64.0, -4.0]];
        for c in [8.0, -8.0] {
            let f = climate_by_hand(&planet, &input, &stroke(&line, 700.0, Change::Current { warmer_c: c }), SEED);
            let warmer = |lat, lon| (mean(&f.temp_c, 180, lat, lon) - mean(&plain.temp_c, 180, lat, lon)) / 12.0;
            let (sea, coast, far) = (warmer([44.0, 48.0], [-20.0, -14.0]), warmer([50.0, 60.0], [0.0, 8.0]), warmer([-50.0, -30.0], [-180.0, 180.0]));
            let rain = mean(&f.precip_mm, 180, [50.0, 60.0], [0.0, 8.0]) / mean(&plain.precip_mm, 180, [50.0, 60.0], [0.0, 8.0]);
            println!("asked for {c}: sea {sea:+.1}, coast {coast:+.1}, other half of the planet {far:+.2} °C, rain on the coast x {rain:.2}");
            assert!((sea / c - 1.0).abs() < 0.4, "{sea}");
            assert!(coast / c > 0.2 && far.abs() < 1.0, "{coast} {far}");
        }
        let f = climate_by_hand(&planet, &input, &stroke(&line, 700.0, Change::Current { warmer_c: 8.0 }), SEED);
        let i = 22 * 180 + 81; // 45 N, 17 W
        assert!(f.current_u[i] > 0.015 && f.current_v[i] > 0.015, "{} {}", f.current_u[i], f.current_v[i]);
    }
}
