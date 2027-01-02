//! Winds and currents as flowing lines: evenly spaced, each with its speed and whether it brings
//! warmth or cold. For the globe, for flat maps and for SVG alike, so they are lines on the
//! sphere, not on a picture.
//!
//! The way of keeping them evenly spaced is Jobard & Lefer's (1997, "Creating evenly-spaced
//! streamlines of arbitrary density"): a new line starts only where no other is near, and ends
//! where it comes too close to one.

use crate::layers::When;
use crate::vector::{Feature, MapLayer, Shape, Style};
use crate::World;
use glam::DVec3;
use rg_climate::ClimateFields;
use rg_geo::DetMath;
use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

/// One line, in the direction it flows. All three lists have the same length.
#[derive(Clone, Debug)]
pub struct FlowLine {
    /// Places on the globe (unit vectors), evenly apart.
    pub points: Vec<DVec3>,
    /// m/s.
    pub speed: Vec<f32>,
    /// Above 0 where it brings warmth: °C that the air (over the sea, for currents) gets colder
    /// over the next 1,000 km along the line. Below 0 where it brings cold.
    pub warmth: Vec<f32>,
}

/// From this much on a line counts as warm, or as cold (°C in 1,000 km).
pub const TELLS_C: f32 = 1.5;
/// Slower than this there is no line, m/s.
const STILL_WIND: f32 = 0.6;
const STILL_WATER: f32 = 0.0015;

/// No wind lines nearer to a pole than 4 degrees: a flat map draws them out to its whole width.
const POLE: f64 = 0.99756;

/// The wind near the ground. `spacing_km`: about how far apart the lines are; 350 is a good start
/// for the whole globe. Milliseconds to a few tenths of a second.
pub fn winds(world: &World, when: When, spacing_km: f64) -> Vec<FlowLine> {
    let c = &world.climate;
    let flow = Flow::new(c, |k| (when.mean(&c.wind_u[k]), when.mean(&c.wind_v[k])), |k| when.mean(&c.temp_c[k]), STILL_WIND);
    lines(&flow, spacing_km * 1000.0 / world.params.tectonics.radius_m, 1e6 / world.params.tectonics.radius_m, &|d| d.z.abs() < POLE)
}

/// The currents of the sea, the mean of the year. Empty in worlds from files of before schema 10,
/// until their climate runs again.
pub fn currents(world: &World, spacing_km: f64) -> Vec<FlowLine> {
    let c = &world.climate;
    if c.current_u.is_empty() {
        return Vec::new();
    }
    let flow = Flow::new(c, |k| (c.current_u[k], c.current_v[k]), |k| When::Year.mean(&c.temp_c[k]), STILL_WATER);
    // Never over the land that is drawn, which is finer than the climate's cells.
    let ground = crate::terrain_sampler(world);
    lines(&flow, spacing_km * 1000.0 / world.params.tectonics.radius_m, 1e6 / world.params.tectonics.radius_m, &|d| ground.macro_height(d) < 0.0)
}

/// A field of arrows on the climate's grid.
struct Flow {
    w: usize,
    h: usize,
    /// As vectors in space, so that they can be averaged at the poles and the date line too.
    way: Vec<DVec3>,
    temp: Vec<f32>,
    still: f64,
}

impl Flow {
    fn new(c: &ClimateFields, way: impl Fn(usize) -> (f32, f32), temp: impl Fn(usize) -> f32, still: f32) -> Self {
        let (w, h) = (c.width as usize, c.height as usize);
        let at = |k: usize| {
            let (sa, ca) = (PI / 2.0 - ((k / w) as f64 + 0.5) / h as f64 * PI).sin_cos_det();
            let (so, co) = (((k % w) as f64 + 0.5) / w as f64 * TAU - PI).sin_cos_det();
            let (u, v) = way(k);
            DVec3::new(-so, co, 0.0) * u as f64 + DVec3::new(-sa * co, -sa * so, ca) * v as f64
        };
        Self { w, h, way: (0..w * h).map(at).collect(), temp: (0..w * h).map(temp).collect(), still: still as f64 }
    }

    /// The four cells around a place and their shares.
    fn around(&self, d: DVec3) -> [(usize, f64); 4] {
        let (w, h) = (self.w as i64, self.h as i64);
        let x = (d.y.atan2_det(d.x) + PI) / TAU * w as f64 - 0.5;
        let y = (PI / 2.0 - d.z.clamp(-1.0, 1.0).asin_det()) / PI * h as f64 - 0.5;
        let (x0, y0) = (x.floor(), y.floor());
        let (tx, ty) = (x - x0, y - y0);
        let cell = |a: i64, b: i64| ((y0 as i64 + b).clamp(0, h - 1) * w + (x0 as i64 + a).rem_euclid(w)) as usize;
        [(cell(0, 0), (1.0 - tx) * (1.0 - ty)), (cell(1, 0), tx * (1.0 - ty)), (cell(0, 1), (1.0 - tx) * ty), (cell(1, 1), tx * ty)]
    }

    /// The way it flows there, and how fast. None where it is still.
    fn at(&self, d: DVec3) -> Option<(DVec3, f64)> {
        let v: DVec3 = self.around(d).iter().map(|&(k, share)| self.way[k] * share).sum();
        let v = v - d * v.dot(d);
        let speed = v.length();
        (speed >= self.still).then(|| (v / speed, speed))
    }

    fn temp_at(&self, d: DVec3) -> f64 {
        self.around(d).iter().map(|&(k, share)| self.temp[k] as f64 * share).sum()
    }
}

/// Finds points near a place.
struct Near {
    size: f64,
    bins: BTreeMap<[i32; 3], Vec<DVec3>>,
}

impl Near {
    fn bin(&self, p: DVec3) -> [i32; 3] {
        (p / self.size).to_array().map(|v| v.floor() as i32)
    }

    fn add(&mut self, p: DVec3) {
        self.bins.entry(self.bin(p)).or_default().push(p);
    }

    /// Is any point closer than `far` (at most `size`)?
    fn any(&self, p: DVec3, far: f64) -> bool {
        let [x, y, z] = self.bin(p);
        (0..27).any(|k| {
            let bin = [x + k % 3 - 1, y + k / 3 % 3 - 1, z + k / 9 - 1];
            self.bins.get(&bin).is_some_and(|b| b.iter().any(|q| q.distance_squared(p) < far * far))
        })
    }
}

/// Steps from line to line.
const STEPS_APART: usize = 6;
/// Lines may come this close, as a share of the spacing, before they end.
const CLOSEST: f64 = 0.55;

/// `apart` and `thousand_km`: radians.
fn lines(flow: &Flow, apart: f64, thousand_km: f64, open: &dyn Fn(DVec3) -> bool) -> Vec<FlowLine> {
    let apart = apart.clamp(0.004, 0.5);
    let step = apart / STEPS_APART as f64;
    let mut near = Near { size: apart, bins: BTreeMap::new() };
    let mut out: Vec<FlowLine> = Vec::new();
    // Starts spread evenly over the sphere (a Fibonacci lattice), taken in a jumbled order.
    let count = (4.0 * PI / (apart * apart) * 3.0) as u64;
    // Long lines first, then short ones in the gaps.
    for shortest in [12.0 * apart, 5.0 * apart, 2.0 * apart] {
        for k in 0..count {
            let i = (k * 7_368_787) % count;
            let z = 1.0 - (2.0 * i as f64 + 1.0) / count as f64;
            let (s, c) = (i as f64 * (PI * (3.0 - 5f64.sqrt()))).rem_euclid(TAU).sin_cos_det();
            let r = (1.0 - z * z).sqrt();
            let start = DVec3::new(r * c, r * s, z);
            if near.any(start, apart) || !open(start) || flow.at(start).is_none() {
                continue;
            }
            let mut back = half(flow, start, -step, &near, open);
            let ahead = half(flow, start, step, &near, open);
            back.reverse();
            back.push(start);
            back.extend(ahead);
            if (back.len() - 1) as f64 * step < shortest {
                continue;
            }
            back.iter().for_each(|&p| near.add(p));
            out.push(told(flow, back, step, thousand_km));
        }
    }
    out
}

/// The line from `start` on, without it. A negative step goes against the flow.
fn half(flow: &Flow, start: DVec3, step: f64, others: &Near, open: &dyn Fn(DVec3) -> bool) -> Vec<DVec3> {
    let apart = others.size;
    let mut own = Near { size: apart, bins: BTreeMap::new() };
    let mut out: Vec<DVec3> = Vec::new();
    let mut p = start;
    // Once around the globe is enough.
    while (out.len() as f64) * step.abs() < TAU {
        let Some((way, _)) = flow.at(p) else { break };
        let middle = (p + way * (0.5 * step)).normalize();
        let Some((way, _)) = flow.at(middle) else { break };
        p = (p + way * step).normalize();
        if !open(p) || others.any(p, CLOSEST * apart) || own.any(p, CLOSEST * apart) {
            break;
        }
        out.push(p);
        // Its own points count only once it has left them: a whirl ends after one turn.
        if out.len() > 2 * STEPS_APART {
            own.add(out[out.len() - 1 - 2 * STEPS_APART]);
        }
    }
    out
}

fn told(flow: &Flow, points: Vec<DVec3>, step: f64, thousand_km: f64) -> FlowLine {
    let n = points.len();
    let temp: Vec<f64> = points.iter().map(|&p| flow.temp_at(p)).collect();
    // Over 500 km to both sides: a single island shouldn't turn a current from warm to cold.
    let reach = ((0.5 * thousand_km / step).round() as usize).max(1);
    let warmth = (0..n)
        .map(|k| {
            let (a, b) = (k.saturating_sub(reach), (k + reach).min(n - 1));
            ((temp[a] - temp[b]) / ((b - a) as f64 * step / thousand_km)) as f32
        })
        .collect();
    let speed = points.iter().map(|&p| flow.at(p).map_or(0.0, |s| s.1 as f32)).collect();
    FlowLine { points, speed, warmth }
}

impl FlowLine {
    /// Arrow heads along the line, about `every` points: three places each, side, tip, other side.
    /// `size` in radians.
    pub fn heads(&self, every: usize, size: f64) -> Vec<[DVec3; 3]> {
        let n = self.points.len();
        let mut at: Vec<usize> = (every.max(1) / 2..n).step_by(every.max(1)).filter(|&k| k > 0).collect();
        if at.is_empty() {
            at.push(n - 1);
        }
        let head = |k: usize| {
            let tip = self.points[k];
            let way = (tip - self.points[k - 1]).normalize();
            let side = tip.cross(way);
            [0.6, 0.0, -0.6].map(|s| (tip - way * if s == 0.0 { 0.0 } else { size } + side * (s * size)).normalize())
        };
        at.into_iter().map(head).collect()
    }

    /// Pieces that are warm (1), cold (-1) or neither (0). Neighbours share their end point.
    pub fn pieces(&self) -> Vec<(i8, FlowLine)> {
        let kind = |w: f32| if w >= TELLS_C { 1 } else if w <= -TELLS_C { -1 } else { 0i8 };
        let mut out = Vec::new();
        let mut from = 0;
        for k in 1..self.points.len() {
            if k + 1 == self.points.len() || kind(self.warmth[k]) != kind(self.warmth[from]) {
                let cut = from..k + 1;
                out.push((kind(self.warmth[from]), FlowLine { points: self.points[cut.clone()].to_vec(), speed: self.speed[cut.clone()].to_vec(), warmth: self.warmth[cut].to_vec() }));
                from = k;
            }
        }
        out
    }
}

/// Colours of the lines, on light maps.
pub const WARM: [u8; 3] = [196, 62, 34];
pub const COLD: [u8; 3] = [24, 92, 168];
pub const NEITHER: [u8; 3] = [92, 98, 110];
pub const WIND: [u8; 3] = [52, 60, 78];

/// Winds as a layer for SVG and other vector files: thicker where they blow harder.
pub fn wind_layer(lines: &[FlowLine]) -> MapLayer {
    layer("Winds", WIND, lines.iter(), 5.0)
}

/// Currents as three layers: cold, neither, warm.
pub fn current_layers(lines: &[FlowLine]) -> Vec<MapLayer> {
    let pieces: Vec<(i8, FlowLine)> = lines.iter().flat_map(|l| l.pieces()).collect();
    let of = |kind: i8| pieces.iter().filter(move |p| p.0 == kind).map(|p| &p.1);
    vec![layer("Cold currents", COLD, of(-1), 0.007), layer("Currents", NEITHER, of(0), 0.007), layer("Warm currents", WARM, of(1), 0.007)]
}

/// `common`: the speed of a line of the usual width, m/s.
fn layer<'a>(name: &str, colour: [u8; 3], lines: impl Iterator<Item = &'a FlowLine>, common: f32) -> MapLayer {
    let mut features = Vec::new();
    for (n, l) in lines.enumerate() {
        let mean = l.speed.iter().sum::<f32>() / l.speed.len() as f32;
        let width = 1.6 * (mean / common).sqrt().clamp(0.5, 2.0) as f64;
        let mut f = Feature::new(format!("{name} {}", n + 1), Shape::Line { points: l.points.clone(), closed: false });
        f.props.push(("speed_m_s".into(), serde_json::json!((mean as f64 * 1e4).round() / 1e4)));
        f.stroke_width = Some(width);
        features.push(f);
        // A short piece between two others is marked by theirs.
        if l.points.len() > STEPS_APART {
            for h in l.heads(4 * STEPS_APART, 0.011) {
                let mut f = Feature::new(format!("{name} {} arrow", n + 1), Shape::Line { points: h.to_vec(), closed: false });
                f.stroke_width = Some(width);
                features.push(f);
            }
        }
    }
    MapLayer::new(name, Style { fill: None, stroke: Some(colour), stroke_width: 1.6, dash: None }, features)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Air going round the axis, west to east, and warmer in the south.
    fn west_wind() -> Flow {
        let (w, h) = (90, 45);
        let c = ClimateFields {
            width: w,
            height: h,
            temp_c: Vec::new(),
            precip_mm: Vec::new(),
            koppen: rg_climate::LatLonGrid::from_vec(w, h, vec![0; (w * h) as usize]),
            wind_u: Vec::new(),
            wind_v: Vec::new(),
            current_u: Vec::new(),
            current_v: Vec::new(),
            before_paint: None,
        };
        Flow::new(&c, |k| (if (10..35).contains(&(k / w as usize)) { 6.0 } else { 0.0 }, 0.0), |k| k as f32 / w as f32, 0.5)
    }

    #[test]
    fn lines_follow_the_flow_and_keep_apart() {
        let apart = 0.1;
        let found = lines(&west_wind(), apart, 0.157, &|_| true);
        assert!((10..60).contains(&found.len()), "{} lines", found.len());
        for (a, l) in found.iter().enumerate() {
            let (first, last) = (l.points[0], l.points[l.points.len() - 1]);
            assert!((first.z - last.z).abs() < 0.03, "it left its latitude: {} to {}", first.z, last.z);
            assert!(l.points.windows(2).all(|p| p[0].cross(p[1]).z > 0.0), "it runs west");
            for m in &found[a + 1..] {
                let close = l.points.iter().flat_map(|p| m.points.iter().map(move |q| p.distance(*q))).fold(9.0, f64::min);
                assert!(close > 0.4 * apart, "{close}");
            }
            assert!(l.speed.len() == l.points.len() && l.warmth.len() == l.points.len());
            assert!(l.heads(20, 0.01).iter().all(|h| h[0].distance(h[1]) < 0.02));
        }
        // They cover it: nowhere in the wind is far from a line.
        let near = |d: DVec3| found.iter().flat_map(|l| &l.points).any(|p| p.distance(d) < 1.6 * apart);
        for lon in 0..36 {
            let (s, c) = (lon as f64 / 36.0 * TAU).sin_cos_det();
            assert!(near(DVec3::new(c, s, 0.1).normalize()));
        }
    }

    #[test]
    fn pieces_make_the_whole_line() {
        let points: Vec<DVec3> = (0..9).map(|k| DVec3::new(1.0, 0.01 * k as f64, 0.0).normalize()).collect();
        let l = FlowLine { speed: vec![1.0; 9], warmth: vec![3.0, 3.0, 3.0, 0.0, 0.0, 0.0, -3.0, -3.0, -3.0], points };
        let kinds: Vec<i8> = l.pieces().iter().map(|p| p.0).collect();
        assert_eq!(kinds, [1, 0, -1]);
        assert_eq!(l.pieces().iter().map(|p| p.1.points.len() - 1).sum::<usize>(), 8);
    }
}
