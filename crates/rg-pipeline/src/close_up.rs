//! Close-ups (`docs/design/close-ups.md`): square windows of a world baked at 150-600 m, stored
//! with it. The bake is committed; what it was made from isn't kept.

use crate::layers::{self, Layer};
use crate::regional::{crust_history, erosion_params, ice_line, planet_input, CrustHistory};
use crate::{Progress, Stage, World};
use rg_geo::{CubeField, DetMath, Window};
use rg_regional::{Bake, BakeParams, Planet};
use rg_world::{Chunk, WorldFile};
use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// Samples along each side: one layer of the renderer's textures.
pub const SAMPLES: usize = 1024;
/// The sizes on offer, km.
pub const SIZES_KM: [f64; 3] = [150.0, 300.0, 600.0];
/// As many as a world can have (the renderer's textures take 17 MB each).
pub const MOST: usize = 8;
/// Goes up when bakes change, so a file says which rules made it.
const MADE_BY: u32 = 1;

/// What stands on a sample, apart from lakes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Water {
    None = 0,
    Sea = 1,
    /// An arm of the sea that glaciers have dug.
    Fjord = 2,
}

#[derive(Clone, Debug)]
pub struct CloseUp {
    pub id: u32,
    pub window: Window,
    /// Width of the edge in which it fades into the planet, m.
    pub band_m: f64,
    pub made_by: u32,
    /// Ground, m above sea level, beds of lakes and seas included. Land is above 0; of what is not,
    /// `water` says sea.
    pub height_m: Vec<f32>,
    pub water: Vec<Water>,
    /// Water level of lakes, m; NaN where there is none.
    pub lake_level_m: Vec<f32>,
    /// Upstream area, km²; 0 at sea.
    pub drainage_km2: Vec<f32>,
    /// The sample each one's water flows to (itself at the end of a river).
    pub receiver: Vec<u32>,
}

/// What a bake needs besides the world. Making it takes longer than a bake, so the app keeps it
/// between close-ups. It fits only the world it was made from.
pub struct Preparation {
    history: CrustHistory,
    ice_line_m: Option<CubeField<f32>>,
}

/// None if stopped, or if the world has no crust history (see [`can_have`]).
pub fn prepare(world: &World, on: &dyn Fn(Progress) -> bool) -> Option<Preparation> {
    Some(Preparation { history: crust_history(world, on)?, ice_line_m: ice_line(world) })
}

/// Whether close-ups of this world can be made: it needs rivers and land with ages.
pub fn can_have(world: &World) -> bool {
    world.hydrology.is_some() && world.params.erosion.land == rg_erosion::LandModel::Ages
}

/// Whether a new one here would touch another one.
pub fn overlaps(world: &World, w: &Window) -> bool {
    world.close_ups.iter().any(|c| touch(&c.window, w))
}

/// Straight lines on one window are straight on the other, so two squares are apart exactly when
/// one side of either of them has the other square wholly beyond it.
fn touch(a: &Window, b: &Window) -> bool {
    if a.centre.dot(b.centre) < 0.5 {
        return false;
    }
    let beyond = |a: &Window, b: &Window| {
        let last = |w: &Window| (w.n - 1) as f64;
        let corners = [(0.0, 0.0), (last(b), 0.0), (0.0, last(b)), (last(b), last(b))].map(|(x, y)| a.place(b.dir(x, y)));
        let Some(c) = corners.into_iter().collect::<Option<Vec<_>>>() else { return true };
        let all = |f: &dyn Fn((f64, f64)) -> bool| c.iter().all(|&p| f(p));
        all(&|p| p.0 < 0.0) || all(&|p| p.1 < 0.0) || all(&|p| p.0 > last(a)) || all(&|p| p.1 > last(a))
    };
    !(beyond(a, b) || beyond(b, a))
}

/// Bake one. The world doesn't change; push the result to `World::close_ups`. None if stopped.
pub fn make(world: &World, prepared: &Preparation, window: Window, on: &dyn Fn(Progress) -> bool) -> Option<CloseUp> {
    assert!(window.n == SAMPLES && window.radius_m == world.params.tectonics.radius_m, "not a window for a close-up of this world");
    bake(world, prepared, window, on)
}

/// [`make`] at any number of samples.
fn bake(world: &World, prepared: &Preparation, window: Window, on: &dyn Fn(Progress) -> bool) -> Option<CloseUp> {
    let hydrology = world.hydrology.as_ref()?;
    let erosion = erosion_params(&world.params);
    let planet = Planet::new(planet_input(world, hydrology, &prepared.history, prepared.ice_line_m.as_ref(), &erosion));
    let b = rg_regional::bake(&planet, &window, &BakeParams::default(), &|step, steps| on(Progress { stage: Stage::CloseUp, step, steps }))?;
    let id = world.close_ups.iter().map(|c| c.id + 1).max().unwrap_or(0);
    Some(CloseUp::new(id, b))
}

impl CloseUp {
    /// Values are rounded to the file's steps here, so a world is the same before and after saving.
    fn new(id: u32, b: Bake) -> Self {
        let water = |i: usize| match b.height_m[i] <= 0.0 && !b.lake_level_m[i].is_finite() {
            true if b.fjord[i] => Water::Fjord,
            true => Water::Sea,
            false => Water::None,
        };
        let mut c = Self {
            water: (0..b.height_m.len()).map(water).collect(),
            id,
            window: b.window,
            band_m: b.band_m,
            made_by: MADE_BY,
            height_m: b.height_m,
            lake_level_m: b.lake_level_m,
            drainage_km2: b.drainage_km2,
            receiver: b.receiver,
        };
        let steps = Steps::of(&c);
        c.height_m.iter_mut().for_each(|h| *h = steps.metres(steps.code(*h)));
        c.lake_level_m.iter_mut().filter(|l| l.is_finite()).for_each(|l| *l = steps.metres(steps.code(*l)));
        c.drainage_km2.iter_mut().for_each(|a| *a = area(area_code(*a)));
        c
    }

    /// What stands there: the ground, or the water of a lake. At sea the sea floor.
    pub fn top_m(&self, i: usize) -> f32 {
        // (`max` takes the number where the other is NaN.)
        self.height_m[i].max(self.lake_level_m[i])
    }

    pub fn is_lake(&self, i: usize) -> bool {
        self.lake_level_m[i] > self.height_m[i]
    }

    pub fn is_sea(&self, i: usize) -> bool {
        self.water[i] != Water::None
    }

    /// A layer's colours, RGBA8, `n × n`.
    pub fn paint(&self, world: &World, layer: Layer) -> Vec<u8> {
        let lakes: Vec<bool> = (0..self.height_m.len()).map(|i| self.is_lake(i)).collect();
        layers::paint_window(world, layer, &self.window, &self.height_m, &lakes)
    }
}

// ---------------------------------------------------------------- the world file

/// The header's entry.
#[derive(Serialize, Deserialize)]
struct Entry {
    id: u32,
    made_by: u32,
    /// "gnomonic": north up, the first sample in the north-west corner.
    projection: String,
    centre: [f64; 3],
    size_m: f64,
    samples: usize,
    band_m: f64,
    #[serde(flatten)]
    steps: Steps,
}

/// Metres = `offset_m` + `step_m` · value. The step is a power of two and the offset a multiple of
/// it, so sea level is exactly one of the values.
#[derive(Clone, Copy, Serialize, Deserialize)]
struct Steps {
    height_offset_m: f64,
    height_step_m: f64,
}

/// In place of a lake's level where there is none.
const NO_LAKE: u16 = u16::MAX;

impl Steps {
    fn of(c: &CloseUp) -> Self {
        let (low, high) = (0..c.height_m.len()).fold((0.0f64, 1.0f64), |(l, h), i| (l.min(c.height_m[i] as f64), h.max(c.top_m(i) as f64)));
        let mut step = 1.0 / 64.0;
        while (high - low) / step > 65_000.0 {
            step *= 2.0;
        }
        Self { height_offset_m: (low / step).floor() * step, height_step_m: step }
    }

    /// Land stays above sea level and the sea doesn't.
    fn code(self, h: f32) -> u16 {
        let sea = -self.height_offset_m / self.height_step_m;
        let v = ((h as f64 - self.height_offset_m) / self.height_step_m).round();
        (if h > 0.0 { v.max(sea + 1.0) } else { v.min(sea) }) as u16
    }

    fn metres(self, code: u16) -> f32 {
        (self.height_offset_m + self.height_step_m * code as f64) as f32
    }
}

/// Upstream areas on a logarithmic scale, to 0.03%: up to 25 million km².
const AREA_STEPS: f64 = 2660.0;

fn area_code(km2: f32) -> u16 {
    ((1.0 + km2 as f64).ln_det() / std::f64::consts::LN_2 * AREA_STEPS).round() as u16
}

fn area(code: u16) -> f32 {
    ((code as f64 / AREA_STEPS * std::f64::consts::LN_2).exp_det() - 1.0) as f32
}

/// Where a sample's water goes: to one of its eight neighbours, or nowhere (8).
const AROUND: [(i64, i64); 8] = [(-1, -1), (0, -1), (1, -1), (-1, 0), (1, 0), (-1, 1), (0, 1), (1, 1)];

fn way(i: usize, to: usize, n: usize) -> u8 {
    let step = ((to % n) as i64 - (i % n) as i64, (to / n) as i64 - (i / n) as i64);
    AROUND.iter().position(|&s| s == step).unwrap_or(8) as u8
}

pub(crate) fn header(world: &World) -> serde_json::Value {
    let entry = |c: &Arc<CloseUp>| Entry {
        id: c.id,
        made_by: c.made_by,
        projection: "gnomonic".into(),
        centre: c.window.centre.to_array(),
        size_m: c.window.size_m,
        samples: c.window.n,
        band_m: c.band_m,
        steps: Steps::of(c),
    };
    serde_json::to_value(world.close_ups.iter().map(entry).collect::<Vec<_>>()).expect("plain numbers")
}

pub(crate) fn to_chunks(world: &World) -> Vec<Chunk> {
    let mut out = Vec::new();
    for c in &world.close_ups {
        let name = |part: &str| format!("close_up.{}.{part}", c.id);
        let steps = Steps::of(c);
        out.push(Chunk::u16s(&name("height"), &c.height_m.iter().map(|&h| steps.code(h)).collect::<Vec<_>>()));
        if c.lake_level_m.iter().any(|l| l.is_finite()) {
            let level = |l: &f32| if l.is_finite() { steps.code(*l) } else { NO_LAKE };
            out.push(Chunk::u16s(&name("lake"), &c.lake_level_m.iter().map(level).collect::<Vec<_>>()));
        }
        out.push(Chunk::u8s(&name("water"), &c.water.iter().map(|&w| w as u8).collect::<Vec<_>>()));
        out.push(Chunk::u16s(&name("drainage"), &c.drainage_km2.iter().map(|&a| area_code(a)).collect::<Vec<_>>()));
        out.push(Chunk::u8s(&name("receiver"), &c.receiver.iter().enumerate().map(|(i, &r)| way(i, r as usize, c.window.n)).collect::<Vec<_>>()));
    }
    out
}

pub(crate) fn from_file(f: &WorldFile, radius_m: f64) -> Result<Vec<Arc<CloseUp>>, String> {
    let Some(list) = f.header.get("close_ups") else { return Ok(Vec::new()) };
    let entries: Vec<Entry> = serde_json::from_value(list.clone()).map_err(|e| format!("close-ups: {e}"))?;
    if entries.len() > MOST {
        return Err(format!("{} close-ups; a world has at most {MOST}", entries.len()));
    }
    entries.into_iter().map(|e| read(f, e, radius_m).map(Arc::new)).collect()
}

fn read(f: &WorldFile, e: Entry, radius_m: f64) -> Result<CloseUp, String> {
    let wrong = |what: &str| format!("close-up {}: {what}", e.id);
    let (n, s) = (e.samples, e.steps);
    let centre = glam::DVec3::from_array(e.centre);
    let sound = (e.size_m > 0.0 && e.size_m < radius_m) && (centre.length() - 1.0).abs() < 1e-6 && e.band_m >= 0.0;
    if n != SAMPLES || !sound || e.projection != "gnomonic" || !(s.height_step_m > 0.0 && s.height_offset_m.is_finite()) {
        return Err(wrong("its place or size can't be right"));
    }
    let chunk = |part: &str| f.chunk(&format!("close_up.{}.{part}", e.id));
    let numbers = |part: &str| -> Result<Vec<u16>, String> {
        chunk(part).and_then(Chunk::as_u16s).filter(|v| v.len() == n * n).ok_or_else(|| wrong(&format!("no {part}, or not all of it")))
    };
    let bytes = |part: &str| chunk(part).map(|c| &c.bytes).filter(|v| v.len() == n * n).ok_or_else(|| wrong(&format!("no {part}, or not all of it")));
    let water = bytes("water")?.iter().map(|&w| [Water::None, Water::Sea, Water::Fjord].get(w as usize).copied()).collect::<Option<Vec<_>>>().ok_or_else(|| wrong("unknown water"))?;
    let ways = bytes("receiver")?;
    let receiver = (0..n * n)
        .map(|i| {
            let Some(&(dx, dy)) = AROUND.get(ways[i] as usize) else { return Some(i as u32) };
            let (x, y) = ((i % n) as i64 + dx, (i / n) as i64 + dy);
            let inside = |v: i64| (0..n as i64).contains(&v);
            (inside(x) && inside(y)).then_some((y * n as i64 + x) as u32)
        })
        .collect::<Option<Vec<u32>>>()
        .ok_or_else(|| wrong("a river leaves the window"))?;
    Ok(CloseUp {
        id: e.id,
        window: Window { centre, size_m: e.size_m, n, radius_m },
        band_m: e.band_m,
        made_by: e.made_by,
        water,
        height_m: numbers("height")?.into_iter().map(|v| s.metres(v)).collect(),
        lake_level_m: match chunk("lake") {
            Some(_) => numbers("lake")?.into_iter().map(|v| if v == NO_LAKE { f32::NAN } else { s.metres(v) }).collect(),
            None => vec![f32::NAN; n * n],
        },
        drainage_km2: numbers("drainage")?.into_iter().map(area).collect(),
        receiver,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::small_world;

    /// A made-up close-up: hills, a lake, sea and a fjord. (A real bake takes most of a minute.)
    fn made_up(id: u32, lat: f64) -> CloseUp {
        let window = Window::new(lat, 30.0, 300_000.0, SAMPLES, 6_371_000.0);
        let n = SAMPLES;
        let height_m: Vec<f32> = (0..n * n).map(|i| (3000.0 * ((i % n) as f64 * 0.01).sin_det() * ((i / n) as f64 * 0.013).cos_det()) as f32 + 0.003).collect();
        let mut lake_level_m = vec![f32::NAN; n * n];
        lake_level_m[5 * n..6 * n].fill(3200.0);
        let fjord = (0..n * n).map(|i| i % n < 9).collect();
        CloseUp::new(
            id,
            Bake {
                window,
                drainage_km2: (0..n * n).map(|i| i as f32 * 3.7).collect(),
                receiver: (0..n * n).map(|i| if i / n > 0 && i % n > 0 { (i - n - 1) as u32 } else { i as u32 }).collect(),
                height_m,
                fjord,
                lake_level_m,
                crossings: Vec::new(),
                band_m: 11_000.0,
                change_m: Vec::new(),
                scale: Vec::new(),
                corrected_m: 0.0,
            },
        )
    }

    fn bytes(w: &World) -> Vec<u8> {
        let mut out = Vec::new();
        crate::file::to_file(w).write_to(&mut out).unwrap();
        out
    }

    #[test]
    fn a_world_keeps_its_close_ups() {
        let mut w = small_world();
        w.close_ups = vec![Arc::new(made_up(0, 0.0)), Arc::new(made_up(3, 20.0))];
        w.eroded_under.global_temp_offset_c = 2.5;
        let saved = bytes(&w);
        let loaded = crate::file::from_file(&WorldFile::read_from(&saved[..]).unwrap()).unwrap();
        assert!(bytes(&loaded) == saved, "saving again changes the file");
        assert_eq!(loaded.eroded_under, w.eroded_under);
        for (a, b) in w.close_ups.iter().zip(&loaded.close_ups) {
            // The same before and after: values are rounded when it is made.
            let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!((a.id, a.window, a.band_m, &a.receiver, &a.water), (b.id, b.window, b.band_m, &b.receiver, &b.water));
            assert!(bits(&a.height_m) == bits(&b.height_m) && bits(&a.drainage_km2) == bits(&b.drainage_km2));
            assert!(a.lake_level_m.iter().zip(&b.lake_level_m).all(|(x, y)| x == y || (x.is_nan() && y.is_nan())));
        }
    }

    #[test]
    fn rounding_keeps_land_land_and_sea_sea() {
        let c = made_up(0, 0.0);
        let (sea, fjord) = (c.water.iter().filter(|&&w| w == Water::Sea).count(), c.water.iter().filter(|&&w| w == Water::Fjord).count());
        assert!(sea > 1000 && fjord > 100);
        for i in 0..c.height_m.len() {
            assert!(c.is_sea(i) == (c.height_m[i] <= 0.0) || c.is_lake(i), "sample {i}: {} m", c.height_m[i]);
        }
        assert!((c.lake_level_m[5 * SAMPLES] - 3200.0).abs() < 0.1);
        assert!((c.drainage_km2[100_000] / 370_000.0 - 1.0).abs() < 1e-3);
    }

    #[test]
    fn damaged_ones_are_refused() {
        let mut w = small_world();
        w.close_ups = vec![Arc::new(made_up(0, 0.0))];
        let good = crate::file::to_file(&w);
        let err = |change: &dyn Fn(&mut WorldFile)| {
            let mut f = good.clone();
            change(&mut f);
            crate::file::from_file(&f).err().expect("a damaged close-up was read")
        };
        fn part<'a>(f: &'a mut WorldFile, name: &str) -> &'a mut Vec<u8> {
            &mut f.chunks.iter_mut().find(|c| c.name == format!("close_up.0.{name}")).unwrap().bytes
        }
        assert!(err(&|f| part(f, "height").truncate(100)).contains("height"));
        assert!(err(&|f| f.chunks.retain(|c| c.name != "close_up.0.water")).contains("water"));
        assert!(err(&|f| part(f, "water")[7] = 9).contains("water"));
        assert!(err(&|f| part(f, "receiver")[0] = 0).contains("leaves the window"));
        assert!(err(&|f| f.header["close_ups"][0]["centre"][0] = 7.0.into()).contains("place or size"));
        assert!(err(&|f| f.header["close_ups"][0]["samples"] = 1_000_000.into()).contains("place or size"));
    }

    #[test]
    fn squares_that_touch_are_found() {
        let at = |lat, lon, km: f64| Window::new(lat, lon, km * 1000.0, SAMPLES, 6_371_000.0);
        let one = at(50.0, 10.0, 300.0);
        for (other, touches) in [(at(50.0, 10.0, 150.0), true), (at(52.0, 12.0, 300.0), true), (at(53.0, 10.0, 300.0), false), (at(50.0, 14.4, 300.0), false), (at(50.0, 13.9, 300.0), true), (at(-50.0, -170.0, 600.0), false)] {
            assert_eq!(touch(&one, &other), touches, "{other:?}");
            assert_eq!(touch(&other, &one), touches, "{other:?}, the other way round");
        }
    }

    /// The whole way, on a small world: prepared, baked and painted. The planet and its people stay.
    #[test]
    fn made_from_a_world() {
        let w = small_world();
        assert!(can_have(&w));
        let ready = prepare(&w, &|_| true).unwrap();
        let (k, _, _, _, d) = w.tectonics.height_m.iter_samples().filter(|s| w.tectonics.height_m.data[s.0] > 300.0).max_by(|a, b| w.tectonics.height_m.data[a.0].total_cmp(&w.tectonics.height_m.data[b.0])).unwrap();
        assert!(w.tectonics.height_m.data[k] > 300.0);
        let window = Window { centre: d, size_m: 600_000.0, n: 256, radius_m: w.params.tectonics.radius_m };
        assert!(bake(&w, &ready, window, &|p| p.step < 1).is_none(), "it can't be stopped");
        let c = bake(&w, &ready, window, &|_| true).unwrap();
        assert!(c.height_m.iter().all(|h| h.is_finite()));
        for layer in Layer::ALL {
            assert_eq!(c.paint(&w, layer).len(), 4 * 256 * 256);
        }
    }
}
