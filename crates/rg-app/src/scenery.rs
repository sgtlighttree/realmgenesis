//! Towns and woods in 3D around the view (`docs/design/scenery.md`), once it is near enough and the
//! ground is fine enough to stand on. A thread makes them tile by tile, the nearest first; what is far
//! away again is dropped. Nothing here is stored.

use glam::DVec3;
use rg_geo::{CubeFace, TileId};
use rg_pipeline::World;
use rg_render::{EarthCamera, SceneryRenderer};
use rg_scenery::{Detail, Frame, Scene, LEVEL};
use rg_terrain::TerrainSampler;
use std::collections::HashSet;
use std::ops::Range;
use std::sync::mpsc::{channel, Receiver, Sender, TryRecvError};
use std::sync::{Arc, Condvar, Mutex, Weak};

/// Every house and tree up to here, m from the eye; then merged blocks and clumps.
const NEAR_M: f32 = 2_500.0;
/// Where those begin: both show for a while, one fading in while the other fades out.
const FAR_FROM_M: f32 = 2_100.0;
const FAR_M: f32 = 13_000.0;
/// Tiles are dropped only when they are so many times as far away, or a step back would cost them.
const KEEP: f64 = 1.4;
/// Scenery stands only where the ground's own samples are so close: on coarser ground the mesh lies
/// metres above or below the real heights, and houses would float.
const FINE_M: f64 = 110.0;
/// How near the view may come to such ground, m.
pub const FLOOR_M: f64 = 300.0;

type Key = (TileId, Detail);

fn shown_from(detail: Detail) -> Range<f32> {
    match detail {
        Detail::Near => 0.0..NEAR_M,
        Detail::Far => FAR_FROM_M..FAR_M,
    }
}

pub struct Scenery {
    /// The switch in the menu "Show".
    pub on: bool,
    /// For pictures made by a script (`RG_DOWN=<m>,<tilt>`): go so near once the ground there is fine.
    pub down: Option<(f64, f64)>,
    /// The one at work for the world that is shown.
    worker: Option<Worker>,
    /// Tiles that show the world as it is now. Others stay until their successor is there.
    current: HashSet<Key>,
    /// Nothing is left to make for this view.
    settled: bool,
}

impl Default for Scenery {
    fn default() -> Self {
        let down = std::env::var("RG_DOWN").ok().and_then(|v| v.split_once(',').and_then(|(m, tilt)| Some((m.parse().ok()?, tilt.parse::<f64>().ok()?.to_radians()))));
        Self { on: std::env::var("RG_SCENERY").is_ok_and(|v| v != "0"), down, worker: None, current: HashSet::new(), settled: true }
    }
}

/// A thread that makes tiles of one world. It ends when this is dropped.
struct Worker {
    world: Weak<World>,
    desk: Arc<Desk>,
    done: Receiver<(Key, Scene)>,
}

/// What the thread is asked for.
#[derive(Default)]
struct Desk {
    todo: Mutex<Todo>,
    bell: Condvar,
}

#[derive(Default)]
struct Todo {
    /// The next one is the last.
    wanted: Vec<Key>,
    /// At work on this one, or just done with it.
    making: Option<Key>,
    over: bool,
}

impl Drop for Worker {
    fn drop(&mut self) {
        if let Ok(mut todo) = self.desk.todo.lock() {
            todo.over = true;
        }
        self.desk.bell.notify_all();
    }
}

impl Worker {
    fn start(world: &Arc<World>, terrain: &TerrainSampler) -> Option<Self> {
        let desk = Arc::new(Desk::default());
        let (tx, done) = channel();
        let (own, weak, terrain) = (desk.clone(), Arc::downgrade(world), terrain.clone());
        let work = move || {
            rg_geo::lower_priority();
            work(&own, &weak, &terrain, &tx);
        };
        // (Without threads, on the web, there is no scenery.)
        std::thread::Builder::new().name("scenery".into()).spawn(work).ok()?;
        Some(Self { world: Arc::downgrade(world), desk, done })
    }

    fn ask(&self, mut wanted: Vec<Key>) {
        if let Ok(mut todo) = self.desk.todo.lock() {
            wanted.retain(|k| todo.making != Some(*k));
            todo.wanted = wanted;
        }
        self.desk.bell.notify_all();
    }
}

/// Holds the world only while it makes a tile: whoever changes the world would have to copy it.
fn work(desk: &Desk, world: &Weak<World>, terrain: &TerrainSampler, done: &Sender<(Key, Scene)>) {
    let Some(maker) = world.upgrade().map(|w| Maker::new(&w)) else { return };
    loop {
        let key = {
            let Ok(todo) = desk.todo.lock() else { return };
            let Ok(mut todo) = desk.bell.wait_while(todo, |t| t.wanted.is_empty() && !t.over) else { return };
            if todo.over {
                return;
            }
            todo.making = todo.wanted.pop();
            todo.making
        };
        let (Some(key), Some(world)) = (key, world.upgrade()) else { return };
        let scene = maker.scene(&world, terrain, key.0, key.1);
        drop(world);
        if done.send((key, scene)).is_err() {
            return;
        }
    }
}

/// The scenery tile at a place.
fn tile_at(d: DVec3) -> TileId {
    let (face, u, v) = CubeFace::from_dir(d);
    let n = (1u32 << LEVEL) as f64;
    let at = |x: f64| (0.5 * (x + 1.0) * n).clamp(0.0, n - 1.0) as u32;
    TileId { face, level: LEVEL, x: at(u), y: at(v) }
}

/// Is the ground there fine enough to stand on?
pub fn fine_at(world: &World, dir: DVec3) -> bool {
    world.close_ups.iter().any(|c| c.window.cell_m() <= FINE_M && c.window.distance_m(dir) == 0.0)
}

/// How far a tile is from the eye, m, and how far it reaches around its middle. `ground_m`: about how
/// high the ground is as it is drawn.
fn distance(tile: TileId, eye: DVec3, radius_m: f64, ground_m: f64) -> (DVec3, f64) {
    let way = Frame::of_tile(tile, radius_m).up * (radius_m + ground_m) - eye;
    (way, 0.75 * std::f64::consts::FRAC_PI_2 * radius_m / (1u32 << LEVEL) as f64)
}

/// The tiles in view, the nearest first.
fn in_view(cam: &EarthCamera, aspect: f64) -> Vec<Key> {
    let (eye, radius_m, ground_m) = (cam.eye(), cam.radius_m, cam.target_height_m);
    let height = eye.length() - radius_m - ground_m;
    if height > FAR_M as f64 {
        return Vec::new();
    }
    let look = (cam.target() - eye).normalize();
    let half_up = (0.5 * cam.fov_y).tan();
    let half = (half_up * aspect.hypot(1.0)).atan();
    let below = Frame::new(eye, radius_m);
    let reach = (FAR_M as f64).powi(2) - height.max(0.0).powi(2);
    // Close enough to hit every tile, also the narrow ones near the cube's corners.
    let step = 0.5 * std::f64::consts::FRAC_PI_2 * radius_m / (1u32 << LEVEL) as f64;
    let n = (reach.sqrt() / step).ceil() as i32;
    let (mut met, mut out) = (HashSet::new(), Vec::new());
    for (x, y) in (-n..=n).flat_map(|x| (-n..=n).map(move |y| (x, y))) {
        let tile = tile_at(below.dir(glam::DVec2::new(x as f64, y as f64) * step));
        if !met.insert(tile) {
            continue;
        }
        let (way, around) = distance(tile, eye, radius_m, ground_m);
        let far = way.length();
        let seen = far < around || way.angle_between(look) < half + (around / far).asin();
        for detail in [Detail::Near, Detail::Far] {
            let shown = shown_from(detail);
            if seen && far - around < shown.end as f64 && far + around > shown.start as f64 {
                out.push((far, (tile, detail)));
            }
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out.into_iter().map(|o| o.1).collect()
}

impl Scenery {
    /// It is still coming.
    pub fn busy(&self) -> bool {
        !self.settled
    }

    /// Once per frame, before the planet is drawn. `cam`: none if the globe isn't shown.
    pub fn follow(&mut self, world: Option<&Arc<World>>, terrain: Option<&TerrainSampler>, cam: Option<&EarthCamera>, aspect: f64, device: &wgpu::Device, shown: &mut SceneryRenderer) {
        self.settled = true;
        let (Some(world), Some(terrain), Some(cam)) = (world.filter(|_| self.on), terrain, cam) else {
            if !self.on || world.is_none() {
                shown.clear();
                self.current.clear();
                self.worker = None;
            }
            return;
        };
        let wanted: Vec<Key> = match cfg!(target_arch = "wasm32") {
            true => Vec::new(),
            false => in_view(cam, aspect).into_iter().filter(|k| fine_at(world, Frame::of_tile(k.0, cam.radius_m).up)).collect(),
        };
        // Far away it costs nothing, not even the thread.
        if wanted.is_empty() && self.worker.is_none() {
            return;
        }
        if self.worker.as_ref().is_none_or(|w| w.world.as_ptr() != Arc::as_ptr(world)) {
            self.current.clear();
            self.worker = Worker::start(world, terrain);
        }
        let Some(worker) = &self.worker else { return };
        let gone = loop {
            match worker.done.try_recv() {
                Ok((key, scene)) => {
                    shown.insert(device, key.0, key.1, Frame::of_tile(key.0, cam.radius_m), &scene, shown_from(key.1));
                    self.current.insert(key);
                }
                // Its thread ended: nothing more comes for this world.
                Err(why) => break why == TryRecvError::Disconnected,
            }
        };
        // What is far away, and what shows another world and isn't made for this one.
        let dropped = |k: &Key| distance(k.0, cam.eye(), cam.radius_m, cam.target_height_m).0.length() > KEEP * shown_from(k.1).end as f64 || !self.current.contains(k) && !wanted.contains(k);
        let too_far: Vec<Key> = shown.resident().filter(dropped).collect();
        for key in too_far {
            shown.remove(key.0, key.1);
            self.current.remove(&key);
        }
        let missing: Vec<Key> = wanted.into_iter().filter(|k| !self.current.contains(k)).rev().collect();
        self.settled = missing.is_empty() || gone;
        worker.ask(missing);
        if shown.resident().next().is_none() && self.settled {
            self.worker = None;
        }
    }
}

/// What stands on a tile. For now trees and a few houses thrown about, until the world itself says.
struct Maker;

impl Maker {
    fn new(_world: &World) -> Self {
        Self
    }

    fn scene(&self, _world: &World, terrain: &TerrainSampler, tile: TileId, detail: Detail) -> Scene {
        let frame = Frame::of_tile(tile, terrain.radius_m);
        let side = 1.3 * std::f64::consts::FRAC_PI_2 * terrain.radius_m / (1u32 << LEVEL) as f64;
        use rg_scenery::kit::id::{FIR, HOUSE, ROUND_TREE};
        let mut scene = Scene::default();
        for k in 0..if detail == Detail::Near { 4000 } else { 400 } {
            let (a, b, c) = rg_noise::pcg3d(k, tile.x, tile.y);
            let [a, b, c] = [a, b, c].map(|v| v as f64 / u32::MAX as f64);
            let at = (glam::DVec2::new(a, b) - 0.5) * side;
            let dir = frame.dir(at);
            let ground = terrain.macro_height(dir);
            if tile_at(dir) != tile || ground <= 0.0 {
                continue;
            }
            let model = if c < 0.05 { HOUSE } else if c < 0.5 { FIR } else { ROUND_TREE };
            scene.pieces.push(rg_scenery::Piece { at: at.as_vec2().to_array(), ground_m: ground as f32, turn: 100.0 * c as f32, size: [1.0; 3], model, tint: if model == HOUSE { [168, 92, 64, 255] } else { [62, 96, 56, 255] } });
        }
        scene.pieces.sort_by_key(|p| p.model);
        scene
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nothing_from_afar_and_all_tiles_near() {
        let mut cam = EarthCamera::new(6_371_000.0);
        assert!(in_view(&cam, 1.5).is_empty());
        cam.distance_m = 2_000.0;
        cam.tilt = 1.0;
        let all = in_view(&cam, 1.5);
        assert!(all.len() > 20 && all.len() < 400, "{}", all.len());
        // Every place in the picture that is near enough lies on one of them.
        for k in 0..400 {
            let Some((lat, lon)) = cam.pick((k % 20) as f64 / 19.0, (k / 20) as f64 / 19.0, 1.5) else { continue };
            let d = rg_render::earth_camera::dir(lat, lon);
            let far = (d * cam.radius_m - cam.eye()).length();
            if far < 0.9 * NEAR_M as f64 {
                assert!(all.contains(&(tile_at(d), Detail::Near)), "{far} m");
            } else if far < 0.9 * FAR_M as f64 {
                assert!(all.contains(&(tile_at(d), Detail::Far)), "{far} m");
            }
        }
    }

    #[test]
    fn tiles_hold_their_middle() {
        for t in [TileId { face: CubeFace::ALL[0], level: LEVEL, x: 17, y: 4000 }, TileId { face: CubeFace::ALL[5], level: LEVEL, x: 8191, y: 0 }] {
            assert_eq!(tile_at(Frame::of_tile(t, 1.0).up), t);
        }
    }
}
