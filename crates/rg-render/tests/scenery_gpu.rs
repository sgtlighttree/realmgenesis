//! Renders towns and woods in 3D offscreen: does a house stand where it should, do streets lie on the
//! ground without holes, and what does a frame cost. Skipped where there's no GPU (or software Vulkan).
//!
//! `RG_TEST_OUT=<dir>` also writes the pictures (as .ppm).
#![allow(clippy::disallowed_methods)] // see rg-render/src/lib.rs

use glam::{DVec2, DVec3};
use rg_geo::{CubeFace, CubeField, TileId, Window};
use rg_render::*;
use rg_scenery::{Cover, Detail, Frame, Piece, Scene};
use rg_terrain::{Patch, TerrainSampler, TileGenerator, TILE_CELLS};
use std::sync::Arc;

const R: f64 = 6_371_000.0;
const SIZE: [u32; 2] = [1200, 800];
const PLANET_LEVEL: u8 = 4;
/// Where the town is, degrees.
const PLACE: (f64, f64) = (44.0, 30.0);
const EXAGGERATION: f64 = 1.5;

/// wgpu's native futures are ready at once, so polling in a loop is enough.
fn block_on<F: std::future::Future>(f: F) -> F::Output {
    let mut f = std::pin::pin!(f);
    let mut cx = std::task::Context::from_waker(std::task::Waker::noop());
    loop {
        if let std::task::Poll::Ready(v) = f.as_mut().poll(&mut cx) {
            return v;
        }
    }
}

struct Globe {
    device: wgpu::Device,
    queue: wgpu::Queue,
    r: PlanetRenderer,
    generator: TileGenerator,
    clock: f64,
}

/// Green hills, up to 150 m high and about 2 km apart, as a close-up 50 km wide has them.
fn globe() -> Option<Globe> {
    let instance = wgpu::Instance::default();
    let adapter = block_on(instance.request_adapter(&Default::default())).ok()?;
    let (device, queue) = block_on(adapter.request_device(&Default::default())).ok()?;
    let window = Window::new(PLACE.0, PLACE.1, 50_000.0, 1024, R);
    let cell = window.cell_m();
    let hill = |x: f64, y: f64| {
        let (x, y) = (x * cell, y * cell);
        320.0 + 70.0 * (x / 900.0).sin() * (y / 1100.0).cos() + 40.0 * (x / 410.0 + y / 700.0).sin() + 10.0 * (y / 190.0 - x / 260.0).sin()
    };
    let n = window.n;
    let heights: Vec<f32> = (0..n * n).map(|k| hill((k % n) as f64, (k / n) as f64) as f32).collect();
    let ground: Vec<[f32; 4]> = (0..n * n)
        .map(|k| {
            let (x, y) = ((k % n) as f64, (k / n) as f64);
            [((hill(x + 0.5, y) - hill(x - 0.5, y)) / cell) as f32, ((hill(x, y - 0.5) - hill(x, y + 0.5)) / cell) as f32, heights[k], 0.0]
        })
        .collect();
    let sampler = TerrainSampler { patches: Arc::new(vec![Patch::new(window, heights)]), ..TerrainSampler::new(Arc::new(CubeField::from_fn(64, |_| 320.0)), R) };
    let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), TILE_CELLS, 900);
    r.set_layer(&device, &queue, &LayerImage { width: 1, height: 1, rgba: vec![104, 122, 70, 255] });
    r.set_heights(&device, &queue, &HeightImage { width: 1, height: 1, metres: vec![320.0], snow_noise: vec![] });
    r.set_look(LayerLook::Satellite { lake: [30, 50, 60] });
    r.set_close_ups(&device, &queue, &[CloseUpImage::new(window, &ground)], &[], R, 19_546.0);
    // (Alpha 255 would make it a beach.)
    r.set_close_up_colours(&queue, 0, &CloseUpColours::new(&[104u8, 122, 70, 0].repeat(n * n)));
    r.resize(&device, SIZE);
    Some(Globe { device, queue, r, generator: TileGenerator { sampler, planet_level: PLANET_LEVEL }, clock: 0.0 })
}

fn place() -> DVec3 {
    let (lat, lon) = (PLACE.0.to_radians(), PLACE.1.to_radians());
    DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
}

/// The scenery tile at a place.
fn tile_at(d: DVec3) -> TileId {
    let (face, u, v) = CubeFace::from_dir(d);
    let n = (1u32 << rg_scenery::LEVEL) as f64;
    TileId { face, level: rg_scenery::LEVEL, x: (0.5 * (u + 1.0) * n) as u32, y: (0.5 * (v + 1.0) * n) as u32 }
}

fn neighbours(t: TileId, around: i32) -> Vec<TileId> {
    (-around..=around).flat_map(|a| (-around..=around).map(move |b| TileId { x: t.x.wrapping_add_signed(a), y: t.y.wrapping_add_signed(b), ..t })).collect()
}

/// The camera over a point of the town, `km` away.
fn camera(g: &Globe, over: DVec3, km: f64, tilt_deg: f64, heading_deg: f64) -> EarthCamera {
    let mut cam = EarthCamera::new(R);
    (cam.lat, cam.lon, cam.distance_m) = (over.z.asin(), over.y.atan2(over.x), km * 1e3);
    (cam.tilt, cam.heading) = (tilt_deg.to_radians(), heading_deg.to_radians());
    cam.target_height_m = g.generator.sampler.macro_height(over) * EXAGGERATION;
    cam
}

impl Globe {
    fn render(&mut self, cam: &EarthCamera, name: &str) -> Vec<u8> {
        let clearance = cam.altitude_m() - self.generator.sampler.macro_height(cam.eye().normalize()) * EXAGGERATION;
        loop {
            self.clock += 1.0;
            let wanted = self.r.tiles.select(&SelectView {
                eye: cam.eye(),
                view_proj: cam.view_proj_f64(SIZE[0] as f64 / SIZE[1] as f64, clearance),
                radius_m: R,
                exaggeration: EXAGGERATION,
                viewport_h_px: SIZE[1] as f64,
                fov_y: cam.fov_y,
                tau_px: 2.0,
                max_cell_px: self.r.max_cell_px,
                max_level: self.generator.max_level(),
                planet_cell_m: self.generator.cell_size_m(PLANET_LEVEL),
                now_s: self.clock,
            });
            if wanted.wanted.is_empty() && !wanted.animating {
                break;
            }
            for id in wanted.wanted {
                let t = self.generator.generate(id);
                let vertices = (0..t.positions.len())
                    .map(|i| TileVertex { pos: t.positions[i], height_m: t.heights[i], face_uv: t.face_uv[i], parent_height_m: t.parent_heights[i], skirt: t.skirt[i] })
                    .collect();
                let up = TileUpload {
                    id: t.id,
                    center: t.center,
                    vertices,
                    patch_radius_m: t.patch_radius_m,
                    max_height_m: t.max_height_m,
                    child_error_m: t.child_error_m,
                    parent_error_m: t.parent_error_m,
                    finest: t.finest,
                };
                self.r.tiles.insert(&self.device, up, self.clock);
            }
        }
        let (up, east, north) = cam.frame();
        let style = RenderStyle { graticule: false, photo: true, sun_dir: up + 0.9 * (0.5 * north - east), ..Default::default() };
        self.r.render(&self.device, &self.queue, ViewMode::Globe, cam, clearance, EXAGGERATION, MapView::default(), &style);
        let (w, h, rgba) = self.r.read_output(&self.device, &self.queue).unwrap();
        if let Ok(dir) = std::env::var("RG_TEST_OUT") {
            let rgb: Vec<u8> = rgba.chunks(4).flat_map(|p| [p[0], p[1], p[2]]).collect();
            std::fs::write(format!("{dir}/{name}.ppm"), [format!("P6 {w} {h} 255\n").as_bytes(), &rgb].concat()).unwrap();
        }
        rgba
    }

    fn ground(&self, f: &Frame, at: DVec2) -> f32 {
        self.generator.sampler.macro_height(f.dir(at)) as f32
    }

    /// Where a point `z` metres above the ground is in the picture, px.
    fn project(&self, cam: &EarthCamera, d: DVec3, z: f64) -> DVec2 {
        let p = d * (R + self.generator.sampler.macro_height(d) * EXAGGERATION + z) - cam.eye();
        let c = cam.view_proj_f64(SIZE[0] as f64 / SIZE[1] as f64, 1000.0) * p.extend(1.0);
        DVec2::new((0.5 + 0.5 * c.x / c.w) * SIZE[0] as f64, (0.5 - 0.5 * c.y / c.w) * SIZE[1] as f64)
    }
}

fn model(name: &str) -> u32 {
    rg_scenery::kit::models().iter().position(|m| m.name == name).unwrap_or(0) as u32
}

/// Squares 30 m wide that follow the ground.
fn cover(g: &Globe, f: &Frame, from: DVec2, to: DVec2, above_m: f32, color: [u8; 4], out: &mut Vec<Cover>) {
    let steps = ((to - from) / 30.0).ceil().max(DVec2::ONE);
    let at = |x: f64, y: f64| {
        let p = from + (to - from) * DVec2::new(x, y) / steps;
        Cover { at: p.as_vec2().to_array(), ground_m: g.ground(f, p), above_m, color }
    };
    for (x, y) in (0..steps.x as u32).flat_map(|x| (0..steps.y as u32).map(move |y| (x as f64, y as f64))) {
        let [a, b, c, d] = [at(x, y), at(x + 1.0, y), at(x + 1.0, y + 1.0), at(x, y + 1.0)];
        out.extend([a, b, c, a, c, d]);
    }
}

fn random(k: u32, seed: u32) -> [f64; 3] {
    let (a, b, c) = rg_noise::pcg3d(k, seed, 77);
    [a, b, c].map(|v| v as f64 / u32::MAX as f64)
}

/// Streets in a grid with houses along them within `town_m` of the town's middle, and trees everywhere else.
fn town(g: &Globe, id: TileId, middle: DVec3, town_m: f64, trees: u32) -> Scene {
    let f = Frame::of_tile(id, R);
    let (house, tree) = (model("House"), model("Fir"));
    let centre = f.at(middle);
    let seed = id.x.wrapping_mul(7919) ^ id.y;
    let mut s = Scene::default();
    let mine = |p: DVec2| tile_at(f.dir(p)) == id;
    for k in -40i32..40 {
        for l in -40i32..40 {
            // A block of 60 by 36 m.
            let corner = centre + DVec2::new(k as f64 * 60.0, l as f64 * 36.0);
            if !mine(corner) || corner.distance(centre) > town_m {
                continue;
            }
            cover(g, &f, corner, corner + DVec2::new(60.0, 5.0), 0.1, [168, 152, 124, 255], &mut s.covers);
            cover(g, &f, corner, corner + DVec2::new(5.0, 36.0), 0.1, [168, 152, 124, 255], &mut s.covers);
            for h in 0..10u32 {
                let [a, b, c] = random(h + 100 * (k + 40) as u32 + 10_000 * (l + 40) as u32, seed);
                let p = corner + DVec2::new(11.0 + 11.0 * (h % 5) as f64, if h < 5 { 10.0 } else { 31.0 });
                let warm = (c * 50.0) as u8;
                s.pieces.push(Piece {
                    at: p.as_vec2().to_array(),
                    ground_m: g.ground(&f, p),
                    turn: (0.5 * std::f64::consts::PI + 0.12 * (a - 0.5)) as f32,
                    size: [0.9 + 0.3 * a as f32, 1.0, 0.8 + 0.7 * b as f32],
                    model: house,
                    tint: [150 + warm / 2, 78 + warm / 2, 56, 255],
                });
            }
        }
    }
    for k in 0..trees {
        let [a, b, c] = random(k, seed ^ 0xBEEF);
        let p = DVec2::new(a - 0.5, b - 0.5) * 1700.0;
        let wood = (p.x / 170.0 + id.x as f64).sin() + (p.y / 130.0 + id.y as f64).cos() > 0.2;
        if !mine(p) || p.distance(centre) < town_m + 60.0 || !wood {
            continue;
        }
        let light = (c * 30.0) as u8;
        s.pieces.push(Piece { at: p.as_vec2().to_array(), ground_m: g.ground(&f, p), turn: 6.0 * c as f32, size: [0.8 + 0.5 * c as f32; 3], model: tree, tint: [52 + light, 84 + light, 48, 255] });
    }
    s.pieces.sort_by_key(|p| p.model);
    s
}

#[test]
fn stands_where_it_should_and_lies_without_holes() {
    let Some(mut g) = globe() else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let id = tile_at(place());
    let f = Frame::of_tile(id, R);
    // A tower 60 m high, off the tile's middle.
    let at = DVec2::new(230.0, -310.0);
    let d = f.dir(at);
    let piece = Piece { at: at.as_vec2().to_array(), ground_m: g.ground(&f, at), turn: 0.3, size: [3.0, 3.0, 8.0], model: 0, tint: [255, 0, 0, 255] };
    for (km, tilt, heading) in [(0.6, 0.0, 0.0), (1.5, 50.0, 200.0), (3.0, 70.0, 40.0)] {
        let cam = camera(&g, d, km, tilt, heading);
        g.r.scenery.clear();
        let without = g.render(&cam, "none");
        g.r.scenery.insert(&g.device, id, Detail::Near, f, &Scene { pieces: vec![piece], covers: vec![] }, 0.0..8000.0);
        let with = g.render(&cam, &format!("one_{km}km"));
        assert_eq!(g.r.scenery.count().pieces, 1);
        // Its roof is red, its shadow isn't.
        let red: Vec<DVec2> = (0..with.len() / 4)
            .filter(|k| without[4 * k..][..4] != with[4 * k..][..4] && with[4 * k] as i32 > 2 * with[4 * k + 1] as i32)
            .map(|k| DVec2::new((k % SIZE[0] as usize) as f64, (k / SIZE[0] as usize) as f64))
            .collect();
        let mean = red.iter().sum::<DVec2>() / red.len().max(1) as f64;
        let (foot, top) = (g.project(&cam, d, 0.0), g.project(&cam, d, 57.0));
        // Straight from above, its height is no way on the picture.
        let tall = (top - foot).length();
        let off = if tall > 5.0 { (mean - foot).dot((top - foot) / tall) } else { 0.0 };
        eprintln!("{km} km, {tilt} deg: {} px, middle {mean:.1}, foot {foot:.1}, top {top:.1}", red.len());
        assert!(red.len() > 20 && mean.distance(0.5 * (foot + top)) < 0.5 * tall + 40.0 / km && off > -2.0, "{km} km");

        // A field 400 m wide, without holes.
        let mut covers = Vec::new();
        cover(&g, &f, at - 200.0, at + 200.0, 0.1, [255, 0, 0, 255], &mut covers);
        g.r.scenery.insert(&g.device, id, Detail::Near, f, &Scene { pieces: vec![], covers }, 0.0..8000.0);
        let with = g.render(&cam, &format!("field_{km}km"));
        let (mut seen, mut red) = (0, 0);
        for k in 0..3600 {
            let p = at + DVec2::new((k % 60) as f64 - 29.5, (k / 60) as f64 - 29.5) * 6.0;
            let d = f.dir(p);
            // In view, and no ground before it.
            let q = d * (R + g.generator.sampler.macro_height(d) * EXAGGERATION);
            let way = cam.eye() - q;
            let clear = (1..100).all(|s| {
                let x = q + way * (s as f64 / 100.0);
                x.length() - R > g.generator.sampler.macro_height(x.normalize()) * EXAGGERATION + 1.0
            });
            let px = g.project(&cam, d, 0.0);
            if clear && px.x > 1.0 && px.y > 1.0 && px.x < SIZE[0] as f64 - 1.0 && px.y < SIZE[1] as f64 - 1.0 {
                let c = &with[4 * (px.y as usize * SIZE[0] as usize + px.x as usize)..][..3];
                seen += 1;
                red += (c[0] as i32 > 2 * c[1] as i32) as i32;
            }
        }
        eprintln!("field: {red} of {seen} places");
        assert!(seen > 300 && red * 1000 >= seen * 995, "{km} km: {red} of {seen}");
    }
}

#[test]
fn a_town_and_its_woods() {
    let Some(mut g) = globe() else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let middle = tile_at(place());
    let centre = Frame::of_tile(middle, R).dir(DVec2::new(100.0, 50.0));
    let mut scenes = Vec::new();
    for id in neighbours(middle, 2) {
        let s = town(&g, id, centre, 420.0, 5200);
        g.r.scenery.insert(&g.device, id, Detail::Near, Frame::of_tile(id, R), &s, 0.0..9000.0);
        scenes.push((id, s));
    }
    for (name, km, tilt, heading) in [("town_500m", 0.5, 62.0, 20.0), ("town_1km", 1.0, 55.0, 330.0), ("town_3km", 3.0, 50.0, 0.0), ("town_8km", 8.0, 40.0, 0.0), ("town_above", 1.5, 0.0, 0.0)] {
        let cam = camera(&g, centre, km, tilt, heading);
        g.render(&cam, name);
        let time = |g: &mut Globe, name: &str| {
            let t = std::time::Instant::now();
            for _ in 0..3 {
                g.r.redraw();
                g.render(&cam, name);
            }
            t.elapsed().as_secs_f64() * 1e3 / 3.0
        };
        let with = time(&mut g, name);
        let count = g.r.scenery.count();
        g.r.scenery.clear();
        let bare = time(&mut g, "bare");
        eprintln!("{name}: {with:.0} ms a frame with the reading back, {bare:.0} ms without scenery; {count:?}");
        assert!(count.pieces > 0);
        for (id, s) in &scenes {
            g.r.scenery.insert(&g.device, *id, Detail::Near, Frame::of_tile(*id, R), s, 0.0..9000.0);
        }
    }
}
