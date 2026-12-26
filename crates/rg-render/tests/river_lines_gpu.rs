//! Renders the river lines offscreen and measures them: width in pixels, and how much of
//! their course the terrain covers. Skipped where there's no GPU (or software Vulkan).
//!
//! `RG_TEST_OUT=<dir>` also writes the pictures (as .ppm).
#![allow(clippy::disallowed_methods)] // see rg-render/src/lib.rs

use glam::DVec3;
use rg_erosion::RiverSegment;
use rg_geo::CubeField;
use rg_pipeline::{layers, river_lines};
use rg_render::*;
use rg_terrain::{TerrainSampler, TileGenerator, TILE_CELLS};
use std::sync::Arc;

const R: f64 = 6_371_000.0;
const SIZE: [u32; 2] = [1200, 800];
const FIELD: (u32, u32) = (8192, 4096);
/// The app's finest tile level for a 320-cell world.
const LEVEL: u8 = 4;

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

struct Scene {
    device: wgpu::Device,
    queue: wgpu::Queue,
    r: PlanetRenderer,
    generator: TileGenerator,
    lines: Vec<Vec<RiverPoint>>,
    field: RiverImage,
    clock: f64,
}

/// Rough land everywhere (mountains 150–400 km apart), with 40 rivers around (20° N, `lon`).
fn scene(lon: f64) -> Option<Scene> {
    let instance = wgpu::Instance::default();
    let adapter = block_on(instance.request_adapter(&Default::default())).ok()?;
    let (device, queue) = block_on(adapter.request_device(&Default::default())).ok()?;
    let height = CubeField::from_fn(320, |d| {
        let waves = (d.x * 95.0).sin() * (d.y * 110.0).cos() + (d.z * 140.0 + d.x * 60.0).sin() + 0.6 * (d.y * 260.0 + d.z * 90.0).sin();
        (2200.0 + 750.0 * waves) as f32
    });
    let sampler = TerrainSampler::new(Arc::new(height), R);
    let mut rivers = Vec::new();
    for k in 0..40usize {
        let node = |n: usize| {
            let (a, b) = (k as f64 * 2.4, n as f64);
            let lat = 20.0 + 9.0 * (a * 0.37).sin() + 0.25 * b * (a + 0.12 * b).sin();
            layers::dir(lat.to_radians(), (lon + 11.0 * (a * 0.71).cos() + 0.25 * b * (a + 0.12 * b).cos()).to_radians())
        };
        for n in 0..14 {
            rivers.push(RiverSegment { from: node(n), to: node(n + 1), area_km2: 2.1e4 * 1.4f32.powi(n as i32) });
        }
    }
    let lines: Vec<Vec<RiverPoint>> = river_lines::river_lines(&rivers, &[], &sampler, LEVEL, FIELD.0)
        .iter()
        .map(|l| l.iter().map(|p| RiverPoint { dir: p.dir, height_m: p.height_m as f32, bonus: p.bonus as f32, water: None, close: None }).collect())
        .collect();
    let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), TILE_CELLS, 900);
    r.set_layer(&device, &queue, &LayerImage { width: 1, height: 1, rgba: vec![200, 200, 200, 255] });
    r.set_heights(&device, &queue, &HeightImage { width: 1, height: 1, metres: vec![500.0], snow_noise: vec![] });
    r.set_river_lines(&device, &lines, R);
    r.resize(&device, SIZE);
    let field = RiverImage { width: FIELD.0, height: FIELD.1, field: layers::bake_rivers(FIELD.0, FIELD.1, &rivers, &[]) };
    Some(Scene { device, queue, r, generator: TileGenerator { sampler, planet_level: LEVEL }, lines, field, clock: 0.0 })
}

#[derive(Clone, Copy, PartialEq)]
enum Draw {
    None,
    Field,
    Lines,
}

impl Scene {
    fn render(&mut self, mode: ViewMode, cam: &EarthCamera, map: &MapView, exag: f64, draw: Draw, name: &str) -> Vec<f64> {
        if mode == ViewMode::Globe {
            // Load every tile the view wants, then let them finish morphing in.
            loop {
                self.clock += 1.0;
                let wanted = self.r.tiles.select(&SelectView {
                    eye: cam.eye(),
                    view_proj: cam.view_proj_f64(SIZE[0] as f64 / SIZE[1] as f64, cam.altitude_m()),
                    radius_m: R,
                    exaggeration: exag,
                    viewport_h_px: SIZE[1] as f64,
                    fov_y: cam.fov_y,
                    tau_px: 2.0,
                    max_cell_px: self.r.max_cell_px,
                    max_level: LEVEL,
                    planet_cell_m: 0.0,
                    now_s: self.clock,
                });
                if wanted.wanted.is_empty() && !wanted.animating {
                    break;
                }
                for id in wanted.wanted {
                    let t = self.generator.generate(id);
                    let vertices = (0..t.positions.len())
                        .map(|i| TileVertex {
                            pos: t.positions[i],
                            height_m: t.heights[i],
                            face_uv: t.face_uv[i],
                            parent_height_m: t.parent_heights[i],
                            skirt: t.skirt[i],
                        })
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
        }
        let blank = RiverImage { width: 1, height: 1, field: vec![255] };
        self.r.set_rivers(&self.device, &self.queue, if draw == Draw::None { &blank } else { &self.field });
        let (up, east, north) = cam.frame();
        let style = RenderStyle {
            river_rgb: [0, 0, 0],
            graticule: false,
            ocean_specular: false,
            sea_floor: 0.0,
            river_lines: draw == Draw::Lines,
            sun_dir: up + 0.8 * (north - east),
            ..Default::default()
        };
        self.r.render(&self.device, &self.queue, mode, cam, cam.altitude_m(), exag, map, &style);
        let (w, h, rgba) = self.r.read_output(&self.device, &self.queue).unwrap();
        if let Ok(dir) = std::env::var("RG_TEST_OUT") {
            let rgb: Vec<u8> = rgba.chunks(4).flat_map(|p| [p[0], p[1], p[2]]).collect();
            std::fs::write(format!("{dir}/{name}.ppm"), [format!("P6 {w} {h} 255\n").as_bytes(), &rgb].concat()).unwrap();
        }
        // Linear brightness.
        rgba.chunks(4).map(|p| (p[1] as f64 / 255.0).powf(2.2)).collect()
    }
}

struct Measured {
    /// Mean painted width, px.
    width: f64,
    /// Mean width the lines should have, px.
    expected: f64,
    /// Share of the course (in clear view) that isn't painted.
    missing: f64,
    /// Course length in clear view, px.
    length: f64,
    /// Share of the course behind mountains that is painted all the same, and its length.
    leaking: f64,
    hidden: f64,
}

/// Coverage under which a stretch counts as not painted. Rivers near the horizon are thinned
/// to 35% and lightened by the atmosphere on purpose; a hidden one is at 0.
const PAINTED: f64 = 0.15;

/// Compare a picture with rivers to the one without, along the courses. `project` gives a
/// point's pixel position, whether it's in clear view (false = behind a mountain), and how
/// many field texels a pixel covers there.
fn measure(scene: &Scene, with: &[f64], without: &[f64], project: impl Fn(&RiverPoint) -> ((f64, f64), bool, f64)) -> Measured {
    // Rivers are black: what's gone from the brightness is the coverage.
    let cover: Vec<f64> = with.iter().zip(without).map(|(a, b)| if *b > 0.02 { (1.0 - a / b).clamp(0.0, 1.0) } else { 0.0 }).collect();
    let at = |x: f64, y: f64| {
        let (x, y) = (x.floor() as i64, y.floor() as i64);
        // The nearest pixel or a neighbour: the mesh may shift the line by a pixel or two.
        let mut best = 0f64;
        for (dx, dy) in (-2..=2).flat_map(|a| (-2..=2).map(move |b| (a, b))) {
            let (px, py) = (x + dx, y + dy);
            if px >= 0 && py >= 0 && px < SIZE[0] as i64 && py < SIZE[1] as i64 {
                best = best.max(cover[(py * SIZE[0] as i64 + px) as usize]);
            }
        }
        best
    };
    let on_screen = |p: (f64, f64)| p.0 > 3.0 && p.1 > 3.0 && p.0 < SIZE[0] as f64 - 3.0 && p.1 < SIZE[1] as f64 - 3.0;
    let (mut length, mut missing, mut hidden, mut leaking, mut area) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for l in &scene.lines {
        for w in l[1..l.len() - 1].windows(2) {
            let ((a, a_clear, tpp), (b, b_clear, _)) = (project(&w[0]), project(&w[1]));
            if !on_screen(a) || !on_screen(b) {
                continue;
            }
            let len = (a.0 - b.0).hypot(a.1 - b.1);
            let painted = at(0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1)) > PAINTED;
            if a_clear && b_clear {
                length += len;
                area += len * 2.0 * (0.6 + w[0].bonus as f64 / tpp.max(1.0));
                missing += if painted { 0.0 } else { len };
            } else if !a_clear && !b_clear {
                hidden += len;
                leaking += if painted { len } else { 0.0 };
            }
        }
    }
    Measured { width: cover.iter().sum::<f64>() / length, expected: area / length, missing: missing / length, length, leaking: leaking / f64::max(hidden, 1.0), hidden }
}

#[test]
fn lines_stay_thin_and_unbroken_on_the_globe() {
    let Some(mut s) = scene(30.0) else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    // The last three keep the full relief all the way down, as the "keep relief" setting does:
    // mountains 100 km high, the hardest case for lines draped on the terrain.
    for (km, tilt_deg, keep_relief) in [
        (5000.0, 0.0, false),
        (2000.0, 0.0, false),
        (2000.0, 30.0, false),
        (700.0, 0.0, false),
        (700.0, 55.0, false),
        (2000.0, 30.0, true),
        (700.0, 0.0, true),
        (700.0, 55.0, true),
    ] {
        let t = ((km * 1e3 - 5.0e4) / (0.6 * R - 5.0e4)).clamp(0.0, 1.0f64);
        // The app's default relief, which fades towards the ground (DisplayParams).
        let exag = if keep_relief { 35.0 } else { 1.5 + 33.5 * t * t * (3.0 - 2.0 * t) };
        let mut cam = EarthCamera::new(R);
        (cam.lat, cam.lon, cam.distance_m) = (20f64.to_radians(), 30f64.to_radians(), km * 1e3);
        cam.tilt = f64::min(tilt_deg, cam.max_tilt().to_degrees()).to_radians();
        cam.target_height_m = s_height(&s.generator.sampler, cam.target().normalize()) * exag;
        let map = MapView::default();
        let name = format!("globe_{km}km_{tilt_deg}deg{}", if keep_relief { "_relief" } else { "" });
        let none = s.render(ViewMode::Globe, &cam, &map, exag, Draw::None, &format!("{name}_none"));
        let field = s.render(ViewMode::Globe, &cam, &map, exag, Draw::Field, &format!("{name}_field"));
        let lines = s.render(ViewMode::Globe, &cam, &map, exag, Draw::Lines, &format!("{name}_lines"));
        let vp = cam.view_proj_f64(SIZE[0] as f64 / SIZE[1] as f64, cam.altitude_m());
        let eye = cam.eye();
        let sampler = s.generator.sampler.clone();
        let project = |p: &RiverPoint| {
            let q = p.dir * (R + p.height_m as f64 * exag);
            // In clear view: the sight line stays above the terrain all the way out.
            let to_eye = (eye - q).normalize();
            // (Fine steps: a crest just in front of a river is what usually hides it.)
            let clear = (1..400).all(|k| {
                let x = q + to_eye * (k as f64 * 1.0e3);
                x.length() - R > s_height(&sampler, x.normalize()) * exag
            });
            let c = vp * (q - eye).extend(1.0);
            let texel_m = std::f64::consts::PI * R / FIELD.1 as f64;
            let tpp = cam.metres_per_px(SIZE[1] as f64) * (q - eye).length() / cam.distance_m / texel_m;
            (((c.x / c.w * 0.5 + 0.5) * SIZE[0] as f64, (0.5 - c.y / c.w * 0.5) * SIZE[1] as f64), clear, tpp)
        };
        let (f, l) = (measure(&s, &field, &none, project), measure(&s, &lines, &none, project));
        eprintln!(
            "{name}: relief x{exag:.1}, {:.0} px in view, {:.0} px hidden; field {:.1} px wide, {:.1}% missing, {:.0}% leaking; lines {:.1} px wide (should be {:.1}), {:.1}% missing, {:.0}% leaking",
            l.length, l.hidden, f.width, f.missing * 100.0, f.leaking * 100.0, l.width, l.expected, l.missing * 100.0, l.leaking * 100.0
        );
        assert!(l.length > 1000.0, "too little river in view to judge");
        assert!(l.missing < 0.03, "{name}: {:.1}% of the visible course isn't painted", l.missing * 100.0);
        // Terrain covering part of a line (depth fighting) shows here: without the pull towards
        // the eye in rivers.wgsl, lines come out half as wide. (Tilted views thin rivers out
        // towards the horizon, so they come out a little under.)
        let low = if cam.tilt > 0.0 { 0.7 } else { 0.9 };
        assert!((low..1.15).contains(&(l.width / l.expected)), "{name}: {:.2} px wide, not {:.2}", l.width, l.expected);
    }
}

fn s_height(s: &TerrainSampler, d: DVec3) -> f64 {
    s.macro_height(d).max(0.0)
}

#[test]
fn lines_match_the_field_on_the_map_and_cross_180_degrees() {
    let Some(mut s) = scene(180.0) else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let cam = EarthCamera::new(R);
    // The view sits east, then west, of the ±180° line, with the rivers across it.
    for (lon, width_deg) in [(178.0, 50.0), (-178.0, 50.0), (180.0, 12.0)] {
        let map = MapView { center_lon: f64::to_radians(lon), center_lat: 20f64.to_radians(), width_rad: f64::to_radians(width_deg) };
        let name = format!("map_{lon}_{width_deg}deg");
        let none = s.render(ViewMode::Map, &cam, &map, 1.0, Draw::None, &format!("{name}_none"));
        let field = s.render(ViewMode::Map, &cam, &map, 1.0, Draw::Field, &format!("{name}_field"));
        let lines = s.render(ViewMode::Map, &cam, &map, 1.0, Draw::Lines, &format!("{name}_lines"));
        let project = |p: &RiverPoint| {
            let (lat, plon) = (p.dir.z.asin(), p.dir.y.atan2(p.dir.x));
            let tau = std::f64::consts::TAU;
            let dx = (plon - map.center_lon + 0.5 * tau).rem_euclid(tau) - 0.5 * tau;
            let px_per_rad = SIZE[0] as f64 / map.width_rad;
            ((0.5 * SIZE[0] as f64 + dx * px_per_rad, 0.5 * SIZE[1] as f64 - (lat - map.center_lat) * px_per_rad), true, FIELD.0 as f64 / std::f64::consts::TAU / px_per_rad)
        };
        let (f, l) = (measure(&s, &field, &none, project), measure(&s, &lines, &none, project));
        eprintln!(
            "{name}: {:.0} px of course; field {:.1} px wide, {:.1}% missing; lines {:.1} px wide (should be {:.1}), {:.1}% missing",
            l.length, f.width, f.missing * 100.0, l.width, l.expected, l.missing * 100.0
        );
        assert!(l.length > 1000.0, "too little river in view to judge");
        assert!(l.missing < 0.005, "{name}: {:.1}% of the course isn't painted", l.missing * 100.0);
        assert!((0.9..1.15).contains(&(l.width / l.expected)), "{name}: {:.2} px wide, not {:.2}", l.width, l.expected);
    }
}
