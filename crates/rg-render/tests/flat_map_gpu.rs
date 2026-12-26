//! Draws a red spot and a river offscreen on every kind of flat map: both must be where
//! `FlatView` says, and beside the map there is only the background. Skipped where there's no GPU
//! (or software Vulkan).
#![allow(clippy::disallowed_methods)] // see rg-render/src/lib.rs

use glam::DVec3;
use rg_geo::ProjectionKind;
use rg_render::earth_camera::dir;
use rg_render::*;

const R: f64 = 6_371_000.0;
const SIZE: [u32; 2] = [960, 600];
const ASPECT: f64 = 1.6;
const BESIDE: [u8; 3] = [6, 12, 23];

fn block_on<F: std::future::Future>(f: F) -> F::Output {
    let mut f = std::pin::pin!(f);
    let mut cx = std::task::Context::from_waker(std::task::Waker::noop());
    loop {
        if let std::task::Poll::Ready(v) = f.as_mut().poll(&mut cx) {
            return v;
        }
    }
}

struct Spot {
    lat: f64,
    lon: f64,
    radius: f64,
}

/// Red around a place, blue elsewhere. All land.
fn layer(spot: &Spot) -> LayerImage {
    let (w, h) = (2880, 1440);
    let at = dir(spot.lat, spot.lon);
    let texel = |k: usize| {
        let (x, y) = ((k % w) as f64 + 0.5, (k / w) as f64 + 0.5);
        let d = dir((0.5 - y / h as f64) * std::f64::consts::PI, (x / w as f64 - 0.5) * std::f64::consts::TAU);
        if d.angle_between(at) < spot.radius { [200, 30, 30, 255] } else { [30, 60, 200, 255] }
    };
    LayerImage { width: w as u32, height: h as u32, rgba: (0..w * h).flat_map(texel).collect() }
}

/// Middle of the pixels that are `yes`, as viewport fractions, and how many there are.
fn middle(rgba: &[u8], yes: impl Fn(&[u8]) -> bool) -> ([f64; 2], usize) {
    let (mut x, mut y, mut n) = (0.0, 0.0, 0);
    for (k, _) in rgba.chunks(4).enumerate().filter(|(_, p)| yes(p)) {
        (x, y, n) = (x + (k % SIZE[0] as usize) as f64 + 0.5, y + (k / SIZE[0] as usize) as f64 + 0.5, n + 1);
    }
    ([x / n.max(1) as f64 / SIZE[0] as f64, y / n.max(1) as f64 / SIZE[1] as f64], n)
}

#[test]
fn everything_is_drawn_where_the_view_says() {
    let instance = wgpu::Instance::default();
    let Ok(adapter) = block_on(instance.request_adapter(&Default::default())) else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let (device, queue) = block_on(adapter.request_device(&Default::default())).unwrap();
    let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), rg_terrain::TILE_CELLS, 1);
    r.resize(&device, SIZE);
    r.set_heights(&device, &queue, &HeightImage { width: 1, height: 1, metres: vec![500.0], snow_noise: vec![] });
    r.set_rivers(&device, &queue, &RiverImage { width: 1, height: 1, field: vec![255] }); // none
    r.set_coast(&device, &queue, &CoastImage { res: 1, field: [255, 0].repeat(6 * 4) });
    let cam = EarthCamera::new(R);
    let style = RenderStyle { graticule: false, sea_floor: 0.0, background: BESIDE, river_rgb: [255, 255, 255], ..Default::default() };
    // Green water 100 km wide along a parallel, across 180° too: its own colour tells it apart.
    let parallel = 12f64.to_radians();
    let river: Vec<RiverPoint> = (0..=480)
        .map(|k| RiverPoint { dir: dir(parallel, (100.0 + k as f64 * 0.25).to_radians()), height_m: 500.0, bonus: 0.0, water: Some(WideWater { half_m: 50_000.0, rgb: [30, 200, 30], fades: false }), close: None })
        .collect();

    for kind in ProjectionKind::ALL {
        // The whole map, then closer around a place that isn't its middle.
        for (width, spot) in [(None, Spot { lat: 0.6, lon: 0.5, radius: 0.12 }), (Some(0.8), Spot { lat: 0.55, lon: 2.9, radius: 0.06 }), (Some(0.3), Spot { lat: -0.7, lon: -3.1, radius: 0.03 })] {
            let mut map = FlatMap::new(kind);
            if let Some(w) = width {
                map.look_at(spot.lat + 0.03 * w, spot.lon - 0.03 * w, w, ASPECT);
            }
            map.fit(ASPECT);
            let view = map.on(ASPECT);
            r.set_layer(&device, &queue, &layer(&spot));
            r.set_fjords(&device, &[], R);
            r.render(&device, &queue, ViewMode::Map, &cam, cam.altitude_m(), 1.0, &map, &style);
            let (_, _, rgba) = r.read_output(&device, &queue).unwrap();
            let is_beside = |p: &[u8]| (0..3).all(|c| p[c].abs_diff(BESIDE[c]) < 3);

            // The spot: the mean of the places its pixels should have.
            let place = dir(spot.lat, spot.lon);
            let (mut sum, mut n, mut wrong) = (DVec3::ZERO, 0, 0);
            for (k, p) in rgba.chunks(4).enumerate() {
                let at = [((k % SIZE[0] as usize) as f64 + 0.5) / SIZE[0] as f64, ((k / SIZE[0] as usize) as f64 + 0.5) / SIZE[1] as f64];
                match view.ground(at) {
                    Some(d) => {
                        let red = d.angle_between(place) < spot.radius;
                        (sum, n) = (sum + if red { DVec3::new(at[0], at[1], 0.0) } else { DVec3::ZERO }, n + usize::from(red));
                    }
                    None => {
                        // A pixel off the edge may still have some of the map in it.
                        let edge = [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)].iter().any(|n| view.ground([at[0] + n.0 / SIZE[0] as f64, at[1] + n.1 / SIZE[1] as f64]).is_some());
                        wrong += usize::from(!edge && !is_beside(p) && kind != ProjectionKind::PlateCarree);
                    }
                }
            }
            let (at, count) = middle(&rgba, |p| p[0] > p[2]);
            let want = [sum.x / n as f64, sum.y / n as f64];
            let off = ((at[0] - want[0]) * SIZE[0] as f64).hypot((at[1] - want[1]) * SIZE[1] as f64);
            println!("{kind:?} {width:?}: {count} red pixels of {n}, {off:.2} px off, {wrong} beside");
            assert!(n > 200 && (count as f64 / n as f64 - 1.0).abs() < 0.05 && off < 1.0, "{kind:?} {width:?}: {count} red pixels instead of {n}, middle {off} px off");
            assert_eq!(wrong, 0, "{kind:?} {width:?}: something is drawn beside the map");
        }

        // The river: green pixels only near the parallel, in every column of its length that is in view.
        for width in [None, Some(0.8)] {
            let mut map = FlatMap::new(kind);
            if let Some(w) = width {
                map.look_at(parallel, 179f64.to_radians(), w, ASPECT);
            }
            map.fit(ASPECT);
            let view = map.on(ASPECT);
            r.set_fjords(&device, std::slice::from_ref(&river), R);
            r.render(&device, &queue, ViewMode::Map, &cam, cam.altitude_m(), 1.0, &map, &style);
            let (_, _, rgba) = r.read_output(&device, &queue).unwrap();
            let green = |p: &[u8]| p[1] > 100 && p[0] < 100;
            let mut stray = 0;
            for (k, _) in rgba.chunks(4).enumerate().filter(|(_, p)| green(p)) {
                let at = [((k % SIZE[0] as usize) as f64 + 0.5) / SIZE[0] as f64, ((k / SIZE[0] as usize) as f64 + 0.5) / SIZE[1] as f64];
                let Some(d) = view.ground(at) else { continue };
                // How much ground a pixel is here: a lot at the rim of the round maps.
                let px = [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]].iter().filter_map(|s| view.ground([at[0] + s[0] / SIZE[0] as f64, at[1] + s[1] / SIZE[1] as f64])).map(|q| q.angle_between(d)).fold(0.0, f64::max);
                // Half its width, more where the map shrinks the ground, and a few pixels.
                stray += usize::from((d.z.asin() - parallel).abs() > 3.0 * 50_000.0 / R + 4.0 * px);
            }
            let (mut there, mut missing) = (0, 0);
            for p in river[2..river.len() - 2].iter().filter_map(|p| view.at(p.dir)).filter(|p| p.iter().all(|a| (0.01..0.99).contains(a))) {
                let k = (p[1] * SIZE[1] as f64) as usize * SIZE[0] as usize + (p[0] * SIZE[0] as f64) as usize;
                let near = [k, k - 1, k + 1, k - SIZE[0] as usize, k + SIZE[0] as usize].iter().any(|k| rgba[k * 4 + 1] > 80 && rgba[k * 4] < 120);
                (there, missing) = (there + 1, missing + usize::from(!near));
            }
            println!("{kind:?} river {width:?}: {there} points in view, {missing} not drawn, {stray} stray pixels");
            assert_eq!(stray, 0, "{kind:?} {width:?}: the river runs across the map");
            assert!(missing * 50 <= there, "{kind:?} {width:?}: {missing} of {there} points of the river aren't drawn");
        }
    }
}

/// How long `render` takes on the CPU (the drawing itself is waited for outside the clock).
/// `cargo test --release -p rg-render --test flat_map_gpu -- --ignored --nocapture`
#[test]
#[ignore = "prints times, checks nothing"]
fn time_of_a_frame() {
    let instance = wgpu::Instance::default();
    let adapter = block_on(instance.request_adapter(&Default::default())).unwrap();
    let (device, queue) = block_on(adapter.request_device(&Default::default())).unwrap();
    let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), rg_terrain::TILE_CELLS, 1);
    r.resize(&device, [1600, 1000]);
    // 10,000 lines of 16 points, all over the planet.
    let line = |k: usize| {
        let (lat, lon) = ((1.0 - 2.0 * (k as f64 + 0.5) / 10_000.0).asin(), k as f64 * 2.4);
        (0..16).map(|n| RiverPoint { dir: dir(lat, lon + n as f64 * 0.001), height_m: 500.0, bonus: 0.0, water: None, close: None }).collect::<Vec<_>>()
    };
    r.set_fjords(&device, &(0..10_000).map(line).collect::<Vec<_>>(), R);
    let cam = EarthCamera::new(R);
    for kind in ProjectionKind::ALL {
        for width in [None, Some(0.8), Some(0.05)] {
            let mut map = FlatMap::new(kind);
            if let Some(w) = width {
                map.look_at(0.4, 0.3, w, ASPECT);
            }
            map.fit(ASPECT);
            let mut best = f64::MAX;
            for _ in 0..8 {
                let start = std::time::Instant::now();
                r.render(&device, &queue, ViewMode::Map, &cam, cam.altitude_m(), 1.0, &map, &RenderStyle::default());
                best = best.min(start.elapsed().as_secs_f64() * 1000.0);
                r.read_output(&device, &queue).unwrap();
            }
            println!("{kind:?} {width:?}: {best:.2} ms");
        }
    }
}
