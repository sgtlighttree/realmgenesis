//! Draws a made-up close-up offscreen: it must lie where its window says, on the globe and on the
//! map, near and far. Skipped where there's no GPU (or software Vulkan).
#![allow(clippy::disallowed_methods)] // see rg-render/src/lib.rs

use rg_geo::{CubeFace, CubeField, TileId, Window};
use rg_render::*;
use rg_terrain::{TerrainSampler, TileGenerator, TILE_CELLS};
use std::sync::Arc;

const R: f64 = 6_371_000.0;
const SIZE: [u32; 2] = [900, 600];

fn block_on<F: std::future::Future>(f: F) -> F::Output {
    let mut f = std::pin::pin!(f);
    let mut cx = std::task::Context::from_waker(std::task::Waker::noop());
    loop {
        if let std::task::Poll::Ready(v) = f.as_mut().poll(&mut cx) {
            return v;
        }
    }
}

/// The pixels that are more red than blue: centre of the lot, their number, and how many lie outside
/// the given box around the centre.
fn red(rgba: &[u8], half: (f64, f64)) -> ((f64, f64), usize, usize) {
    let at: Vec<(f64, f64)> = rgba
        .chunks(4)
        .enumerate()
        .filter(|(_, p)| p[0] > p[2])
        .map(|(k, _)| ((k % SIZE[0] as usize) as f64 + 0.5, (k / SIZE[0] as usize) as f64 + 0.5))
        .collect();
    let n = at.len().max(1) as f64;
    let c = (at.iter().map(|p| p.0).sum::<f64>() / n, at.iter().map(|p| p.1).sum::<f64>() / n);
    let out = at.iter().filter(|p| (p.0 - c.0).abs() > half.0 || (p.1 - c.1).abs() > half.1).count();
    (c, at.len(), out)
}

#[test]
fn a_close_up_lies_in_its_window() {
    let instance = wgpu::Instance::default();
    let Ok(adapter) = block_on(instance.request_adapter(&Default::default())) else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let (device, queue) = block_on(adapter.request_device(&Default::default())).unwrap();
    let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), TILE_CELLS, 900);
    r.resize(&device, SIZE);
    r.set_layer(&device, &queue, &LayerImage { width: 1, height: 1, rgba: vec![40, 40, 200, 255] });
    r.set_heights(&device, &queue, &HeightImage { width: 1, height: 1, metres: vec![500.0], snow_noise: vec![] });
    let flat = TerrainSampler::new(Arc::new(CubeField::from_fn(16, |_| 500.0)), R);
    let tiles = TileGenerator { sampler: flat, planet_level: 3 };
    for face in CubeFace::ALL {
        let mut ids = vec![TileId::root(face)];
        while let Some(id) = ids.pop() {
            let t = tiles.generate(id);
            let vertices = (0..t.positions.len())
                .map(|i| TileVertex { pos: t.positions[i], height_m: t.heights[i], face_uv: t.face_uv[i], parent_height_m: t.parent_heights[i], skirt: t.skirt[i] })
                .collect();
            let up = TileUpload { id: t.id, center: t.center, vertices, patch_radius_m: t.patch_radius_m, max_height_m: t.max_height_m, child_error_m: t.child_error_m, parent_error_m: t.parent_error_m, finest: t.finest };
            r.tiles.insert(&device, up, 0.0);
            if id.level < 3 {
                ids.extend(id.children());
            }
        }
    }

    // Mid latitudes, the date line and next to a pole; the second of two each time.
    for (lat, lon) in [(47.0, 12.0), (-20.0, 179.9), (88.5, -60.0)] {
        let km = 300.0;
        let n = 256;
        let image = |lat: f64, lon: f64| CloseUpImage::new(Window::new(lat, lon, km * 1000.0, n, R), &vec![[0.0, 0.0, 500.0, 0.0]; n * n]);
        r.set_close_ups(&device, &queue, &[image(-lat, lon + 90.0), image(lat, lon)], &[], R, 40_000.0);
        r.set_close_up_colours(&queue, 0, &CloseUpColours::new(&[40, 200, 40, 255].repeat(n * n)));
        r.set_close_up_colours(&queue, 1, &CloseUpColours::new(&[200, 40, 40, 255].repeat(n * n)));
        let style = |cam: &EarthCamera| RenderStyle { graticule: false, ocean_specular: false, sea_floor: 0.0, sun_dir: cam.frame().0, ..Default::default() };
        for dist_m in [600.0e3, 3000.0e3] {
            let mut cam = EarthCamera::new(R);
            (cam.lat, cam.lon, cam.distance_m) = (f64::to_radians(lat), f64::to_radians(lon), dist_m);
            let sel = r.tiles.select(&SelectView {
                eye: cam.eye(),
                view_proj: cam.view_proj_f64(SIZE[0] as f64 / SIZE[1] as f64, cam.altitude_m()),
                radius_m: R,
                exaggeration: 1.0,
                viewport_h_px: SIZE[1] as f64,
                fov_y: cam.fov_y,
                tau_px: 2.0,
                max_cell_px: r.max_cell_px,
                max_level: 3,
                planet_cell_m: 0.0,
                now_s: 100.0,
            });
            assert!(sel.drawn > 0);
            r.render(&device, &queue, ViewMode::Globe, &cam, cam.altitude_m(), 1.0, MapView::default(), &style(&cam));
            let (_, _, rgba) = r.read_output(&device, &queue).unwrap();
            // Seen from right above, 300 km across less half of the soft edge on each side.
            let px_per_km = SIZE[1] as f64 / (2.0 * (0.5 * cam.fov_y).tan() * dist_m * 1e-3);
            let side = km * px_per_km * 0.98;
            let (centre, count, out) = red(&rgba, (0.5 * side + 2.0, 0.5 * side + 2.0));
            assert!((centre.0 - 450.0).hypot(centre.1 - 300.0) < 1.5, "at {lat} {lon} from {dist_m} m: centre {centre:?}");
            assert!((count as f64 / (side * side) - 1.0).abs() < 0.06 && out == 0, "at {lat} {lon} from {dist_m} m: {count} pixels, {} expected, {out} outside", side * side);
        }
        if lat > 80.0 {
            continue; // on this map everything near a pole is smeared out
        }
        let cam = EarthCamera::new(R);
        for width_deg in [6.0, 40.0f64] {
            let map = MapView { center_lon: f64::to_radians(lon), center_lat: f64::to_radians(lat), width_rad: width_deg.to_radians() };
            r.render(&device, &queue, ViewMode::Map, &cam, cam.altitude_m(), 1.0, map, &style(&cam));
            let (_, _, rgba) = r.read_output(&device, &queue).unwrap();
            let px_per_rad = SIZE[0] as f64 / map.width_rad;
            let high = 0.98 * km * 1000.0 / R * px_per_rad;
            let wide = high / map.center_lat.cos();
            let (centre, count, out) = red(&rgba, (0.53 * wide + 2.0, 0.51 * high + 2.0));
            // The square's northern side is wider than its southern one here, so the middle is a bit off.
            assert!((centre.0 - 450.0).abs() < 1.5 && (centre.1 - 300.0).abs() < 1.5 + 0.015 * high, "map at {lat} {lon}, {width_deg} degrees wide: centre {centre:?}");
            assert!((count as f64 / (wide * high) - 1.0).abs() < 0.06 && out == 0, "map at {lat} {lon}, {width_deg} degrees wide: {count} pixels, {} expected, {out} outside", wide * high);
        }
    }
}
