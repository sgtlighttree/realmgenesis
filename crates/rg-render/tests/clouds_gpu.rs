//! Clouds lie over the globe seen from afar, and are gone near the ground and on flat maps.
//! Skipped where there's no GPU (or software Vulkan).
#![allow(clippy::disallowed_methods)] // see rg-render/src/lib.rs

use rg_render::*;
use rg_terrain::TILE_CELLS;

const SIZE: [u32; 2] = [256, 256];

fn block_on<F: std::future::Future>(f: F) -> F::Output {
    let mut f = std::pin::pin!(f);
    let mut cx = std::task::Context::from_waker(std::task::Waker::noop());
    loop {
        if let std::task::Poll::Ready(v) = f.as_mut().poll(&mut cx) {
            return v;
        }
    }
}

#[test]
fn clouds_only_from_afar() {
    let instance = wgpu::Instance::default();
    let Ok(adapter) = block_on(instance.request_adapter(&Default::default())) else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let (device, queue) = block_on(adapter.request_device(&Default::default())).unwrap();
    let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), TILE_CELLS, 900);
    r.resize(&device, SIZE);
    r.set_layer(&device, &queue, &LayerImage { width: 1, height: 1, rgba: vec![20, 40, 90, 255] });
    // The faces around the equator are half covered: from the middle to one side.
    let n = 65u32;
    let data = (0..6 * n * n).flat_map(|i| [if i % n < n / 2 { 255 } else { 0 }, 128]).collect();
    r.set_clouds(&device, &queue, &CloudImage { res: n - 1, data });

    let radius = 6_371_000.0;
    let mut shot = |mode, distance_m: f64, clouds: f32| {
        let cam = EarthCamera { lat: 0.0, lon: 0.0, distance_m, ..EarthCamera::new(radius) };
        let style = RenderStyle { graticule: false, clouds, sun_dir: glam::DVec3::X, ..Default::default() };
        r.render(&device, &queue, mode, &cam, cam.altitude_m(), 1.0, MapView::default(), &style);
        r.read_output(&device, &queue).unwrap().2
    };
    // No tiles are loaded, so behind the clouds is the sky.
    let at = |rgba: &[u8], x: u32, y: u32| rgba[(4 * (y * SIZE[0] + x)) as usize];
    let afar = 2.2 * radius;
    let (clear, cloudy) = (shot(ViewMode::Globe, afar, 0.0), shot(ViewMode::Globe, afar, 1.0));
    let (west, east) = (100, 156);
    assert!(at(&cloudy, west, 128) > 200, "clouds are white: {}", at(&cloudy, west, 128));
    assert!(at(&cloudy, east, 128).abs_diff(at(&clear, east, 128)) < 4, "none there");
    assert_eq!(at(&cloudy, 2, 2), at(&clear, 2, 2), "none in space");
    let near = 0.05 * radius;
    assert!(shot(ViewMode::Globe, near, 0.0) == shot(ViewMode::Globe, near, 1.0), "none near the ground");
    assert!(shot(ViewMode::Map, afar, 0.0) == shot(ViewMode::Map, afar, 1.0), "none on the map");
}
