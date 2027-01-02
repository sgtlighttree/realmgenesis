//! Clouds lie over the globe and flat maps seen from afar, are gone near the ground, and go with the wind.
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
    r.set_clouds(&device, &queue, &CloudImage { res: n - 1, data, drift_res: 1, drift: vec![[0.0, 0.2]; 24] });

    let radius = 6_371_000.0;
    let map = |width_deg: f64| MapView { width_rad: width_deg.to_radians(), ..Default::default() };
    let mut shot_at = |mode, distance_m: f64, clouds: f32, drift: Option<f32>, width_deg: f64| {
        let cam = EarthCamera { lat: 0.0, lon: 0.0, distance_m, ..EarthCamera::new(radius) };
        let style = RenderStyle { graticule: false, clouds, drift, sun_dir: glam::DVec3::X, ..Default::default() };
        r.render(&device, &queue, mode, &cam, cam.altitude_m(), 1.0, map(width_deg), &style);
        r.read_output(&device, &queue).unwrap().2
    };
    let mut shot = |mode, distance_m, clouds| shot_at(mode, distance_m, clouds, None, 360.0);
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
    let (clear, cloudy) = (shot(ViewMode::Map, afar, 0.0), shot(ViewMode::Map, afar, 1.0));
    // Four faces lie side by side on the map: each is half covered. The map's middle is one's middle.
    assert!(at(&cloudy, 120, 128) > 180, "also on the map: {}", at(&cloudy, 120, 128));
    assert!(at(&cloudy, 140, 128).abs_diff(at(&clear, 140, 128)) < 4, "none there on the map");
    assert!(shot_at(ViewMode::Map, afar, 0.0, None, 5.0) == shot_at(ViewMode::Map, afar, 1.0, None, 5.0), "none on a map of a small piece");

    // The edge at the middle goes with the wind. How far white goes to the right from inside the cloud.
    let mut white = |drift| {
        let picture = shot_at(ViewMode::Map, afar, 1.0, drift, 90.0);
        (64..SIZE[0]).take_while(|&x| at(&picture, x, 128) > 180).count() as i32
    };
    let (still, early, late) = (white(None), white(Some(0.42)), white(Some(0.58)));
    assert!(early < still - 4 && late > still + 4, "{early} {still} {late}");
}
