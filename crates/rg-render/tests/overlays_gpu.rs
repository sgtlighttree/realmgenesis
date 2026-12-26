//! Layers over the first one: the shader must mix them as `rg_pipeline::layers::mix_over` does for
//! files. Skipped where there's no GPU (or software Vulkan).
#![allow(clippy::disallowed_methods)] // see rg-render/src/lib.rs

use rg_pipeline::layers::mix_over;
use rg_render::*;
use rg_terrain::TILE_CELLS;

const SIZE: [u32; 2] = [256, 128];
const GROUND: [u8; 3] = [200, 180, 90];
const SEA: [u8; 3] = [20, 60, 120];
const TOP: [u8; 3] = [30, 200, 60];

fn block_on<F: std::future::Future>(f: F) -> F::Output {
    let mut f = std::pin::pin!(f);
    let mut cx = std::task::Context::from_waker(std::task::Waker::noop());
    loop {
        if let std::task::Poll::Ready(v) = f.as_mut().poll(&mut cx) {
            return v;
        }
    }
}

/// 64 x 32 texels: the colour and alpha of each by its column.
fn image(texel: impl Fn(u32) -> [u8; 4]) -> LayerImage {
    LayerImage { width: 64, height: 32, rgba: (0..64 * 32).flat_map(|i| texel(i % 64)).collect() }
}

#[test]
fn overlays_mix_as_in_files() {
    let instance = wgpu::Instance::default();
    let Ok(adapter) = block_on(instance.request_adapter(&Default::default())) else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let (device, queue) = block_on(adapter.request_device(&Default::default())).unwrap();
    let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), TILE_CELLS, 900);
    r.resize(&device, SIZE);
    r.set_rivers(&device, &queue, &RiverImage { width: 1, height: 1, field: vec![255] });
    // Its colours for land and sea lie next to each other everywhere.
    r.set_layer(&device, &queue, &image(|x| if x % 2 == 0 { [GROUND[0], GROUND[1], GROUND[2], 255] } else { [SEA[0], SEA[1], SEA[2], 0] }));
    let [t0, t1, t2] = TOP;
    let everywhere = image(|x| [t0, t1, t2, if x % 2 == 0 { 255 } else { 0 }]);
    // Somebody's in the eastern half only.
    let east = image(|x| if x >= 32 { [t0, t1, t2, 255] } else { [136, 132, 124, 0] });

    let cam = EarthCamera::new(6_371_000.0);
    let map = MapView { center_lon: 0.0, center_lat: 0.0, width_rad: std::f64::consts::TAU };
    // The colours a quarter of the way in from the west and from the east.
    let mut look = |r: &mut PlanetRenderer, all_land: bool, overlays: &[Overlay], strength: f32| -> [[u8; 3]; 2] {
        r.set_coast(&device, &queue, &CoastImage { res: 1, field: [if all_land { 255 } else { 0 }, 0].repeat(6 * 4) });
        r.set_overlays(&device, &queue, overlays);
        let style = RenderStyle { relief_shading: 0.0, graticule: false, sea_floor: 0.0, overlays: [strength; OVERLAYS], ..Default::default() };
        r.render(&device, &queue, ViewMode::Map, &cam, cam.altitude_m(), 1.0, &map, &style);
        let (w, h, rgba) = r.read_output(&device, &queue).unwrap();
        [w / 4, 3 * w / 4].map(|x| {
            let at = 4 * (h / 2 * w + x) as usize;
            [rgba[at], rgba[at + 1], rgba[at + 2]]
        })
    };
    let near = |got: [u8; 3], want: [u8; 3], what: &str| assert!((0..3).all(|k| got[k].abs_diff(want[k]) <= 2), "{what}: {got:?}, not {want:?}");

    let over = |image, kind| [Overlay { image, kind }];
    for got in look(&mut r, true, &[], 1.0) {
        near(got, GROUND, "nothing over it");
    }
    for got in look(&mut r, true, &over(&everywhere, OverlayKind::Land), 0.4) {
        near(got, mix_over(GROUND, TOP, 0.4), "a picture over land");
    }
    for got in look(&mut r, false, &over(&everywhere, OverlayKind::Land), 0.4) {
        near(got, SEA, "a picture for land only, at sea");
    }
    for got in look(&mut r, false, &over(&everywhere, OverlayKind::LandAndWater), 0.4) {
        near(got, mix_over(SEA, TOP, 0.4), "a picture over the sea");
    }
    let [west, there] = look(&mut r, true, &over(&east, OverlayKind::Areas), 0.6);
    near(west, GROUND, "nobody's land");
    near(there, mix_over(GROUND, TOP, 0.6), "somebody's land");
    // Two of them, from the bottom up.
    let two = [Overlay { image: &everywhere, kind: OverlayKind::Land }, Overlay { image: &east, kind: OverlayKind::Areas }];
    let [west, there] = look(&mut r, true, &two, 0.5);
    near(west, mix_over(GROUND, TOP, 0.5), "the lower one alone");
    near(there, mix_over(mix_over(GROUND, TOP, 0.5), TOP, 0.5), "both");
}
