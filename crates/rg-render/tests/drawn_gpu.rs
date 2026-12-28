//! Maps in the look of a drawn one: tints by height, the pen along the coast, water lines, paper.
//! Skipped where there's no GPU (or software Vulkan).
#![allow(clippy::disallowed_methods)] // see rg-render/src/lib.rs

use rg_render::*;
use rg_terrain::TILE_CELLS;

const SIZE: [u32; 2] = [512, 384];
const LOW: [u8; 3] = [200, 219, 163];
const HIGH: [u8; 3] = [234, 206, 152];
const SEA: [u8; 3] = [214, 234, 243];
const DEEP: [u8; 3] = [130, 176, 209];
const PEN: [u8; 3] = [60, 40, 20];
const RIPPLE: [u8; 3] = [90, 20, 90];
const PAPER: [u8; 3] = [236, 219, 180];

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
fn a_drawn_map_has_coasts_tints_and_paper() {
    let instance = wgpu::Instance::default();
    let Ok(adapter) = block_on(instance.request_adapter(&Default::default())) else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let (device, queue) = block_on(adapter.request_device(&Default::default())).unwrap();
    let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), TILE_CELLS, 900);
    r.resize(&device, SIZE);
    r.set_rivers(&device, &queue, &RiverImage { width: 1, height: 1, field: vec![255] });
    // Land on the first of the cube's faces, 45° to each side of the prime meridian: high in the
    // north, low in the south. The sea is deep in the north.
    let field = (0..6).flat_map(|face| [if face == 0 { 255 } else { 0 }, 0].repeat(4)).collect();
    r.set_coast(&device, &queue, &CoastImage { res: 1, field });
    let metres = (0..64 * 32)
        .map(|k| match (k / 64 < 16, (24..40).contains(&(k % 64))) {
            (true, true) => 1500.0,
            (false, true) => 100.0,
            (true, false) => -4000.0,
            (false, false) => -50.0,
        })
        .collect();
    r.set_heights(&device, &queue, &HeightImage { width: 64, height: 32, metres, snow_noise: vec![] });
    r.set_look(LayerLook::Drawn(Box::new(DrawnLook {
        paper: PAPER,
        age: 0.0,
        land: LOW,
        heights: vec![(0.0, LOW), (1000.0, HIGH)],
        sea: SEA,
        depths: vec![(-3000.0, DEEP)],
        lake: SEA,
        relief: 1.0,
        coast: (PEN, 3.0),
        ripples: (2, 8.0, RIPPLE),
        shore: None,
        grid: PEN,
    })));
    let cam = EarthCamera::new(6_371_000.0);
    let style = RenderStyle { relief_shading: 0.0, graticule: false, ..Default::default() };
    let map = MapView { center_lon: 0.0, center_lat: 0.0, width_rad: std::f64::consts::TAU };
    let mut picture = |mode| {
        r.render(&device, &queue, mode, &cam, cam.altitude_m(), 1.0, map, &style);
        let (w, _, rgba) = r.read_output(&device, &queue).unwrap();
        move |x: u32, y: u32| {
            let at = 4 * (y * w + x) as usize;
            [rgba[at], rgba[at + 1], rgba[at + 2]]
        }
    };
    let near = |got: [u8; 3], want: [u8; 3], what: &str| assert!((0..3).all(|k| got[k].abs_diff(want[k]) <= 3), "{what}: {got:?}, not {want:?}");
    // 256 pixels are 180°: the equator is in row 192, the coast in columns 192 and 320.
    let at = picture(ViewMode::Map);
    near(at(256, 160), HIGH, "high land");
    near(at(256, 224), LOW, "low land");
    near(at(60, 160), DEEP, "deep sea");
    near(at(60, 224), SEA, "shallow sea");
    near(at(320, 210), PEN, "the coast");
    // Lines 8 and 16 pixels out, and nothing after them.
    let red = |x: u32| at(x, 210)[1];
    // The hand that draws them isn't quite steady.
    let line = |x: u32| red(x - 1).min(red(x));
    assert!(line(328) < red(324) && line(336) < red(332), "water lines: {:?}", (320..340).map(red).collect::<Vec<_>>());
    near(at(350, 210), SEA, "the sea beyond the lines");
    near(at(256, 20), PAPER.map(|c| (c as f32 * 0.972).round() as u8), "beside the map");
    let at = picture(ViewMode::Globe);
    near(at(3, 3), PAPER.map(|c| (c as f32 * 0.972).round() as u8), "beside the globe");
}
