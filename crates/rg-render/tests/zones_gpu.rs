//! The shader works out Köppen's climate zones and the ground seen from space by itself for every
//! pixel. They must be what `rg_pipeline` finds, since the legend, readouts and exports use that. Skipped where there's no
//! GPU (or software Vulkan).
//!
//! The ground is compared on worlds as they are made: what a year comes to is worked out for a grid
//! (`year.rs`), and between its places a climate that jumps from cell to cell, as the made-up one does
//! over 4 km high cliffs, would come out a little different.
#![allow(clippy::disallowed_methods)] // see rg-render/src/lib.rs

use rg_pipeline::layers;
use rg_render::*;
use rg_terrain::TILE_CELLS;

const SIZE: [u32; 2] = [1024, 512];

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
fn the_shader_finds_the_same_climate() {
    let instance = wgpu::Instance::default();
    let Ok(adapter) = block_on(instance.request_adapter(&Default::default())) else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let (device, queue) = block_on(adapter.request_device(&Default::default())).unwrap();

    // A small world with a made-up climate, which has every zone somewhere.
    let mut p = rg_pipeline::WorldParams::default();
    p.tectonics.seed = 3;
    p.tectonics.res = 48;
    let mut world = rg_pipeline::generate(&p);
    for v in &mut world.tectonics.height_m.data {
        *v = v.abs().max(20.0);
    }
    let (w, h) = (world.climate.width as usize, world.climate.height as usize);
    for y in 0..h {
        for x in 0..w {
            let (a, b) = (x as f32 / w as f32 * std::f32::consts::TAU, y as f32 / h as f32 * std::f32::consts::TAU);
            let k = y * w + x;
            let mean = 14.0 + 22.0 * (3.0 * a).sin() - 12.0 * (2.0 * b).cos();
            let swing = 16.0 + 15.0 * (2.0 * b + a).sin();
            let rain = 10f32.powf(1.75 + 0.75 * (5.0 * a + 3.0 * b).sin());
            let wet = 1.1 * (4.0 * b - 2.0 * a).sin(); // when in the year it rains
            for m in 0..12 {
                let season = -((m as f32 + 0.5) / 12.0 * std::f32::consts::TAU).cos() * if y < h / 2 { 1.0 } else { -1.0 };
                world.climate.temp_c[k][m] = mean + swing * season;
                world.climate.precip_mm[k][m] = rain * (2.2 * wet * season).exp();
            }
        }
    }

    let eq = layers::Equirect::new(&world, SIZE[0], SIZE[1]);
    let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), TILE_CELLS, 900);
    r.resize(&device, SIZE);
    r.set_heights(&device, &queue, &HeightImage { width: eq.width, height: eq.height, metres: eq.heights.clone(), snow_noise: eq.ragged.clone() });
    let (res, field) = layers::bake_coast(&world);
    r.set_coast(&device, &queue, &CoastImage { res, field });
    r.set_layer(&device, &queue, &LayerImage { width: 1, height: 1, rgba: vec![0, 0, 0, 255] });
    r.set_rivers(&device, &queue, &RiverImage { width: 1, height: 1, field: vec![255] }); // none
    let colours = layers::koppen_colours();
    let c = &world.climate;
    r.set_climate(&device, &queue, &ClimateImage { width: c.width, height: c.height, data: layers::climate_images(&world), rule: layers::CLIMATE_RULE, colours, ground: layers::ground_colours() });
    r.set_look(LayerLook::ClimateZones);
    // Each pixel is one of the height picture's.
    let cam = EarthCamera::new(6_371_000.0);
    let map = MapView { center_lon: 0.0, center_lat: 0.0, width_rad: std::f64::consts::TAU };
    let style = RenderStyle { relief_shading: 0.0, graticule: false, sea_floor: 0.0, ..Default::default() };
    r.render(&device, &queue, ViewMode::Map, &cam, cam.altitude_m(), 1.0, map, &style);
    let (_, _, rgba) = r.read_output(&device, &queue).unwrap();

    let class = |x: usize, y: usize| {
        let (lat, lon) = (layers::lat_of_row(y as u32, SIZE[1]), layers::lon_of_col(x as u32, SIZE[0]));
        layers::ClimateSample::at(&world, lat, lon, eq.heights[y * SIZE[0] as usize + x]).koppen(lat) as usize
    };
    let mut seen = [0u32; 31];
    let mut wrong = Vec::new();
    for y in 1..SIZE[1] as usize - 1 {
        for x in 1..SIZE[0] as usize - 1 {
            // Away from borders, where a pixel is a mix of zones.
            let k = class(x, y);
            if [(x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)].iter().any(|&(x, y)| class(x, y) != k) {
                continue;
            }
            seen[k] += 1;
            let at = 4 * (y * SIZE[0] as usize + x);
            if (0..3).any(|c| rgba[at + c].abs_diff(colours[k][c]) > 2) {
                wrong.push((x, y, k, [rgba[at], rgba[at + 1], rgba[at + 2]]));
            }
        }
    }
    let missing: Vec<usize> = (1..=30).filter(|&k| seen[k] == 0).collect();
    assert!(missing.is_empty(), "the made-up climate doesn't have the zones {missing:?}: {seen:?}");
    // Thin tongues of a zone can lie between the pixels.
    let share = wrong.len() as f64 / seen.iter().sum::<u32>() as f64;
    assert!(share < 1e-3, "{} pixels differ ({share:.4}), such as {:?}", wrong.len(), &wrong[..wrong.len().min(8)]);

}

#[test]
fn the_shader_finds_the_same_ground() {
    let instance = wgpu::Instance::default();
    let Ok(adapter) = block_on(instance.request_adapter(&Default::default())) else {
        eprintln!("skipped: no GPU adapter");
        return;
    };
    let (device, queue) = block_on(adapter.request_device(&Default::default())).unwrap();
    for seed in [3, 7] {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.seed = seed;
        p.tectonics.res = 96;
        let world = rg_pipeline::generate(&p);
        let eq = layers::Equirect::new(&world, SIZE[0], SIZE[1]);
        let mut r = PlanetRenderer::new(&device, &queue, &rg_terrain::tile_indices(), TILE_CELLS, 900);
        r.resize(&device, SIZE);
        r.set_heights(&device, &queue, &HeightImage { width: eq.width, height: eq.height, metres: eq.heights.clone(), snow_noise: eq.ragged.clone() });
        // No coast field: everything is drawn as land.
        r.set_layer(&device, &queue, &LayerImage { width: 1, height: 1, rgba: vec![0, 0, 0, 255] });
        r.set_rivers(&device, &queue, &RiverImage { width: 1, height: 1, field: vec![255] }); // none
        let c = &world.climate;
        r.set_climate(&device, &queue, &ClimateImage { width: c.width, height: c.height, data: layers::climate_images(&world), rule: layers::CLIMATE_RULE, colours: layers::koppen_colours(), ground: layers::ground_colours() });
        r.set_look(LayerLook::Satellite { lake: [40, 80, 120] });
        let cam = EarthCamera::new(6_371_000.0);
        let map = MapView { center_lon: 0.0, center_lat: 0.0, width_rad: std::f64::consts::TAU };
        let style = RenderStyle { relief_shading: 0.0, graticule: false, sea_floor: 0.0, ..Default::default() };
        r.render(&device, &queue, ViewMode::Map, &cam, cam.altitude_m(), 1.0, map, &style);
        let (_, _, rgba) = r.read_output(&device, &queue).unwrap();
        let ours = eq.bake(&world, layers::Layer::Satellite);
        let off = |at: usize| (0..3).map(|c| rgba[at + c].abs_diff(ours[at + c])).max().unwrap();
        let mut off: Vec<u8> = (0..ours.len() / 4).filter(|&k| eq.heights[k] > 0.0).map(|k| off(4 * k)).collect();
        off.sort();
        assert!(off.len() > 50_000, "seed {seed} has land");
        let (most, nearly_all) = (off[off.len() - 1], off[(off.len() - 1) * 999 / 1000]);
        assert!(nearly_all <= 3 && most <= 10, "seed {seed}: 1 pixel in 1000 is off by {nearly_all} of 255 or more, one by {most}");
    }
}
