//! Run the climate model on Earth's real relief, to compare it with measurements.
//!
//! `cargo run -p rg-climate --release --example earth_score <heights.f32> <out stem> [width] [name=value ...]`
//! (`name=value` changes a constant of [`rg_climate::physics::Tune`]; `old` runs tier A).
//!
//! Input: raw little-endian f32 metres, twice as wide as high, row 0 in the north, column 0 at
//! 180° W. Output: `<stem>.temp` (°C) and `<stem>.rain` (mm), raw f32, January to December.
//! The measurements used in s10 are WorldClim 2.1 (monthly normals 1970-2000), which may not be
//! redistributed, so they are not in the repository.

use rg_climate::physics::{Tune, climate_with};
use rg_climate::{ClimateInput, LatLonGrid, PlanetParams, tier_a};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let raw = std::fs::read(&args[0]).expect("read the heights");
    let fine: Vec<f32> = raw.as_chunks::<4>().0.iter().map(|b| f32::from_le_bytes(*b)).collect();
    let fh = ((fine.len() / 2) as f64).sqrt() as usize;
    let w: usize = args.get(2).map_or(360, |a| a.parse().expect("width"));
    let (h, k) = (w / 2, 2 * fh / w);
    // A cell is land if most of it is, and then as high as its land.
    let mut height = LatLonGrid::from_vec(w as u32, h as u32, vec![0.0f32; w * h]);
    for (i, out) in height.data.iter_mut().enumerate() {
        let (x, y) = (i % w * k, i / w * k);
        let part: Vec<f32> = (0..k * k).map(|j| fine[(y + j / k) * 2 * fh + x + j % k]).collect();
        let land: Vec<f32> = part.iter().copied().filter(|&v| v > 0.0).collect();
        let of = if 2 * land.len() >= part.len() { land } else { part.into_iter().filter(|&v| v <= 0.0).collect() };
        *out = of.iter().sum::<f32>() / of.len() as f32;
    }
    let t0 = std::time::Instant::now();
    let mut tune = Tune::default();
    for change in args.iter().skip(3).filter(|a| a.contains('=')) {
        let (name, value) = change.split_once('=').expect("name=value");
        let (_, field) = tune.fields().into_iter().find(|f| f.0 == name).expect("no such constant");
        *field = value.parse().expect("a number");
    }
    let (planet, input) = (PlanetParams::default(), ClimateInput { height_m: height });
    let c = if args.iter().any(|a| a == "old") { tier_a(&planet, &input) } else { climate_with(&planet, &input, &tune) };
    println!("{w}x{h}: {:.0} ms", t0.elapsed().as_secs_f64() * 1000.0);
    for (name, field) in [("temp", &c.temp_c), ("rain", &c.precip_mm), ("u", &c.wind_u), ("v", &c.wind_v)] {
        let bytes: Vec<u8> = (0..12).flat_map(|m| field.iter().flat_map(move |v| v[m].to_le_bytes())).collect();
        std::fs::write(format!("{}.{name}", args[1]), bytes).expect("write");
    }
}
