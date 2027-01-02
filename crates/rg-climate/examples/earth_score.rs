//! Run the climate model on Earth's real relief, to compare it with measurements.
//!
//! `cargo run -p rg-climate --release --example earth_score <heights.f32> <out stem> [width] [name=value ...]`
//! (`name=value` changes a constant of [`rg_climate::physics::Tune`]).
//!
//! Input: raw little-endian f32 metres, twice as wide as high, row 0 in the north, column 0 at
//! 180° W. Output: `<stem>.temp` (°C) and `<stem>.rain` (mm), raw f32, January to December.
//! The measurements used in s10 are WorldClim 2.1 (monthly normals 1970-2000), which may not be
//! redistributed, so they are not in the repository.

use rg_climate::physics::{Tune, climate_with};
use rg_climate::{ClimateInput, LatLonGrid, PlanetParams};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let raw = std::fs::read(&args[0]).expect("read the heights");
    let fine: Vec<f32> = raw.as_chunks::<4>().0.iter().map(|b| f32::from_le_bytes(*b)).collect();
    let fh = ((fine.len() / 2) as f64).sqrt() as usize;
    let w: usize = args.get(2).map_or(360, |a| a.parse().expect("width"));
    // Seen at 1/6 degree, like a generated world.
    let seen = (0..2160 * 1080).map(|i| fine[(i / 2160 * 2 + 1) * fh / 2160 * 2 * fh + (i % 2160 * 2 + 1) * fh / 2160]).collect();
    let input = ClimateInput::from_fine(&LatLonGrid::from_vec(2160, 1080, seen), 2160 / w);
    let mut tune = Tune::default();
    for change in args.iter().skip(3).filter(|a| a.contains('=')) {
        let (name, value) = change.split_once('=').expect("name=value");
        let (_, field) = tune.fields().into_iter().find(|f| f.0 == name).expect("no such constant");
        *field = value.parse().expect("a number");
    }
    let planet = PlanetParams::default();
    let t0 = std::time::Instant::now();
    let c = climate_with(&planet, &input, &tune);
    println!("{w} wide: {:.0} ms", t0.elapsed().as_secs_f64() * 1000.0);
    for (name, field) in [("temp", &c.temp_c), ("rain", &c.precip_mm), ("u", &c.wind_u), ("v", &c.wind_v)] {
        let bytes: Vec<u8> = (0..12).flat_map(|m| field.iter().flat_map(move |v| v[m].to_le_bytes())).collect();
        std::fs::write(format!("{}.{name}", args[1]), bytes).expect("write");
    }
}
