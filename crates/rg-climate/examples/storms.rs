//! Typhoons on Earth's real relief, to compare them with real ones (`docs/design/typhoons.md`).
//!
//! `cargo run -p rg-climate --release --example storms <heights.f32> <out.png> [years drawn]`
//! (the heights as for `earth_score`).

use rg_climate::storms::{Sky, Storm, TYPHOON};
use rg_geo::DetMath;
use rg_climate::{ClimateInput, LatLonGrid, PlanetParams, climate};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let raw = std::fs::read(&args[0]).expect("read the heights");
    let fine: Vec<f32> = raw.as_chunks::<4>().0.iter().map(|b| f32::from_le_bytes(*b)).collect();
    let fh = ((fine.len() / 2) as f64).sqrt() as usize;
    let seen = (0..2160 * 1080).map(|i| fine[(i / 2160 * 2 + 1) * fh / 2160 * 2 * fh + (i % 2160 * 2 + 1) * fh / 2160]).collect();
    let input = ClimateInput::from_fine(&LatLonGrid::from_vec(2160, 1080, seen), 6);
    let planet = PlanetParams::default();
    let c = climate(&planet, &input);
    let t0 = std::time::Instant::now();
    let sky = Sky::new(&c, &input.height_m, &planet);
    let made = t0.elapsed();
    const YEARS: u32 = 100;
    let storms = sky.storms(1, YEARS);
    println!("sky {:.0} ms, {YEARS} years {:.0} ms", made.as_secs_f64() * 1e3, (t0.elapsed() - made).as_secs_f64() * 1e3);
    let place = |s: &Storm| (s.points[0].z.asin_det().to_degrees(), s.points[0].y.atan2_det(s.points[0].x).to_degrees());
    let basin = |s: &Storm| match place(s) {
        (lat, lon) if lat > 0.0 && lon > 100.0 => "Western North Pacific",
        (lat, lon) if lat > 0.0 && !(-100.0..100.0).contains(&lon) || lat > 0.0 && lon < -84.0 && lat < 17.0 => "Eastern North Pacific",
        (lat, lon) if lat > 0.0 && lon < 0.0 => "Atlantic",
        (lat, _) if lat > 0.0 => "North Indian",
        (_, lon) if (20.0..135.0).contains(&lon) => "South Indian",
        (_, lon) if !(-70.0..135.0).contains(&lon) => "South Pacific",
        _ => "South Atlantic",
    };
    for (name, real) in [("Western North Pacific", 26.0), ("Eastern North Pacific", 17.0), ("Atlantic", 12.0), ("North Indian", 5.0), ("South Indian", 16.0), ("South Pacific", 10.0), ("South Atlantic", 0.1)] {
        let of: Vec<&Storm> = storms.iter().filter(|s| basin(s) == name).collect();
        let mut months = [0; 12];
        of.iter().for_each(|s| months[s.month as usize] += 1);
        let strong = of.iter().filter(|s| s.strongest() >= TYPHOON).count();
        println!("{name:22} {:5.1} a year (Earth about {real:4.1}), {:3.0}% typhoons, born by month {months:?}", of.len() as f64 / YEARS as f64, 100.0 * strong as f64 / of.len().max(1) as f64);
    }
    let days = storms.iter().map(|s| s.points.len() as f64 / 4.0).sum::<f64>() / storms.len() as f64;
    println!("all: {:.1} a year, {days:.1} days each", storms.len() as f64 / YEARS as f64);
    for (name, lat, lon) in [("Luzon", 17.0f64, 121.0f64), ("Mindanao", 7.5, 125.0), ("Taiwan", 23.7, 121.0), ("Tokyo", 35.7, 139.7), ("Florida", 26.0, -80.5), ("Madagascar", -18.0, 48.0), ("Hawaii", 20.0, -156.0), ("Rio", -23.0, -43.0)] {
        let (sa, ca) = lat.to_radians().sin_cos_det();
        let (so, co) = lon.to_radians().sin_cos_det();
        let d = glam::DVec3::new(ca * co, ca * so, sa);
        let near = |least: f32| storms.iter().filter(|s| s.wind_near(d, 200.0 / 6371.0) >= least).count() as f64 / YEARS as f64;
        println!("{name:12} within 200 km: {:.2} storms a year, {:.2} typhoons", near(17.5), near(TYPHOON));
    }
    for (name, lat, lon) in [("Philippine Sea", 14.0f64, 135.0f64), ("off Mexico", 14.0, -105.0), ("Atlantic", 14.0, -45.0), ("Caribbean", 16.0, -75.0), ("Bay of Bengal", 14.0, 88.0), ("Coral Sea", -15.0, 155.0), ("Tahiti", -17.0, -145.0), ("off Peru", -12.0, -100.0), ("off Brazil", -14.0, -32.0), ("Mauritius", -15.0, 65.0)] {
        let d = glam::DVec3::new(lat.to_radians().cos_det() * lon.to_radians().cos_det(), lat.to_radians().cos_det() * lon.to_radians().sin_det(), lat.to_radians().sin_det());
        print!("{name:15}");
        for m in [1, 4, 7, 10] {
            let [t, r, s] = sky.told(d, m);
            print!("  {t:4.1} C {r:4.0} mm {s:4.1} m/s |");
        }
        println!();
    }
    // The map.
    let drawn: f32 = args.get(2).map_or(8.0, |a| a.parse().expect("years"));
    let (w, h) = (1800usize, 900usize);
    let mut rgb: Vec<u8> = (0..w * h).flat_map(|k| if fine[(k / w * 2 + 1) * fh / 1800 * 2 * fh + (k % w * 2 + 1) * 2 * fh / 3600] > 0.0 { [70, 74, 82] } else { [22, 30, 46] }).collect();
    for s in &storms[..(storms.len() as f32 * drawn / YEARS as f32) as usize] {
        for (p, v) in s.points.windows(2).zip(&s.wind) {
            for k in 0..24 {
                let d = p[0].lerp(p[1], k as f64 / 24.0).normalize();
                let x = ((d.y.atan2_det(d.x) / std::f64::consts::TAU + 0.5) * w as f64) as usize % w;
                let y = ((0.5 - d.z.asin_det() / std::f64::consts::PI) * h as f64) as usize % h;
                let c = match *v { v if v < 17.5 => [90, 130, 170], v if v < 33.0 => [120, 210, 190], v if v < 50.0 => [250, 220, 110], v if v < 60.0 => [250, 140, 60], _ => [235, 60, 60] };
                rgb[(y * w + x) * 3..][..3].copy_from_slice(&c);
            }
        }
    }
    let mut png = png::Encoder::new(std::fs::File::create(&args[1]).expect("write"), w as u32, h as u32);
    png.set_color(png::ColorType::Rgb);
    png.write_header().and_then(|mut p| p.write_image_data(&rgb)).expect("write");
}
