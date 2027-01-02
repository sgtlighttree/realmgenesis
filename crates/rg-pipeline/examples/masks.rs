//! The masks of a close-up, or of a face of the planet, as pictures to look at:
//! `cargo run -p rg-pipeline --release --example masks -- <world.rgworld> <folder> [close-up number | face:0-5] [points]`
//! Without a number it lists the close-ups.

use rg_geo::{CubeFace, DetMath};
use rg_pipeline::masks::{Cover, Measure, Piece, Place, PlanetSource};
use std::path::Path;

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [source, folder, rest @ ..] = a.as_slice() else { return Err("usage: masks <world.rgworld> <folder> [close-up | face:0-5] [points]".into()) };
    let bytes = std::fs::read(source).map_err(|e| format!("{source}: {e}"))?;
    let world = rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).map_err(|e| e.to_string())?)?;
    let Some(which) = rest.first() else {
        println!("seed {}, {} cells", world.params.tectonics.seed, world.tectonics.height_m.res);
        for (k, c) in world.close_ups.iter().enumerate() {
            let d = c.window.centre;
            let (low, high) = (0..c.height_m.len()).fold((f32::MAX, f32::MIN), |(l, h), i| (l.min(c.height_m[i]), h.max(c.top_m(i))));
            let sea = (0..c.height_m.len()).filter(|&i| c.is_sea(i)).count() * 100 / c.height_m.len();
            println!("{k}: {:.1} {:.1}, {} km, {low:.0} to {high:.0} m, {sea}% sea", d.z.asin_det().to_degrees(), d.y.atan2_det(d.x).to_degrees(), c.window.size_m / 1000.0);
        }
        return Ok(());
    };
    let points = rest.get(1).and_then(|p| p.parse().ok()).unwrap_or(1024);
    let t = std::time::Instant::now();
    let p = match which.strip_prefix("face:") {
        Some(f) => {
            let face = CubeFace::ALL[f.parse::<usize>().map_err(|_| "faces are 0 to 5")?];
            let planet = PlanetSource::new(&world);
            println!("{:.1} s for the planet", t.elapsed().as_secs_f64());
            Piece::of_planet(&world, &planet, Place::Face { face, points, radius_m: world.params.tectonics.radius_m }, &|_| true)
        }
        None => Piece::of_close_up(&world, &world.close_ups[which.parse::<usize>().map_err(|_| "which close-up?")?], points, 1.0, &|_| true),
    }
    .ok_or("stopped")?;
    println!("{:.1} s", t.elapsed().as_secs_f64());
    let dir = Path::new(folder);
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let n = p.place.points();
    // Slopes of the whole planet are gentle: steeper there, or nothing would show.
    let steeper = if which.starts_with("face") { 14.0 } else { 1.6 };
    let light = |i: usize| {
        let v = p.normal(i, steeper).map(|v| v as f64 / 127.5 - 1.0);
        ((-0.5 * v[0] + 0.5 * v[1] + 0.707 * v[2]) / 0.707).clamp(0.25, 1.6)
    };
    let lit = |c: [u8; 3], i: usize| c.map(|c| (c as f64 * light(i)).min(255.0) as u8);
    save(dir, "colour", n, &(0..n * n).flat_map(|i| lit(p.colour[i], i)).collect::<Vec<_>>())?;
    let cover = |i: usize| {
        let mut c = [0.0; 3];
        for (k, &w) in p.cover[i].iter().enumerate() {
            (0..3).for_each(|j| c[j] += Cover::ALL[k].colour()[j] as f64 * w as f64 / 255.0);
        }
        c.map(|c| c as u8)
    };
    save(dir, "cover", n, &(0..n * n).flat_map(cover).collect::<Vec<_>>())?;
    save(dir, "normal", n, &(0..n * n).flat_map(|i| p.normal(i, 1.0)).collect::<Vec<_>>())?;
    // Eight and eight masks on one sheet each, at half their size.
    let half = n / 2;
    let sheet = |of: &dyn Fn(usize, usize) -> u8| -> Vec<u8> { (0..2 * half).flat_map(|y| (0..4 * half).map(move |x| (x, y))).flat_map(|(x, y)| [of(x / half + 4 * (y / half), (y % half) * 2 * n + (x % half) * 2); 3]).collect() };
    save_wide(dir, "covers", 4 * half, 2 * half, &sheet(&|k, i| p.cover[i][k]))?;
    save_wide(dir, "measures", 4 * half, 2 * half, &sheet(&|k, i| p.measure[i][k]))?;
    println!("covers: {:?}", Cover::ALL.map(|c| (c.word(), p.cover.iter().map(|v| v[c as usize] as u64).sum::<u64>() * 100 / 255 / p.cover.len() as u64)));
    println!("measures: {:?}", Measure::ALL.map(|c| (c.word(), p.measure.iter().map(|v| v[c as usize] as u64).sum::<u64>() / p.cover.len() as u64)));
    Ok(())
}

fn save(dir: &Path, name: &str, n: usize, rgb: &[u8]) -> Result<(), String> {
    save_wide(dir, name, n, n, rgb)
}

fn save_wide(dir: &Path, name: &str, w: usize, h: usize, rgb: &[u8]) -> Result<(), String> {
    let file = std::fs::File::create(dir.join(format!("{name}.png"))).map_err(|e| e.to_string())?;
    let mut png = png::Encoder::new(std::io::BufWriter::new(file), w as u32, h as u32);
    png.set_color(png::ColorType::Rgb);
    png.write_header().and_then(|mut p| p.write_image_data(rgb)).map_err(|e| e.to_string())
}
