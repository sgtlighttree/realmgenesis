//! A close-up of 150 km and one of 50 km inside it, as shaded pictures of the same ground:
//! `cargo run -p rg-pipeline --release --example closer -- <world.rgworld> <lat> <lon> <out folder>`
use rg_geo::Window;
use rg_pipeline::close_up::{self, CloseUp};
use std::sync::Arc;

/// Light from the north-west on the ground, `side × side` pixels of the middle `km`; rivers in blue.
fn picture(c: &CloseUp, km: f64, side: usize, path: &str) {
    let n = c.window.n;
    let part = km * 1000.0 / c.window.size_m;
    let at = |v: f64| (0.5 + (v / side as f64 - 0.5) * part) * (n - 1) as f64;
    let top = |x: f64, y: f64| {
        let (i, j) = ((x as usize).min(n - 2), (y as usize).min(n - 2));
        let (u, v) = (x - i as f64, y - j as f64);
        let h = |i: usize, j: usize| c.top_m(j * n + i) as f64;
        (h(i, j) * (1.0 - u) + h(i + 1, j) * u) * (1.0 - v) + (h(i, j + 1) * (1.0 - u) + h(i + 1, j + 1) * u) * v
    };
    let mut rgb = Vec::with_capacity(side * side * 3);
    for k in 0..side * side {
        let (x, y) = (at((k % side) as f64 + 0.5).clamp(1.0, n as f64 - 2.5), at((k / side) as f64 + 0.5).clamp(1.0, n as f64 - 2.5));
        let two = 2.0 * c.window.cell_m();
        let (e, s) = ((top(x + 1.0, y) - top(x - 1.0, y)) / two, (top(x, y + 1.0) - top(x, y - 1.0)) / two);
        let light = ((0.6 * e + 0.6 * s + 0.7) / (1.0 + e * e + s * s).sqrt() / 0.7).clamp(0.2, 1.5);
        let i = y.round() as usize * n + x.round() as usize;
        let c = if c.is_sea(i) || c.is_lake(i) { [120.0, 160.0, 185.0] } else { [170.0 * light; 3] };
        rgb.extend(c.map(|v: f64| v.min(255.0) as u8));
    }
    for line in c.rivers() {
        for pair in line[1..line.len() - 1].windows(2) {
            let [Some(p), Some(q)] = [pair[0].dir, pair[1].dir].map(|d| c.window.place(d)) else { continue };
            for t in 0..12 {
                let to = |a: f64, b: f64| ((a + (b - a) * t as f64 / 12.0) / (n - 1) as f64 - 0.5) / part * side as f64 + 0.5 * side as f64;
                let (x, y) = (to(p.0, q.0), to(p.1, q.1));
                if x >= 0.0 && y >= 0.0 && x < side as f64 && y < side as f64 {
                    let k = 3 * (y as usize * side + x as usize);
                    rgb[k..k + 3].copy_from_slice(&[40, 90, 150]);
                }
            }
        }
    }
    let mut e = png::Encoder::new(std::io::BufWriter::new(std::fs::File::create(path).unwrap()), side as u32, side as u32);
    e.set_color(png::ColorType::Rgb);
    e.write_header().unwrap().write_image_data(&rgb).unwrap();
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let bytes = std::fs::read(&a[0]).unwrap();
    let mut world = rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).unwrap()).unwrap();
    let (lat, lon): (f64, f64) = (a[1].parse().unwrap(), a[2].parse().unwrap());
    std::fs::create_dir_all(&a[3]).unwrap();
    world.close_ups.clear();
    let ready = close_up::prepare(&world, &|_| true).unwrap();
    for km in [150.0, close_up::FINEST_KM] {
        let t = std::time::Instant::now();
        let c = close_up::make(&world, &ready, Window::new(lat, lon, km * 1000.0, close_up::SAMPLES, world.params.tectonics.radius_m), &|_| true).unwrap();
        println!("{km} km: {:.1} s", t.elapsed().as_secs_f64());
        picture(&c, close_up::FINEST_KM, 1000, &format!("{}/{km}.png", a[3]));
        picture(&c, 12.0, 1000, &format!("{}/{km}-near.png", a[3]));
        world.close_ups.push(Arc::new(c));
    }
}
