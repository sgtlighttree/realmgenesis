//! Do glaciers keep cold mountains as low as on Earth (`docs/design/peaks-and-glacial.md` §4)?
//!
//! `cargo run -p rg-pipeline --release --example glaciers -- <res> <seed,seed,...> [cut,cut,...]`
//!
//! For each world and each `AgeParams::glacier_cut`: the share of the land within 60° of the
//! equator above today's snow line, and more than 1 km above it, at Normal's cell size.
//! `EARTH=<3600x1800 f32 heights>` measures Earth first. `SAVE=<folder>` keeps the worlds.
#[path = "common/land_scores.rs"]
mod land_scores;
use land_scores::{earth_cells, read_earth};
use rg_climate::{ClimateFields, ClimateInput, LatLonGrid};
use rg_geo::DetMath;
use rg_tectonics::grid::Grid;

fn row(name: &str, g: &Grid, h: &[f64], heights: &LatLonGrid<f32>, climate: &ClimateFields, note: &str) {
    let line = rg_pipeline::fjords::snow_line(heights, climate, 0.0);
    let above: Vec<f64> = (0..g.n).map(|i| h[i] - line.sample(g.dir[i].z.clamp(-1.0, 1.0).asin_det(), g.dir[i].y.atan2_det(g.dir[i].x)) as f64).collect();
    let share = |of: &dyn Fn(usize) -> bool, f: &dyn Fn(usize) -> bool| {
        let sum = |both: bool| (0..g.n).filter(|&i| h[i] > 0.0 && of(i) && (!both || f(i))).map(|i| g.weight[i] as f64).sum::<f64>();
        100.0 * sum(true) / sum(false).max(1e-12)
    };
    let plateaus = land_scores::high_plateaus(g, &land_scores::Surface { h: h.to_vec(), skip: vec![false; g.n] });
    let mild = |i: usize| g.dir[i].z.abs() < 60f64.to_radians().sin_det();
    let all = |_: usize| true;
    let land: Vec<usize> = (0..g.n).filter(|&i| h[i] > 0.0).collect();
    let area: f64 = land.iter().map(|&i| g.weight[i] as f64).sum();
    let mean = land.iter().map(|&i| h[i] * g.weight[i] as f64).sum::<f64>() / area;
    let worst = land.iter().copied().filter(|&i| mild(i)).max_by(|&a, &b| above[a].total_cmp(&above[b])).unwrap();
    let max = land.iter().map(|&i| h[i]).fold(0.0, f64::max);
    println!(
        "{name:<14} {:5.2} {:5.2} {:5.2}   {mean:5.0} {:5.2} {:5.2} {max:5.0}  {:5.2} {:5.2}  {:5.0} m above at {:.0}, {:.0} ({:.0} m)  {note}",
        share(&mild, &|i| above[i] > 0.0), share(&mild, &|i| above[i] > 500.0), share(&mild, &|i| above[i] > 1000.0),
        share(&all, &|i| h[i] > 2000.0), share(&all, &|i| h[i] > 4000.0),
        share(&mild, &|i| above[i] > -500.0), plateaus,
        above[worst], g.dir[worst].z.asin_det().to_degrees(), g.dir[worst].y.atan2_det(g.dir[worst].x).to_degrees(), h[worst],
    );
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let g = Grid::new(320);
    println!("% of land <60°  >line +500 +1 km    mean  >2km  >4km   max  ice age line, high plateaus");
    if let Ok(path) = std::env::var("EARTH") {
        let e = read_earth(&path);
        let input = ClimateInput::from_fine(&LatLonGrid::from_vec(3600, 1800, e.clone()), 10);
        let climate = rg_climate::climate(&rg_climate::PlanetParams::default(), &input);
        row("Earth", &g, &earth_cells(&g, &e, true).h, &input.height_m, &climate, "");
    }
    let cuts = a.get(2).map_or("0,1", |s| s);
    for seed in a[1].split(',') {
        for cut in cuts.split(',') {
            let mut p = rg_pipeline::WorldParams::default();
            p.tectonics.seed = seed.parse().unwrap();
            p.tectonics.res = a[0].parse().unwrap();
            p.erosion.ages.glacier_cut = cut.parse().unwrap();
            let w = rg_pipeline::generate(&p);
            let h: Vec<f64> = (0..g.n).map(|i| w.tectonics.height_m.sample(g.dir[i]) as f64).collect();
            row(&format!("{seed} cut {cut}"), &g, &h, &w.climate_heights, &w.climate, "");
            if let Ok(folder) = std::env::var("SAVE") {
                let f = std::fs::File::create(format!("{folder}/{seed}-{}-{cut}.rgworld", a[0])).unwrap();
                rg_pipeline::file::to_file(&w).write_to(std::io::BufWriter::new(f)).unwrap();
            }
        }
    }
}
