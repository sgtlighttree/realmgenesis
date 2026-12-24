//! The seas, lakes, ranges and rivers of a world, with their names.
//! `cargo run --release -p rg-pipeline --example list_nature -- <seed> [world file]`

use rg_geo::DetMath;
use rg_pipeline::alive::{populate, settle_again};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut w = match args.get(1) {
        Some(path) => {
            let file = std::fs::File::open(path).expect("the world file opens");
            rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(std::io::BufReader::new(file)).expect("a world file")).expect("a world")
        }
        None => {
            let mut p = rg_pipeline::WorldParams::default();
            p.tectonics.res = 640;
            p.tectonics.seed = args[0].parse().expect("a seed");
            rg_pipeline::generate(&p)
        }
    };
    let t = std::time::Instant::now();
    w.alive = if w.alive.is_some() { settle_again(&w, &w.params.alive, &|_| true) } else { populate(&w, &|_| true) };
    println!("settled in {:.1} s", t.elapsed().as_secs_f64());
    let a = w.alive.as_ref().expect("a world with rivers");
    let title = |p: &rg_pipeline::alive::Place| p.what.title(&a.name(p.what.kind(), p.id).expect("a name").text);
    for p in &a.nature {
        let (lat, lon) = (p.at.z.asin_det().to_degrees(), p.at.y.atan2_det(p.at.x).to_degrees());
        let km: f64 = p.line.windows(2).map(|q| q[0].angle_between(q[1])).sum::<f64>() * w.params.tectonics.radius_m / 1000.0;
        let into = p.into.map_or(String::new(), |i| format!(", into {}", title(&a.nature[i as usize])));
        println!("{:9} {:28} {lat:4.0} {lon:5.0}  {:9.0} km², room {:4.0} km, line {km:5.0} km, summit {:4.0} m{into}", format!("{:?}", p.what), title(p), p.area_km2, p.room_km, p.summit_m);
    }
}
