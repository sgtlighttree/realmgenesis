//! Put people on a saved world again, as the app's "Update" does, and save it.
//! `cargo run --release -p rg-pipeline --example resettle -- <world.rgworld> [<out.rgworld>]`

use rg_pipeline::alive::settle_again;
use rg_world::WorldFile;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let input = args.first().expect("a world file");
    let bytes = std::fs::read(input).expect("can't read the world");
    let mut w = rg_pipeline::file::from_file(&WorldFile::read_from(&bytes[..]).expect("a world file")).expect("a world");
    let begin = std::time::Instant::now();
    w.alive = settle_again(&w, &w.params.alive, &|_| true);
    let a = w.alive.as_ref().expect("nobody can live there");
    println!("{:.1} s: {} towns, {} states, {} provinces", begin.elapsed().as_secs_f64(), a.society.settlements.len(), a.realms.states.len(), a.realms.provinces.len());
    let mut kinds = std::collections::BTreeMap::new();
    let mut counts = std::collections::BTreeMap::new();
    for p in &a.realms.provinces {
        *kinds.entry(format!("{:?}", p.kind)).or_insert(0) += 1;
        *counts.entry(p.state).or_insert(0) += 1;
    }
    let mut land: Vec<f64> = a.realms.provinces.iter().map(|p| p.land_km2).collect();
    land.sort_by(f64::total_cmp);
    let at = |q: f64| land[(q * (land.len() - 1) as f64) as usize].round();
    println!("{kinds:?}; most in one state: {:?}; km²: {} {} {} {} {}", counts.values().max(), at(0.0), at(0.1), at(0.5), at(0.9), at(1.0));
    for kind in rg_pipeline::alive::LandmarkKind::ALL {
        let mine: Vec<_> = a.sights().filter(|l| l.kind == kind).collect();
        let Some(first) = mine.first() else { continue };
        println!("{} {:?}: {}", mine.len(), kind, first.why);
        for l in mine.iter().take(8) {
            let (lat, lon) = (l.at.z.asin().to_degrees(), l.at.y.atan2(l.at.x).to_degrees());
            println!("    {} ({:.1}, {:.1}) {:.0} m", a.landmark_title(l), lat, lon, w.tectonics.height_m.sample(l.at));
        }
    }
    let mut out = Vec::new();
    rg_pipeline::file::to_file(&w).write_to(&mut out).expect("in memory");
    std::fs::write(args.get(1).unwrap_or(input), out).expect("can't write the world");
}
