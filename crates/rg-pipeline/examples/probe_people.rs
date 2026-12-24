//! Do towns keep their coast, lake or river when a world is made finer than Normal?
//! `cargo run --release -p rg-pipeline --example probe_people -- <cells per face> <seed>…`

use rg_pipeline::alive::{populate, rg_settle::PortKind};

fn main() {
    let args: Vec<u64> = std::env::args().skip(1).map(|a| a.parse().expect("a number")).collect();
    for &seed in &args[1..] {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.res = args[0] as u32;
        p.tectonics.seed = seed;
        let mut w = rg_pipeline::generate(&p);
        let fine = populate(&w, &|_| true).unwrap();
        // The same people on the ground they were settled on.
        if let Some(n) = w.normal.take() {
            w.tectonics.height_m = n.height_m;
            w.hydrology = Some(n.hydrology);
            (w.climate_heights, w.climate) = (n.climate_heights, n.climate);
        }
        let normal = populate(&w, &|_| true).unwrap();
        let ports = |a: &rg_pipeline::alive::Alive, k| a.society.settlements.iter().filter(|t| t.port.is_some_and(|p| p.kind == k)).count();
        let mut moved: Vec<f64> = fine.society.settlements.iter().zip(&normal.society.settlements).map(|(a, b)| a.dir.angle_between(b.dir) * p.tectonics.radius_m / 1000.0).collect();
        moved.sort_by(f64::total_cmp);
        println!(
            "seed {seed}: {} towns, {} states, {} cultures; in the water {}; moved {:.0} km (median), {:.0} (most)",
            moved.len(),
            fine.realms.states.len(),
            fine.realms.cultures.len(),
            fine.society.settlements.iter().filter(|t| t.elevation_m <= 0.0).count(),
            moved[moved.len() / 2],
            moved[moved.len() - 1]
        );
        for (k, name) in [(PortKind::Sea, "sea"), (PortKind::Lake, "lake"), (PortKind::River, "river")] {
            println!("  {name} ports: {} at Normal, {} here", ports(&normal, k), ports(&fine, k));
        }
    }
}
