//! Put people on a saved world again, as the app's "Update" does, and save it.
//! `cargo run --release -p rg-pipeline --example resettle -- <world.rgworld> [<out.rgworld>]`

use rg_geo::DetMath;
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
            let (lat, lon) = (l.at.z.asin_det().to_degrees(), l.at.y.atan2_det(l.at.x).to_degrees());
            println!("    {} ({:.1}, {:.1}) {:.0} m", a.landmark_title(l), lat, lon, w.tectonics.height_m.sample(l.at));
        }
    }
    let name = |id: u32| a.name(rg_pipeline::alive::rg_names::Kind::Settlement, id).map_or("?", |n| &n.text);
    let mut goods = std::collections::BTreeMap::new();
    for m in &a.trade.markets {
        for d in &m.sells {
            *goods.entry(d.good.word()).or_insert(0) += 1;
        }
    }
    println!("towns known for: {goods:?}; {} for nothing", a.trade.markets.iter().filter(|m| m.sells.is_empty()).count());
    let mut busiest: Vec<_> = a.trade.markets.iter().zip(&a.society.settlements).collect();
    busiest.sort_by_key(|m| m.0.rank);
    for (m, t) in busiest.iter().take(25).chain(busiest.iter().skip(25).step_by(busiest.len() / 25 + 1)) {
        let list = |d: &[rg_pipeline::alive::trade::Deal]| d.iter().map(|d| format!("{} ({})", d.good.word(), name(d.with))).collect::<Vec<_>>().join(", ");
        println!("{:4} {} {} {:?} sells {} | buys {}", m.rank, name(m.town), t.population, t.port.map(|p| p.kind), list(&m.sells), list(&m.buys));
    }
    let shares = |v: &[f32]| { let mut v = v.to_vec(); v.sort_by(f32::total_cmp); [0.5, 0.75, 0.9, 0.97, 1.0].map(|q| v[(q * (v.len() - 1) as f32) as usize]) };
    println!("busy: roads {:?}, ships {:?}", shares(&a.trade.roads), shares(&a.trade.sea));
    for r in &a.religions {
        let from = r.parent.map_or(String::new(), |p| format!(", from {}", a.religion_title(&a.religions[p as usize])));
        println!("{:>5.1}% of people, {:>5.1} M km²: {} ({:?}, {}{from})", r.people / a.society.total_population * 100.0, r.land_km2 / 1e6, a.religion_title(r), r.belief, r.id.city().map_or("old".into(), |c| name(c).to_string()));
    }
    let mut out = Vec::new();
    rg_pipeline::file::to_file(&w).write_to(&mut out).expect("in memory");
    std::fs::write(args.get(1).unwrap_or(input), out).expect("can't write the world");
}
