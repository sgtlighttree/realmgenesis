//! Fjords of new worlds: how many, how long, where.
//!
//! `cargo run --release -p rg-pipeline --example fjords -- <res> <seeds, e.g. 1,3,50> [folder to save the worlds in]`

use rg_geo::DetMath;
use std::collections::HashMap;

struct Fjord {
    lat_deg: f64,
    length_km: f64,
    width_m: f64,
    depth_m: f64,
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let res: u32 = args[0].parse().expect("resolution");
    for seed in args[1].split(',').map(|s| s.parse::<u64>().expect("seed")) {
        let mut p = rg_pipeline::WorldParams::default();
        (p.tectonics.res, p.tectonics.seed) = (res, seed);
        let t = std::time::Instant::now();
        let w = rg_pipeline::generate(&p);
        let made = t.elapsed().as_secs_f64();
        let hy = w.hydrology.as_ref().unwrap();
        let km = p.tectonics.radius_m / 1000.0;
        // Reaches of one fjord follow each other, the mouth first.
        let mut fjords: Vec<Fjord> = Vec::new();
        let key = |d: glam::DVec3| d.to_array().map(|v| (v * 1e6).round() as i64);
        let mut length: HashMap<[i64; 3], (usize, f64)> = HashMap::new();
        for r in &hy.fjords {
            let l = (r.from - r.to).length() * km;
            let (id, below) = *length.entry(key(r.to)).or_insert_with(|| {
                fjords.push(Fjord { lat_deg: r.to.z.asin_det().to_degrees(), length_km: 0.0, width_m: 0.0, depth_m: 0.0 });
                (fjords.len() - 1, -0.5 * l)
            });
            length.insert(key(r.from), (id, below + l));
            let f = &mut fjords[id];
            f.length_km = f.length_km.max(below + l);
            f.width_m = f.width_m.max(r.width_m[1] as f64);
            f.depth_m = f.depth_m.max(r.depth_m[1] as f64);
        }
        let mid = |v: &dyn Fn(&Fjord) -> f64| {
            let mut x: Vec<f64> = fjords.iter().map(v).collect();
            x.sort_by(f64::total_cmp);
            if x.is_empty() { [0.0; 3] } else { [x[x.len() / 10], x[x.len() / 2], x[x.len() * 9 / 10]] }
        };
        println!("seed {seed} at {res} ({made:.0} s): {} fjords, {} reaches", fjords.len(), hy.fjords.len());
        println!("  tenth/middle/top tenth: length {:.0?} km, width {:.0?} m, depth {:.0?} m, latitude {:.0?}", mid(&|f| f.length_km), mid(&|f| f.width_m), mid(&|f| f.depth_m), mid(&|f| f.lat_deg.abs()));
        let longest = fjords.iter().map(|f| f.length_km).fold(0.0, f64::max);
        fjords.sort_by(|a, b| a.lat_deg.abs().total_cmp(&b.lat_deg.abs()));
        println!("  nearest to the equator: {:.0?}; longest {:.0?} km", fjords.iter().take(5).map(|f| f.lat_deg).collect::<Vec<_>>(), longest);
        // Where to look: the mouth with the most fjord within 500 km.
        let near = |d: glam::DVec3| hy.fjords.iter().filter(|r| (r.to - d).length() * km < 500.0).count();
        if let Some(r) = hy.fjords.iter().step_by(3).max_by_key(|r| near(r.to)) {
            println!("  most of them around {:.1}, {:.1} (latitude, longitude)", r.to.z.asin_det().to_degrees(), r.to.y.atan2_det(r.to.x).to_degrees());
        }
        if let Some(dir) = args.get(2) {
            let mut w = w;
            w.alive = rg_pipeline::alive::populate(&w, &|_| true);
            let f = std::fs::File::create(format!("{dir}/fjords-{seed}-{res}.rgworld")).unwrap();
            rg_pipeline::file::to_file(&w).write_to(std::io::BufWriter::new(f)).unwrap();
        }
    }
}
