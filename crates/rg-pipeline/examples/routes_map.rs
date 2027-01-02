//! Roads and sea routes of a saved world, as a PNG and as numbers.
//!
//! `cargo run -p rg-pipeline --release --example routes_map -- <world.rgworld> <out.png>`
//!   Dark red = main roads, brown = side roads, dotted = trails; blue = sea routes, white =
//!   ferries; yellow dots = bridges, orange = river ferries, white triangles = passes.
//!   `RG_BOX=lat0,lat1,lon0,lon1` (degrees) zooms in. `RG_SETTLE=1` settles the world anew first.
#[path = "common/mod.rs"]
mod common;
use rg_geo::DetMath;
use glam::DVec3;
use rg_pipeline::alive::rg_realms::NOBODY;
use rg_pipeline::alive::rg_routes::{CrossingKind, RoadClass, Routes, travel::{By, Travel}};
use rg_pipeline::{World, alive};

const W: usize = 2400;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let file = rg_world::WorldFile::read_from(&std::fs::read(&a[0]).unwrap()[..]).expect("a world file");
    let mut w = rg_pipeline::file::from_file(&file).expect("a readable world");
    if common::env::<u32>("RG_SETTLE").is_some() || w.alive.is_none() {
        w.alive = alive::populate(&w, &|_| true);
    }
    let t = std::time::Instant::now();
    let r = alive::routes_of(&w).expect("people");
    println!("laid in {:.2} s", t.elapsed().as_secs_f64());
    report(&w, &r);
    draw(&w, &r, &a[1]);
}

fn spread(mut v: Vec<f64>) -> String {
    if v.is_empty() {
        return "none".into();
    }
    v.sort_by(f64::total_cmp);
    let at = |q: f64| v[((v.len() - 1) as f64 * q).round() as usize];
    format!("{:.2} / {:.2} / {:.2} / {:.2} / {:.2}", at(0.0), at(0.1), at(0.5), at(0.9), at(1.0))
}

fn report(w: &World, r: &Routes) {
    let a = w.alive.as_ref().unwrap();
    let r_km = w.params.tectonics.radius_m / 1000.0;
    for c in [RoadClass::Main, RoadClass::Side, RoadClass::Trail] {
        let of = || r.roads.iter().filter(|r| r.class == c);
        println!("{c:?}: {} stretches, {:.0} km", of().count(), of().map(|r| r.km).sum::<f64>());
    }
    let count = |k: CrossingKind| r.crossings.iter().filter(|c| c.kind == k).count();
    let km: f64 = r.roads.iter().map(|r| r.km).sum();
    println!("{} bridges, {} fords, {} river ferries (one crossing per {:.0} km), {} passes", count(CrossingKind::Bridge), count(CrossingKind::Ford), count(CrossingKind::Ferry), km / r.crossings.len().max(1) as f64, r.passes.len());
    println!("{} knots, {} of them towns ({} settlements)", r.knots.len(), r.knots.iter().filter(|k| k.town.is_some()).count(), a.society.settlements.len());
    let with_road: std::collections::BTreeSet<u32> = r.roads.iter().flat_map(|r| r.ends).collect();
    let without: Vec<_> = r.knots.iter().enumerate().filter(|(i, k)| k.town.is_some() && !with_road.contains(&(*i as u32))).collect();
    println!("{} towns without a road", without.len());
    let mut size = std::collections::BTreeMap::<u32, usize>::new();
    for (n, k) in Travel::networks(r).iter().zip(&r.knots) {
        *size.entry(*n).or_default() += usize::from(k.town.is_some());
    }
    let mut sizes: Vec<usize> = size.into_values().filter(|&n| n > 0).collect();
    sizes.sort_unstable_by(|a, b| b.cmp(a));
    println!("networks, by towns: {:?}", &sizes[..sizes.len().min(20)]);
    println!("walking km/day (5 numbers: least, tenth, median, nine tenths, most): {}", spread(r.roads.iter().map(|r| r.km / (r.walk_h / 6.0)).collect()));
    // Way by road against the straight line, to the six nearest towns by road.
    let travel = Travel::new(r);
    let at: std::collections::BTreeMap<u32, DVec3> = r.knots.iter().filter_map(|k| Some((k.town?, k.at))).collect();
    let mut detours = Vec::new();
    let t = std::time::Instant::now();
    for (&id, &p) in &at {
        for j in travel.from_town(id, By::Land, |_, n| n == 6) {
            detours.push(j.road_km / (p.angle_between(at[&j.to]) * r_km));
        }
    }
    println!("detour to the six nearest: {} ({:.2} ms per town)", spread(detours), t.elapsed().as_secs_f64() * 1000.0 / at.len() as f64);
    let ferries = r.sea.iter().filter(|s| s.ferry).count();
    let (boats, ships): (Vec<_>, Vec<_>) = r.sea.iter().partition(|s| s.river);
    println!("river boats: {}; km {}", boats.len(), spread(boats.iter().map(|s| s.km).collect()));
    println!("sea: {} routes, {} ferries; km {}; km/day {}; there against back {}", ships.len() - ferries, ferries, spread(ships.iter().map(|s| s.km).collect()), spread(ships.iter().map(|s| 2.0 * s.km / (s.out_days + s.home_days)).collect()), spread(ships.iter().map(|s| s.out_days.max(s.home_days) / s.out_days.min(s.home_days)).collect()));
}

fn lat_lon(d: DVec3) -> (f64, f64) {
    (d.z.asin_det().to_degrees(), d.y.atan2_det(d.x).to_degrees())
}

fn draw(w: &World, r: &Routes, out: &str) {
    let a = w.alive.as_ref().unwrap();
    let b: Vec<f64> = std::env::var("RG_BOX").map_or(vec![-90.0, 90.0, -180.0, 180.0], |v| v.split(',').map(|x| x.trim().parse().unwrap()).collect());
    let h = (W as f64 * (b[1] - b[0]) / (b[3] - b[2])) as usize;
    let zoom = (360.0 / (b[3] - b[2])).sqrt();
    let height = &w.tectonics.height_m;
    let lake = w.hydrology.as_ref().map(|x| &x.lake_depth_m);
    let dir = |lat: f64, lon: f64| DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det());
    let mut img = vec![0u8; W * h * 3];
    for y in 0..h {
        for x in 0..W {
            let lat = (b[1] - (y as f64 + 0.5) / h as f64 * (b[1] - b[0])).to_radians();
            let lon = (b[2] + (x as f64 + 0.5) / W as f64 * (b[3] - b[2])).to_radians();
            let d = dir(lat, lon);
            let z = height.sample(d);
            let shade = 1.0 + ((z - height.sample(dir(lat - 0.002, lon + 0.002))) as f64 / 600.0).clamp(-0.45, 0.45);
            let c = if lake.is_some_and(|l| l.nearest(d) > 0.0) {
                [90.0, 125.0, 155.0]
            } else if z <= 0.0 {
                [40.0, 56.0, 76.0]
            } else {
                let s = a.realms.state.nearest(d);
                let tint = if s == NOBODY { [186.0, 182.0, 172.0] } else { [[206.0, 200.0, 170.0], [190.0, 204.0, 180.0], [212.0, 190.0, 176.0], [184.0, 196.0, 206.0], [204.0, 186.0, 204.0]][s as usize % 5] };
                tint.map(|v: f64| v * shade)
            };
            for q in 0..3 {
                img[(y * W + x) * 3 + q] = c[q].clamp(0.0, 255.0) as u8;
            }
        }
    }
    let px = |d: DVec3| {
        let (lat, lon) = lat_lon(d);
        ((lon - b[2]) / (b[3] - b[2]) * W as f64, (b[1] - lat) / (b[1] - b[0]) * h as f64)
    };
    let mut dot = |(x, y): (f64, f64), r: f64, c: [u8; 3]| {
        let n = r.ceil() as i64;
        for (i, j) in (-n..=n).flat_map(|i| (-n..=n).map(move |j| (i, j))) {
            let (u, v) = ((x + i as f64).floor(), (y + j as f64).floor());
            if (u + 0.5 - x).hypot_det(v + 0.5 - y) <= r.max(0.71) && u >= 0.0 && v >= 0.0 && (u as usize) < W && (v as usize) < h {
                let k = (v as usize * W + u as usize) * 3;
                img[k..k + 3].copy_from_slice(&c);
            }
        }
    };
    let mut line = |line: &[DVec3], r: f64, c: [u8; 3], dash: Option<f64>| {
        let mut s = 0.0;
        for l in line.windows(2) {
            let (p, q) = (px(l[0]), px(l[1]));
            let len = (p.0 - q.0).hypot_det(p.1 - q.1);
            if len > W as f64 / 2.0 {
                continue;
            }
            let n = (2.0 * len).ceil().max(1.0) as usize;
            for k in 0..n {
                let t = k as f64 / n as f64;
                s += len / n as f64;
                if dash.is_none_or(|d| (s / d).fract() < 0.55) {
                    dot((p.0 + (q.0 - p.0) * t, p.1 + (q.1 - p.1) * t), r, c);
                }
            }
        }
    };
    for v in alive::rivers(w).iter().filter(|v| v.discharge_m3s >= 150.0) {
        line(&[v.from, v.to], 0.4 * zoom, [90, 125, 155], None);
    }
    for b in &a.realms.state_borders.lines {
        if b.kind != alive::rg_realms::BorderKind::Water {
            line(&b.line, 0.3 * zoom, [255, 255, 255], None);
        }
    }
    for s in &r.sea {
        line(&s.line, 0.35 * zoom, if s.ferry { [255, 255, 255] } else { [120, 170, 210] }, Some(5.0));
    }
    for class in [RoadClass::Trail, RoadClass::Side, RoadClass::Main] {
        let (r_px, c, dash) = match class {
            RoadClass::Trail => (0.3, [120, 90, 60], Some(4.0)),
            RoadClass::Side => (0.35, [120, 80, 50], None),
            RoadClass::Main => (0.65, [130, 30, 24], None),
        };
        for road in r.roads.iter().filter(|r| r.class == class) {
            line(&road.line, r_px * zoom, c, dash);
        }
    }
    if zoom > 2.0 {
        for c in &r.crossings {
            dot(px(c.at), 0.8 * zoom, if c.kind == CrossingKind::Ferry { [240, 130, 30] } else { [250, 220, 80] });
        }
        for p in &r.passes {
            dot(px(p.at), 0.9 * zoom, [255, 255, 255]);
        }
    }
    for t in a.society.settlements.iter().rev() {
        let p = px(t.dir);
        let size = if t.population >= 50_000 { 1.1 } else if t.population >= 10_000 { 0.75 } else { 0.5 };
        dot(p, size * zoom + 1.0, [250, 246, 236]);
        dot(p, size * zoom, [20, 18, 16]);
    }
    let file = std::io::BufWriter::new(std::fs::File::create(out).unwrap());
    let mut e = png::Encoder::new(file, W as u32, h as u32);
    e.set_color(png::ColorType::Rgb);
    e.write_header().unwrap().write_image_data(&img).unwrap();
}
