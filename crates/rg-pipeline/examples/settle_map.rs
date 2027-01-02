//! Habitability, population and settlements of a world, as a PNG and as numbers.
//!
//! `cargo run -p rg-pipeline --release --example settle_map -- <seed> <out.png>`
//!   top: habitability (sand → green), rivers, settlements (red = capital, cyan = sea port,
//!   white = other; larger = more people). Bottom: people per km² (log scale), capitals.
//!   `RG_BOX=lat0,lat1,lon0,lon1` (degrees) zooms in. `RG_DENSITY`, `RG_PEOPLE`, `RG_TECH` (0–4)
//!   set the parameters.
//! `… -- --compare <seed> <res_a> <res_b>`: do both resolutions give the same major towns?
//!
//! Also the example of how to call `rg-settle` from a `World` ([`settle_world`]) and `rg-names`
//! from the result ([`names`]).
#[path = "common/mod.rs"]
mod common;
use rg_geo::DetMath;
use glam::DVec3;
use rg_climate::Koppen;
use rg_pipeline::World;
use rg_settle::{PortKind, SettleInput, SettleParams, Settlement, SettlementClass, Site, Society, TechLevel, SOCIETY_RES};
use rg_tectonics::grid::Grid;

fn settle_world(w: &World) -> Society {
    let hy = w.hydrology.as_ref();
    let water = rg_pipeline::water_balance(&w.params.planet, &w.climate, &w.tectonics.height_m);
    let input = SettleInput {
        radius_m: w.params.tectonics.radius_m,
        height_m: &w.tectonics.height_m,
        lake_depth_m: hy.map(|h| &h.lake_depth_m),
        drainage_km2: hy.map(|h| &h.drainage_km2),
        flow_dir: hy.map(|h| &h.flow_dir),
        mean_runoff_mm: water.mean_land_runoff_mm,
        climate: &w.climate,
        climate_heights: Some(&w.climate_heights),
        axial_tilt_deg: w.params.planet.axial_tilt_deg,
    };
    let tech = [TechLevel::EarlyFarming, TechLevel::Classical, TechLevel::Medieval, TechLevel::EarlyModern, TechLevel::EarlyIndustrial];
    let params = SettleParams {
        seed: w.params.tectonics.seed,
        tech: common::env::<usize>("RG_TECH").map_or(TechLevel::default(), |t| tech[t]),
        population: common::env("RG_PEOPLE"),
        settlement_density: common::env("RG_DENSITY").unwrap_or(1.0),
        capitals: None,
    };
    let t = std::time::Instant::now();
    let s = rg_settle::settle(&input, &params);
    eprintln!("settle: {:.0} ms", t.elapsed().as_secs_f64() * 1000.0);
    s
}

/// One name per settlement, from a single language (cultures come with `rg-realms`).
fn names(seed: u64, towns: &[Settlement]) -> Vec<String> {
    let mut book = rg_names::NameBook::new(seed);
    book.add_culture(0, rg_names::Preset::Brook);
    let name = |t: &Settlement| {
        let k = Koppen::from_u8(t.koppen).map_or("", |k| k.code());
        let setting = rg_names::Setting {
            coast: t.port.is_some_and(|p| p.kind == PortKind::Sea),
            river: t.discharge_m3s > 0.0,
            hills: t.elevation_m > 500.0,
            forest: false,
            cold: k.starts_with('E') || k.starts_with("Df") && !k.ends_with(['a', 'b']),
            dry: k.starts_with('B'),
        };
        rg_names::Request { key: rg_names::Key { culture: 0, kind: rg_names::Kind::Settlement, id: t.id.0 as u64 }, setting }
    };
    book.name_all(&towns.iter().map(name).collect::<Vec<_>>()).into_iter().map(|n| n.text).collect()
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a[0] == "--compare" {
        return compare(a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap());
    }
    let seed: u64 = a[0].parse().unwrap();
    let w = common::world(seed);
    let s = settle_world(&w);
    report(seed, &w, &s);
    draw(&w, &s, &a[1]);
}

fn report(seed: u64, w: &World, s: &Society) {
    let grid = Grid::new(SOCIETY_RES);
    let r_km = w.params.tectonics.radius_m / 1000.0;
    let (mut land, mut ceiling, mut hab) = (0.0, 0.0, 0.0);
    // Per Köppen group: land, habitability, people.
    let mut groups = std::collections::BTreeMap::<&str, [f64; 3]>::new();
    let mut cells: Vec<(f64, f64)> = Vec::new(); // (density, land km²)
    for (k, rural) in s.cells(&grid) {
        let km2 = s.land_km2.data[k] as f64;
        if km2 == 0.0 {
            continue;
        }
        land += km2;
        ceiling += km2 * s.capacity_per_km2.data[k] as f64;
        hab += km2 * s.habitability.data[k] as f64;
        cells.push((rural / km2, km2));
        let class = w.climate.koppen.data[{
            let d = grid.dir[grid.sample_node[k] as usize];
            let (x, y) = (((d.y.atan2_det(d.x) / std::f64::consts::TAU + 0.5) * 360.0) as u32 % 360, (((0.5 - d.z.asin_det() / std::f64::consts::PI) * 180.0) as u32).min(179));
            w.climate.koppen.index(x, y)
        }];
        let e = groups.entry(Koppen::from_u8(class).map_or("sea", |k| k.code())).or_default();
        *e = [e[0] + km2, e[1] + km2 * s.habitability.data[k] as f64, e[2] + rural];
    }
    cells.sort_by(|p, q| q.0.total_cmp(&p.0));
    // Density of the best land making up each share of the total land.
    let mut at_share = [0.0; 4];
    for (out, share) in at_share.iter_mut().zip([0.01, 0.05, 0.10, 0.25]) {
        let mut sum = 0.0;
        *out = cells.iter().find(|c| { sum += c.1; sum >= share * land }).map_or(0.0, |c| c.0);
    }
    let people_on = |share: f64| {
        let (mut km2, mut people) = (0.0, 0.0);
        for c in &cells {
            if km2 >= share * land { break; }
            km2 += c.1;
            people += c.0 * c.1;
        }
        100.0 * people / s.cells(&grid).map(|c| c.1).sum::<f64>()
    };
    println!("  the most crowded 3% of land holds {:.0}% of rural people, 10% holds {:.0}%", people_on(0.03), people_on(0.10));
    let towns = &s.settlements;
    let mut seats: Vec<u32> = towns.iter().filter(|t| t.capital).map(|t| t.rank).collect();
    seats.sort();
    println!("  capitals among the largest 20: {} · median rank {} · last {}", seats.iter().filter(|r| **r <= 20).count(), seats[seats.len() / 2], seats[seats.len() - 1]);
    let urban: f64 = towns.iter().map(|t| t.population as f64).sum();
    println!("seed {seed} res {}: {:.0} M people on {:.1} M km² = {:.2}/km² · fills {:.1}% of capacity · mean habitability {:.3}",
        w.tectonics.height_m.res, s.total_population / 1e6, land / 1e6, s.total_population / land, 100.0 * s.total_population / ceiling, hab / land);
    println!("  rural density: top 1% of land {:.0}, 5% {:.0}, 10% {:.0}, 25% {:.1} per km²", at_share[0], at_share[1], at_share[2], at_share[3]);
    println!("  climate: land % / habitability / people %");
    let line: Vec<String> = groups.iter().filter(|g| g.1[0] > 0.01 * land).map(|(k, v)| format!("{k} {:.0}/{:.2}/{:.0}", 100.0 * v[0] / land, v[1] / v[0], 100.0 * v[2] / s.total_population)).collect();
    println!("    {}", line.join(" · "));
    let count = |f: &dyn Fn(&Settlement) -> bool| towns.iter().filter(|t| f(t)).count();
    println!("  {} settlements ({} capitals) hold {:.1}% · great cities {} · cities {} · towns {} · small towns {}", towns.len(), count(&|t| t.capital), 100.0 * urban / s.total_population,
        count(&|t| t.class == SettlementClass::GreatCity), count(&|t| t.class == SettlementClass::City), count(&|t| t.class == SettlementClass::Town), count(&|t| t.class == SettlementClass::SmallTown));
    for (label, n) in [("all", towns.len()), ("largest 100", towns.len().min(100))] {
        let share = |f: &dyn Fn(&Settlement) -> bool| 100.0 * towns[..n].iter().filter(|t| f(t)).count() as f64 / n.max(1) as f64;
        println!("  sites ({label}, %): mouth {:.0} · harbour {:.0} · coast {:.0} · lake outlet {:.1} · lake shore {:.1} · confluence {:.0} · riverside {:.0} · inland {:.0}",
            share(&|t| t.site == Site::RiverMouth), share(&|t| t.site == Site::Harbour), share(&|t| t.site == Site::Coast), share(&|t| t.site == Site::LakeOutlet), share(&|t| t.site == Site::LakeShore), share(&|t| t.site == Site::Confluence), share(&|t| t.site == Site::Riverside), share(&|t| t.site == Site::Inland));
    }
    let km = |a: &Settlement, b: &Settlement| a.dir.distance(b.dir) * r_km;
    let median_gap = |v: &[&Settlement]| {
        let mut g: Vec<f64> = v.iter().map(|a| v.iter().filter(|b| b.id != a.id).map(|b| km(a, b)).fold(f64::MAX, f64::min)).collect();
        g.sort_by(f64::total_cmp);
        (g.first().copied().unwrap_or(0.0), g.get(g.len() / 2).copied().unwrap_or(0.0))
    };
    let (all, caps) = (median_gap(&towns.iter().collect::<Vec<_>>()), median_gap(&towns.iter().filter(|t| t.capital).collect::<Vec<_>>()));
    println!("  nearest neighbour, km (least, median): all {:.0}, {:.0} · capitals {:.0}, {:.0}", all.0, all.1, caps.0, caps.1);
    for (t, name) in towns.iter().zip(names(seed, towns)).take(10) {
        let (lat, lon) = (t.dir.z.asin_det().to_degrees(), t.dir.y.atan2_det(t.dir.x).to_degrees());
        println!("  {:>2}. {name:<13} {:>7} {:?}{} · {lat:.1}, {lon:.1} · {} · river {:.0} m³/s · harbour {:.2}", t.rank, t.population, t.site, if t.capital { ", capital" } else { "" },
            Koppen::from_u8(t.koppen).map_or("-", |k| k.code()), t.discharge_m3s, t.harbour);
    }
}

/// Of the largest N settlements at one resolution, how many are among the largest 2N of the
/// other within 80 km (two society cells)?
fn compare(seed: u64, ra: u32, rb: u32) {
    let run = |res: u32| {
        // SAFETY: single-threaded here (before generation starts its own threads).
        unsafe { std::env::set_var("RG_RES", res.to_string()) };
        let w = common::world(seed);
        (settle_world(&w), w.params.tectonics.radius_m / 1000.0)
    };
    let ((sa, r_km), (sb, _)) = (run(ra), run(rb));
    // How alike are the fields underneath?
    let corr = |x: &[f32], y: &[f32]| {
        let v: Vec<(f64, f64)> = x.iter().zip(y).zip(sa.land_km2.data.iter().zip(&sb.land_km2.data)).filter(|(_, l)| *l.0 > 0.0 && *l.1 > 0.0).map(|(p, _)| (*p.0 as f64, *p.1 as f64)).collect();
        let n = v.len() as f64;
        let (mx, my) = (v.iter().map(|p| p.0).sum::<f64>() / n, v.iter().map(|p| p.1).sum::<f64>() / n);
        let c = |f: &dyn Fn(&(f64, f64)) -> f64| v.iter().map(f).sum::<f64>();
        c(&|p| (p.0 - mx) * (p.1 - my)) / (c(&|p| (p.0 - mx).powi_det(2)) * c(&|p| (p.1 - my).powi_det(2))).sqrt()
    };
    println!("  fields: habitability r {:.3} · rural density r {:.3} · people {:.0} vs {:.0} M", corr(&sa.habitability.data, &sb.habitability.data), corr(&sa.rural_per_km2.data, &sb.rural_per_km2.data), sa.total_population / 1e6, sb.total_population / 1e6);
    let (a, b) = (sa.settlements, sb.settlements);
    let share = |x: &[Settlement], y: &[Settlement], km: f64| 100.0 * x.iter().filter(|s| y.iter().any(|t| s.dir.distance(t.dir) * r_km <= km)).count() as f64 / x.len().max(1) as f64;
    print!("seed {seed} res {ra} vs {rb}: {} and {} settlements", a.len(), b.len());
    for n in [20, 50, 100, 300] {
        let (m, k) = (n.min(a.len()), n.min(b.len()));
        let both = 0.5 * (share(&a[..m], &b[..(2 * n).min(b.len())], 80.0) + share(&b[..k], &a[..(2 * n).min(a.len())], 80.0));
        print!(" · top {n} {both:.0}%");
    }
    let caps = |v: &[Settlement]| v.iter().filter(|s| s.capital).copied().collect::<Vec<_>>();
    let ids: std::collections::BTreeSet<_> = b.iter().map(|s| s.id).collect();
    println!(" · capitals {:.0}% · all, in any rank {:.0}% · same id {:.0}%", share(&caps(&a), &caps(&b), 80.0), share(&a, &b, 80.0), 100.0 * a.iter().filter(|s| ids.contains(&s.id)).count() as f64 / a.len() as f64);
}

fn draw(w: &World, s: &Society, out: &str) {
    const W: usize = 2000;
    let b: Vec<f64> = std::env::var("RG_BOX").map_or(vec![-90.0, 90.0, -180.0, 180.0], |v| v.split(',').map(|x| x.trim().parse().unwrap()).collect());
    let h = (W as f64 * (b[1] - b[0]) / (b[3] - b[2])) as usize;
    let zoom = 360.0 / (b[3] - b[2]);
    let hm = &w.tectonics.height_m;
    let lake = w.hydrology.as_ref().map(|x| &x.lake_depth_m);
    let mut img = vec![0u8; W * 2 * h * 3];
    let mix = |a: [f64; 3], b: [f64; 3], t: f64| [0, 1, 2].map(|k| a[k] + (b[k] - a[k]) * t.clamp(0.0, 1.0));
    for y in 0..h {
        for x in 0..W {
            let lat = (b[1] - (y as f64 + 0.5) / h as f64 * (b[1] - b[0])).to_radians();
            let lon = (b[2] + (x as f64 + 0.5) / W as f64 * (b[3] - b[2])).to_radians();
            let dir = |lat: f64, lon: f64| DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det());
            let d = dir(lat, lon);
            let z = hm.sample(d);
            let mut c = [[20.0, 32.0, 48.0]; 2];
            if lake.is_some_and(|l| l.nearest(d) > 0.0) {
                c = [[40.0, 80.0, 120.0]; 2];
            } else if z > 0.0 {
                let shade = 1.0 + ((z - hm.sample(dir(lat - 0.003, lon + 0.003))) as f64 / 900.0).clamp(-0.35, 0.35);
                let hab = s.habitability.sample(d) as f64;
                let people = (s.rural_per_km2.sample(d) as f64).max(1e-3);
                c[0] = mix([196.0, 180.0, 150.0], [30.0, 110.0, 45.0], hab / 0.9).map(|v| v * shade);
                // 0.1 to 60 per km², light to dark red.
                let t = (people / 0.1).ln_det() / 600f64.ln_det();
                c[1] = mix(mix([225.0, 222.0, 210.0], [235.0, 150.0, 70.0], t * 2.0), [120.0, 10.0, 40.0], t * 2.0 - 1.0);
            }
            for (panel, c) in c.iter().enumerate() {
                let k = ((y + panel * h) * W + x) * 3;
                for q in 0..3 {
                    img[k + q] = c[q].clamp(0.0, 255.0) as u8;
                }
            }
        }
    }
    let px = |d: DVec3| {
        let (lat, lon) = (d.z.asin_det().to_degrees(), d.y.atan2_det(d.x).to_degrees());
        ((lon - b[2]) / (b[3] - b[2]) * W as f64, (b[1] - lat) / (b[1] - b[0]) * h as f64)
    };
    let mut dot = |panel: usize, x: f64, y: f64, r: f64, square: bool, c: [u8; 3]| {
        let n = r.ceil() as i64;
        for j in -n..=n {
            for i in -n..=n {
                let (u, v) = (x as i64 + i, y as i64 + j);
                let inside = if square { true } else { (i * i + j * j) as f64 <= r * r };
                if inside && u >= 0 && v >= 0 && (u as usize) < W && (v as usize) < h {
                    let k = ((v as usize + panel * h) * W + u as usize) * 3;
                    img[k..k + 3].copy_from_slice(&c);
                }
            }
        }
    };
    // Rivers that matter to towns: discharge ≥ 50 m³/s (same conversion as rg-settle).
    let runoff = rg_pipeline::water_balance(&w.params.planet, &w.climate, hm).mean_land_runoff_mm;
    for r in w.hydrology.iter().flat_map(|h| &h.rivers) {
        if r.area_km2 as f64 * runoff * 1e3 / 3.156e7 < 50.0 {
            continue;
        }
        for k in 0..12 {
            let (x, y) = px(r.from.lerp(r.to, k as f64 / 12.0).normalize());
            dot(0, x, y, if zoom > 3.0 { 1.0 } else { 0.0 }, false, [70, 130, 190]);
        }
    }
    let scale = zoom.sqrt().min(3.0);
    for t in s.settlements.iter().rev() {
        let (x, y) = px(t.dir);
        let r = scale * match t.class { SettlementClass::GreatCity => 5.0, SettlementClass::City => 3.0, SettlementClass::Town => 2.0, SettlementClass::SmallTown => 1.0 };
        let c = if t.capital { [220, 30, 30] } else if t.port.is_some_and(|p| p.kind == PortKind::Sea) { [90, 230, 240] } else { [255, 255, 255] };
        dot(0, x, y, r + 1.0, t.capital, [0, 0, 0]);
        dot(0, x, y, r, t.capital, c);
        if t.capital {
            dot(1, x, y, r + 1.0, true, [0, 0, 0]);
            dot(1, x, y, r, true, [255, 255, 255]);
        }
    }
    let file = std::fs::File::create(out).unwrap();
    let mut enc = png::Encoder::new(std::io::BufWriter::new(file), W as u32, 2 * h as u32);
    enc.set_color(png::ColorType::Rgb);
    enc.write_header().unwrap().write_image_data(&img).unwrap();
    eprintln!("wrote {out}");
}
