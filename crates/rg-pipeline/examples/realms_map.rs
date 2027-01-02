//! Cultures, states and borders of a world, as a PNG and as numbers.
//!
//! `cargo run -p rg-pipeline --release --example realms_map -- <seed> <out.png>`
//!   top: cultures (one hue per family; white crosses = hearths). Bottom: states (white line =
//!   border, dotted = frontier, square = capital, dot = lesser seat; unclaimed land is grey;
//!   a vassal has its overlord's hue, paler).
//!   `RG_BOX=lat0,lat1,lon0,lon1` (degrees) zooms in. `RG_CULTURES`, `RG_LESSER`, `RG_REACH`
//!   set the parameters.
//! `… -- --compare <seed> <res_a> <res_b>`: do both terrain resolutions give the same realms?
//!
//! `RG_WORLDS=<dir>` keeps the generated worlds there and reads them back, also after a
//! rebuild (the probe cache doesn't outlive one). Empty it when the terrain code changes.
#[path = "common/mod.rs"]
mod common;
use rg_geo::DetMath;
use glam::DVec3;
use rg_geo::CubeField;
use rg_pipeline::World;
use rg_realms::{realms, Border, BorderKind, Edits, Kinship, Realms, RealmParams, RealmsInput, RiverStretch, Town, NOBODY};
use rg_settle::{SettleInput, SettleParams, Society, SOCIETY_RES};
use rg_tectonics::grid::Grid;

fn world(seed: u64) -> World {
    let Ok(dir) = std::env::var("RG_WORLDS") else { return common::world(seed) };
    let path = std::path::Path::new(&dir).join(format!("{seed}-{}.rgw", common::env::<u32>("RG_RES").map_or("default".into(), |r| r.to_string())));
    if let Ok(bytes) = std::fs::read(&path) {
        let file = rg_world::WorldFile::read_from(&bytes[..]).expect("a world file");
        return rg_pipeline::file::from_file(&file).expect("a readable world");
    }
    let w = common::world(seed);
    let mut buf = Vec::new();
    rg_pipeline::file::to_file(&w).write_to(&mut buf).unwrap();
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(&path, buf).unwrap();
    w
}

/// People first (as in `settle_map.rs`), then cultures and states.
fn populate(w: &World) -> (Society, Realms) {
    let hy = w.hydrology.as_ref();
    let mean_runoff_mm = rg_pipeline::water_balance(&w.params.planet, &w.climate, &w.tectonics.height_m).mean_land_runoff_mm;
    let seed = w.params.tectonics.seed;
    let society = rg_settle::settle(
        &SettleInput {
            radius_m: w.params.tectonics.radius_m,
            height_m: &w.tectonics.height_m,
            lake_depth_m: hy.map(|h| &h.lake_depth_m),
            drainage_km2: hy.map(|h| &h.drainage_km2),
            flow_dir: hy.map(|h| &h.flow_dir),
            mean_runoff_mm,
            climate: &w.climate,
            climate_heights: Some(&w.climate_heights),
            axial_tilt_deg: w.params.planet.axial_tilt_deg,
        },
        &SettleParams { seed, ..SettleParams::default() },
    );
    let towns: Vec<Town> = society.settlements.iter().map(|s| Town { id: s.id.0, dir: s.dir, population: s.population, capital: s.capital, generated: Some(s.population), gone: false, instead_of: None, first: None }).collect();
    let to_m3s = mean_runoff_mm * 1e3 / 3.156e7;
    let rivers: Vec<RiverStretch> = hy.iter().flat_map(|h| &h.rivers).map(|r| RiverStretch { from: r.from, to: r.to, discharge_m3s: (r.area_km2 as f64 * to_m3s) as f32 }).collect();
    let input = RealmsInput {
        radius_m: w.params.tectonics.radius_m,
        height_m: &w.tectonics.height_m,
        lake_depth_m: hy.map(|h| &h.lake_depth_m),
        rivers: &rivers,
        koppen: &w.climate.koppen,
        people: &society.people_per_cell(),
        habitability: &society.habitability,
        towns: &towns,
    };
    let default = RealmParams::default();
    let params = RealmParams {
        seed,
        cultures: common::env("RG_CULTURES"),
        lesser_states: common::env("RG_LESSER").unwrap_or(default.lesser_states),
        reach: common::env("RG_REACH").unwrap_or(default.reach),
        generated: true,
    };
    let t = std::time::Instant::now();
    let r = realms(&input, &params, &Edits::default());
    eprintln!("realms: {:.0} ms", t.elapsed().as_secs_f64() * 1000.0);
    (society, r)
}

/// A language per culture, following the culture tree: each family starts from a sound of its
/// own, and every other culture speaks a daughter of its parent's language.
fn languages(seed: u64, r: &Realms) -> rg_names::NameBook {
    let mut book = rg_names::NameBook::new(seed);
    let mut families = 0;
    for (k, c) in r.cultures.iter().enumerate() {
        match c.parent {
            Some(p) => {
                let distance = match p.kinship {
                    Kinship::Dialect => rg_names::Distance::Dialect,
                    Kinship::Sister => rg_names::Distance::Sister,
                    Kinship::Cousin => rg_names::Distance::Cousin,
                };
                book.add_related_culture(k as u32, p.culture as u32, distance);
            }
            None => {
                book.add_culture(k as u32, rg_names::Preset::ALL[families % rg_names::Preset::ALL.len()]);
                families += 1;
            }
        }
    }
    book
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a[0] == "--compare" {
        return compare(a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap());
    }
    let seed: u64 = a[0].parse().unwrap();
    let w = world(seed);
    let (s, r) = populate(&w);
    report(seed, &w, &s, &r);
    draw(&w, &s, &r, &a[1]);
}

fn lat_lon(d: DVec3) -> (f64, f64) {
    (d.z.asin_det().to_degrees(), d.y.atan2_det(d.x).to_degrees())
}

fn length_km(b: &Border, r_km: f64) -> f64 {
    b.line.windows(2).map(|w| w[0].distance(w[1]) * r_km).sum()
}

fn report(seed: u64, w: &World, s: &Society, r: &Realms) {
    let r_km = w.params.tectonics.radius_m / 1000.0;
    let grid = Grid::new(SOCIETY_RES);
    let people = s.people_per_cell();
    // Share of (land, people) held by anyone.
    let held = |f: &CubeField<u16>| {
        let (mut all, mut some) = ([0.0; 2], [0.0; 2]);
        for &k in &grid.node_sample {
            let v = [s.land_km2.data[k as usize] as f64, people.data[k as usize] as f64];
            for q in 0..2 {
                all[q] += v[q];
                some[q] += if f.data[k as usize] != NOBODY { v[q] } else { 0.0 };
            }
        }
        [100.0 * some[0] / all[0], 100.0 * some[1] / all[1]]
    };
    let spread = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        let at = |q: f64| v[((v.len() - 1) as f64 * q).round() as usize];
        format!("{:.2} / {:.2} / {:.2} / {:.2} / {:.2}", at(0.0), at(0.25), at(0.5), at(0.75), at(1.0))
    };
    let (c, t) = (held(&r.culture), held(&r.state));
    println!("seed {seed}: {} cultures in {} families, on {:.0}% of land with {:.1}% of people", r.cultures.len(), r.cultures.iter().filter(|c| c.parent.is_none()).count(), c[0], c[1]);
    println!("  land, M km² (least / quarter / median / three quarters / most): {}", spread(r.cultures.iter().map(|c| c.land_km2 / 1e6).collect()));
    for (k, c) in r.cultures.iter().enumerate() {
        let (lat, lon) = lat_lon(c.hearth);
        println!("  {k:>2}. family {:>2} {:<12} {:>5.2} M km² {:>4.0} M people · hearth {lat:.0}, {lon:.0}{}", c.family, format!("{:?}", c.way), c.land_km2 / 1e6, c.people / 1e6, c.parent.map_or(String::new(), |p| format!(" · {:?} of {}", p.kinship, p.culture)));
    }
    let kin: Vec<String> = [Kinship::Dialect, Kinship::Sister, Kinship::Cousin].iter().map(|k| format!("{} {k:?}", r.cultures.iter().filter(|c| c.parent.is_some_and(|p| p.kinship == *k)).count())).collect();
    println!("  related: {}", kin.join(", "));
    let mut book = languages(seed, r);
    let mut largest: Vec<_> = r.states.iter().filter(|s| s.culture != NOBODY).collect();
    largest.sort_by(|p, q| q.people.total_cmp(&p.people));
    let named: Vec<String> = largest.iter().take(8).map(|t| {
        let key = rg_names::Key { culture: t.culture as u32, kind: rg_names::Kind::State, id: t.id.0 as u64 };
        format!("{} ({:.0} M people, culture {})", book.name(key, rg_names::Setting::default()).text, t.people / 1e6, t.culture)
    }).collect();
    println!("  largest states: {}", named.join(", "));
    println!("  {} states ({} great, {} vassals) on {:.0}% of land with {:.1}% of people", r.states.len(), r.states.iter().filter(|s| s.great).count(), r.states.iter().filter(|s| s.overlord.is_some()).count(), t[0], t[1]);
    println!("  land, M km²: {}", spread(r.states.iter().map(|c| c.land_km2 / 1e6).collect()));
    println!("  people, M:   {}", spread(r.states.iter().map(|c| c.people / 1e6).collect()));
    println!("  detached parts: {} in {} states", r.states.iter().map(|s| s.detached.len()).sum::<usize>(), r.states.iter().filter(|s| !s.detached.is_empty()).count());
    let km = |k: BorderKind| r.state_borders.lines.iter().filter(|b| b.kind == k).map(|b| length_km(b, r_km)).sum::<f64>();
    println!("  borders: {:.0} km on land, {:.0} km of frontier", km(BorderKind::Land), km(BorderKind::Frontier));
    for (label, borders) in [("state", &r.state_borders), ("culture", &r.culture_borders)] {
        let on_land = || borders.lines.iter().filter(|b| b.kind == BorderKind::Land);
        let natural = on_land().map(|b| b.natural * length_km(b, r_km)).sum::<f64>() / on_land().map(|b| length_km(b, r_km)).sum::<f64>().max(1.0);
        println!("  {label} borders on a river or crest: {:.0}% (blind lines would be {:.0}%)", 100.0 * natural, 100.0 * r.natural_ground);
    }
}

/// Match the realms of two terrain resolutions by the land they share, and measure how much of
/// the land and of the people lives under the same one in both.
fn compare(seed: u64, ra: u32, rb: u32) {
    let run = |res: u32| {
        // SAFETY: single-threaded here (before generation starts its own threads).
        unsafe { std::env::set_var("RG_RES", res.to_string()) };
        populate(&world(seed))
    };
    let ((sa, a), (sb, b)) = (run(ra), run(rb));
    let grid = Grid::new(SOCIETY_RES);
    let people = sa.people_per_cell();
    let agree = |fa: &CubeField<u16>, fb: &CubeField<u16>, na: usize, nb: usize| {
        let cells = || grid.node_sample.iter().map(|&k| k as usize).filter(|&k| sa.land_km2.data[k] > 0.0 && sb.land_km2.data[k] > 0.0);
        let mut shared = vec![0.0; (na + 1) * (nb + 1)];
        for k in cells() {
            shared[(fa.data[k] as usize).min(na) * (nb + 1) + (fb.data[k] as usize).min(nb)] += sa.land_km2.data[k] as f64;
        }
        // Largest overlaps first, each realm matched once; nobody's land matches nobody's.
        let mut pairs: Vec<(f64, usize, usize)> = (0..na).flat_map(|p| (0..nb).map(move |q| (p, q))).map(|(p, q)| (shared[p * (nb + 1) + q], p, q)).collect();
        pairs.sort_by(|x, y| y.0.total_cmp(&x.0));
        let (mut partner, mut taken) = (vec![usize::MAX; na + 1], vec![false; nb]);
        partner[na] = nb;
        for (km2, p, q) in pairs {
            if km2 > 0.0 && partner[p] == usize::MAX && !taken[q] {
                (partner[p], taken[q]) = (q, true);
            }
        }
        let (mut all, mut same) = ([0.0; 2], [0.0; 2]);
        for k in cells() {
            let hit = partner[(fa.data[k] as usize).min(na)] == (fb.data[k] as usize).min(nb);
            for (q, v) in [sa.land_km2.data[k], people.data[k]].into_iter().enumerate() {
                all[q] += v as f64;
                same[q] += if hit { v as f64 } else { 0.0 };
            }
        }
        format!("{:.0}% of land, {:.0}% of people", 100.0 * same[0] / all[0], 100.0 * same[1] / all[1])
    };
    println!("seed {seed} res {ra} vs {rb}: cultures {} vs {}, same on {} · states {} vs {}, same on {}", a.cultures.len(), b.cultures.len(), agree(&a.culture, &b.culture, a.cultures.len(), b.cultures.len()), a.states.len(), b.states.len(), agree(&a.state, &b.state, a.states.len(), b.states.len()));
}

fn hsv(h: f64, s: f64, v: f64) -> [f64; 3] {
    [5.0, 3.0, 1.0].map(|n| {
        let k = (n + h * 6.0).rem_euclid(6.0);
        255.0 * (v - v * s * k.min(4.0 - k).clamp(0.0, 1.0))
    })
}

/// Colours in which neighbours differ: each state in turn takes the hue least like its
/// neighbours' (vassals follow their overlord).
fn state_colours(r: &Realms) -> Vec<[f64; 3]> {
    const HUES: usize = 11;
    let n = r.states.len();
    let mut touch = vec![std::collections::BTreeSet::new(); n];
    for b in r.state_borders.lines.iter().filter(|b| b.left != NOBODY && b.right != NOBODY) {
        touch[b.left as usize].insert(b.right as usize);
        touch[b.right as usize].insert(b.left as usize);
    }
    let mut hue = vec![usize::MAX; n];
    for k in (0..n).filter(|&k| r.states[k].overlord.is_none()) {
        hue[k] = (0..HUES).map(|h| (h * 4 + k) % HUES).min_by_key(|h| touch[k].iter().filter(|&&o| hue[o] != usize::MAX).map(|&o| {
            let gap = (hue[o] as i32 - *h as i32).unsigned_abs() as usize;
            [9, 3, 1, 0, 0, 0][gap.min(HUES - gap)]
        }).sum::<i32>()).unwrap();
    }
    (0..n).map(|k| match r.states[k].overlord {
        Some(o) => hsv(hue[o as usize] as f64 / HUES as f64, 0.3, 0.95),
        None => hsv(hue[k] as f64 / HUES as f64, 0.58, 0.85),
    }).collect()
}

fn culture_colours(r: &Realms) -> Vec<[f64; 3]> {
    let families: Vec<u16> = r.cultures.iter().enumerate().filter(|(k, c)| c.family as usize == *k).map(|(k, _)| k as u16).collect();
    let mut members = vec![0usize; r.cultures.len()];
    r.cultures.iter().map(|c| {
        let f = families.iter().position(|&f| f == c.family).unwrap();
        members[c.family as usize] += 1;
        let m = members[c.family as usize] - 1;
        hsv((f as f64 * 0.382 + 0.015 * m as f64).fract(), [0.65, 0.4, 0.75, 0.3, 0.55][m % 5], [0.85, 0.95, 0.65, 0.8, 0.5][m % 5])
    }).collect()
}

fn draw(w: &World, s: &Society, r: &Realms, out: &str) {
    const W: usize = 2400;
    let b: Vec<f64> = std::env::var("RG_BOX").map_or(vec![-90.0, 90.0, -180.0, 180.0], |v| v.split(',').map(|x| x.trim().parse().unwrap()).collect());
    let h = (W as f64 * (b[1] - b[0]) / (b[3] - b[2])) as usize;
    let zoom = 360.0 / (b[3] - b[2]);
    let hm = &w.tectonics.height_m;
    let lake = w.hydrology.as_ref().map(|x| &x.lake_depth_m);
    let grid = Grid::new(SOCIETY_RES);
    let colours = [culture_colours(r), state_colours(r)];
    let mut img = vec![0u8; W * 2 * h * 3];
    let px = |d: DVec3| {
        let (lat, lon) = lat_lon(d);
        ((lon - b[2]) / (b[3] - b[2]) * W as f64, (b[1] - lat) / (b[1] - b[0]) * h as f64)
    };
    // Which territory each pixel is in: fill the smoothed outlines, not the grid cells, so the
    // picture also checks that rings and lines agree.
    let fields = [&r.culture, &r.state];
    let mut owner = [vec![NOBODY; W * h], vec![NOBODY; W * h]];
    for (panel, (borders, n)) in [(&r.culture_borders, r.cultures.len()), (&r.state_borders, r.states.len())].into_iter().enumerate() {
        for o in 0..n as u16 {
            let inside = |y: usize, lon: f64| {
                let (lat, lon) = ((b[1] - (y as f64 + 0.5) / h as f64 * (b[1] - b[0])).to_radians(), lon.to_radians());
                let d = DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det());
                fields[panel].data[grid.node_sample[grid.nearest_node(d)] as usize] == o
            };
            fill(&borders.rings(o), &b, W, h, o, inside, &mut owner[panel]);
        }
    }
    for y in 0..h {
        for x in 0..W {
            let lat = (b[1] - (y as f64 + 0.5) / h as f64 * (b[1] - b[0])).to_radians();
            let lon = (b[2] + (x as f64 + 0.5) / W as f64 * (b[3] - b[2])).to_radians();
            let dir = |lat: f64, lon: f64| DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det());
            let d = dir(lat, lon);
            let z = hm.sample(d);
            let shade = 1.0 + ((z - hm.sample(dir(lat - 0.003, lon + 0.003))) as f64 / 900.0).clamp(-0.4, 0.4);
            for panel in 0..2 {
                // Around the poles an outline has no inside on this map: use the grid.
                let o = if lat.abs() > 1.3 { fields[panel].data[grid.node_sample[grid.nearest_node(d)] as usize] } else { owner[panel][y * W + x] };
                let c = if lake.is_some_and(|l| l.nearest(d) > 0.0) {
                    [60.0, 95.0, 130.0]
                } else if z <= 0.0 {
                    [24.0, 34.0, 48.0]
                } else if o == NOBODY {
                    [150.0, 146.0, 138.0].map(|v| v * shade)
                } else {
                    colours[panel][o as usize].map(|v| v * shade)
                };
                for q in 0..3 {
                    img[((y + panel * h) * W + x) * 3 + q] = c[q].clamp(0.0, 255.0) as u8;
                }
            }
        }
    }
    let mut dot = |panel: usize, (x, y): (f64, f64), r: f64, square: bool, c: [u8; 3]| {
        let n = r.ceil() as i64;
        for j in -n..=n {
            for i in -n..=n {
                let (u, v) = (x as i64 + i, y as i64 + j);
                if (square || (i * i + j * j) as f64 <= r * r) && u >= 0 && v >= 0 && (u as usize) < W && (v as usize) < h {
                    let k = ((v as usize + panel * h) * W + u as usize) * 3;
                    img[k..k + 3].copy_from_slice(&c);
                }
            }
        }
    };
    let runoff = rg_pipeline::water_balance(&w.params.planet, &w.climate, hm).mean_land_runoff_mm;
    for v in w.hydrology.iter().flat_map(|h| &h.rivers) {
        if v.area_km2 as f64 * runoff * 1e3 / 3.156e7 >= 150.0 {
            for k in 0..12 {
                let p = px(v.from.lerp(v.to, k as f64 / 12.0).normalize());
                (0..2).for_each(|panel| dot(panel, p, if zoom > 3.0 { 1.0 } else { 0.0 }, false, [50, 90, 150]));
            }
        }
    }
    for (panel, borders) in [&r.culture_borders, &r.state_borders].into_iter().enumerate() {
        for border in borders.lines.iter().filter(|l| l.kind != BorderKind::Water) {
            let mut walked = 0.0;
            let dash = if zoom > 2.0 { 2.0 } else { 1.0 };
            for p in border.line.windows(2) {
                let ((x0, y0), (x1, y1)) = (px(p[0]), px(p[1]));
                if (x1 - x0).abs() > W as f64 / 2.0 {
                    continue;
                }
                let len = (x1 - x0).hypot_det(y1 - y0);
                let n = (2.0 * len).ceil().max(1.0);
                for k in 0..n as usize {
                    let t = k as f64 / n;
                    walked += len / n;
                    if border.kind == BorderKind::Land || walked % (7.0 * dash) < 3.0 * dash {
                        dot(panel, (x0 + (x1 - x0) * t, y0 + (y1 - y0) * t), if zoom > 2.0 { 1.5 } else { 0.5 }, true, [250, 250, 245]);
                    }
                }
            }
        }
    }
    for c in &r.cultures {
        dot(0, px(c.hearth), 4.0, true, [0, 0, 0]);
        dot(0, px(c.hearth), 2.0, true, [255, 255, 255]);
    }
    if zoom > 2.0 {
        s.settlements.iter().filter(|t| t.population > 5000).for_each(|t| dot(1, px(t.dir), 2.0, false, [30, 30, 30]));
    }
    for t in &r.states {
        let size = if t.great { 3.0 } else { 2.0 };
        dot(1, px(t.seat), size + 1.0, t.great, [0, 0, 0]);
        dot(1, px(t.seat), size - 1.0, t.great, [255, 255, 255]);
    }
    let file = std::fs::File::create(out).unwrap();
    let mut enc = png::Encoder::new(std::io::BufWriter::new(file), W as u32, 2 * h as u32);
    enc.set_color(png::ColorType::Rgb);
    enc.write_header().unwrap().write_image_data(&img).unwrap();
    eprintln!("wrote {out}");
}

/// Fill closed rings (even-odd) on the latitude/longitude picture, row by row.
fn fill(rings: &[Vec<DVec3>], view: &[f64], w: usize, h: usize, value: u16, inside: impl Fn(usize, f64) -> bool, out: &mut [u16]) {
    // Longitudes repeat every 360°, and so do the cuts: no special case at the date line.
    let mut cuts: Vec<Vec<f64>> = vec![Vec::new(); h];
    for ring in rings {
        let mut from = lat_lon(ring[ring.len() - 1]);
        for &p in ring {
            let mut to = lat_lon(p);
            to.1 -= 360.0 * ((to.1 - from.1) / 360.0).round();
            let row = |lat: f64| (view[1] - lat) / (view[1] - view[0]) * h as f64 - 0.5;
            let (y0, y1) = (row(from.0), row(to.0));
            let (lo, hi) = (y0.min(y1).ceil().clamp(0.0, h as f64), y0.max(y1).ceil().min(h as f64));
            let rows = lo as usize..(hi.max(0.0) as usize).max(lo as usize);
            for (y, cuts) in rows.clone().zip(&mut cuts[rows]) {
                let lon = (from.1 + (to.1 - from.1) * (y as f64 - y0) / (y1 - y0) - view[2]).rem_euclid(360.0) + view[2];
                cuts.push(lon);
            }
            from = lat_lon(p);
        }
    }
    for (y, cuts) in cuts.iter_mut().enumerate() {
        cuts.sort_by(f64::total_cmp);
        if cuts.is_empty() || cuts.len() % 2 == 1 {
            continue; // not here, or a ring round a pole (the caller draws those from the grid)
        }
        // Between which cuts is the inside? Ask in the middle of the widest gap, far from any
        // outline. (Past the last cut the row goes on at the first, one turn further.)
        cuts.push(cuts[0] + 360.0);
        let widest = (0..cuts.len() - 1).max_by(|&p, &q| (cuts[p + 1] - cuts[p]).total_cmp(&(cuts[q + 1] - cuts[q]))).unwrap();
        let odd = usize::from(inside(y, 0.5 * (cuts[widest] + cuts[widest + 1]))) ^ (widest & 1);
        let col = |lon: f64| ((lon - view[2]) / (view[3] - view[2]) * w as f64 - 0.5).ceil().clamp(0.0, w as f64) as usize;
        for k in (0..cuts.len() - 1).filter(|k| k & 1 != odd) {
            out[y * w + col(cuts[k])..y * w + col(cuts[k + 1])].fill(value);
            // The part of a gap that wraps round to the left edge.
            out[y * w + col(cuts[k] - 360.0)..y * w + col(cuts[k + 1] - 360.0)].fill(value);
        }
    }
}
