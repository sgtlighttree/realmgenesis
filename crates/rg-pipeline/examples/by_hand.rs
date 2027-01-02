//! Mountains by hand: draws a world without the edits, with them the simple way (heights added at
//! the end) and with them built in, side by side, and measures how well they came out.
//!
//! `cargo run -p rg-pipeline --release --example by_hand -- <seed> <edits.json> <lat> <lon> <width_km> <out.png>`
//! `RG_RES` = detail (320 is Normal). `<edits.json>`: a list of shapes with places as [lat, lon]:
//! `[{"kind":"range","path":[[10,20],[12,28]],"width_km":300,"height_m":4000,"age":"young"},
//! {"kind":"river","path":[[10,20],[2,18]]}, {"kind":"lake","path":[[5,19]],"width_km":200,"depth_m":300}]`.
#[path = "common/mod.rs"]
mod common;

use glam::DVec3;
use rg_pipeline::layers::Layer;
use rg_pipeline::picture::{ground, View};
use rg_pipeline::vector::RegionalMap;
use rg_pipeline::{by_hand, World};
use rg_tectonics::by_hand::{ByHand, Lake, Line, Relief, River, Shape};
use rg_tectonics::mask::dir_of;
use rg_tectonics::util::par_map;

const SIDE: usize = 700;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let num = |k: usize| a[k].parse::<f64>().expect("a number");
    let seed = num(0) as u64;
    let mut edits = ByHand::default();
    let mut list: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    for shape in list.as_array_mut().unwrap() {
        for p in shape["path"].as_array_mut().unwrap() {
            *p = serde_json::to_value(dir_of(p[0].as_f64().unwrap(), p[1].as_f64().unwrap())).unwrap();
        }
        let shape = match shape["kind"].as_str() {
            Some("river") => Shape::River(serde_json::from_value::<River>(shape.clone()).unwrap()),
            Some("lake") => Shape::Lake(serde_json::from_value::<Lake>(shape.clone()).unwrap()),
            _ => Shape::Relief(serde_json::from_value::<Relief>(shape.clone()).unwrap()),
        };
        edits.add(shape, seed).unwrap();
    }
    let view = View { map: Some(RegionalMap { centre_deg: [num(2), num(3)], size_km: [num(4), num(4)] }), world: Default::default(), long_side: SIDE as u32 };
    let plain = common::world(seed);

    let t = std::time::Instant::now();
    let changed = by_hand::preview(&plain, &edits);
    println!("preview: {} samples in {:.1} ms", changed.len(), t.elapsed().as_secs_f64() * 1000.0);
    let mut params = plain.params.clone();
    params.tectonics.by_hand = edits.clone();
    let t = std::time::Instant::now();
    let built = rg_pipeline::generate(&params);
    println!("generate: {:.1} s", t.elapsed().as_secs_f64());

    for ((id, h), e) in by_hand::reached(&built).iter().zip(edits.edits.iter().filter(|e| matches!(e.shape, Shape::Relief(_)))) {
        let Shape::Relief(r) = &e.shape else { continue };
        println!("stroke {id} {:?} {:?}: asked {:.0} m, reached {}", r.kind, r.age, r.height_m, h.map_or("-".into(), |h| format!("{h:.0} m ({:+.0}%)", 100.0 * (h / r.height_m - 1.0))));
    }
    edits.rivers(seed).for_each(|r| follows(&built, r));
    for l in edits.lakes(seed) {
        let hy = built.hydrology.as_ref().unwrap();
        let line = Line::new(&l.path, params.tectonics.radius_m, 10_000.0);
        let cells = built.tectonics.height_m.iter_samples().filter(|s| line.spot(s.4, 480.0 * l.width_km).is_some());
        let water: Vec<(f32, f32)> = cells.map(|s| (built.tectonics.height_m.data[s.0], hy.lake_depth_m.data[s.0])).collect();
        let level = |f: fn(f32, f32) -> f32| water.iter().filter(|w| w.1 > 0.0).map(|w| w.0 + w.1).fold(f32::NAN, f);
        println!("lake: water in {} of {} cells, level {:.1} to {:.1} m, {:.0} m deep", water.iter().filter(|w| w.1 > 0.0).count(), water.len(), level(f32::min), level(f32::max), water.iter().map(|w| w.1).fold(0.0, f32::max));
    }
    far_away(&plain, &built, &edits);
    println!("pits: {} (without: {})", pits(&built), pits(&plain));

    let before = picture(&plain, &view);
    let mut simple = plain;
    for (k, h) in changed {
        simple.tectonics.height_m.data[k as usize] = h;
    }
    let panels = [before, picture(&simple, &view), picture(&built, &view)];
    let gap = 8;
    let width = 3 * SIDE + 2 * gap;
    let mut out = vec![255u8; width * SIDE * 3];
    for (k, p) in panels.iter().enumerate() {
        for y in 0..SIDE {
            let at = (y * width + k * (SIDE + gap)) * 3;
            out[at..at + SIDE * 3].copy_from_slice(&p[y * SIDE * 3..(y + 1) * SIDE * 3]);
        }
    }
    let mut png = png::Encoder::new(std::fs::File::create(&a[5]).unwrap(), width as u32, SIDE as u32);
    png.set_color(png::ColorType::Rgb);
    png.write_header().unwrap().write_image_data(&out).unwrap();
}

/// The ground with the larger rivers.
fn picture(world: &World, view: &View) -> Vec<u8> {
    let mut img = ground(world, view, Layer::Elevation).unwrap();
    let Some(hy) = &world.hydrology else { return img };
    let mut dot = |x: f64, y: f64| {
        if (0.0..SIDE as f64).contains(&x) && (0.0..SIDE as f64).contains(&y) {
            let k = (y as usize * SIDE + x as usize) * 3;
            img[k..k + 3].copy_from_slice(&[40, 80, 170]);
        }
    };
    for r in hy.rivers.iter().filter(|r| r.area_km2 >= 20_000.0) {
        let (Some(p), Some(q)) = (view.pixel(world, r.from), view.pixel(world, r.to)) else { continue };
        let steps = ((q[0] - p[0]).abs().max((q[1] - p[1]).abs()).ceil()).clamp(1.0, 200.0);
        for s in 0..=steps as usize {
            let t = s as f64 / steps;
            let (x, y) = (p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t);
            dot(x, y);
            if r.area_km2 > 200_000.0 {
                dot(x + 1.0, y);
                dot(x, y + 1.0);
            }
        }
    }
    img
}

/// Is there one river all along the line, how much water does it have, and how does it fall?
fn follows(w: &World, r: &River) {
    let radius = w.params.tectonics.radius_m;
    let line = Line::new(&r.path, radius, 10_000.0);
    let near = |d: DVec3, km: f64| line.spot(d, km * 1000.0);
    let hy = w.hydrology.as_ref().unwrap();
    // Down from the river cell nearest to the source, along the segments.
    let mut at = hy.rivers.iter().filter(|s| near(s.from, 60.0).is_some()).min_by(|a, b| (a.from - r.path[0]).length().total_cmp(&(b.from - r.path[0]).length()));
    let (mut on, mut steps, mut tops, mut last) = (0, 0, Vec::new(), None);
    while let Some(s) = at {
        steps += 1;
        on += near(s.from, 60.0).is_some() as u32;
        if steps % 8 == 1 {
            tops.push(format!("{:.0} m/{:.0}k km²", w.tectonics.height_m.sample(s.from), s.area_km2 / 1000.0));
        }
        last = Some(s);
        at = hy.rivers.iter().find(|n| (n.from - s.to).length() < 1e-9).filter(|_| steps < 3000);
    }
    let Some(last) = last else { return println!("river: NOT THERE") };
    let left = (last.to - r.path[r.path.len() - 1]).length() * radius / 1000.0;
    println!("river: {steps} cells, {on} of them by the line, ends {left:.0} km from the line's end at {:.0} m; {}", w.tectonics.height_m.sample(last.to), tops.join(", "));
}

/// How much the land changed, by distance from the strokes' lines.
fn far_away(before: &World, after: &World, edits: &ByHand) {
    let t = &before.params.tectonics;
    let line = |path: &[DVec3]| Line::new(path, t.radius_m, 10_000.0);
    let reliefs = edits.reliefs(t.seed).map(|(_, r)| (line(&r.path), 500.0 * r.width_km));
    let lines: Vec<_> = reliefs.chain(edits.rivers(t.seed).map(|r| (line(&r.path), 0.0))).chain(edits.lakes(t.seed).map(|l| (line(&l.path), 500.0 * l.width_km))).collect();
    let (h0, h1) = (&before.tectonics.height_m, &after.tectonics.height_m);
    let dirs: Vec<DVec3> = h0.iter_samples().map(|s| s.4).collect();
    let far = par_map(dirs.len(), |k| lines.iter().filter_map(|(l, half)| l.spot(dirs[k], 2.1e7).map(|s| s.distance_m - half)).fold(f64::INFINITY, f64::min) / 1000.0);
    for (from, to) in [(0.0, 250.0), (250.0, 500.0), (500.0, 1000.0), (1000.0, 2000.0), (2000.0, 4000.0), (4000.0, 21_000.0)] {
        let mut off: Vec<f32> = (0..dirs.len()).filter(|&k| far[k] >= from && far[k] < to && (h0.data[k] > 0.0 || h1.data[k] > 0.0)).map(|k| (h1.data[k] - h0.data[k]).abs()).collect();
        if off.is_empty() {
            continue;
        }
        off.sort_by(f32::total_cmp);
        let n = off.len();
        let share = |m: f32| 100.0 * off.iter().filter(|&&d| d > m).count() as f64 / n as f64;
        println!("{from:>6}-{to:<6} km: median {:.1} m, 99th percentile {:.0} m, most {:.0} m; over 1 m {:.1}%, over 50 m {:.2}%", off[n / 2], off[n * 99 / 100], off[n - 1], share(1.0), share(50.0));
    }
    outside_basins(before, after, &far);
}

/// Land without a lower neighbour that isn't a lake or its bed.
fn pits(w: &World) -> usize {
    let grid = rg_tectonics::grid::Grid::new(w.tectonics.height_m.res);
    let h = |a: usize| w.tectonics.height_m.data[grid.node_sample[a] as usize];
    let hy = w.hydrology.as_ref().unwrap();
    (0..grid.n).filter(|&a| h(a) > 0.0 && hy.lake_depth_m.sample(grid.dir[a]) <= 0.0 && grid.neighbors(a).iter().all(|&b| h(b as usize) >= h(a))).count()
}

/// Land whose river ends in the same place in both worlds, and never passes within 300 km of a
/// stroke in either: nothing the author did can reach it. How much of it changed?
fn outside_basins(before: &World, after: &World, far_km: &[f64]) {
    let grid = rg_tectonics::grid::Grid::new(before.hydrology.as_ref().unwrap().flow_dir.res);
    // For each node, whether anything upstream or downstream of it is near: walk down, mark the
    // end of every river that starts near, then ask each node for its river's end.
    let ends = |w: &World| -> Vec<u32> {
        let f = &w.hydrology.as_ref().unwrap().flow_dir;
        let next = |a: usize| {
            let v = f.data[grid.node_sample[a] as usize];
            let v = DVec3::new(v[0] as f64, v[1] as f64, v[2] as f64);
            if v.length() < 0.5 {
                return a;
            }
            let at = grid.dir[a];
            *grid.neighbors(a).iter().max_by(|&&p, &&q| (grid.dir[p as usize] - at).normalize().dot(v).total_cmp(&(grid.dir[q as usize] - at).normalize().dot(v))).unwrap() as usize
        };
        par_map(grid.n, |a| {
            let mut at = a;
            for _ in 0..4000 {
                let n = next(at);
                if n == at {
                    break;
                }
                at = n;
            }
            at as u32
        })
    };
    let mut touched = vec![false; grid.n];
    let both = [ends(before), ends(after)];
    for e in &both {
        for a in (0..grid.n).filter(|&a| far_km[grid.node_sample[a] as usize] < 300.0) {
            touched[e[a] as usize] = true;
        }
    }
    let (mut n, mut over) = (0, [0; 3]);
    let mut most = 0.0f32;
    for a in 0..grid.n {
        let k = grid.node_sample[a] as usize;
        if before.tectonics.height_m.data[k] <= 0.0 || both.iter().any(|e| touched[e[a] as usize]) {
            continue;
        }
        let d = (before.tectonics.height_m.data[k] - after.tectonics.height_m.data[k]).abs();
        n += 1;
        most = most.max(d);
        for (o, m) in over.iter_mut().zip([1.0, 10.0, 50.0]) {
            *o += (d > m) as usize;
        }
    }
    println!("outside the touched river basins ({n} cells of land): {} over 1 m, {} over 10 m, {} over 50 m, most {most:.0} m", over[0], over[1], over[2]);
    // Cliffs that weren't there: between neighbours of which one hardly changed.
    let (mut cliffs, mut highest) = ([0; 3], 0.0f32);
    for a in 0..grid.n {
        let of = |w: &World, a: usize| w.tectonics.height_m.data[grid.node_sample[a] as usize];
        for b in grid.neighbors(a).iter().map(|&b| b as usize).filter(|&b| b > a) {
            let (was, is) = ((of(before, a) - of(before, b)).abs(), (of(after, a) - of(after, b)).abs());
            let least = (of(before, a) - of(after, a)).abs().min((of(before, b) - of(after, b)).abs());
            if [a, b].iter().all(|&c| of(before, c) > 0.0) && least < 1.0 {
                highest = highest.max(is - was);
                cliffs.iter_mut().zip([100.0, 200.0, 400.0]).for_each(|(c, m)| *c += (is - was > m) as usize);
            }
        }
    }
    println!("new steps at the edge of what changed: {} over 100 m, {} over 200 m, {} over 400 m, most {highest:.0} m", cliffs[0], cliffs[1], cliffs[2]);
}
