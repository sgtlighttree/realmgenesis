//! A landmass moved by hand: draws the planet and both places before and after, and measures what
//! else changed.
//!
//! `cargo run -p rg-pipeline --release --example move_land -- <seed> <moves.json> <out.png>`
//! `RG_RES` = detail (320 is Normal). `<moves.json>`:
//! `{"edits":[...],"moves":[{"at":[lat,lon],"to":[lat,lon],"turn_deg":0,"size":1}],"look":[[lat,lon,width_km],...]}`.
//! `edits` (as for the example `by_hand`, only relief) are drawn before the moves.
#[path = "common/mod.rs"]
mod common;

use rg_geo::DetMath;
use rg_pipeline::World;
use rg_pipeline::layers::Layer;
use rg_pipeline::picture::{View, ground};
use rg_pipeline::vector::RegionalMap;
use rg_tectonics::by_hand::{Move, Relief, Shape, landmass};
use rg_tectonics::mask::dir_of;

const SIDE: usize = 640;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let seed: u64 = a[0].parse().unwrap();
    let plan: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let place = |v: &serde_json::Value| dir_of(v[0].as_f64().unwrap(), v[1].as_f64().unwrap());
    let none = Vec::new();
    let list = |key: &str| plan[key].as_array().unwrap_or(&none);

    let plain = common::world(seed);
    let radius = plain.params.tectonics.radius_m;
    let mut params = plain.params.clone();
    for e in list("edits") {
        let mut e = e.clone();
        for p in e["path"].as_array_mut().unwrap() {
            *p = serde_json::to_value(place(p)).unwrap();
        }
        params.tectonics.by_hand.add(Shape::Relief(serde_json::from_value::<Relief>(e).unwrap()), seed).unwrap();
    }
    let mut now: Option<World> = None;
    for m in list("moves") {
        let on = now.as_ref().unwrap_or(&plain);
        let t = std::time::Instant::now();
        let found = landmass::find(&on.tectonics.height_m, place(&m["at"]), radius).expect("no land there");
        println!("found {:.2} million km² with {} islands in {:.0} ms", found.km2 / 1e6, found.islands, t.elapsed().as_secs_f64() * 1000.0);
        let shape = Shape::Move(Move { land: found.land, from: found.middle, to: place(&m["to"]), turn_deg: m["turn_deg"].as_f64().unwrap_or(0.0), size: m["size"].as_f64().unwrap_or(1.0) });
        println!("stored in {} bytes", serde_json::to_string(&shape).unwrap().len());
        params.tectonics.by_hand.add(shape, seed).unwrap();
        let t = std::time::Instant::now();
        now = Some(rg_pipeline::generate(&params));
        println!("generate: {:.1} s", t.elapsed().as_secs_f64());
    }
    let moved = now.unwrap_or_else(|| rg_pipeline::generate(&params));
    report(&plain, &moved);

    let globe = |layer, w: &World| ground(w, &View { map: None, world: Default::default(), long_side: 2 * SIDE as u32 + 8 }, layer).unwrap();
    let mut rows: Vec<Vec<(usize, Vec<u8>)>> = vec![vec![(2 * SIDE + 8, globe(Layer::Elevation, &plain))], vec![(2 * SIDE + 8, globe(Layer::Elevation, &moved))]];
    for l in list("look") {
        let km = l[2].as_f64().unwrap();
        let view = View { map: Some(RegionalMap { centre_deg: [l[0].as_f64().unwrap(), l[1].as_f64().unwrap()], size_km: [km, km] }), world: Default::default(), long_side: SIDE as u32 };
        rows.push([&plain, &moved].map(|w| (SIDE, picture(w, &view))).into());
    }
    let width = 2 * SIDE + 8;
    let mut out = Vec::new();
    for row in rows {
        let high = row[0].1.len() / 3 / row[0].0;
        for y in 0..high {
            for (k, (w, p)) in row.iter().enumerate() {
                out.extend(std::iter::repeat_n(255u8, if k > 0 { 24 } else { 0 }));
                out.extend_from_slice(&p[y * w * 3..(y + 1) * w * 3]);
            }
        }
        out.extend(std::iter::repeat_n(255u8, 8 * width * 3));
    }
    let mut png = png::Encoder::new(std::fs::File::create(&a[2]).unwrap(), width as u32, (out.len() / 3 / width) as u32);
    png.set_color(png::ColorType::Rgb);
    png.write_header().unwrap().write_image_data(&out).unwrap();
}

/// The ground with the larger rivers.
fn picture(world: &World, view: &View) -> Vec<u8> {
    let mut img = ground(world, view, Layer::Elevation).unwrap();
    let Some(hy) = &world.hydrology else { return img };
    for r in hy.rivers.iter().filter(|r| r.area_km2 >= 20_000.0) {
        let (Some(p), Some(q)) = (view.pixel(world, r.from), view.pixel(world, r.to)) else { continue };
        let steps = ((q[0] - p[0]).abs().max((q[1] - p[1]).abs()).ceil()).clamp(1.0, 200.0);
        for s in 0..=steps as usize {
            let t = s as f64 / steps;
            let (x, y) = (p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t);
            if (0.0..SIDE as f64).contains(&x) && (0.0..SIDE as f64).contains(&y) {
                let k = (y as usize * SIDE + x as usize) * 3;
                img[k..k + 3].copy_from_slice(&[40, 80, 170]);
            }
        }
    }
    img
}

/// What changed on land that no move touched, and what the rest looks like.
fn report(before: &World, after: &World) {
    let grid = rg_tectonics::grid::Grid::new(before.tectonics.height_m.res);
    let of = |w: &World| -> Vec<f32> { grid.node_sample.iter().map(|&s| w.tectonics.height_m.data[s as usize]).collect() };
    let (was, is) = (of(before), of(after));
    let land = |h: &[f32]| (0..grid.n).filter(|&a| h[a] > 0.0).map(|a| grid.weight[a] as f64).sum::<f64>() * 100.0;
    let top = |h: &[f32]| h.iter().copied().fold(0.0, f32::max);
    println!("land {:.2}% -> {:.2}%, highest {:.0} -> {:.0} m", land(&was), land(&is), top(&was), top(&is));
    // Landmasses with the same coast as before.
    let (piece, km2) = landmass::pieces(&grid, &is.iter().map(|h| *h > 0.0).collect::<Vec<_>>(), before.params.tectonics.radius_m);
    let mut same = vec![true; km2.len()];
    for a in (0..grid.n).filter(|&a| is[a] > 0.0) {
        same[piece[a] as usize] &= was[a] > 0.0;
    }
    let mut off: Vec<f32> = (0..grid.n).filter(|&a| is[a] > 0.0 && same[piece[a] as usize]).map(|a| (is[a] - was[a]).abs()).collect();
    off.sort_by(f32::total_cmp);
    if !off.is_empty() {
        println!("on {} cells of land that stayed: {} changed, 99th percentile {:.1} m, most {:.0} m", off.len(), off.iter().filter(|d| **d > 0.01).count(), off[off.len() * 99 / 100], off[off.len() - 1]);
    }
    // Where, if anywhere.
    for p in (1..km2.len()).filter(|&p| same[p]) {
        let off: Vec<(f32, usize)> = (0..grid.n).filter(|&a| piece[a] as usize == p && (is[a] - was[a]).abs() > 1.0).map(|a| ((is[a] - was[a]).abs(), a)).collect();
        if let Some((most, a)) = off.iter().copied().max_by(|a, b| a.0.total_cmp(&b.0)) {
            let d = grid.dir[a];
            println!("  {} cells over 1 m on a landmass of {:.2} million km², most {most:.0} m at {:.1}, {:.1}", off.len(), km2[p] / 1e6, d.z.asin_det().to_degrees(), d.y.atan2_det(d.x).to_degrees());
        }
    }
    let sea: Vec<f32> = (0..grid.n).filter(|&a| was[a] <= 0.0 && is[a] <= 0.0).map(|a| (is[a] - was[a]).abs()).collect();
    println!("sea floor: {:.1}% of the cells changed by more than 50 m", 100.0 * sea.iter().filter(|d| **d > 50.0).count() as f64 / sea.len() as f64);
    for (name, w, h) in [("before", before, &was), ("after", after, &is)] {
        let hy = w.hydrology.as_ref().unwrap();
        let low = |a: usize| h[a] > 0.0 && hy.lake_depth_m.sample(grid.dir[a]) <= 0.0 && grid.neighbors(a).iter().all(|&b| h[b as usize] >= h[a]);
        let steps = |m: f32| (0..grid.n).filter(|&a| grid.neighbors(a).iter().any(|&b| (h[a] - h[b as usize]).abs() > m)).count();
        println!("{name}: {} pits, {} cells by a step over 1500 m, {} over 2500 m", (0..grid.n).filter(|&a| low(a)).count(), steps(1500.0), steps(2500.0));
    }
}
