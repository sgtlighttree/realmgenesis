//! Close-ups on a regional map: inside their windows their own rivers, lakes and contours take the
//! place of the planet's. Their coasts and big lakes are the planet's anyway.

use super::{rivers, Feature, MapLayer, Region, Ring, Shape};
use crate::close_up::CloseUp;
use crate::export_raster::Ground;
use crate::World;
use glam::DVec3;
use rg_geo::DetMath;
use serde_json::json;

/// A lake with fewer samples isn't worth an outline.
const SMALLEST_LAKE: usize = 5;
/// How far beside a planet's river the close-up's own can be at its edge.
const REACH_KM: f64 = 20.0;

/// The parts of a line outside all close-ups.
pub(crate) fn outside(world: &World, points: &[DVec3]) -> Vec<Vec<DVec3>> {
    let inside = |d: DVec3| world.close_ups.iter().any(|c| c.window.place(d).is_some_and(|p| c.window.contains(p)));
    let mut out = vec![Vec::new()];
    for (k, &p) in points.iter().enumerate() {
        if k > 0 && inside(p) != inside(points[k - 1]) {
            // Where it crosses the edge.
            let (mut out_there, mut in_there) = if inside(p) { (points[k - 1], p) } else { (p, points[k - 1]) };
            for _ in 0..12 {
                let middle = (out_there + in_there).normalize();
                *if inside(middle) { &mut in_there } else { &mut out_there } = middle;
            }
            out.last_mut().expect("never empty").push(out_there);
            if inside(p) {
                out.push(Vec::new());
            }
        }
        if !inside(p) {
            out.last_mut().expect("never empty").push(p);
        }
    }
    out.retain(|line| line.len() > 1);
    out
}

/// Cut a layer of lines at the close-ups.
pub(crate) fn cut_out(world: &World, layer: &mut MapLayer) {
    let cut = |f: Feature| {
        let Shape::Line { points, closed } = &f.shape else { return vec![f] };
        let around: Vec<DVec3> = points.iter().chain(points.first().filter(|_| *closed)).copied().collect();
        let parts = outside(world, &around);
        if parts.len() == 1 && parts[0].len() == around.len() {
            return vec![f]; // nothing cut
        }
        parts.into_iter().map(|points| Feature { shape: Shape::Line { points, closed: false }, ..f.clone() }).collect()
    };
    layer.features = std::mem::take(&mut layer.features).into_iter().flat_map(cut).collect();
}

/// Put the close-ups that `within` touches into the layers of the ground. `unit_m`: what one unit
/// of the map covers.
pub(super) fn put_in(world: &World, layers: &mut [MapLayer], within: &dyn Fn(DVec3) -> bool, unit_m: f64) {
    if world.close_ups.is_empty() {
        return;
    }
    let ground = Ground::new(world);
    let on_map = |c: &&std::sync::Arc<CloseUp>| {
        let step = (c.window.n - 1) as f64 / 20.0;
        (0..21 * 21).any(|k| within(c.window.dir((k % 21) as f64 * step, (k / 21) as f64 * step)))
    };
    let shown: Vec<&CloseUp> = world.close_ups.iter().filter(on_map).map(|c| &**c).collect();
    for l in layers {
        match l.name.as_str() {
            "Rivers" => {
                cut_out(world, l);
                join(world, l, &shown);
                l.features.splice(0..0, shown.iter().flat_map(|c| river_lines(c, unit_m)));
            }
            "Lakes" => l.features.extend(shown.iter().flat_map(|c| lakes(c, &ground))),
            "Contours" => {
                let mut levels: Vec<f64> = l.features.iter().filter_map(level_of).collect();
                levels.dedup();
                cut_out(world, l);
                l.features.extend(shown.iter().flat_map(|c| contours(c, &levels, unit_m)));
                // The lines of one height stay together (stable sort).
                l.features.sort_by(|a, b| level_of(a).unwrap_or(0.0).total_cmp(&level_of(b).unwrap_or(0.0)));
            }
            _ => {}
        }
    }
}

/// Let the planet's rivers that were cut at a close-up go on to the same river there, which is up to a
/// cell of the planet away.
fn join(world: &World, planet: &mut MapLayer, shown: &[&CloseUp]) {
    let Some(hydrology) = &world.hydrology else { return };
    // The basin of the planet's river at a place on it.
    let basin = |at: DVec3| {
        let far = |s: &rg_erosion::RiverSegment| {
            let along = s.to - s.from;
            let t = ((at - s.from).dot(along) / along.length_squared().max(1e-30)).clamp(0.0, 1.0);
            (s.from + along * t).distance_squared(at)
        };
        hydrology.rivers.iter().min_by(|a, b| far(a).total_cmp(&far(b))).map_or(0.0, |s| s.area_km2)
    };
    for c in shown {
        let w = &c.window;
        let reach = REACH_KM * 1000.0 / w.radius_m;
        // Where rivers come in or go out.
        let to_edge = |d: DVec3| w.place(d).map_or(f64::MAX, |(x, y)| [x, y].iter().map(|&v| v.min((w.n - 1) as f64 - v)).fold(f64::MAX, f64::min));
        let mut doors: Vec<(DVec3, f32)> = c
            .rivers()
            .iter()
            .flat_map(|l| [l[1], l[l.len() - 2]])
            .filter(|p| to_edge(p.dir) < 6.0)
            .map(|p| (p.dir, p.area_km2))
            .collect();
        for f in &mut planet.features {
            let Shape::Line { points, closed: false } = &mut f.shape else { continue };
            for at_end in [false, true] {
                let end = if at_end { points[points.len() - 1] } else { points[0] };
                if to_edge(end).abs() > 0.5 {
                    continue; // not cut here
                }
                // The one of its size; not a neighbour that is nearer or bigger.
                let km2 = basin(end).max(1.0);
                let unlike = |k: usize| (doors[k].1.max(1.0) / km2).ln_det().abs();
                let same = (0..doors.len()).filter(|&k| doors[k].0.distance(end) < reach && unlike(k) < 1.1).min_by(|&a, &b| unlike(a).total_cmp(&unlike(b)));
                let Some(door) = same.map(|k| doors.swap_remove(k).0) else { continue };
                // It turns there from a little way off.
                let from = 2.0 * door.distance(end);
                if at_end {
                    let keep = points.iter().rposition(|p| p.distance(end) >= from).unwrap_or(0);
                    points.truncate(keep + 1);
                    points.push(door);
                } else {
                    let keep = points.iter().position(|p| p.distance(end) >= from).unwrap_or(points.len() - 1);
                    points.splice(..keep, [door]);
                }
            }
        }
    }
}

fn level_of(f: &Feature) -> Option<f64> {
    f.props.iter().find(|p| p.0 == "height_m").and_then(|p| p.1.as_f64())
}

/// As many as the scale allows, thinner than the planet's.
fn river_lines(c: &CloseUp, unit_m: f64) -> Vec<Feature> {
    let mut lines = c.rivers();
    lines.sort_by(|a, b| b[b.len() - 2].area_km2.total_cmp(&a[a.len() - 2].area_km2));
    let mut out = Vec::new();
    for line in lines {
        // The first and last point are guides.
        let line = &line[1..line.len() - 1];
        let points: Vec<DVec3> = line.iter().skip_while(|p| (p.seen_m as f64) < unit_m).map(|p| p.dir).collect();
        if points.len() < 2 {
            continue;
        }
        let area = line[line.len() - 1].area_km2 as f64;
        let mut f = Feature::new(format!("Close-up {} River {}", c.id + 1, out.len() + 1), Shape::Line { points, closed: false });
        f.group = format!("Close-up {}", c.id + 1);
        f.stroke_width = Some(if area < 2.0e4 { (0.12 * area.max(1.0).log10_det()).clamp(0.2, 0.5) } else { rivers::stroke_width(area) });
        f.props = vec![("basin_km2".into(), json!(area.round()))];
        out.push(f);
    }
    out
}

/// Heights every `step` samples, for lines no finer than the map can show.
fn contours(c: &CloseUp, levels: &[f64], unit_m: f64) -> Vec<Feature> {
    let n = c.window.n;
    let step = ((0.7 * unit_m / c.window.cell_m()) as usize).max(1);
    let m = (n - 1) / step + 1;
    let heights: Vec<f32> = (0..m * m).map(|i| c.top_m((i / m) * step * n + (i % m) * step)).collect();
    let mut out = Vec::new();
    for &level in levels {
        for (k, line) in lines_at(&heights, m, level as f32).into_iter().filter(|l| l.at.len() > 8).enumerate() {
            let points = line.at.iter().map(|&(x, y)| c.window.dir(x * step as f64, y * step as f64)).collect();
            let mut f = Feature::new(format!("{level} m, Close-up {} {}", c.id + 1, k + 1), Shape::Line { points, closed: line.closed });
            f.group = format!("{level} m");
            f.props.push(("height_m".into(), json!(level)));
            out.push(f);
        }
    }
    out
}

/// The lakes that only the close-up has.
fn lakes(c: &CloseUp, ground: &Ground) -> Vec<Feature> {
    let n = c.window.n;
    let around = |i: usize| {
        let (x, y) = (i % n, i / n);
        let near = |v: usize| v.saturating_sub(1)..=(v + 1).min(n - 1);
        near(y).flat_map(move |v| near(x).map(move |u| v * n + u))
    };
    // Which lake each sample is in; 0: none.
    let mut lake = vec![0u32; n * n];
    let mut keep = vec![false];
    for start in 0..n * n {
        if lake[start] > 0 || !c.is_lake(start) {
            continue;
        }
        let id = keep.len() as u32;
        lake[start] = id;
        let mut all = vec![start];
        let mut k = 0;
        while k < all.len() {
            for j in around(all[k]) {
                if lake[j] == 0 && c.is_lake(j) {
                    lake[j] = id;
                    all.push(j);
                }
            }
            k += 1;
        }
        let planets = all.iter().filter(|&&i| ground.lake_margin(c.window.dir((i % n) as f64, (i / n) as f64)) > 0.0).count();
        keep.push(all.len() >= SMALLEST_LAKE && 4 * planets < all.len());
    }
    // How deep the water is; on land beside it, how far the ground stands above it.
    let depth: Vec<f32> = (0..n * n)
        .map(|i| {
            let edge = [i % n, i / n].iter().any(|&v| v == 0 || v == n - 1);
            if keep[lake[i] as usize] && !edge {
                return (c.lake_level_m[i] - c.height_m[i]).max(0.01);
            }
            let level = around(i).filter(|&j| keep[lake[j] as usize]).map(|j| c.lake_level_m[j]).fold(f32::NAN, f32::max);
            if level.is_nan() { -1.0 } else { (level - c.height_m[i]).min(-0.01) }
        })
        .collect();
    let mut shores: std::collections::BTreeMap<u32, Vec<Ring>> = Default::default();
    // Outlines have their area on the left as seen from above; in a window that has its corners the
    // other way round, that is the right.
    let [a, b, d] = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)].map(|(x, y)| c.window.dir(x, y));
    let mirrored = (b - a).cross(d - a).dot(a) < 0.0;
    for line in lines_at(&depth, n, 0.0) {
        let mut ring: Ring = line.at.iter().map(|&(x, y)| c.window.dir(x, y)).collect();
        if mirrored {
            ring.reverse();
        }
        shores.entry(lake[line.inside]).or_default().push(ring);
    }
    let radius_km = c.window.radius_m / 1000.0;
    let mut out: Vec<(f64, Feature)> = Vec::new();
    for rings in shores.into_values() {
        let region = Region { rings };
        let km2 = region.area() * radius_km * radius_km;
        let mut f = Feature::new("", Shape::Area(region));
        f.group = format!("Close-up {}", c.id + 1);
        f.props.push(("area_km2".into(), json!((km2 * 10.0).round() / 10.0)));
        out.push((km2, f));
    }
    out.sort_by(|a, b| b.0.total_cmp(&a.0));
    let name = |(k, (_, f)): (usize, (f64, Feature))| Feature { name: format!("Close-up {} Lake {}", c.id + 1, k + 1), ..f };
    out.into_iter().enumerate().map(name).collect()
}

struct Line {
    /// Places on the square, in samples.
    at: Vec<(f64, f64)>,
    closed: bool,
    /// A sample above the level, beside its start.
    inside: usize,
}

/// Where a square of `n × n` values passes `level` ("marching squares"), values above it on the left
/// if x goes right and y goes up. Lines end at the edge of the square.
fn lines_at(values: &[f32], n: usize, level: f32) -> Vec<Line> {
    const NONE: u32 = u32::MAX;
    let above = |i: usize| values[i] > level;
    // The side from sample i to the right is 2i, the one upwards 2i + 1. Each side has at most one
    // piece of line that leaves it.
    let mut next = vec![NONE; 2 * n * n];
    let mut entered = vec![false; 2 * n * n];
    for y in 0..n - 1 {
        for x in 0..n - 1 {
            let i = y * n + x;
            // Corners and sides counter-clockwise.
            let corners = [i, i + 1, i + n + 1, i + n];
            let sides = [2 * i, 2 * (i + 1) + 1, 2 * (i + n), 2 * i + 1];
            let is = corners.map(above);
            // A line starts on a side where going round leaves the high part, and ends where it came in.
            let (leaves, enters) = (|k: usize| is[k] && !is[(k + 1) % 4], |k: usize| !is[k] && is[(k + 1) % 4]);
            let saddle = (0..4).filter(|&k| leaves(k)).count() == 2;
            let joined = saddle && corners.iter().map(|&c| values[c]).sum::<f32>() / 4.0 > level;
            for k in (0..4).filter(|&k| leaves(k)) {
                // Backwards around the high corner, or, if the high corners meet in the middle, on around the low one.
                let end = (1..4).map(|s| if joined { (k + s) % 4 } else { (k + 4 - s) % 4 }).find(|&e| enters(e)).expect("comes in as often as it leaves");
                next[sides[k]] = sides[end] as u32;
                entered[sides[end]] = true;
            }
        }
    }
    let ends = |side: usize| (side / 2, if side.is_multiple_of(2) { side / 2 + 1 } else { side / 2 + n });
    let place = |side: usize| {
        let (a, b) = ends(side);
        let t = ((level - values[a]) / (values[b] - values[a])) as f64;
        let ((ax, ay), (bx, by)) = (((a % n) as f64, (a / n) as f64), ((b % n) as f64, (b / n) as f64));
        (ax + t * (bx - ax), ay + t * (by - ay))
    };
    let mut out = Vec::new();
    // First the lines that start at the edge, then what is left: rings.
    for from_edge in [true, false] {
        for start in 0..next.len() {
            if next[start] == NONE || (from_edge && entered[start]) {
                continue;
            }
            let (a, b) = ends(start);
            let mut line = Line { at: vec![place(start)], closed: !from_edge, inside: if above(a) { a } else { b } };
            let mut side = start;
            while next[side] != NONE {
                side = std::mem::replace(&mut next[side], NONE) as usize;
                if side != start {
                    line.at.push(place(side));
                }
            }
            out.push(line);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::small_world;
    use std::sync::Arc;

    /// Twice the area, positive if it goes round counter-clockwise.
    fn area2(at: &[(f64, f64)]) -> f64 {
        (0..at.len()).map(|k| (at[k], at[(k + 1) % at.len()])).map(|(a, b)| a.0 * b.1 - b.0 * a.1).sum()
    }

    #[test]
    fn lines_go_round_hills_and_stop_at_the_edge() {
        let n = 41;
        let hill = |x: f64, y: f64| move |i: usize| 10.0 - ((i % n) as f64 - x).hypot_det((i / n) as f64 - y);
        let (whole, cut) = (hill(12.0, 20.0), hill(40.0, 20.0));
        let values: Vec<f32> = (0..n * n).map(|i| whole(i).max(cut(i)) as f32).collect();
        let lines = lines_at(&values, n, 4.0);
        assert_eq!(lines.iter().map(|l| l.closed).collect::<Vec<_>>(), [false, true]);
        // A circle of radius 6, with the hill on the left; the other one is half a circle.
        assert!((area2(&lines[1].at) / 2.0 - 36.0 * std::f64::consts::PI).abs() < 1.5);
        assert!([lines[0].at[0], *lines[0].at.last().unwrap()].iter().all(|p| p.0 == 40.0));
        assert!(area2(&lines[0].at) > 0.0 && values[lines[1].inside] > 4.0);
        // Checkered ground: every line still comes back to where it began.
        let checkered: Vec<f32> = (0..n * n).map(|i| ((i % n + i / n) % 2) as f32 + 0.01 * (i % 7) as f32).collect();
        assert!(lines_at(&checkered, n, 0.5).iter().all(|l| l.closed || [l.at[0], *l.at.last().unwrap()].iter().all(|p| [p.0, p.1].iter().any(|&v| v == 0.0 || v == 40.0))));
    }

    #[test]
    fn a_close_up_takes_the_place_of_the_planets_lines() {
        let mut w = small_world();
        let mut c = crate::close_up::tests::made_up(0, 0.0);
        // A bowl with an island, filled to 100 m: a round lake of 30 samples radius.
        let n = c.window.n;
        for i in 0..n * n {
            c.lake_level_m[i] = f32::NAN;
            let r = ((i % n) as f64 - 200.0).hypot_det((i / n) as f64 - 300.0);
            if r < 40.0 {
                c.height_m[i] = if r < 5.0 { 150.0 } else { 70.0 + r as f32 };
                if r > 5.0 && r < 30.0 {
                    c.lake_level_m[i] = 100.0;
                }
            }
        }
        w.close_ups = vec![Arc::new(c)];
        let options = super::super::VectorOptions { spacing_km: 80.0, contours_m: vec![500.0, 1000.0], ..Default::default() };
        let before = super::super::world_layers(&w, &options);
        let mut after = before.clone();
        put_in(&w, &mut after, &|_| true, 300.0);
        let c = &w.close_ups[0];
        let inside = |d: DVec3| c.window.place(d).is_some_and(|p| c.window.contains(p));
        for (l, old) in after.iter().zip(&before) {
            let (own, planet): (Vec<_>, Vec<_>) = l.features.iter().partition(|f| f.name.contains("Close-up 1"));
            match l.name.as_str() {
                "Rivers" | "Contours" => {
                    assert!(!own.is_empty() && !planet.is_empty(), "{}", l.name);
                    for f in planet {
                        let Shape::Line { points, .. } = &f.shape else { panic!() };
                        assert!(!points.iter().any(|&p| inside(p)), "{}", f.name);
                    }
                }
                "Lakes" => {
                    // With the island as a hole, of the size it has in the close-up.
                    assert!(own.len() == 1 && matches!(&own[0].shape, Shape::Area(r) if r.rings.len() == 2));
                    let samples = (0..c.height_m.len()).filter(|&i| c.is_lake(i)).count() as f64;
                    let km2: f64 = own.iter().map(|f| f.props[0].1.as_f64().unwrap()).sum();
                    let real = samples * (c.window.cell_m() / 1000.0).powi_det(2);
                    assert!((km2 / real - 1.0).abs() < 0.05, "{km2} {real}");
                }
                _ => assert_eq!(l.features.len(), old.features.len()),
            }
        }
        // Heights stay together, so that the file has one group for each.
        let contours = after.iter().find(|l| l.name == "Contours").unwrap();
        assert!(contours.features.windows(2).all(|f| level_of(&f[0]) <= level_of(&f[1])));
        // Nothing changes on a map of somewhere else, except that the planet's lines end at its edge.
        let mut far = before.clone();
        put_in(&w, &mut far, &|_| false, 300.0);
        assert!(far.iter().all(|l| l.features.iter().all(|f| !f.name.contains("Close-up"))));
    }
}
