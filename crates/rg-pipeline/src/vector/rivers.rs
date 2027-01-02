//! Rivers as whole lines: each one from its source to the sea, to the end of its course, or to
//! the bigger river it joins. They follow the curves the app draws (`river_lines::Courses`).

use rg_geo::DetMath;
use super::{Feature, MapLayer, Shape, Style};
use crate::river_lines::{land_spans, Courses, STEPS};
use crate::World;
use glam::DVec3;
use serde_json::json;

/// One river. It keeps its name where a smaller one joins; at every confluence the tributary
/// with the largest basin is the one that goes on.
pub(crate) struct River {
    /// Its reaches (indices into `Hydrology::rivers`), downstream.
    pub reaches: Vec<usize>,
    /// Strahler order at its lower end.
    order: u32,
    /// Basin at its last reach, km².
    pub area_km2: f64,
    /// The river it joins (index), if any.
    pub joins: Option<usize>,
}

/// The Strahler order of every drawn reach: 1 at a source, and one more where two of the same
/// order meet.
fn strahler(courses: &Courses, count: usize) -> Vec<u32> {
    let mut waiting = vec![0u32; count];
    for i in courses.drawn() {
        if let Some(j) = courses.next(i) {
            waiting[j] += 1;
        }
    }
    // Per reach: the highest order flowing in, and how many bring it.
    let mut inflow = vec![(0u32, 0u32); count];
    let mut order = vec![0u32; count];
    let mut ready: Vec<usize> = courses.drawn().filter(|&i| waiting[i] == 0).collect();
    while let Some(i) = ready.pop() {
        let (highest, times) = inflow[i];
        order[i] = (highest + (times > 1) as u32).max(1);
        if let Some(j) = courses.next(i) {
            let (highest, times) = &mut inflow[j];
            match order[i].cmp(highest) {
                std::cmp::Ordering::Greater => (*highest, *times) = (order[i], 1),
                std::cmp::Ordering::Equal => *times += 1,
                std::cmp::Ordering::Less => {}
            }
            waiting[j] -= 1;
            if waiting[j] == 0 {
                ready.push(j);
            }
        }
    }
    order
}

/// All rivers, the largest basin first.
pub(crate) fn trace(courses: &Courses, areas: &[f32]) -> Vec<River> {
    let order = strahler(courses, areas.len());
    let mut rivers = Vec::new();
    for source in courses.drawn().filter(|&i| courses.drawn_donor(i).is_none()) {
        let mut reaches = vec![source];
        let mut last = source;
        while let Some(j) = courses.next(last).filter(|&j| courses.drawn_donor(j) == Some(last)) {
            reaches.push(j);
            last = j;
        }
        rivers.push(River { reaches, order: order[last], area_km2: areas[last] as f64, joins: None });
    }
    // Ties go by position in the list, so the order is always the same.
    rivers.sort_by(|a, b| b.area_km2.total_cmp(&a.area_km2).then(a.reaches[0].cmp(&b.reaches[0])));
    let mut river_of = vec![None; areas.len()];
    for (k, r) in rivers.iter().enumerate() {
        r.reaches.iter().for_each(|&i| river_of[i] = Some(k));
    }
    for r in &mut rivers {
        r.joins = courses.next(r.reaches[r.reaches.len() - 1]).and_then(|j| river_of[j]);
    }
    rivers
}

/// Line width on the map, in SVG units. A map convention, not the river's real width: it grows
/// with the logarithm of the basin.
pub(super) fn stroke_width(area_km2: f64) -> f64 {
    0.5 + 0.5 * (area_km2 / 2.0e4).max(1.0).log10_det()
}

/// The colour of rivers and lakes' shores.
pub const WATER: [u8; 3] = [84, 128, 156];

/// The layer "Rivers", grouped by order with the smallest streams first, so that the big rivers
/// lie on top. Empty for a world without erosion.
pub fn river_layer(world: &World) -> MapLayer {
    let style = Style { fill: None, stroke: Some(WATER), stroke_width: 0.5, dash: None };
    let mut layer = MapLayer::new("Rivers", style, Vec::new());
    let Some(hydrology) = &world.hydrology else { return layer };
    let segments = &hydrology.rivers;
    let areas: Vec<f32> = segments.iter().map(|s| s.area_km2).collect();
    let courses = Courses::new(segments, &[]);
    let surface = crate::terrain_sampler(world);
    let radius_km = world.params.tectonics.radius_m / 1000.0;

    let rivers = trace(&courses, &areas);
    let ends: Vec<(DVec3, f64)> = rivers.iter().map(|r| (segments[r.reaches[r.reaches.len() - 1]].to, r.area_km2)).collect();
    let names = crate::alive::atlas::river_names(world, &ends);
    let name = |k: usize| names[k].clone().unwrap_or_else(|| format!("River {}", k + 1));
    for (k, river) in rivers.iter().enumerate() {
        // The line stops at the shore. (One that crosses a sea arm would continue behind it.)
        let mut lines: Vec<Vec<DVec3>> = Vec::new();
        let mut open = false;
        for &i in &river.reaches {
            let reach = courses.reach(i);
            for (t0, t1) in land_spans(&reach, &surface) {
                if !(open && t0 == 0.0) {
                    lines.push(vec![reach.at(t0)]);
                }
                let line = lines.last_mut().expect("just started");
                line.extend((1..STEPS).map(|s| s as f64 / STEPS as f64).filter(|&t| t > t0 && t < t1).map(|t| reach.at(t)));
                line.push(reach.at(t1));
                open = t1 == 1.0;
            }
        }
        for points in lines {
            let length_km: f64 = points.windows(2).map(|p| p[0].angle_between(p[1])).sum::<f64>() * radius_km;
            let mut f = Feature::new(name(k), Shape::Line { points, closed: false });
            f.group = format!("Order {}", river.order);
            f.stroke_width = Some(stroke_width(river.area_km2));
            f.props = vec![
                ("order".into(), json!(river.order)),
                ("basin_km2".into(), json!(river.area_km2.round())),
                ("length_km".into(), json!(length_km.round())),
                ("line_width".into(), json!((stroke_width(river.area_km2) * 100.0).round() / 100.0)),
            ];
            if let Some(j) = river.joins {
                f.props.push(("joins".into(), json!(name(j))));
            }
            layer.features.push(f);
        }
    }
    layer.features.sort_by_key(|f| f.props[0].1.as_u64()); // stable: keeps the size order
    layer
}

#[cfg(test)]
mod tests {
    use super::super::tests::eroded_world;
    use super::*;
    use rg_erosion::RiverSegment;

    #[test]
    fn a_small_network_has_the_right_rivers_and_orders() {
        // Two sources of three reaches meet, run on, and a longer third stream joins further down.
        let at = |x: f64, y: f64| crate::layers::dir(y / 100.0, x / 100.0);
        let seg = |a: (f64, f64), b: (f64, f64), area_km2| RiverSegment { from: at(a.0, a.1), to: at(b.0, b.1), area_km2 };
        let segments = [
            seg((0.0, 9.0), (0.0, 8.0), 10.0),
            seg((0.0, 8.0), (0.0, 7.0), 20.0),
            seg((0.0, 7.0), (0.0, 6.0), 30.0),
            seg((3.0, 9.0), (2.0, 8.0), 10.0),
            seg((2.0, 8.0), (1.0, 7.0), 15.0),
            seg((1.0, 7.0), (0.0, 6.0), 18.0),
            seg((0.0, 6.0), (0.0, 5.0), 50.0),
            seg((-3.0, 8.0), (-2.0, 7.0), 10.0),
            seg((-2.0, 7.0), (-1.0, 6.0), 15.0),
            seg((-1.0, 6.0), (0.0, 5.0), 18.0),
            seg((0.0, 5.0), (0.0, 4.0), 70.0),
        ];
        let areas: Vec<f32> = segments.iter().map(|s| s.area_km2).collect();
        let rivers = trace(&Courses::new(&segments, &[]), &areas);
        let found: Vec<(Vec<usize>, u32, Option<usize>)> = rivers.into_iter().map(|r| (r.reaches, r.order, r.joins)).collect();
        assert_eq!(found, [(vec![0, 1, 2, 6, 10], 2, None), (vec![3, 4, 5], 1, Some(0)), (vec![7, 8, 9], 1, Some(0))]);
    }

    #[test]
    fn rivers_connect_and_end_on_land_or_at_the_shore() {
        let world = eroded_world();
        let layer = river_layer(world);
        let surface = crate::terrain_sampler(world);
        let lines: Vec<(&Feature, &Vec<DVec3>)> = layer.features.iter().map(|f| if let Shape::Line { points, .. } = &f.shape { (f, points) } else { panic!() }).collect();
        assert!(lines.len() > 20);
        let (mut joined, mut to_sea) = (0, 0);
        for (f, points) in &lines {
            assert!(points.len() >= 2 && points.iter().all(|&p| surface.macro_height(p) > 0.0));
            let end = *points.last().unwrap();
            let joins = f.props.iter().find(|p| p.0 == "joins").and_then(|p| p.1.as_str());
            let at_shore = (0..8).any(|k| {
                let a = k as f64 / 8.0 * std::f64::consts::TAU;
                let side = end.any_orthonormal_vector();
                surface.macro_height((end + (side * a.cos_det() + end.cross(side) * a.sin_det()) * 2e-3).normalize()) <= 0.0
            });
            if at_shore {
                to_sea += 1;
            } else if let Some(name) = joins {
                let near = lines.iter().filter(|l| l.0.name == name).flat_map(|l| l.1).map(|p| p.distance(end)).fold(f64::MAX, f64::min);
                assert!(near < 1e-9, "{} misses {name} by {near}", f.name);
                joined += 1;
            }
        }
        println!("{} rivers: {joined} join another, {to_sea} reach the sea", lines.len());
        assert!(joined > 0 && to_sea > 0);
    }
}
