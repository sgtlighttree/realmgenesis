//! Fjords as areas of water: the lines of `fjords::fjord_lines` with their width.

use super::{Feature, MapLayer, Region, Shape, Style};
use crate::fjords::{fjord_lines, FjordPoint};
use crate::World;
use glam::DVec3;
use serde_json::json;

/// The layer "Fjords": every fjord and every side arm is an area of its own, so they can be
/// selected one by one. Goes above the land and the rivers.
pub fn fjord_layer(world: &World, sea: [u8; 3]) -> MapLayer {
    let mut layer = MapLayer::new("Fjords", Style { fill: Some(sea), ..Style::default() }, Vec::new());
    let Some(hydrology) = &world.hydrology else { return layer };
    let reaches = &hydrology.fjords;
    let radius_m = world.params.tectonics.radius_m;
    let lines = fjord_lines(hydrology, &crate::terrain_sampler(world), 3);
    let same = |a: DVec3, b: DVec3| (a - b).length_squared() < 1.0e-12;
    // The widest reach that flows into each one is the same fjord, the others are arms.
    let main = |i: usize| {
        let donors = (0..reaches.len()).filter(|&d| same(reaches[d].to, reaches[i].from));
        donors.reduce(|a, b| if reaches[b].width_m[0] > reaches[a].width_m[0] { b } else { a })
    };
    let goes_on: Vec<Option<usize>> = (0..reaches.len()).map(main).collect();
    let mut is_start = vec![true; reaches.len()];
    goes_on.iter().flatten().for_each(|&d| is_start[d] = false);
    for start in (0..reaches.len()).filter(|&i| is_start[i]) {
        // From the sea inland.
        let mut stem = vec![start];
        while let Some(up) = goes_on[stem[stem.len() - 1]] {
            stem.push(up);
        }
        let mut points: Vec<FjordPoint> = Vec::new();
        for &i in stem.iter().rev() {
            let line = &lines[i].1;
            points.extend(&line[if points.is_empty() { 1 } else { 2 }..line.len() - 1]);
        }
        let bank = |k: usize, side: f64| {
            let along = points[(k + 1).min(points.len() - 1)].dir - points[k.saturating_sub(1)].dir;
            let right = along.cross(points[k].dir).normalize_or_zero();
            (points[k].dir + right * (side * points[k].half_m / radius_m)).normalize()
        };
        // Down the right bank and back up the left one: the water is on the left.
        let ring: Vec<DVec3> = (0..points.len()).map(|k| bank(k, 1.0)).chain((0..points.len()).rev().map(|k| bank(k, -1.0))).collect();
        let length_km = points.windows(2).map(|p| (p[0].dir - p[1].dir).length()).sum::<f64>() * radius_m / 1000.0;
        let most = |f: &dyn Fn(usize) -> f32| stem.iter().map(|&i| f(i)).fold(0.0, f32::max);
        let mut f = Feature::new(format!("Fjord {}", layer.features.len() + 1), Shape::Area(Region { rings: vec![ring] }));
        f.props = vec![
            ("length_km".into(), json!(length_km.round())),
            ("width_m".into(), json!(most(&|i| reaches[i].width_m[1]).round())),
            ("depth_m".into(), json!(most(&|i| reaches[i].depth_m[1]).round())),
        ];
        layer.features.push(f);
    }
    layer
}

#[cfg(test)]
mod tests {
    use super::super::tests::eroded_world;
    use super::*;
    use rg_erosion::fjords::FjordReach;

    /// A fjord in the lowest two reaches of a river, with an arm.
    fn with_a_fjord() -> World {
        let mut world = eroded_world().clone();
        let surface = crate::terrain_sampler(&world);
        let hy = world.hydrology.as_mut().unwrap();
        let from = |to: DVec3| hy.rivers.iter().filter(move |r| r.to == to);
        let mouth = hy.rivers.iter().find(|r| surface.macro_height(r.to) <= 0.0 && from(r.from).count() == 2).expect("a river with two arms");
        let reach = |r: &rg_erosion::RiverSegment, w: f32| FjordReach { from: r.from, to: r.to, width_m: [w, w + 500.0], depth_m: [400.0, 500.0] };
        let mut fjords = vec![reach(mouth, 3000.0)];
        fjords.extend(from(mouth.from).zip([2500.0, 1000.0]).map(|(r, w)| reach(r, w)));
        hy.fjords = fjords;
        world
    }

    #[test]
    fn a_fjord_and_its_arm_are_two_areas() {
        let world = with_a_fjord();
        let layer = fjord_layer(&world, [0; 3]);
        assert_eq!(layer.features.len(), 2);
        for f in &layer.features {
            let Shape::Area(r) = &f.shape else { panic!("fjords are areas") };
            // Counter-clockwise: the water is on the left.
            let ring = &r.rings[0];
            let middle: DVec3 = ring.iter().sum::<DVec3>().normalize();
            let turn: DVec3 = (0..ring.len()).map(|k| (ring[k] - middle).cross(ring[(k + 1) % ring.len()] - middle)).sum();
            assert!(turn.dot(middle) > 0.0);
        }
        assert_eq!(layer.features[0].props[1].1, 3500.0);
    }

    #[test]
    fn fjords_are_in_the_file() {
        let world = with_a_fjord();
        let mut bytes = Vec::new();
        crate::file::to_file(&world).write_to(&mut bytes).unwrap();
        let read = crate::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).unwrap()).unwrap();
        let (a, b) = (&world.hydrology.unwrap().fjords, &read.hydrology.unwrap().fjords);
        assert_eq!(a.len(), b.len());
        assert!(a.iter().zip(b).all(|(a, b)| a.width_m == b.width_m && a.depth_m == b.depth_m && (a.from - b.from).length() < 1e-6 && (a.to - b.to).length() < 1e-6));
    }
}
