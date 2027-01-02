//! Fjords as areas of water: the lines of `fjords::fjord_lines` with their width.

use super::{Feature, MapLayer, Region, Shape, Style};
use crate::fjords::{fjord_lines, whole, FjordPoint};
use crate::World;
use glam::DVec3;
use i_overlay::core::{fill_rule::FillRule, overlay::{IntOverlayOptions, Overlay}, overlay_rule::OverlayRule};
use i_overlay::i_float::int::point::IntPoint;
use serde_json::json;

/// The layer "Fjords": every fjord and every side arm is an area of its own, so they can be
/// selected one by one. Goes above the land and the rivers.
pub fn fjord_layer(world: &World, sea: [u8; 3]) -> MapLayer {
    let mut layer = MapLayer::new("Fjords", Style { fill: Some(sea), ..Style::default() }, Vec::new());
    let Some(hydrology) = &world.hydrology else { return layer };
    let reaches = &hydrology.fjords;
    let radius_m = world.params.tectonics.radius_m;
    let lines = fjord_lines(hydrology, &crate::terrain_sampler(world), 3);
    let names = crate::alive::atlas::fjord_names(world);
    for fjord in whole(reaches) {
        let stem = &fjord.reaches;
        let mut points: Vec<FjordPoint> = Vec::new();
        for &i in stem.iter().rev() {
            let line = &lines[i].1;
            points.extend(&line[if points.is_empty() { 1 } else { 2 }..line.len() - 1]);
        }
        let length_km = points.windows(2).map(|p| (p[0].dir - p[1].dir).length()).sum::<f64>() * radius_m / 1000.0;
        let most = |f: &dyn Fn(usize) -> f32| stem.iter().map(|&i| f(i)).fold(0.0, f32::max);
        let name = names.iter().find(|n| (n.0 - reaches[stem[0]].to).length() < 1.0e-6).map(|n| n.1.clone());
        let mut f = Feature::new(name.unwrap_or_else(|| format!("Fjord {}", layer.features.len() + 1)), Shape::Area(untangled(&banks(&points, radius_m), radius_m)));
        f.props = vec![
            ("length_km".into(), json!(length_km.round())),
            ("width_m".into(), json!(most(&|i| reaches[i].width_m[1]).round())),
            ("depth_m".into(), json!(most(&|i| reaches[i].depth_m[1]).round())),
        ];
        layer.features.push(f);
    }
    layer
}

/// The fjords as areas in the colour of the sea on `layer`, without those that close-ups have
/// themselves: for on top of the ground.
pub(crate) fn fjords_over(world: &World, layer: crate::layers::Layer) -> MapLayer {
    let mut out = MapLayer::new("Fjords", Style::default(), Vec::new());
    let Some(hydrology) = &world.hydrology else { return out };
    let radius_m = world.params.tectonics.radius_m;
    let lines = crate::close_up::without_own_fjords(world, fjord_lines(hydrology, &crate::terrain_sampler(world), 3));
    let colours = crate::fjords::colours(world, layer, &lines);
    for (k, (_, line)) in lines.iter().enumerate() {
        // The first and last point are guides.
        let mut f = Feature::new(String::new(), Shape::Area(untangled(&banks(&line[1..line.len() - 1], radius_m), radius_m)));
        f.fill = Some(colours.as_ref().map_or(super::rivers::WATER, |c| c[k]));
        out.features.push(f);
    }
    out
}

/// Down the right bank and back up the left one: the water is on the left.
fn banks(points: &[FjordPoint], radius_m: f64) -> Vec<DVec3> {
    let bank = |k: usize, side: f64| {
        let along = points[(k + 1).min(points.len() - 1)].dir - points[k.saturating_sub(1)].dir;
        let right = along.cross(points[k].dir).normalize_or_zero();
        (points[k].dir + right * (side * points[k].half_m / radius_m)).normalize()
    };
    (0..points.len()).map(|k| bank(k, 1.0)).chain((0..points.len()).rev().map(|k| bank(k, -1.0))).collect()
}

/// In a bend tighter than the fjord is wide, its inner bank crosses itself. The water is all that
/// the banks go around.
fn untangled(ring: &[DVec3], radius_m: f64) -> Region {
    let middle = ring.iter().sum::<DVec3>().normalize();
    let (x, y) = middle.any_orthonormal_pair();
    // On the plane that touches the planet there, in metres.
    let flat = |d: &DVec3| {
        let p = *d * (radius_m / d.dot(middle));
        IntPoint::new(p.dot(x).round() as i32, p.dot(y).round() as i32)
    };
    let round = |p: IntPoint<i32>| (middle * radius_m + x * p.x as f64 + y * p.y as f64).normalize();
    let contour: Vec<IntPoint<i32>> = ring.iter().map(flat).collect();
    let shapes = Overlay::from_subj_and_clip_custom(&[contour], &[] as &[Vec<IntPoint<i32>>], IntOverlayOptions::ogc(), Default::default()).overlay(OverlayRule::Subject, FillRule::NonZero);
    Region { rings: shapes.into_iter().flatten().map(|r| r.into_iter().map(round).collect()).collect() }
}

#[cfg(test)]
mod tests {
    use super::super::tests::eroded_world;
    use super::*;
    use rg_erosion::fjords::FjordReach;
    use rg_geo::DetMath;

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
    fn a_tight_bend_leaves_no_hole() {
        // 30 km that turn by 90 degrees in a bend of 1 km, 6 km wide.
        let r = 6.371e6;
        let at = |x: f64, y: f64| FjordPoint { dir: DVec3::new(x * 1e3 / r, y * 1e3 / r, 1.0).normalize(), height_m: 0.0, half_m: 3000.0, depth_m: 300.0, fades: false };
        let mut points: Vec<FjordPoint> = (0..15).map(|k| at(k as f64, 0.0)).collect();
        points.extend((0..=6).map(|k| (k as f64 * 15.0).to_radians()).map(|a| at(15.0 + a.sin_det(), 1.0 - a.cos_det())));
        points.extend((2..16).map(|k| at(16.0, k as f64)));
        let region = untangled(&banks(&points, r), r);
        assert_eq!(region.rings.len(), 1, "no hole and no second piece");
        assert!(points[1..points.len() - 1].iter().all(|p| region.contains(p.dir)));
        assert!(region.contains(at(14.0, 2.0).dir) && !region.contains(at(10.0, 5.0).dir));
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
