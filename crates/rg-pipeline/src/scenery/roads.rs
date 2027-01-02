//! The roads between the towns as ribbons on the ground, and their bridges.

use super::land::Land;
use super::lines::{Way, WayKind};
use super::town::Built;
use crate::alive::rg_routes::{Crossing, CrossingKind};
use glam::DVec2;
use rg_geo::DetMath;
use rg_scenery::{Cover, Detail, Piece, Scene, kit::id};

/// A river that a road crosses gets the kind of the crossing that the world has for the two, if one is
/// at most so far away: the world laid its roads on a coarser map.
const SAME_CROSSING_M: f64 = 40_000.0;
/// Wider rivers have no bridge, whatever the world says: its own map may show the river further up.
const WIDEST_BRIDGE_M: f64 = 250.0;
/// One bridge model is so long and so wide.
const SPAN_M: f64 = 10.0;
const DECK_M: f64 = 5.2;
/// No tree stands closer to a road.
const VERGE_M: f64 = 3.0;
/// Its deck is so high above its foot.
const DECK_HIGH_M: f32 = 1.3;

/// Where a road as it is drawn meets a river as it is drawn.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bridge {
    /// Metres on the tile's frame.
    pub at: DVec2,
    /// Along the road, length 1.
    pub along: DVec2,
    /// From the middle to each end, which is on dry land.
    pub half_m: f64,
    pub kind: CrossingKind,
    pub road: WayKind,
}

pub(super) fn crossing(road: &Way, river: &Way) -> Option<(DVec2, DVec2, f64)> {
    let (p, d) = (road.stretch.a, road.stretch.b - road.stretch.a);
    let (q, e) = (river.stretch.a, river.stretch.b - river.stretch.a);
    let turn = d.perp_dot(e);
    if turn.abs() < 1e-9 {
        return None;
    }
    let (t, s) = ((q - p).perp_dot(e) / turn, (q - p).perp_dot(d) / turn);
    // Each end belongs to one stretch only.
    if !(0.0..1.0).contains(&t) || !(0.0..1.0).contains(&s) {
        return None;
    }
    let along = d.normalize();
    // At a slant the way over is longer.
    let slant = along.perp_dot(e.normalize()).abs().max(0.35);
    Some((p + d * t, along, river.stretch.half(s) / slant + 4.0))
}

/// `known`: sorted by road.
pub(super) fn bridges(land: &Land, known: &[Crossing]) -> Vec<Bridge> {
    let mut out = Vec::new();
    for road in &land.roads {
        // The world knows nothing of lanes.
        let known = if road.kind == WayKind::Lane { &[] } else { known };
        let of_road = &known[known.partition_point(|c| c.road < road.of)..known.partition_point(|c| c.road <= road.of)];
        for river in &land.rivers {
            let Some((at, along, mut half_m)) = crossing(road, river) else { continue };
            // Where the river bends, the other bank is further off.
            let wet = |half_m: f64| [-1.0, 1.0].iter().any(|e| land.to_river(at + along * (e * half_m)) < 1.0);
            while wet(half_m) && 2.0 * half_m < WIDEST_BRIDGE_M {
                half_m += 5.0;
            }
            let here = land.frame.dir(at);
            let far = |c: &Crossing| c.at.distance(here) * land.frame.radius_m;
            let nearest = of_road.iter().min_by(|a, b| far(a).total_cmp(&far(b))).filter(|c| far(c) < SAME_CROSSING_M);
            let kind = match nearest {
                _ if 2.0 * half_m >= WIDEST_BRIDGE_M => CrossingKind::Ferry,
                Some(c) => c.kind,
                None => CrossingKind::Bridge,
            };
            out.push(Bridge { at, along, half_m, kind, road: road.kind });
        }
    }
    out
}

fn color(kind: WayKind, desert: f32) -> [u8; 4] {
    let earth = match kind {
        WayKind::Main => [168.0, 150.0, 122.0],
        // Like the streets of the villages.
        WayKind::Lane => [176.0, 155.0, 118.0],
        _ => [150.0, 128.0, 98.0],
    };
    let mix = |k: usize| (earth[k] + ([204.0, 180.0, 140.0][k] - earth[k]) * desert) as u8;
    [mix(0), mix(1), mix(2), if kind == WayKind::Trail { 150 } else { 235 }]
}

/// The part of a polygon left of the line from `a` to `b`.
fn cut(polygon: &[DVec2], a: DVec2, b: DVec2, out: &mut Vec<DVec2>) {
    out.clear();
    let side = |p: DVec2| (b - a).perp_dot(p - a);
    for k in 0..polygon.len() {
        let (p, q) = (polygon[k], polygon[(k + 1) % polygon.len()]);
        let (sp, sq) = (side(p), side(q));
        if sp >= 0.0 {
            out.push(p);
        }
        if (sp >= 0.0) != (sq >= 0.0) {
            out.push(p + (q - p) * (sp / (sp - sq)));
        }
    }
}

/// A flat shape on the ground, as far as it is on the tile. Corners counter-clockwise, no dents.
pub(super) fn spread(land: &Land, shape: &[DVec2], above_m: f32, color: [u8; 4], covers: &mut Vec<Cover>) {
    let (mut now, mut next) = (shape.to_vec(), Vec::new());
    let side = |p: DVec2, k: usize| (land.corners[(k + 1) % 4] - land.corners[k]).perp_dot(p - land.corners[k]);
    if !(0..4).all(|k| shape.iter().all(|p| side(*p, k) >= 0.0)) {
        for k in 0..4 {
            cut(&now, land.corners[k], land.corners[(k + 1) % 4], &mut next);
            std::mem::swap(&mut now, &mut next);
            if now.len() < 3 {
                return;
            }
        }
    }
    let corner = |p: &DVec2| Cover { at: p.as_vec2().to_array(), ground_m: land.ground(land.uv(*p)), above_m, color };
    let corners: Vec<Cover> = now.iter().map(corner).collect();
    for k in 1..corners.len() - 1 {
        covers.extend([corners[0], corners[k], corners[k + 1]]);
    }
}

/// Inside a town its own streets go on.
pub(super) fn lay(land: &Land, towns: &[&Built], detail: Detail, scene: &mut Scene) {
    if land.is_all_water() {
        return;
    }
    let middle = land.climate((0.5, 0.5));
    let in_town = |p: DVec2| {
        let d = land.frame.dir(p);
        // (Far away the plane of a town has nothing to say.)
        towns.iter().any(|t| d.distance(t.town.frame.up) * land.frame.radius_m < t.town.reach_m && t.town.frame.at(d).abs().max_element() < t.edge_m)
    };
    // Trees and hedges were planted without knowing the roads.
    if !land.roads.is_empty() {
        scene.pieces.retain(|p| {
            let at = DVec2::new(p.at[0] as f64, p.at[1] as f64);
            !((id::FIR..=id::ROCK).contains(&p.model) || (id::FENCE..=id::HAYSTACK).contains(&p.model)) || land.to_road(at) >= VERGE_M || in_town(at)
        });
    }
    let step_m = if detail == Detail::Near { 20.0 } else { 80.0 };
    let reach = super::land::half_diagonal_m(land.tile, &land.frame);
    for road in &land.roads {
        let s = &road.stretch;
        if s.gap(DVec2::ZERO) > reach {
            continue;
        }
        let color = color(road.kind, middle.desert);
        let parts = (s.a.distance(s.b) / step_m).ceil().max(1.0) as u32;
        let at = |k: u32, left: f64| {
            let t = k as f64 / parts as f64;
            s.a.lerp(s.b, t) + s.side[0].lerp(s.side[1], t) * left
        };
        for k in 0..parts {
            let shape = [at(k, -1.0), at(k + 1, -1.0), at(k + 1, 1.0), at(k, 1.0)];
            let middle = 0.5 * (shape[0] + shape[2]);
            if (middle.length() > reach + step_m) || land.to_river(middle) < 0.0 || in_town(middle) {
                continue;
            }
            // Just outside the tile this asks the nearest place on it.
            let (u, v) = land.uv(middle);
            if land.is_wet((u.clamp(0.0, 1.0), v.clamp(0.0, 1.0))) {
                continue;
            }
            // Lanes end in the middle of a road, under it.
            let above_m = if road.kind == WayKind::Lane { 0.14 } else { 0.15 };
            spread(land, &shape, above_m, color, &mut scene.covers);
        }
    }
    for b in land.bridges.iter().filter(|b| b.kind == CrossingKind::Bridge && !in_town(b.at)) {
        let spans = (2.0 * b.half_m / SPAN_M).ceil();
        let long = 2.0 * b.half_m / (spans * SPAN_M);
        // Level, from the higher bank.
        let foot = [-1.0, 1.0].map(|e| land.ground_at(b.at + b.along * (e * b.half_m)));
        let ground_m = foot[0].max(foot[1]) - DECK_HIGH_M + 0.3;
        let wide = (b.road.width_m() / DECK_M).max(0.55) as f32;
        for k in 0..spans as u32 {
            let at = b.at + b.along * ((k as f64 + 0.5) / spans * 2.0 - 1.0) * b.half_m;
            if land.holds(at) {
                let turn = b.along.y.atan2_det(b.along.x) as f32;
                scene.pieces.push(Piece { at: at.as_vec2().to_array(), ground_m, turn, size: [long as f32, wide, 1.0], model: id::BRIDGE, tint: [170, 160, 146, 255] });
            }
        }
    }
}
