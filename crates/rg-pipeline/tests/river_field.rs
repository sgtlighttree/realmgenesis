//! The curves rivers are drawn along (`river_lines::Courses`) and the picture of them for the far view
//! (`layers::bake_rivers`).
//!
//! Until s08 this compared the picture byte by byte with a frozen copy of the function. The curves have
//! changed since, on purpose: they followed the grid's stairs.

use rg_geo::DetMath;
use glam::DVec3;
use rg_erosion::RiverSegment;
use rg_pipeline::layers::{bake_rivers, dir, RIVER_FIELD_BIAS, RIVER_FIELD_SPAN};
use rg_pipeline::river_lines::{Courses, STEPS};
use std::f64::consts::PI;

const KM: f64 = 1.0 / 6371.0;

/// Every curve is in the picture, no further from a river than half a texel's diagonal.
#[test]
fn the_picture_shows_every_curve() {
    let rivers = network();
    let courses = Courses::new(&rivers, &[]);
    for (w, h) in [(2048u32, 1024u32), (4096, 2048)] {
        let img = bake_rivers(w, h, &rivers, &[]);
        assert!(img.iter().filter(|&&v| v < 128).count() > 10_000, "the network must cover something");
        for i in courses.drawn() {
            let reach = courses.reach(i);
            for k in 0..=STEPS {
                let d = reach.at(k as f64 / STEPS as f64);
                let x = (d.y.atan2_det(d.x) + PI) / (2.0 * PI) * w as f64;
                let y = (PI / 2.0 - d.z.clamp(-1.0, 1.0).asin_det()) / PI * h as f64;
                let texel = img[((y as u32).min(h - 1) * w + (x as u32) % w) as usize];
                let off = texel as f64 / 255.0 * RIVER_FIELD_SPAN - RIVER_FIELD_BIAS;
                assert!(off < 0.72, "{off} texels at segment {i}, {w} x {h}");
            }
        }
    }
}

/// Reaches stay joined, mouths stay where they are, and no river goes far from its cells.
#[test]
fn rivers_stay_joined_and_near_their_cells() {
    let rivers = network();
    let courses = Courses::new(&rivers, &[]);
    for (i, river) in rivers.iter().enumerate() {
        let (from, to) = (courses.reach(i).at(0.0), courses.reach(i).at(1.0));
        assert!(from.distance(river.from) < 18.1 * KM, "{} km away", from.distance(river.from) / KM);
        match courses.next(i) {
            Some(j) => assert!(to.distance(courses.reach(j).at(0.0)) < 1e-9),
            None => assert!(to.distance(river.to) < 1e-9, "a mouth has moved"),
        }
    }
}

/// On the grid, a river to the north-east climbs in stairs: east, north, east, north.
#[test]
fn stairs_are_not_drawn() {
    let node = |k: usize| dir(k.div_ceil(2) as f64 * 10.0 * KM, (k / 2) as f64 * 10.0 * KM);
    let rivers: Vec<RiverSegment> = (0..40).map(|k| RiverSegment { from: node(k), to: node(k + 1), area_km2: 1e5 }).collect();
    let courses = Courses::new(&rivers, &[]);
    // How it runs from one node to the next. The ends have to meet their places.
    let runs: Vec<DVec3> = (8..32).map(|i| (courses.reach(i).at(1.0) - courses.reach(i).at(0.0)).normalize()).collect();
    let sharpest = runs.windows(2).map(|r| r[0].angle_between(r[1]).to_degrees()).fold(0.0, f64::max);
    assert!(sharpest < 45.0, "a corner of {sharpest}°");
}

/// A made-up network: 60 trunks all over the globe (across the antimeridian and near the
/// poles too), each with tributaries of 1–5 hops, so there are stubs, confluences and sizes
/// from the threshold to far above it.
fn network() -> Vec<RiverSegment> {
    // A small repeatable random stream in 0..1.
    let mut state = 12345u64;
    let mut rnd = move || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (state >> 40) as f64 / (1u64 << 24) as f64
    };
    let mut out = Vec::new();
    // Walk `n` hops of about 0.3° from (lat, lon) and return the nodes.
    let mut course = |lat: f64, lon: f64, n: usize| {
        let heading = rnd() * 2.0 * PI;
        let (mut lat, mut lon) = (lat, lon);
        let mut nodes = vec![dir(lat.to_radians(), lon.to_radians())];
        for _ in 0..n {
            let a = heading + (rnd() - 0.5) * 1.5;
            lat += 0.3 * a.sin_det();
            lon += 0.3 * a.cos_det() / lat.to_radians().cos_det();
            nodes.push(dir(lat.to_radians(), lon.to_radians()));
        }
        nodes
    };
    for t in 0..60usize {
        let (lat, lon) = (-85.0 + 170.0 * t as f64 / 59.0, 180.0 + 47.0 * t as f64);
        let trunk = course(lat, lon, 30);
        for k in 0..30 {
            let area_km2 = 2.1e4 * (1.0 + k as f32).powf_det(1.0 + t as f32 / 40.0);
            out.push(RiverSegment { from: trunk[k], to: trunk[k + 1], area_km2 });
            if k % 4 == 3 {
                // Reversed, so it flows into the trunk's node.
                let p = trunk[k];
                let mut side = course(p.z.asin_det().to_degrees(), p.y.atan2_det(p.x).to_degrees(), 1 + (k + t) % 5);
                side[0] = p;
                side.reverse();
                for (m, w) in side.windows(2).enumerate() {
                    out.push(RiverSegment { from: w[0], to: w[1], area_km2: 2.0e4 + 900.0 * m as f32 });
                }
            }
        }
    }
    out
}
