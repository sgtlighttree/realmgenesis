//! `layers::bake_rivers` must keep drawing exactly the same bytes: the lines of the near view
//! follow the same curves (`river_lines.rs`), and the far view is settled.
//!
//! The reference is a frozen copy of the function as it was before the curves moved out
//! (commit fda2114), rather than a stored hash, so the test holds on every platform's `sin`.

use rg_geo::DetMath;
use glam::DVec3;
use rg_erosion::RiverSegment;
use rg_pipeline::layers::{bake_rivers, dir, RIVER_FIELD_BIAS, RIVER_FIELD_SPAN};
use std::f64::consts::PI;

#[test]
fn the_field_is_byte_identical_to_the_frozen_one() {
    let rivers = network();
    for (w, h) in [(2048, 1024), (4096, 2048)] {
        let (new, old) = (bake_rivers(w, h, &rivers, &[]), frozen_bake_rivers(w, h, &rivers));
        assert!(old.iter().filter(|&&v| v < 128).count() > 10_000, "the network must cover something");
        let differing = new.iter().zip(&old).filter(|(a, b)| a != b).count();
        assert_eq!(differing, 0, "{w} x {h}");
    }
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

/// `bake_rivers` as of fda2114, unchanged. Don't "improve" this: it's the reference.
fn frozen_bake_rivers(w: u32, h: u32, rivers: &[RiverSegment]) -> Vec<u8> {
    use std::collections::HashMap;
    let mut img = vec![255u8; (w * h) as usize];
    let scale = w as f64 / 2048.0;
    let key = |d: DVec3| ((d.x * 1e6).round() as i64, (d.y * 1e6).round() as i64, (d.z * 1e6).round() as i64);
    let by_from: HashMap<_, usize> = rivers.iter().enumerate().map(|(i, s)| (key(s.from), i)).collect();
    let next: Vec<Option<usize>> = rivers.iter().map(|s| by_from.get(&key(s.to)).copied()).collect();
    // Per segment: how many drawn segments flow into it, and the biggest of them.
    let mut inflow = vec![0u32; rivers.len()];
    let mut donor: Vec<Option<usize>> = vec![None; rivers.len()];
    for (i, s) in rivers.iter().enumerate() {
        if let Some(j) = next[i] {
            inflow[j] += 1;
            if donor[j].is_none_or(|d| rivers[d].area_km2 < s.area_km2) {
                donor[j] = Some(i);
            }
        }
    }
    // Stubs: from a source, at most two hops before joining another river.
    let mut hidden = vec![false; rivers.len()];
    for i in (0..rivers.len()).filter(|&i| inflow[i] == 0) {
        let mut run = vec![i];
        let mut k = i;
        let mut joins = false;
        while let Some(j) = next[k] {
            if inflow[j] > 1 {
                joins = true;
                break;
            }
            run.push(j);
            k = j;
            if run.len() > 2 {
                break;
            }
        }
        if joins && run.len() <= 2 {
            for k in run {
                hidden[k] = true;
            }
        }
    }
    let to_px = |d: DVec3| -> (f64, f64) {
        let lat = d.z.clamp(-1.0, 1.0).asin_det();
        let lon = d.y.atan2_det(d.x);
        ((lon + PI) / (2.0 * PI) * w as f64, (PI / 2.0 - lat) / PI * h as f64)
    };
    // Size bonus in px of a 2048-wide image, from the drainage area: 0 at the threshold,
    // 0.5 from a hundred times that.
    let width_of = |area_km2: f64| (0.25 * (area_km2 / 2.0e4).max(1.0).log10_det()).min(0.5);
    // A value in −1..1 from a node's position (the same in every bake and resolution).
    let wander = |d: DVec3, salt: u64| -> f64 {
        let (x, y, z) = key(d);
        let mut v = (x as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (y as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F) ^ (z as u64).wrapping_mul(0x1656_67B1_9E37_79F9) ^ salt;
        v ^= v >> 31;
        v = v.wrapping_mul(0xD6E8_FEB8_6659_FD93);
        v ^= v >> 32;
        (v >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
    };
    // How far the field reaches from a centre line, texels.
    let reach = RIVER_FIELD_SPAN - RIVER_FIELD_BIAS;
    let mut line = |a: DVec3, b: DVec3, bonus: f64| {
        let (x0, y0) = to_px(a);
        let (mut x1, y1) = to_px(b);
        if (x1 - x0).abs() > w as f64 / 2.0 {
            x1 += if x1 < x0 { w as f64 } else { -(w as f64) };
        }
        let (minx, maxx) = (x0.min(x1) - reach - 1.0, x0.max(x1) + reach + 1.0);
        let (miny, maxy) = (y0.min(y1) - reach - 1.0, y0.max(y1) + reach + 1.0);
        let (dx, dy) = (x1 - x0, y1 - y0);
        let len2 = (dx * dx + dy * dy).max(1e-9);
        for py in (miny.floor() as i64)..=(maxy.ceil() as i64) {
            if py < 0 || py >= h as i64 {
                continue;
            }
            for px in (minx.floor() as i64)..=(maxx.ceil() as i64) {
                let (cx, cy) = (px as f64 + 0.5, py as f64 + 0.5);
                let t = (((cx - x0) * dx + (cy - y0) * dy) / len2).clamp(0.0, 1.0);
                let (qx, qy) = (x0 + dx * t - cx, y0 + dy * t - cy);
                let field = (qx * qx + qy * qy).sqrt() - bonus;
                if field >= reach {
                    continue;
                }
                let xi = px.rem_euclid(w as i64) as u32;
                let k = (py as u32 * w + xi) as usize;
                let a = ((field + RIVER_FIELD_BIAS) / RIVER_FIELD_SPAN * 255.0).round().clamp(0.0, 254.0);
                img[k] = img[k].min(a as u8);
            }
        }
    };
    const STEPS: usize = 8;
    for (i, s) in rivers.iter().enumerate() {
        if hidden[i] {
            continue;
        }
        let (p1, p2) = (s.from, s.to);
        // Neighbours along the main stem give the spline its direction at each end.
        let p0 = donor[i].filter(|&d| !hidden[d]).map_or(p1 - (p2 - p1), |d| rivers[d].from);
        let p3 = next[i].map_or(p2 + (p2 - p1), |j| rivers[j].to);
        let (w1, w2) = (width_of(s.area_km2 as f64), next[i].map_or(width_of(s.area_km2 as f64), |j| width_of(rivers[j].area_km2 as f64)));
        let chord = p2 - p1;
        let side = p1.cross(chord).normalize_or_zero() * chord.length();
        let (s1, s2) = (wander(p1, 1), wander(p1, 2));
        let at = |t: f64| -> DVec3 {
            let (t2, t3) = (t * t, t * t * t);
            let c = 0.5 * ((2.0 * p1) + (p2 - p0) * t + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * t2 + (3.0 * p1 - p0 - 3.0 * p2 + p3) * t3);
            // Sideways wander, zero (and flat) at both nodes so reaches join smoothly.
            let (sp, s2p) = ((PI * t).sin_det(), (2.0 * PI * t).sin_det());
            (c + side * (0.22 * s1 * sp * sp + 0.12 * s2 * s2p * sp)).normalize()
        };
        let mut prev = at(0.0);
        for k in 1..=STEPS {
            let t = k as f64 / STEPS as f64;
            let cur = at(t);
            let width = w1 + (w2 - w1) * (t - 0.5 / STEPS as f64);
            // The bonus must stay inside the field's bias.
            line(prev, cur, (width * scale).min(RIVER_FIELD_BIAS - 0.1));
            prev = cur;
        }
    }
    img
}
