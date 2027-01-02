//! Fields in strips around the town, with hedges, trees and farms between them.

use super::build::Works;
use super::plan::Plot;
use super::{Kept, Style};
use crate::kit::id;
use crate::land::{soft, vary, Climate, Dice};
use glam::DVec2;
use rg_geo::DetMath;
use std::f64::consts::{FRAC_PI_2, TAU};

/// Fields are patches about this wide, each ploughed its own way.
const PATCH: f64 = 165.0;

/// The part of a polygon on one side of a line (where `n · p <= d`).
fn cut(poly: &[DVec2], n: DVec2, d: f64) -> Vec<DVec2> {
    let mut out = Vec::new();
    for k in 0..poly.len() {
        let (a, b) = (poly[k], poly[(k + 1) % poly.len()]);
        let (sa, sb) = (n.dot(a) - d, n.dot(b) - d);
        if sa <= 0.0 {
            out.push(a);
        }
        if sa * sb < 0.0 {
            out.push(a.lerp(b, sa / (sa - sb)));
        }
    }
    out
}

fn area(poly: &[DVec2]) -> f64 {
    (1..poly.len().saturating_sub(1)).map(|k| (poly[k] - poly[0]).perp_dot(poly[k + 1] - poly[0]) * 0.5).sum()
}

/// Lays them out and returns what belongs to the town (cells of its raster).
pub(super) fn lay(w: &mut Works) -> Kept {
    let belt = w.belt;
    let mut kept: Vec<bool> = (0..w.close.len()).map(|k| w.close[k] > 0.0 && !w.ground.water[k]).collect();
    let ways = w.road_ways();
    for line in &ways {
        for &p in line {
            keep(w, &mut kept, p);
        }
    }
    let seed = w.site.seed as u32;
    let dry = matches!(w.land.climate(w.frame.up), Climate::Desert | Climate::Savanna | Climate::DrySummer);
    let bare = matches!(w.land.climate(w.frame.up), Climate::Desert | Climate::Bare);
    let crops: &[[u8; 3]] = if dry {
        &[[206, 182, 110], [190, 166, 102], [150, 150, 88], [172, 138, 98], [132, 140, 78], [214, 194, 128]]
    } else {
        &[[196, 180, 108], [178, 172, 98], [126, 146, 76], [142, 156, 82], [146, 122, 88], [110, 136, 70], [206, 190, 122], [132, 150, 80]]
    };
    let mut dice = Dice::new(w.site.seed, 0xf1e1d);
    let n = (w.ground.half / PATCH) as i32 + 1;
    let seat = |x: i32, y: i32| {
        let mut d = Dice::new(w.site.seed ^ 0xfa53, (x * 4099 + y) as u32);
        (DVec2::new(x as f64, y as f64) + DVec2::new(d.between(-0.38, 0.38), d.between(-0.38, 0.38))) * PATCH
    };
    let seats: Vec<(i32, i32)> = (-n..=n).flat_map(|y| (-n..=n).map(move |x| (x, y))).collect();
    let polys: Vec<(DVec2, Vec<DVec2>)> = seats
        .iter()
        .map(|&(x, y)| {
            let me = seat(x, y);
            let b = PATCH * 1.5;
            let mut poly = vec![me + DVec2::new(-b, -b), me + DVec2::new(b, -b), me + DVec2::new(b, b), me + DVec2::new(-b, b)];
            for (dx, dy) in (-2..=2).flat_map(|a| (-2..=2).map(move |b| (a, b))).filter(|d| *d != (0, 0)) {
                let o = seat(x + dx, y + dy);
                let to = (o - me).normalize();
                // A way of a few metres stays free between two patches.
                poly = cut(&poly, to, to.dot(me.midpoint(o)) - 2.2);
            }
            (me, poly)
        })
        .collect();
    for (me, poly) in polys {
        let c = w.closeness(me);
        let out = -c.min(0.0) * w.radius;
        // Ragged at the outer edge; more woods, fewer fields.
        let wild = w.land.woods(w.frame.dir(me)) as f64;
        if c > 0.1 || out > belt * (0.8 - 0.35 * wild + 0.45 * soft(me, 420.0, seed)) || (bare && out > 0.3 * belt) || poly.len() < 3 {
            continue;
        }
        if dice.chance(0.1) {
            continue; // A common, left to itself.
        }
        // Ploughed across the slope, else towards the town with a turn of its own.
        let e = 30.0;
        let down = DVec2::new(w.ground.height(me + DVec2::X * e) - w.ground.height(me - DVec2::X * e), w.ground.height(me + DVec2::Y * e) - w.ground.height(me - DVec2::Y * e));
        let way = if down.length() > 4.0 { down.perp().normalize() } else { me.normalize_or(DVec2::X) };
        let (s, co) = (dice.between(-0.5, 0.5) + if dice.chance(0.5) { FRAC_PI_2 } else { 0.0 }).sin_cos_det();
        let way = if down.length() > 4.0 { way } else { DVec2::new(co, s).rotate(way) };
        let (lo, hi) = poly.iter().fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p.dot(way.perp())), h.max(p.dot(way.perp()))));
        let mut at = lo;
        let mut laid = false;
        while at < hi {
            let wide = dice.between(13.0, 30.0);
            let base = dice.pick(crops);
            let color = vary(base, 0.07, &mut dice);
            let strip = cut(&cut(&poly, way.perp(), at + wide - 0.7), -way.perp(), -at);
            at += wide;
            if strip.len() < 3 {
                continue;
            }
            // In pieces that follow the ground and leave out what can't be ploughed.
            let (a, b) = strip.iter().fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p.dot(way)), h.max(p.dot(way))));
            let parts = ((b - a) / 24.0).ceil();
            let mut last = false;
            for k in 0..parts as usize {
                let (from, to) = (a + (b - a) * k as f64 / parts, a + (b - a) * (k + 1) as f64 / parts);
                let piece = cut(&cut(&strip, way, to), -way, -from);
                if piece.len() < 3 || area(&piece) < 12.0 {
                    continue;
                }
                let middle = piece.iter().sum::<DVec2>() / piece.len() as f64;
                let good = piece.iter().chain([&middle]).all(|p| {
                    p.abs().max_element() < w.ground.half - 10.0 && w.closeness(*p) < 0.02 && !w.ground.wet(*p) && !w.land.water(w.frame.dir(*p))
                }) && w.ground.slope(middle) < 0.2
                    && w.taken.no_plot(&Plot { at: middle, x: way, half: DVec2::new(12.0, 0.45 * wide) });
                last = good;
                if good {
                    laid = true;
                    for i in 1..piece.len() - 1 {
                        w.lie([piece[0], piece[i], piece[i + 1]], 0.1, [color; 3], true);
                    }
                    // Every cell of the raster under the piece.
                    let step = w.ground.cell * 0.9;
                    let (along, across) = ((to - from) * 0.5, wide * 0.5);
                    let (m, n) = ((along / step).ceil() as i32, (across / step).ceil() as i32);
                    for (x, y) in (-n..=n).flat_map(|y| (-m..=m).map(move |x| (x, y))) {
                        keep(w, &mut kept, middle + way * along * x as f64 / m as f64 + way.perp() * across * y as f64 / n as f64);
                    }
                }
            }
            if last && dry && dice.chance(0.3) {
                let p = way * (b - 5.0) + way.perp() * (at - 0.5 * wide);
                if !w.near_road(p, 9.0) {
                    w.tree(p, 0.8);
                }
            }
        }
        if !laid {
            continue;
        }
        edges(w, &poly, &mut dice, dry);
        if dice.chance(0.3) && out > 40.0 {
            farm(w, poly[0], &mut dice);
        }
    }
    Kept { cells: kept, ways }
}

fn keep(w: &Works, kept: &mut [bool], p: DVec2) {
    let c = w.ground.cell * 0.6;
    for d in [DVec2::ZERO, DVec2::new(c, 0.0), DVec2::new(-c, 0.0), DVec2::new(0.0, c), DVec2::new(0.0, -c)] {
        if let Some(k) = w.ground.cell_of(p + d) {
            kept[k] = true;
        }
    }
}

/// Hedges or rows of trees along some sides of a patch.
fn edges(w: &mut Works, poly: &[DVec2], dice: &mut Dice, dry: bool) {
    for k in 0..poly.len() {
        let (a, b) = (poly[k], poly[(k + 1) % poly.len()]);
        let long = a.distance(b);
        let what = dice.roll();
        if long < 24.0 || what > 0.55 {
            continue;
        }
        let along = (b - a) / long;
        let hedge = what < 0.3 && !dry;
        let step = if hedge { 9.0 } else { 15.0 };
        let mut s = 0.5 * step + 2.0;
        while s < long - 0.5 * step {
            let p = a + along * s;
            s += step;
            let free = w.taken.open(p, 7.0) && !w.ground.wet(p) && w.closeness(p) < 0.0 && w.ground.slope(p) < 0.25 && p.abs().max_element() < w.ground.half - 12.0;
            if !free || dice.chance(0.12) {
                continue;
            }
            if hedge {
                let tint = vary([96, 124, 64], 0.08, dice);
                w.put(id::HEDGE, p, along.y.atan2_det(along.x), [step, 1.0, 1.0], tint);
                if dice.chance(0.14) {
                    w.tree(p + along * 2.0, 0.85);
                }
            } else {
                w.tree(p + along * dice.between(-3.0, 3.0), 0.85);
            }
        }
    }
}

fn farm(w: &mut Works, p: DVec2, dice: &mut Dice) {
    let turn = dice.between(0.0, TAU);
    let (s, c) = turn.sin_cos_det();
    let x = DVec2::new(c, s);
    let (home, barn) = match w.site.style {
        Style::Flat => (id::FLAT_HOUSE, id::GRANARY),
        Style::Huts => (id::ROUND_HUT, id::GRANARY),
        Style::Longhouses => (id::LONGHOUSE, id::BARN),
        Style::TreeCity => (id::TRUNK_HOUSE, id::BARN),
        Style::Modern => (id::BUNGALOW, id::BARN),
        Style::Future => (id::POD_HOUSE, id::GRANARY),
        _ => (id::HOUSE_L, id::BARN),
    };
    if w.closeness(p) > -0.05 || !w.build(home, p, turn, 1.0, 4.0) {
        return;
    }
    w.build(barn, p - x.perp() * 17.0 + x * 5.0, turn + FRAC_PI_2, 1.0, 1.0);
    w.build(barn, p - x.perp() * 15.0 - x * 13.0, turn, 0.8, 1.0);
    for k in 0..4 {
        let q = p + x * (12.0 + 4.5 * k as f64) - x.perp() * 6.0;
        if w.taken.open(q, 2.5) && !w.ground.wet(q) {
            w.put(id::HAYSTACK, q, 0.7 * k as f64, [1.0; 3], [255; 4]);
        }
    }
    for k in 0..5 {
        let q = p + x * (dice.between(-18.0, 18.0)) + x.perp() * (9.0 + 3.0 * (k % 3) as f64);
        if w.taken.open(q, 3.0) && !w.ground.wet(q) {
            w.tree(q, 0.9);
        }
    }
}
