//! Rivers that wind. Water is fastest at the outside of a bend and a little below it, so the bank
//! wears there: bends grow, move down the valley, and where two of them meet the river breaks
//! through and leaves the loop behind as an oxbow lake. The rule is the one of Howard & Knutson
//! (1984): how fast a bank moves follows from the bend there and those upstream of it.
//!
//! Worked out from the committed rivers each time, like the rest of how they are drawn.

use rg_geo::DetMath;
use rg_tectonics::util::smoothstep;

/// Rounds, and how far a bank moves in one of them, in widths of the river for a bend as sharp as its width.
const ROUNDS: usize = 350;
const SPEED: f64 = 0.36;
/// The softest banks there are: rivers get up to about four times as long as the straight way.
pub(crate) const MOST_FREE: f64 = 0.85;
/// The bend itself holds the bank back, those upstream push it on (Ω and Γ), and they are felt
/// this far down, in widths.
const OWN: f64 = -1.0;
const UPSTREAM: f64 = 2.5;
const FELT: f64 = 2.6;
/// Farthest a bank moves in a round, in widths.
const FARTHEST: f64 = 0.22;
/// Points along the river are this far apart, in widths: at least and at most.
const APART: (f64, f64) = (0.6, 1.4);
/// The river breaks through where two of its parts are nearer than this, in widths, and more than
/// `LOOP` widths apart along it.
const NECK: f64 = 1.15;
const LOOP: f64 = 5.0;
/// Looked for every so many rounds.
const LOOK: usize = 4;
/// Oxbows from earlier rounds than this many before the end have silted up.
const SILTED: usize = 130;

pub(crate) type Place = (f64, f64);

/// A river from up to down. All in samples.
pub(crate) struct Course {
    pub at: Vec<Place>,
    pub width: Vec<f64>,
    /// How easily its banks give way, 0..1.
    pub free: Vec<f64>,
}

#[derive(Clone)]
pub(crate) struct Oxbow {
    pub line: Vec<Place>,
    /// Which point of the course it lay at.
    pub from: usize,
    /// 0: just cut off, 1: nearly silted up.
    pub age: f64,
}

/// A point of the river, and where on the course it was: 3.5 is halfway from point 3 to point 4.
#[derive(Clone, Copy)]
struct Point {
    at: Place,
    s: f64,
}

/// The river after its bends have grown, each point with its place on the course, and its oxbows.
/// Both ends stay. `room(s, place)`: 0..1, whether the bank can move there.
pub(crate) fn wind(c: &Course, room: &dyn Fn(f64, Place) -> f64) -> (Vec<(f64, Place)>, Vec<Oxbow>) {
    let read = |v: &[f64], s: f64| {
        let i = (s as usize).min(v.len() - 2);
        v[i] + (v[i + 1] - v[i]) * (s - i as f64)
    };
    let mut river: Vec<Point> = c.at.iter().enumerate().map(|(i, &at)| Point { at, s: i as f64 }).collect();
    let mut oxbows: Vec<(usize, Oxbow)> = Vec::new();
    for round in 0..ROUNDS {
        river = spaced(&river, &|s| read(&c.width, s));
        river = moved(&river, &|s| (read(&c.width, s), read(&c.free, s)), room);
        if round % LOOK == LOOK - 1 {
            for (line, s) in break_through(&mut river, &|s| read(&c.width, s)) {
                oxbows.push((round, Oxbow { line, from: s as usize, age: 0.0 }));
            }
        }
    }
    // The newest first: where one lies across an older one, the older one is gone.
    let mut left: Vec<Oxbow> = Vec::new();
    for (round, o) in oxbows.into_iter().rev().take_while(|o| o.0 + SILTED > ROUNDS) {
        let wide = c.width[o.from];
        // Where the river has come back since, nothing is left.
        // Its two arms silt up first, where they lie close together.
        let n = o.line.len();
        let open = (0..n / 2).find(|&k| apart(o.line[k], o.line[n - 1 - k]) > 2.2 * wide).unwrap_or(n / 2);
        let newer: Vec<Place> = left.iter().filter(|l| l.from.abs_diff(o.from) < 60).flat_map(|l| l.line.iter().copied()).collect();
        let clear = |p: &Place| river.iter().filter(|r| (r.at.0 - p.0).abs() < 2.0 * wide).all(|r| apart(r.at, *p) > 1.3 * wide) && newer.iter().all(|q| apart(*q, *p) > 1.3 * wide);
        let age = (ROUNDS - round) as f64 / SILTED as f64;
        let mut part: Vec<Place> = Vec::new();
        for p in o.line[open..n - open].iter().map(|p| Some(*p).filter(clear)).chain([None]) {
            match p {
                Some(p) => part.push(p),
                None => {
                    let line = std::mem::take(&mut part);
                    if line.windows(2).map(|w| apart(w[0], w[1])).sum::<f64>() > 4.0 * wide {
                        left.push(Oxbow { line, from: o.from, age });
                    }
                }
            }
        }
    }
    (river.iter().map(|p| (p.s, p.at)).collect(), left)
}

fn apart(a: Place, b: Place) -> f64 {
    (a.0 - b.0).hypot_det(a.1 - b.1)
}

/// The same line with its points as far apart as [`APART`] says.
fn spaced(river: &[Point], width: &dyn Fn(f64) -> f64) -> Vec<Point> {
    let mut out: Vec<Point> = Vec::with_capacity(river.len() + 16);
    out.push(river[0]);
    let last = river.len() - 1;
    for i in 1..=last {
        let (a, b) = (out[out.len() - 1], river[i]);
        let (far, wide) = (apart(a.at, b.at), width(b.s));
        if far < APART.0 * wide && i < last {
            continue;
        }
        let parts = (far / (APART.1 * wide)).ceil().max(1.0) as usize;
        // On a curve through the points beside them, or every new point would be a flat place.
        let (before, after) = (out[out.len().saturating_sub(2)].at, river[(i + 1).min(last)].at);
        for k in 1..parts {
            let t = k as f64 / parts as f64;
            let curve = |o: f64, p: f64, q: f64, r: f64| p + 0.5 * t * (q - o + t * (2.0 * o - 5.0 * p + 4.0 * q - r + t * (3.0 * (p - q) + r - o)));
            let at = if parts > 3 { (a.at.0 + (b.at.0 - a.at.0) * t, a.at.1 + (b.at.1 - a.at.1) * t) } else { (curve(before.0, a.at.0, b.at.0, after.0), curve(before.1, a.at.1, b.at.1, after.1)) };
            out.push(Point { at, s: a.s + (b.s - a.s) * t });
        }
        out.push(b);
    }
    out
}

/// One round. `bank(s)`: width and how easily it gives way.
fn moved(river: &[Point], bank: &dyn Fn(f64) -> (f64, f64), room: &dyn Fn(f64, Place) -> f64) -> Vec<Point> {
    let n = river.len();
    let mut out = river.to_vec();
    // What is felt of the bends upstream, and how much river that is.
    let (mut felt, mut of) = (0.0, 0.0);
    for i in 1..n - 1 {
        let (a, b, c) = (river[i - 1].at, river[i].at, river[i + 1].at);
        let ((ux, uy), (vx, vy)) = ((b.0 - a.0, b.1 - a.1), (c.0 - b.0, c.1 - b.1));
        let (u, v) = (ux.hypot_det(uy).max(1e-9), vx.hypot_det(vy).max(1e-9));
        let (wide, free) = bank(river[i].s);
        // Curvature times width; above 0 it turns from x to y.
        let bend = ((ux * vy - uy * vx) / (u * v) * 2.0 / (u + v) * wide).clamp(-1.2, 1.2);
        let fade = (-u / (FELT * wide)).exp_det();
        (felt, of) = (felt * fade + bend * u, of * fade + u);
        let push = (SPEED * (OWN * bend + UPSTREAM * felt / of)).clamp(-FARTHEST, FARTHEST) * free * wide;
        // Outwards: to the side it turns away from.
        let (tx, ty) = (c.0 - a.0, c.1 - a.1);
        let long = tx.hypot_det(ty).max(1e-9);
        let to = |much: f64| (b.0 + ty / long * much, b.1 - tx / long * much);
        let near_end = (i.min(n - 1 - i) as f64 / 8.0).min(1.0);
        let much = push * near_end * if push == 0.0 { 0.0 } else { room(river[i].s, to(push)) };
        let new = to(much);
        // A little even, or points crowd into corners. No bend is much sharper than twice the width:
        // where a wall stops the river, the water rounds the corner.
        let even = 0.04 * (much.abs() / wide / 0.05).min(1.0) + 0.5 * smoothstep(0.45, 1.0, bend.abs()) * near_end;
        out[i].at = (new.0 + even * (0.5 * (a.0 + c.0) - b.0), new.1 + even * (0.5 * (a.1 + c.1) - b.1));
    }
    out
}

/// Takes out the loops whose ends meet and gives them back with their places on the course.
fn break_through(river: &mut Vec<Point>, width: &dyn Fn(f64) -> f64) -> Vec<(Vec<Place>, f64)> {
    let widest = river.iter().map(|p| width(p.s)).fold(0.0, f64::max);
    let cell = NECK * widest;
    let (x0, y0) = river.iter().fold((f64::MAX, f64::MAX), |l, p| (l.0.min(p.at.0), l.1.min(p.at.1)));
    let square = |p: Place| (((p.0 - x0) / cell) as usize + 1, ((p.1 - y0) / cell) as usize + 1);
    let (w, h) = river.iter().map(|p| square(p.at)).fold((0, 0), |m, s| (m.0.max(s.0 + 2), m.1.max(s.1 + 2)));
    // The points of each square as chains, last one first.
    let mut first = vec![u32::MAX; w * h];
    let mut next = vec![u32::MAX; river.len()];
    let mut far = vec![0.0; river.len()];
    for i in 1..river.len() {
        far[i] = far[i - 1] + apart(river[i - 1].at, river[i].at);
    }
    for (i, p) in river.iter().enumerate() {
        let (x, y) = square(p.at);
        next[i] = std::mem::replace(&mut first[y * w + x], i as u32);
    }
    let mut loops = Vec::new();
    let mut out: Vec<Point> = Vec::with_capacity(river.len());
    let mut i = 0;
    while i < river.len() {
        let p = river[i];
        out.push(p);
        let wide = width(p.s);
        let (x, y) = square(p.at);
        let mut meets = 0;
        for sq in (y - 1..=y + 1).flat_map(|v| (x - 1..=x + 1).map(move |u| v * w + u)) {
            let mut j = first[sq];
            while j != u32::MAX {
                let k = j as usize;
                if k > i && far[k] - far[i] > LOOP * wide && apart(p.at, river[k].at) < NECK * wide {
                    meets = meets.max(k);
                }
                j = next[k];
            }
        }
        if meets > 0 {
            loops.push((river[i..=meets].iter().map(|p| p.at).collect(), p.s));
            i = meets;
        } else {
            i += 1;
        }
    }
    *river = out;
    loops
}

/// Where the way from `a` to `b` crosses that from `c` to `d`.
pub(crate) fn crossing(a: Place, b: Place, c: Place, d: Place) -> Option<Place> {
    let ((ux, uy), (vx, vy)) = ((b.0 - a.0, b.1 - a.1), (d.0 - c.0, d.1 - c.1));
    let area = ux * vy - uy * vx;
    if area.abs() < 1e-12 {
        return None;
    }
    let (wx, wy) = (c.0 - a.0, c.1 - a.1);
    let (t, r) = ((wx * vy - wy * vx) / area, (wx * uy - wy * ux) / area);
    ((0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&r)).then_some((a.0 + ux * t, a.1 + uy * t))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A river of one width across a plain, nearly straight.
    fn plain(free: f64) -> Course {
        let at: Vec<Place> = (0..200).map(|i| (i as f64, 0.4 * (i as f64 * 0.61).sin_det() + 0.3 * (i as f64 * 0.23).sin_det())).collect();
        Course { width: vec![0.5; at.len()], free: vec![free; at.len()], at }
    }

    fn longer(line: &[(f64, Place)]) -> f64 {
        line.windows(2).map(|w| apart(w[0].1, w[1].1)).sum::<f64>() / apart(line[0].1, line[line.len() - 1].1)
    }

    #[test]
    fn rivers_on_plains_wind_and_leave_oxbows() {
        let c = plain(MOST_FREE);
        let (line, oxbows) = wind(&c, &|_, _| 1.0);
        assert!((1.4..4.2).contains(&longer(&line)), "{} times as long as straight", longer(&line));
        assert!(oxbows.len() > 2, "{} oxbows", oxbows.len());
        assert_eq!((line[0].1, line[line.len() - 1].1), (c.at[0], c.at[199]));
        assert!(line.windows(2).all(|w| w[0].0 <= w[1].0), "it runs back up its course");
        // It never crosses itself.
        for (i, a) in line.iter().enumerate() {
            assert!(line[i + 1..].iter().skip(12).all(|b| apart(a.1, b.1) > 0.3), "two parts meet at {:?}", a.1);
        }
    }

    #[test]
    fn walls_and_hard_banks_hold_it() {
        let (line, _) = wind(&plain(1.0), &|_, p| if p.1.abs() < 1.5 { 1.0 } else { 0.0 });
        assert!(line.iter().all(|p| p.1.1.abs() < 1.8));
        assert!(longer(&wind(&plain(0.0), &|_, _| 1.0).0) < 1.2);
    }
}
