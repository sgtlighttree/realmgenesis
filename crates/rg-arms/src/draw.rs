//! From data to filled outlines. The shield lies between x -50 and 50, y -60 and 60, y down.

use crate::charges::{Contours, circle, parts, turn};
use crate::{Arms, Band, Charge, Edge, Field, Ordinary, Partition, Rgb, Shield, Tincture};
use glam::{DVec2, dvec2};
use rg_geo::DetMath;
use std::f64::consts::{FRAC_PI_4, PI};

/// Closed lines, filled; what an even number of them encloses is a hole. Later ones lie on top.
/// All of it ends at the [`shield_line`].
#[derive(Clone, Debug)]
pub struct Shape {
    pub lines: Contours,
    pub fill: Rgb,
    /// With a thin dark line around it.
    pub inked: bool,
}

/// Further out than any shield.
const FAR: f64 = 90.0;
/// Half as wide as a band, and as the wood in it.
const HALF_BAND: f64 = 13.0;
/// Where the chief ends.
const CHIEF: f64 = -29.0;

pub fn shield_line(shield: Shield) -> Vec<DVec2> {
    let mirrored = |right: &[DVec2]| right.iter().copied().chain(right.iter().rev().map(|p| dvec2(-p.x, p.y))).collect();
    // From the top round to the foot, on the right.
    let curve = |from: DVec2, a: DVec2, b: DVec2, to: DVec2| {
        (0..=16).map(move |k| {
            let t = k as f64 / 16.0;
            let s = 1.0 - t;
            from * (s * s * s) + a * (3.0 * s * s * t) + b * (3.0 * s * t * t) + to * (t * t * t)
        })
    };
    match shield {
        Shield::Heater => mirrored(&[dvec2(50.0, -60.0)].into_iter().chain(curve(dvec2(50.0, -12.0), dvec2(50.0, 26.0), dvec2(24.0, 48.0), dvec2(0.0, 60.0))).collect::<Vec<_>>()),
        Shield::Kite => mirrored(&curve(dvec2(0.0, -60.0), dvec2(28.0, -60.0), dvec2(50.0, -44.0), dvec2(46.0, -22.0)).chain(curve(dvec2(46.0, -22.0), dvec2(42.0, 8.0), dvec2(18.0, 42.0), dvec2(0.0, 60.0))).collect::<Vec<_>>()),
        Shield::Round => circle(0.0, 0.0, 50.0).remove(0),
        Shield::Oval => circle(0.0, 0.0, 60.0).remove(0).into_iter().map(|p| dvec2(p.x * 0.78, p.y)).collect(),
        Shield::Banner => vec![dvec2(-50.0, -56.0), dvec2(50.0, -56.0), dvec2(50.0, 56.0), dvec2(-50.0, 56.0)],
    }
}

/// How much smaller things are on a shield with less room, and where the middle is.
fn room(shield: Shield) -> (f64, f64) {
    match shield {
        Shield::Heater => (1.0, -7.0),
        Shield::Banner => (1.0, 0.0),
        Shield::Round => (0.77, 0.0),
        Shield::Oval => (0.77, -2.0),
        Shield::Kite => (0.80, -14.0),
    }
}

pub fn shapes(a: &Arms) -> Vec<Shape> {
    let mut out = Vec::new();
    field(a.field, &mut out);
    // The chief pushes everything else down; a frame makes it smaller.
    let (mut scale, mut middle) = room(a.shield);
    let top = if a.chief.is_some() { chief_line(a.shield) } else { f64::NEG_INFINITY };
    if a.chief.is_some() {
        scale *= 0.78;
        middle += 14.0;
    }
    if a.bordure.is_some() {
        scale *= 0.84;
    }
    let put = |out: &mut Vec<Shape>, c: Charge, t: Tincture, at: DVec2, size: f64, angle: f64| charge(out, c, t, dvec2(at.x * scale, middle + at.y * scale), size * scale, angle);
    if let Some(b) = a.band {
        out.push(Shape { lines: band(&b, middle, scale), fill: b.tincture.colour(), inked: true });
        if b.tincture == Tincture::Ermine {
            let lines = out[out.len() - 1].lines.clone();
            spots(&lines, &mut out);
        }
        if let Some(c) = a.charges {
            let (places, size) = beside(b.ordinary);
            places.iter().for_each(|&p| put(&mut out, c.charge, c.tincture, p, size, 0.0));
        }
        if let Some((c, t)) = b.upon {
            let (places, size) = upon(b.ordinary);
            places.iter().for_each(|&(p, angle)| put(&mut out, c, t, p, size, angle));
        }
    } else if let Some(c) = a.charges {
        let (places, size) = alone(c.count);
        places.iter().for_each(|&p| put(&mut out, c.charge, c.tincture, p, size, 0.0));
    }
    if let Some(c) = a.chief {
        out.push(Shape { lines: vec![vec![dvec2(-FAR, -FAR), dvec2(FAR, -FAR), dvec2(FAR, top), dvec2(-FAR, top)]], fill: c.tincture.colour(), inked: true });
        if let Some((k, t)) = c.upon {
            let (small, high) = room(a.shield);
            let wide = if a.bordure.is_some() { 0.84 } else { 1.0 } * small;
            // Halfway between the upper edge, where the shield is wide enough, and the line.
            let y = (top + high - 53.0 * small) * 0.5 + if matches!(a.shield, Shield::Heater | Shield::Banner) { 0.0 } else { 3.0 };
            let narrow = if small < 1.0 { 0.84 } else { 1.0 };
            for x in [-29.0, 0.0, 29.0] {
                charge(&mut out, k, t, dvec2(x * wide * narrow, y), 22.0 * wide * narrow, 0.0);
            }
        }
    }
    if let Some(t) = a.bordure {
        let line = shield_line(a.shield);
        let inner = line.iter().map(|p| dvec2(p.x * 0.80, (p.y - middle_of(a.shield)) * 0.82 + middle_of(a.shield))).collect();
        out.push(Shape { lines: vec![line, inner], fill: t.colour(), inked: true });
    }
    out
}

fn middle_of(shield: Shield) -> f64 {
    if shield == Shield::Heater { -6.0 } else { 0.0 }
}

fn chief_line(shield: Shield) -> f64 {
    match shield {
        Shield::Heater | Shield::Banner => CHIEF,
        Shield::Round => -17.0,
        Shield::Oval | Shield::Kite => -24.0,
    }
}

fn field(f: Field, out: &mut Vec<Shape>) {
    let all = vec![dvec2(-FAR, -FAR), dvec2(FAR, -FAR), dvec2(FAR, FAR), dvec2(-FAR, FAR)];
    let mut fill = |lines: Contours, t: Tincture| {
        out.push(Shape { lines: lines.clone(), fill: t.colour(), inked: false });
        if t == Tincture::Ermine {
            spots(&lines, out);
        }
    };
    let (p, t, u) = match f {
        Field::Plain(t) => return fill(vec![all], t),
        Field::Parted(p, t, u) => (p, t, u),
    };
    fill(vec![all], t);
    let m = -4.0; // the middle of most shields lies a little high
    let block = |x0: f64, y0: f64, x1: f64, y1: f64| vec![dvec2(x0, y0), dvec2(x1, y0), dvec2(x1, y1), dvec2(x0, y1)];
    let turned = |c: Vec<DVec2>, angle: f64| -> Vec<DVec2> { c.into_iter().map(|p| turn(p, angle) + dvec2(0.0, m)).collect() };
    let lines: Contours = match p {
        Partition::Pale => vec![block(0.0, -FAR, FAR, FAR)],
        Partition::Fess => vec![block(-FAR, m, FAR, FAR)],
        Partition::Bend => vec![turned(block(-2.0 * FAR, 0.0, 2.0 * FAR, 2.0 * FAR), FRAC_PI_4)],
        Partition::Saltire => vec![vec![dvec2(0.0, m), dvec2(FAR, m - FAR), dvec2(FAR, m + FAR)], vec![dvec2(0.0, m), dvec2(-FAR, m + FAR), dvec2(-FAR, m - FAR)]],
        Partition::Chevron => vec![vec![dvec2(0.0, -14.0), dvec2(FAR, -14.0 + FAR), dvec2(FAR, 2.0 * FAR), dvec2(-FAR, 2.0 * FAR), dvec2(-FAR, -14.0 + FAR)]],
        Partition::Quarterly => vec![block(0.0, -FAR, FAR, m), block(-FAR, m, 0.0, FAR)],
        Partition::Paly => (0..3).map(|k| block(-50.0 + 16.67 * (2 * k + 1) as f64, -FAR, -50.0 + 16.67 * (2 * k + 2) as f64, FAR)).collect(),
        Partition::Barry => (0..3).map(|k| block(-FAR, -60.0 + 19.0 * (2 * k + 1) as f64, FAR, -60.0 + 19.0 * (2 * k + 2) as f64)).collect(),
        Partition::Bendy => (-3..3).map(|k| turned(block(-2.0 * FAR, 17.0 * (2 * k) as f64, 2.0 * FAR, 17.0 * (2 * k + 1) as f64), FRAC_PI_4)).collect(),
        Partition::Chequy => (0..8).flat_map(|y| (0..6).filter(move |x| (x + y) % 2 == 1).map(move |x| (x, y))).map(|(x, y)| block(-50.0 + 16.67 * x as f64, -60.0 + 16.67 * y as f64, -50.0 + 16.67 * (x + 1) as f64, -60.0 + 16.67 * (y + 1) as f64)).collect(),
        Partition::Lozengy => {
            let (w, h) = (12.5, 17.0);
            (-4..=4).flat_map(|y| (-4..=4).map(move |x| (x, y))).map(|(x, y)| {
                let c = dvec2(2.0 * w * x as f64, m + 2.0 * h * y as f64);
                vec![c + dvec2(0.0, -h), c + dvec2(w, 0.0), c + dvec2(0.0, h), c + dvec2(-w, 0.0)]
            }).collect()
        }
    };
    fill(lines, u);
}

/// The black tails on ermine, wherever a whole one fits between these lines.
fn spots(lines: &Contours, out: &mut Vec<Shape>) {
    let is_in = |p: DVec2| lines.iter().filter(|c| inside(c, p)).count() % 2 == 1;
    let mut tails: Contours = Vec::new();
    for y in -5..=5 {
        for x in -4..=4 {
            let c = dvec2(19.0 * x as f64 + if y % 2 == 0 { 0.0 } else { 9.5 }, 15.0 * y as f64 - 4.0);
            if [(-4.0, 5.0), (4.0, 5.0), (0.0, -6.0)].iter().all(|&(dx, dy)| is_in(c + dvec2(dx, dy))) {
                tails.push([(0.0, -2.0), (1.5, 2.0), (4.0, 5.5), (1.2, 4.6), (0.0, 7.0), (-1.2, 4.6), (-4.0, 5.5), (-1.5, 2.0)].map(|(dx, dy)| c + dvec2(dx, dy)).to_vec());
                tails.extend([(-2.8, -3.6), (2.8, -3.6), (0.0, -6.0)].map(|(dx, dy)| circle(c.x + dx, c.y + dy, 1.2).remove(0)));
            }
        }
    }
    out.push(Shape { lines: tails, fill: Tincture::Sable.colour(), inked: false });
}

pub fn inside(line: &[DVec2], p: DVec2) -> bool {
    let mut is = false;
    for (k, a) in line.iter().enumerate() {
        let b = line[(k + 1) % line.len()];
        if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
            is = !is;
        }
    }
    is
}

/// `size`: the side of its square.
fn charge(out: &mut Vec<Shape>, c: Charge, t: Tincture, at: DVec2, size: f64, angle: f64) {
    for part in parts(c) {
        let lines: Contours = part.into_iter().map(|l| l.into_iter().map(|p| at + turn(p * size / 100.0, angle)).collect()).collect();
        out.push(Shape { lines: lines.clone(), fill: t.colour(), inked: true });
    }
}

fn alone(count: u8) -> (Vec<DVec2>, f64) {
    let at = |list: &[(f64, f64)]| list.iter().map(|&(x, y)| dvec2(x, y)).collect();
    match count {
        0 | 1 => (at(&[(0.0, 0.0)]), 74.0),
        2 => (at(&[(-22.0, 0.0), (22.0, 0.0)]), 40.0),
        3 => (at(&[(-23.0, -25.0), (23.0, -25.0), (0.0, 23.0)]), 41.0),
        4 => (at(&[(-22.0, -26.0), (22.0, -26.0), (-18.0, 17.0), (18.0, 17.0)]), 34.0),
        5 => (at(&[(-26.0, -30.0), (26.0, -30.0), (0.0, -4.0), (-19.0, 23.0), (19.0, 23.0)]), 28.0),
        _ => (at(&[(-29.0, -30.0), (0.0, -30.0), (29.0, -30.0), (-16.0, 0.0), (16.0, 0.0), (0.0, 30.0)]), 26.0),
    }
}

fn beside(o: Ordinary) -> (Vec<DVec2>, f64) {
    let at = |list: &[(f64, f64)]| list.iter().map(|&(x, y)| dvec2(x, y)).collect();
    match o {
        Ordinary::Fess => (at(&[(-26.0, -32.5), (26.0, -32.5), (0.0, 34.0)]), 30.0),
        Ordinary::Pale => (at(&[(-31.0, -10.0), (31.0, -10.0)]), 30.0),
        Ordinary::Bend => (at(&[(24.0, -28.0), (-20.0, 24.0)]), 34.0),
        Ordinary::Chevron => (at(&[(-29.0, -32.0), (29.0, -32.0), (0.0, 36.0)]), 28.0),
        Ordinary::Cross => (at(&[(-30.0, -33.0), (30.0, -33.0), (-26.0, 25.0), (26.0, 25.0)]), 26.0),
        Ordinary::Saltire => (at(&[(0.0, -36.0), (-34.0, 0.0), (34.0, 0.0), (0.0, 34.0)]), 24.0),
    }
}

/// Place and turn of the charges on it.
fn upon(o: Ordinary) -> (Vec<(DVec2, f64)>, f64) {
    let at = |list: &[(f64, f64, f64)]| list.iter().map(|&(x, y, turn)| (dvec2(x, y), turn)).collect();
    let t = FRAC_PI_4;
    match o {
        Ordinary::Fess => (at(&[(-29.0, 0.0, 0.0), (0.0, 0.0, 0.0), (29.0, 0.0, 0.0)]), 20.0),
        Ordinary::Pale => (at(&[(0.0, -34.0, 0.0), (0.0, 0.0, 0.0), (0.0, 34.0, 0.0)]), 21.0),
        Ordinary::Bend => (at(&[(-27.0, -27.0, -t), (0.0, 0.0, -t), (27.0, 27.0, -t)]), 20.0),
        Ordinary::Chevron => (at(&[(0.0, -9.0, 0.0), (-25.0, 16.0, 0.0), (25.0, 16.0, 0.0)]), 16.0),
        Ordinary::Cross | Ordinary::Saltire => (at(&[(0.0, 0.0, 0.0)]), 22.0),
    }
}

/// `middle`: the y of its middle. `scale`: how large things around it are.
fn band(b: &Band, middle: f64, scale: f64) -> Contours {
    let h = HALF_BAND * scale;
    let edge = if b.ordinary.has_edges() { b.edge } else { Edge::Plain };
    let long = 1.5 * FAR;
    // Lying, from left to right; the upper edge, then the lower one backwards.
    let lying = || -> Vec<DVec2> {
        let upper = side(edge, long, true).into_iter().map(|p| dvec2(p.x, p.y - h));
        let lower = side(if edge == Edge::Embattled { Edge::Plain } else { edge }, long, false).into_iter().rev().map(|p| dvec2(p.x, p.y + h));
        upper.chain(lower).collect()
    };
    let turned = |angle: f64| -> Vec<DVec2> { lying().into_iter().map(|p| turn(p, angle) + dvec2(0.0, middle)).collect() };
    match b.ordinary {
        Ordinary::Fess => vec![turned(0.0)],
        Ordinary::Pale => vec![turned(-PI / 2.0)],
        Ordinary::Bend => vec![turned(FRAC_PI_4)],
        Ordinary::Chevron => {
            let (top, down) = (middle - 27.0 * scale, 2.0 * h * 1.28);
            vec![vec![dvec2(0.0, top), dvec2(FAR, top + FAR), dvec2(FAR, top + FAR + down), dvec2(0.0, top + down), dvec2(-FAR, top + FAR + down), dvec2(-FAR, top + FAR)]]
        }
        Ordinary::Cross | Ordinary::Saltire => {
            let h = h * 0.8;
            let quarter = [dvec2(-h, -long), dvec2(h, -long), dvec2(h, -h)];
            let angle = if b.ordinary == Ordinary::Cross { 0.0 } else { FRAC_PI_4 };
            vec![(0..4).flat_map(|k| quarter.map(|p| turn(p, angle + PI / 2.0 * k as f64) + dvec2(0.0, middle))).collect()]
        }
    }
}

/// One edge along x, around y = 0.
fn side(edge: Edge, long: f64, upper: bool) -> Vec<DVec2> {
    match edge {
        Edge::Plain => vec![dvec2(-long, 0.0), dvec2(long, 0.0)],
        Edge::Wavy => {
            let n = (long * 2.0 / 2.0) as usize;
            // Both edges swing together, like a river.
            (0..=n).map(|k| -long + 2.0 * long * k as f64 / n as f64).map(|x| dvec2(x, 4.0 * (x * PI / 12.5).sin_det())).collect()
        }
        Edge::Embattled => {
            let (w, up) = (8.0, if upper { -6.0 } else { 0.0 });
            let n = (long / w) as i32;
            (-n..n).flat_map(|k| [dvec2((k as f64 - 0.5) * w, if k % 2 == 0 { up } else { 0.0 }), dvec2((k as f64 + 0.5) * w, if k % 2 == 0 { up } else { 0.0 })]).collect()
        }
    }
}
