//! The small drawings on a map: mountains, hills, trees, reeds, dunes and houses. Each is drawn
//! anew from its [`Dice`], so no two are alike, and light always comes from the left (north-west).
//!
//! `at` is the middle of the foot of the thing. y runs down.

use super::pen::{Dice, Path, arc, both_ends, running_out, shaky};
use super::trace::even;
use glam::DVec2;
use rg_geo::DetMath;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Kind {
    Mountain,
    Volcano,
    Hill,
    Broadleaf,
    Conifer,
    Jungle,
    Swamp,
    Dune,
    Grass,
    /// Houses and towers, by the size of the town: 0 (a village) to 3 (a great city).
    Town(u8),
    Castle,
}

impl Kind {
    pub const ALL: [Kind; 14] = [
        Kind::Mountain,
        Kind::Volcano,
        Kind::Hill,
        Kind::Broadleaf,
        Kind::Conifer,
        Kind::Jungle,
        Kind::Swamp,
        Kind::Dune,
        Kind::Grass,
        Kind::Town(0),
        Kind::Town(1),
        Kind::Town(2),
        Kind::Town(3),
        Kind::Castle,
    ];

    /// What the legend says.
    pub fn words(self) -> &'static str {
        match self {
            Kind::Mountain => "Mountains",
            Kind::Volcano => "Volcano",
            Kind::Hill => "Hills",
            Kind::Broadleaf => "Woods",
            Kind::Conifer => "Pine forest",
            Kind::Jungle => "Jungle",
            Kind::Swamp => "Marsh",
            Kind::Dune => "Desert",
            Kind::Grass => "Grassland",
            Kind::Town(0) => "Small town",
            Kind::Town(1) => "Town",
            Kind::Town(2) => "City",
            Kind::Town(_) => "Great city",
            Kind::Castle => "Seat of a state",
        }
    }
}

/// One drawing, in three colours that the look chooses.
#[derive(Clone, Debug, Default)]
pub struct Drawing {
    /// Hides what stands behind.
    pub body: Path,
    /// The side away from the light.
    pub shade: Path,
    pub ink: Path,
    /// Roofs.
    pub roof: Path,
    /// Width of the line around the body, 0 = none.
    pub outline: f64,
}

/// How a drawing is made: `size` is its width in points, `height` how high it stands, `line` how
/// wide the pen is.
#[derive(Clone, Copy, Debug)]
pub struct Shape {
    pub size: f64,
    pub height: f64,
    pub line: f64,
}

pub fn draw(kind: Kind, at: DVec2, shape: Shape, dice: &mut Dice) -> Drawing {
    match kind {
        Kind::Mountain => mountain(at, shape, dice, false),
        Kind::Volcano => mountain(at, shape, dice, true),
        Kind::Hill => hill(at, shape, dice),
        Kind::Broadleaf => broadleaf(at, shape, dice),
        Kind::Conifer => conifer(at, shape, dice),
        Kind::Jungle if dice.chance(0.4) => palm(at, shape, dice),
        Kind::Jungle => broadleaf(at, Shape { size: shape.size * 1.15, ..shape }, dice),
        Kind::Swamp => swamp(at, shape, dice),
        Kind::Dune => dune(at, shape, dice),
        Kind::Grass => grass(at, shape, dice),
        Kind::Town(class) => town(at, shape, class, dice),
        Kind::Castle => castle(at, shape, dice),
    }
}

/// Where a line of points is at height `y`: walks from its start.
fn x_at(line: &[DVec2], y: f64) -> f64 {
    for p in line.windows(2) {
        if (p[0].y - y) * (p[1].y - y) <= 0.0 && p[0].y != p[1].y {
            return p[0].lerp(p[1], (y - p[0].y) / (p[1].y - p[0].y)).x;
        }
    }
    line[line.len() - 1].x
}

fn mountain(at: DVec2, s: Shape, dice: &mut Dice, volcano: bool) -> Drawing {
    let (w, h, pen) = (s.size, s.height, s.line);
    let mut out = Drawing::default();
    let top = DVec2::new(dice.off(0.13) * w, -h);
    // One side, from the top down to the foot: steep above, running out below, with a shoulder.
    let side = |towards: f64, dice: &mut Dice| {
        let foot = DVec2::new(towards * w * dice.range(0.46, 0.54), h * dice.off(0.05));
        let shoulder = dice.range(0.3, 0.6);
        let ledge = dice.range(0.05, 0.13);
        let n = 7;
        let mut line = vec![top];
        for k in 1..n {
            let t = k as f64 / n as f64;
            let mut down = 1.0 - (1.0 - t).powf_det(1.22);
            if (t - shoulder).abs() < 0.12 {
                down -= ledge * 0.6;
            }
            let x = top.x + (foot.x - top.x) * t + dice.off(0.022) * w;
            line.push(DVec2::new(x, top.y * (1.0 - down) + foot.y * down + dice.off(0.03) * h));
        }
        line.push(foot);
        line
    };
    let (mut left, mut right) = (side(-1.0, dice), side(1.0, dice));
    if volcano {
        // The top cut off, with a dip.
        let rim = w * 0.09;
        left[0] = top + DVec2::new(-rim, h * 0.02);
        right[0] = top + DVec2::new(rim, h * 0.03);
    }
    let fine = |l: &[DVec2], dice: &mut Dice| shaky(l, (h * 0.07).max(0.9), pen * 0.32, dice);
    let (left, right) = (fine(&left, dice), fine(&right, dice));

    // The edge between light and shade runs down from the top in a zigzag.
    let mut spine = vec![if volcano { right[0] } else { top }];
    let lean = dice.range(0.02, 0.12) * w;
    let turns = 4 + dice.chance(0.5) as usize;
    let swing = if dice.chance(0.5) { 1.0 } else { -1.0 };
    for k in 1..=turns {
        let t = k as f64 / turns as f64;
        let sway = if k % 2 == 0 { swing } else { -swing } * w * dice.range(0.02, 0.055) * (0.5 + t);
        spine.push(DVec2::new(top.x + lean * t + sway, -h + h * t * dice.range(0.86, 0.93)));
    }
    let spine = shaky(&spine, (h * 0.09).max(0.9), pen * 0.25, dice);

    let move_to = |l: &[DVec2]| -> Vec<DVec2> { l.iter().map(|&p| at + p).collect() };
    // Down one side and along a foot that sags a little: rows in front cover it.
    let mut body: Vec<DVec2> = left.iter().rev().copied().collect();
    body.extend(&right[if volcano { 0 } else { 1 }..]);
    let foot = [right[right.len() - 1], DVec2::new(w * 0.22, h * 0.05), DVec2::new(-w * 0.2, h * 0.055), left[left.len() - 1]];
    body.extend(&foot[1..3]);
    out.body.polygon(&move_to(&body));

    let mut shade: Vec<DVec2> = spine.clone();
    shade.push(DVec2::new(w * 0.24, h * 0.02));
    shade.extend(right.iter().rev());
    out.shade.polygon(&move_to(&shade));

    // The lit side in a thin line, the other in a heavy one.
    let mut l = move_to(&left);
    l.reverse();
    out.ink.stroke(&l, |t| pen * (0.35 + 0.65 * t));
    out.ink.stroke(&move_to(&right), |t| pen * (1.45 - 0.95 * t * t));
    out.ink.stroke(&move_to(&spine), |t| pen * (1.0 - 0.75 * t));
    if volcano {
        let rim = [left[0], top + DVec2::new(-w * 0.02, h * 0.06), top + DVec2::new(w * 0.03, h * 0.055), right[0]];
        out.ink.stroke(&move_to(&rim), both_ends(pen));
        for k in 0..3 {
            // A little smoke.
            let x = w * (0.02 * k as f64 - 0.02);
            let puff = [top + DVec2::new(x, -h * 0.03), top + DVec2::new(x + w * 0.05, -h * 0.13), top + DVec2::new(x + w * 0.01, -h * 0.22), top + DVec2::new(x + w * (0.1 + 0.03 * k as f64), -h * (0.3 + 0.03 * k as f64))];
            out.ink.stroke(&move_to(&even(&puff, 0.8)), both_ends(pen * 0.6));
        }
    }

    // Strokes on the dark side, from the ridge down along the slope. Closer near the top.
    let count = ((h / (pen * 3.4)).round() as usize).clamp(4, 13);
    for k in 0..count {
        let t = (k as f64 + dice.range(0.25, 0.75)) / count as f64;
        let y = -h * (1.0 - 0.9 * t);
        let from = DVec2::new(x_at(&spine, y), y);
        let edge = x_at(&right, y);
        let room = (edge - from.x).max(0.0);
        // As steep as the slope outside, and never beyond it.
        let slope = DVec2::new(0.5 * w - top.x, h).normalize();
        let down = (-y) * dice.range(0.35, 0.62) + h * 0.05;
        let to = from + DVec2::new(slope.x / slope.y * down * dice.range(0.62, 0.86), down);
        if room < w * 0.025 && k > 1 {
            continue;
        }
        let middle = from.lerp(to, 0.5) + DVec2::new(w * dice.off(0.012), h * 0.012);
        out.ink.stroke(&move_to(&[from, middle, to]), running_out(pen * dice.range(0.55, 0.8)));
    }
    // A few on the lit side.
    for _ in 0..(1 + dice.chance(0.6) as usize + (h > pen * 34.0) as usize) {
        let y = -h * dice.range(0.35, 0.78);
        let edge = x_at(&left, y);
        let from = DVec2::new(edge + (top.x - edge) * dice.range(0.3, 0.75), y);
        let to = from + DVec2::new(-w * dice.range(0.05, 0.1), h * dice.range(0.1, 0.22));
        out.ink.stroke(&move_to(&[from, from.lerp(to, 0.5) + DVec2::new(w * 0.01, 0.0), to]), running_out(pen * 0.5));
    }
    out
}

fn hill(at: DVec2, s: Shape, dice: &mut Dice) -> Drawing {
    let (w, h, pen) = (s.size, s.height, s.line);
    let mut out = Drawing::default();
    let lean = dice.off(0.12);
    let dome: Vec<DVec2> = (0..=10)
        .map(|k| {
            let u = k as f64 / 5.0 - 1.0; // -1..1
            let off = u - lean * (1.0 - u * u);
            let bell = (1.0 - off * off).max(0.0);
            at + DVec2::new(u * w * 0.5, -h * bell.powf_det(0.85))
        })
        .collect();
    let dome = shaky(&dome, 1.1, pen * 0.2, dice);
    let mut body = dome.clone();
    body.push(at + DVec2::new(w * 0.2, h * 0.08));
    body.push(at + DVec2::new(-w * 0.2, h * 0.08));
    out.body.polygon(&body);
    let n = dome.len();
    out.ink.stroke(&dome, |t| pen * (0.35 + 0.85 * t.min(1.0) * (1.0 - (2.0 * t - 1.3).max(0.0))));
    let crest = n / 2 + n / 10;
    let mut shade = dome[crest..].to_vec();
    shade.push(at + DVec2::new(w * 0.16, h * 0.02));
    out.shade.polygon(&shade);
    // Short strokes that follow the round of the hill on its dark side.
    let count = ((w / (pen * 5.5)).round() as usize).clamp(2, 6);
    for k in 0..count {
        let i = crest + (n - crest) * (k + 1) / (count + 2);
        let from = dome[i.min(n - 1)] + DVec2::new(-w * 0.015, h * 0.07);
        let long = (at.y - from.y) * dice.range(0.35, 0.6);
        let to = from + DVec2::new(w * 0.035 * (k as f64 / count as f64 + 0.3), long);
        out.ink.stroke(&[from, from.lerp(to, 0.5) + DVec2::new(w * 0.012, 0.0), to], running_out(pen * 0.6));
    }
    out
}

fn broadleaf(at: DVec2, s: Shape, dice: &mut Dice) -> Drawing {
    let (w, h, pen) = (s.size, s.height, s.line);
    let mut out = Drawing { outline: pen, ..Drawing::default() };
    let trunk = h * dice.range(0.16, 0.24);
    let centre = at + DVec2::new(0.0, -trunk - (h - trunk) * 0.5);
    let radius = DVec2::new(w * 0.5, (h - trunk) * 0.5);
    let bumps = 6 + dice.chance(0.5) as usize;
    let turn = dice.range(0.0, 60.0);
    let on = |a: f64, r: f64| {
        let (s, c) = a.to_radians().sin_cos_det();
        centre + radius * DVec2::new(c, s) * r
    };
    let step = 360.0 / bumps as f64;
    let angles: Vec<f64> = (0..bumps).map(|k| turn + step * (k as f64 + dice.off(0.22))).collect();
    out.body.scallops(&angles.iter().map(|&a| on(a, 0.84)).collect::<Vec<_>>(), &angles.iter().map(|&a| on(a + step * 0.5, 1.22 + dice.off(0.08))).collect::<Vec<_>>());
    // Leaves in the shade, as small round strokes at the lower right.
    for (a, r) in [(20.0, 0.42), (75.0, 0.36), (-30.0, 0.5)].into_iter().take(if w > pen * 11.0 { 3 } else { 2 }) {
        let c = on(a + dice.off(14.0), r);
        out.ink.stroke(&arc(c, radius * 0.3, -40.0, 120.0, 5), both_ends(pen * 0.95));
    }
    let shade: Vec<DVec2> = arc(centre, radius * 0.94, -55.0, 115.0, 8).into_iter().chain(arc(centre + DVec2::new(-w * 0.04, -h * 0.03), radius * 0.62, 115.0, -55.0, 6)).collect();
    out.shade.blob(&shade);
    let foot = centre + DVec2::new(0.0, radius.y * 0.95);
    out.ink.stroke(&[foot + DVec2::new(-w * 0.04, 0.0), at + DVec2::new(-w * 0.05, 0.0)], |_| pen * 0.9);
    out.ink.stroke(&[foot + DVec2::new(w * 0.06, 0.0), at + DVec2::new(w * 0.07, 0.0)], |_| pen * 1.3);
    out
}

fn conifer(at: DVec2, s: Shape, dice: &mut Dice) -> Drawing {
    let (w, h, pen) = (s.size * 0.8, s.height * 1.15, s.line);
    let mut out = Drawing { outline: pen * 0.9, ..Drawing::default() };
    let trunk = h * 0.13;
    let tiers = 3;
    let top = at + DVec2::new(dice.off(0.05) * w, -h);
    let mut sides = [Vec::new(), Vec::new()];
    for (k, side) in sides.iter_mut().enumerate() {
        let towards = if k == 0 { -1.0 } else { 1.0 };
        for t in 1..=tiers {
            let y = -h + (h - trunk) * t as f64 / tiers as f64;
            let out = w * 0.5 * (0.35 + 0.65 * t as f64 / tiers as f64) * dice.range(0.88, 1.1);
            side.push(at + DVec2::new(towards * out, y + dice.off(0.03) * h));
            if t < tiers {
                side.push(at + DVec2::new(towards * out * 0.5, y - h * 0.045));
            }
        }
    }
    let mut body = vec![top];
    body.extend(&sides[1]);
    body.push(at + DVec2::new(0.0, -trunk + h * 0.03));
    body.extend(sides[0].iter().rev());
    out.body.polygon(&body);
    let mut shade = vec![top];
    shade.extend(&sides[1]);
    shade.push(at + DVec2::new(w * 0.04, -trunk));
    out.shade.polygon(&shade);
    for t in 0..tiers {
        let y = -h + (h - trunk) * (t as f64 + 0.62) / tiers as f64;
        let long = w * 0.13 * (t as f64 + 1.0);
        let from = at + DVec2::new(w * 0.03, y);
        out.ink.stroke(&[from, from + DVec2::new(long, h * 0.09)], running_out(pen * 0.9));
    }
    out.ink.stroke(&[at + DVec2::new(0.0, -trunk), at], |_| pen * 1.5);
    out
}

fn palm(at: DVec2, s: Shape, dice: &mut Dice) -> Drawing {
    let (w, h, pen) = (s.size, s.height * 1.2, s.line);
    let mut out = Drawing::default();
    let lean = dice.off(0.35) * w;
    let top = at + DVec2::new(lean, -h * 0.72);
    out.ink.stroke(&[at, at + DVec2::new(lean * 0.25, -h * 0.4), top], |t| pen * (1.7 - 0.6 * t));
    for (dx, dy) in [(-0.62, 0.1), (-0.5, -0.2), (-0.14, -0.36), (0.26, -0.34), (0.56, -0.14), (0.6, 0.14)] {
        let end = top + DVec2::new(dx * w, dy * h + dice.off(0.05) * h);
        let bow = top.lerp(end, 0.55) + DVec2::new(0.0, -h * 0.13);
        out.ink.stroke(&[top, bow, end], both_ends(pen * 1.6));
    }
    out
}

fn swamp(at: DVec2, s: Shape, dice: &mut Dice) -> Drawing {
    let (w, h, pen) = (s.size, s.height, s.line);
    let mut out = Drawing::default();
    // The water, in flat strokes one above the other.
    for (y, a, b) in [(0.0, -0.5, 0.42), (-0.2, -0.2, 0.52), (0.17, -0.22, 0.2)] {
        let (from, to) = (at + DVec2::new((a + dice.off(0.08)) * w, y * h), at + DVec2::new((b + dice.off(0.08)) * w, y * h));
        out.ink.stroke(&[from, from.lerp(to, 0.5) + DVec2::new(0.0, dice.off(0.05) * h), to], both_ends(pen * 0.8));
    }
    // Reeds.
    for x in [-0.22 + dice.off(0.08), 0.2 + dice.off(0.08)] {
        let foot = at + DVec2::new(x * w, -0.05 * h);
        let high = h * dice.range(0.75, 1.0);
        for lean in [-0.26, -0.1, 0.04, 0.2] {
            let end = foot + DVec2::new(lean * w * 0.75, -high * (1.0 - lean.abs()));
            out.ink.stroke(&[foot + DVec2::new(lean * w * 0.2, 0.0), foot.lerp(end, 0.6) + DVec2::new(-lean * w * 0.06, 0.0), end], running_out(pen * 0.85));
        }
    }
    out
}

fn dune(at: DVec2, s: Shape, dice: &mut Dice) -> Drawing {
    let (w, h, pen) = (s.size, s.height, s.line);
    let mut out = Drawing::default();
    let peak = dice.range(-0.05, 0.18);
    let crest = [DVec2::new(-0.5, 0.0), DVec2::new(-0.25, -0.45), DVec2::new(peak, -1.0), DVec2::new(peak + 0.16, -0.42), DVec2::new(0.5, 0.0)];
    let crest: Vec<DVec2> = crest.iter().map(|&p| at + p * DVec2::new(w, h)).collect();
    out.ink.stroke(&crest, both_ends(pen));
    // The slip face in dots and short strokes.
    let from = at + DVec2::new(peak * w, -h * 0.82);
    for k in 0..3 {
        let a = from + DVec2::new(w * (0.02 + 0.075 * k as f64), h * (0.12 + 0.2 * k as f64));
        out.ink.stroke(&[a, a + DVec2::new(-w * 0.045, h * 0.24)], running_out(pen * 0.7));
    }
    out
}

fn grass(at: DVec2, s: Shape, dice: &mut Dice) -> Drawing {
    let (w, h, pen) = (s.size, s.height, s.line);
    let mut out = Drawing::default();
    for x in [-0.4, -0.13, 0.13, 0.4] {
        let foot = at + DVec2::new(x * w * 0.6, 0.0);
        let end = foot + DVec2::new(x * w * 0.55, -h * (1.0 - x.abs() * 0.8) * dice.range(0.85, 1.1));
        out.ink.stroke(&[foot, foot.lerp(end, 0.5) + DVec2::new(-x * w * 0.08, 0.0), end], running_out(pen));
    }
    out
}

/// A house seen from the front left: gable, long side and roof.
fn house(out: &mut Drawing, at: DVec2, w: f64, h: f64, pen: f64) {
    let p = |x: f64, y: f64| at + DVec2::new(x * w, y * h);
    let gable = [p(-0.5, 0.0), p(-0.5, -0.5), p(-0.25, -1.0), p(0.0, -0.5), p(0.0, 0.0)];
    let side = [p(0.0, 0.0), p(0.0, -0.5), p(0.5, -0.5), p(0.5, 0.0)];
    let roof = [p(-0.25, -1.0), p(0.25, -1.0), p(0.5, -0.5), p(0.0, -0.5)];
    out.body.polygon(&gable);
    out.body.polygon(&side);
    out.shade.polygon(&side);
    out.roof.polygon(&roof);
    for l in [&[gable[0], gable[1], gable[2]][..], &[gable[2], gable[3], gable[4]], &[roof[0], roof[1], roof[2], side[3]], &[side[1], side[2]], &[gable[0], side[3]]] {
        for q in l.windows(2) {
            out.ink.stroke(&[q[0], q[1]], |_| pen);
        }
    }
}

/// A tower with battlements, or with a pointed roof.
fn tower(out: &mut Drawing, at: DVec2, w: f64, h: f64, pen: f64, pointed: bool) {
    let p = |x: f64, y: f64| at + DVec2::new(x * w, y * h);
    let line = |out: &mut Drawing, l: &[DVec2]| l.windows(2).for_each(|q| out.ink.stroke(&[q[0], q[1]], |_| pen));
    let walls = [p(-0.5, 0.0), p(-0.5, -1.0), p(0.5, -1.0), p(0.5, 0.0)];
    out.body.polygon(&walls);
    out.shade.polygon(&[p(0.08, 0.0), p(0.08, -1.0), p(0.5, -1.0), p(0.5, 0.0)]);
    line(out, &walls);
    if pointed {
        let top = at + DVec2::new(0.0, -h - w * 1.25);
        let roof = [p(-0.72, -1.0), top, p(0.72, -1.0)];
        out.roof.polygon(&roof);
        line(out, &[roof[0], roof[1], roof[2], roof[0]]);
    } else {
        let y = |up: f64| DVec2::new(0.0, -h - up * w);
        let x = |x: f64| DVec2::new(x * w, 0.0);
        let b: Vec<DVec2> = [(-0.65, 0.0), (-0.65, 0.42), (-0.35, 0.42), (-0.35, 0.2), (-0.15, 0.2), (-0.15, 0.42), (0.15, 0.42), (0.15, 0.2), (0.35, 0.2), (0.35, 0.42), (0.65, 0.42), (0.65, 0.0)].into_iter().map(|(u, v)| at + x(u) + y(v)).collect();
        out.body.polygon(&b);
        line(out, &b);
        line(out, &[b[0], b[11]]);
    }
    out.ink.stroke(&[p(0.0, -0.62), p(0.0, -0.42)], |_| pen * 1.4);
}

fn town(at: DVec2, s: Shape, class: u8, dice: &mut Dice) -> Drawing {
    let (w, h, pen) = (s.size, s.height, s.line);
    let mut out = Drawing::default();
    let p = |x: f64, y: f64| at + DVec2::new(x * w, y * h);
    match class {
        0 => house(&mut out, at, w * 0.8, h * 0.8, pen),
        1 => {
            house(&mut out, p(0.24, -0.12), w * 0.5, h * 0.62, pen);
            house(&mut out, p(-0.2, 0.0), w * 0.56, h * 0.72, pen);
        }
        2 => {
            house(&mut out, p(-0.28, -0.14), w * 0.38, h * 0.5, pen);
            tower(&mut out, p(0.03, -0.08), w * 0.17, h * 0.78, pen, true);
            house(&mut out, p(0.3, -0.05), w * 0.4, h * 0.5, pen);
            house(&mut out, p(-0.08, 0.05), w * 0.42, h * 0.48, pen);
        }
        _ => {
            tower(&mut out, p(-0.2, -0.12), w * 0.13, h * 0.9, pen, true);
            tower(&mut out, p(0.16, -0.12), w * 0.15, h * 1.05, pen, true);
            house(&mut out, p(-0.36, -0.08), w * 0.32, h * 0.5, pen);
            house(&mut out, p(0.38, -0.08), w * 0.32, h * 0.5, pen);
            house(&mut out, p(-0.02, 0.0), w * 0.36, h * 0.56, pen);
        }
    }
    _ = dice;
    out
}

fn castle(at: DVec2, s: Shape, dice: &mut Dice) -> Drawing {
    let (w, h, pen) = (s.size, s.height, s.line);
    let mut out = Drawing::default();
    let p = |x: f64, y: f64| at + DVec2::new(x * w, y * h);
    tower(&mut out, p(0.0, -0.1), w * 0.26, h * 0.95, pen, dice.chance(0.5));
    // The wall between the two towers in front, with its gate.
    let wall = [p(-0.36, 0.0), p(-0.36, -0.42), p(0.36, -0.42), p(0.36, 0.0)];
    out.body.polygon(&wall);
    for q in [[wall[1], wall[2]], [wall[0], wall[3]]] {
        out.ink.stroke(&q, |_| pen);
    }
    out.ink.polygon(&[p(-0.07, 0.0), p(-0.07, -0.2), p(0.0, -0.28), p(0.07, -0.2), p(0.07, 0.0)]);
    tower(&mut out, p(-0.38, 0.02), w * 0.2, h * 0.62, pen, false);
    tower(&mut out, p(0.38, 0.02), w * 0.2, h * 0.62, pen, false);
    out
}
