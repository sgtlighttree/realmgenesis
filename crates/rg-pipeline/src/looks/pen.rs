//! Drawing by hand: lines that swell and taper like a pen's, a little unsteady. Everything becomes
//! filled shapes, so it looks the same in every program and can be changed point by point.

use super::trace::even;
use glam::DVec2;
use rg_geo::DetMath;
use std::fmt::Write;

/// Random numbers that belong to a place: the same place always gets the same drawing.
#[derive(Clone, Debug)]
pub struct Dice(u32);

impl Dice {
    pub fn new(seed: u64, a: i64, b: i64) -> Self {
        let (x, _, _) = rg_noise::pcg3d(rg_noise::salt(seed, 0x10_0C5), a as u32, b as u32);
        Self(x)
    }

    /// 0..1
    pub fn unit(&mut self) -> f64 {
        let (x, y, _) = rg_noise::pcg3d(self.0, 0x9E37_79B9, 0x51ED);
        self.0 = x;
        y as f64 / u32::MAX as f64
    }

    pub fn range(&mut self, from: f64, to: f64) -> f64 {
        from + (to - from) * self.unit()
    }

    /// Around 0, at most `by` away, most often close.
    pub fn off(&mut self, by: f64) -> f64 {
        (self.unit() + self.unit() - 1.0) * by
    }

    pub fn chance(&mut self, share: f64) -> bool {
        self.unit() < share
    }
}

/// The text of a path (`d` in SVG).
#[derive(Clone, Debug, Default)]
pub struct Path(pub String);

/// Two decimals: a hundredth of a point is far finer than any print.
pub fn num(v: f64) -> String {
    let s = format!("{v:.2}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" || s.is_empty() { "0".into() } else { s.into() }
}

impl Path {
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    fn point(&mut self, letter: &str, p: DVec2) {
        write!(self.0, "{letter}{} {}", num(p.x), num(p.y)).expect("writing to a String");
    }

    pub fn polygon(&mut self, points: &[DVec2]) {
        self.lines(points);
        if points.len() > 1 {
            self.0.push('Z');
        }
    }

    pub fn lines(&mut self, points: &[DVec2]) {
        for (k, &p) in points.iter().enumerate() {
            self.point(if k == 0 { "M" } else { "L" }, p);
        }
    }

    /// A round closed shape that leans on these points.
    pub fn blob(&mut self, points: &[DVec2]) {
        if points.len() < 3 {
            return;
        }
        // Long straight pieces stay where they are: only their ends are rounded.
        let mut all = Vec::with_capacity(points.len());
        for (k, &p) in points.iter().enumerate() {
            let next = points[(k + 1) % points.len()];
            all.push(p);
            let long = p.distance(next);
            if long > 9.0 {
                all.extend([p.lerp(next, 2.0 / long), p.lerp(next, 1.0 - 2.0 / long)]);
            }
        }
        let (points, n) = (&all, all.len());
        self.point("M", points[n - 1].midpoint(points[0]));
        for k in 0..n {
            self.point("Q", points[k]);
            self.point(" ", points[k].midpoint(points[(k + 1) % n]));
        }
        self.0.push('Z');
    }

    /// A cloud: round bumps between the `notches`, each bulging out towards its point in `bumps`.
    pub fn scallops(&mut self, notches: &[DVec2], bumps: &[DVec2]) {
        self.point("M", notches[0]);
        for (k, &b) in bumps.iter().enumerate() {
            self.point("Q", b);
            self.point(" ", notches[(k + 1) % notches.len()]);
        }
        self.0.push('Z');
    }

    /// An open round line from the first point to the last.
    pub fn curve(&mut self, points: &[DVec2]) {
        let n = points.len();
        if n < 3 {
            return self.lines(points);
        }
        self.point("M", points[0]);
        for k in 1..n - 1 {
            self.point("Q", points[k]);
            self.point(" ", if k + 2 == n { points[n - 1] } else { points[k].midpoint(points[k + 1]) });
        }
    }

    /// A stroke of the pen along `points`; `width(t)` is how wide it is, `t` from 0 to 1.
    pub fn stroke(&mut self, points: &[DVec2], width: impl Fn(f64) -> f64) {
        let n = points.len();
        if n < 2 {
            return;
        }
        let (mut left, mut right) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for k in 0..n {
            let along = (points[(k + 1).min(n - 1)] - points[k.saturating_sub(1)]).normalize_or_zero();
            let side = along.perp() * width(k as f64 / (n - 1) as f64) * 0.5;
            left.push(points[k] + side);
            right.push(points[k] - side);
        }
        right.reverse();
        // Round along the line, sharp at its ends.
        self.curve(&left);
        let mut back = Path::default();
        back.curve(&right);
        self.0.push('L');
        self.0.push_str(&back.0[1..]);
        self.0.push('Z');
    }
}

/// Width of a pen stroke that begins and ends in a point.
pub fn both_ends(width: f64) -> impl Fn(f64) -> f64 {
    move |t| width * (0.15 + 0.85 * (4.0 * t * (1.0 - t)).max(0.0).sqrt())
}

/// Width of a pen stroke that begins full and runs out.
pub fn running_out(width: f64) -> impl Fn(f64) -> f64 {
    move |t| width * (1.0 - 0.9 * t * t)
}

/// The same line drawn by a hand that isn't quite steady: `by` points off at most.
pub fn shaky(line: &[DVec2], step: f64, by: f64, dice: &mut Dice) -> Vec<DVec2> {
    let mut out = even(line, step);
    let n = out.len();
    let mut drift = DVec2::ZERO;
    for p in out.iter_mut().take(n.saturating_sub(1)).skip(1) {
        drift = drift * 0.6 + DVec2::new(dice.off(by), dice.off(by)) * 0.8;
        *p += drift;
    }
    out
}

/// Points on a part of an ellipse, from angle `a` to `b` (degrees, 0 = right, clockwise).
pub fn arc(centre: DVec2, radius: DVec2, a: f64, b: f64, count: usize) -> Vec<DVec2> {
    (0..=count)
        .map(|k| {
            let (s, c) = (a + (b - a) * k as f64 / count as f64).to_radians().sin_cos_det();
            centre + radius * DVec2::new(c, s)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_same_place_gets_the_same_drawing() {
        let draw = |a: i64| {
            let mut dice = Dice::new(7, a, -3);
            let mut p = Path::default();
            p.stroke(&shaky(&[DVec2::ZERO, DVec2::new(10.0, 4.0)], 1.0, 0.3, &mut dice), both_ends(1.0));
            p.0
        };
        assert_eq!(draw(5), draw(5));
        assert_ne!(draw(5), draw(6));
        assert!(draw(5).starts_with('M') && draw(5).ends_with('Z') && !draw(5).contains("NaN"));
        let mut dice = Dice::new(1, 0, 0);
        let mean = (0..2000).map(|_| dice.unit()).sum::<f64>() / 2000.0;
        assert!((mean - 0.5).abs() < 0.03, "{mean}");
    }
}
