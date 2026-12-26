//! The pictures on the shields, drawn by us. Each is a few parts, back to front, in a square from
//! -50 to 50 with y down. A part is a set of closed lines; what an even number of them encloses
//! is a hole. The text is SVG path data with the commands M, L, Q, C and Z in capitals, so a
//! drawing from Illustrator can be pasted in.

use crate::Charge;
use glam::{DVec2, dvec2};
use rg_geo::DetMath;
use std::f64::consts::{PI, TAU};

pub type Contours = Vec<Vec<DVec2>>;

pub fn parts(charge: Charge) -> Vec<Contours> {
    match charge {
        Charge::Anchor => vec![
            path("M-4 -28 L4 -28 L4 33 Q22 30 30 12 L21 15 L38 -5 L47 19 L39 15 Q30 45 0 50 Q-30 45 -39 15 L-47 19 L-38 -5 L-21 15 L-30 12 Q-22 30 -4 33 Z"),
            path("M-25 -25 L25 -25 L25 -17 L-25 -17 Z"),
            ring(0.0, -39.0, 10.0, 5.5),
        ],
        Charge::Annulet => vec![ring(0.0, 0.0, 42.0, 25.0)],
        Charge::Arrow => vec![path("M-4 -36 L4 -36 L4 46 L-4 46 Z"), path("M-16 -24 L0 -50 L16 -24 L0 -32 Z"), both("M4 18 L17 8 L17 38 L4 50 Z")],
        Charge::Axe => vec![path("M-4 -46 L4 -46 L4 50 L-4 50 Z"), path("M4 -34 Q20 -34 32 -46 Q46 -20 32 8 Q20 -8 4 -8 Z")],
        Charge::Bell => vec![circle(0.0, 38.0, 8.0), path("M-38 32 Q-24 18 -22 -8 Q-20 -36 0 -38 Q20 -36 22 -8 Q24 18 38 32 Z"), ring(0.0, -44.0, 7.0, 3.0)],
        Charge::Billet => vec![path("M-20 -38 L20 -38 L20 38 L-20 38 Z")],
        Charge::Book => vec![path("M-46 -28 Q-22 -38 0 -28 Q22 -38 46 -28 L46 34 Q22 24 0 34 Q-22 24 -46 34 Z M-1.2 -23 L1.2 -23 L1.2 28 L-1.2 28 Z M-36 -18 L-10 -18 L-10 -15 L-36 -15 Z M-36 -4 L-10 -4 L-10 -1 L-36 -1 Z M-36 10 L-10 10 L-10 13 L-36 13 Z M10 -18 L36 -18 L36 -15 L10 -15 Z M10 -4 L36 -4 L36 -1 L10 -1 Z M10 10 L36 10 L36 13 L10 13 Z")],
        Charge::Bow => vec![path("M-14 -48 L-12 -48 L-12 48 L-14 48 Z"), path("M-16 -50 C32 -30 32 30 -16 50 L-18 44 C16 26 16 -26 -18 -44 Z"), path("M-40 -2 L34 -2 L34 2 L-40 2 Z"), path("M32 -8 L50 0 L32 8 L36 0 Z"), path("M-50 -8 L-38 -8 L-30 0 L-38 8 L-50 8 L-43 0 Z")],
        Charge::Bridge => vec![path("M-50 -24 L-44 -24 L-44 -18 L-34 -18 L-34 -24 L-22 -24 L-22 -18 L-12 -18 L-12 -24 L12 -24 L12 -18 L22 -18 L22 -24 L34 -24 L34 -18 L44 -18 L44 -24 L50 -24 L50 34 L43 34 Q43 2 25 2 Q7 2 7 34 L-7 34 Q-7 2 -25 2 Q-43 2 -43 34 L-50 34 Z")],
        Charge::Castle => vec![
            path("M-17 -10 L-10 -10 L-10 -18 L-3 -18 L-3 -10 L3 -10 L3 -18 L10 -18 L10 -10 L17 -10 L17 46 L-17 46 Z M-9 46 L-9 22 Q-9 11 0 11 Q9 11 9 22 L9 46 Z"),
            both("M16 -34 L16 -44 L24 -44 L24 -36 L30 -36 L30 -44 L38 -44 L38 -36 L43 -36 L43 -44 L50 -44 L50 -28 L46 -24 L48 46 L17 46 L20 -24 L16 -28 Z M30 -12 L36 -12 L36 2 L30 2 Z"),
        ],
        Charge::Crescent => vec![path("M-34 -34 C-66 18 -26 48 0 48 C26 48 66 18 34 -34 C36 10 14 20 0 20 C-14 20 -36 10 -34 -34 Z")],
        Charge::Crown => vec![path("M-40 34 L-47 -20 L-24 4 L0 -34 L24 4 L47 -20 L40 34 Z M-37 20 L37 20 L37 24 L-37 24 Z"), circle(-47.0, -24.0, 5.5), circle(0.0, -39.0, 5.5), circle(47.0, -24.0, 5.5)],
        Charge::Cup => vec![path("M-29 -46 L29 -46 Q30 -4 6 4 L6 28 Q22 32 26 46 L-26 46 Q-22 32 -6 28 L-6 4 Q-30 -4 -29 -46 Z M-23 -40 L-23 -36 L23 -36 L23 -40 Z"), path("M-12 10 L12 10 L12 18 L-12 18 Z")],
        Charge::Fish => vec![path("M-49 2 Q-20 -28 20 -7 L46 -24 Q36 0 46 24 L20 9 Q-20 30 -49 2 Z M-24 -13 Q-14 2 -24 16 Q-18 2 -24 -13 Z M2 -6 Q12 2 2 9 Q6 2 2 -6 Z M-12 -9 Q-2 2 -12 12 Q-8 2 -12 -9 Z").into_iter().chain(circle(-35.0, -1.0, 2.6)).collect()],
        Charge::Flame => vec![path("M0 50 Q-36 46 -34 12 Q-32 -8 -18 -22 Q-20 -6 -9 -2 Q-16 -30 6 -50 Q4 -30 18 -14 Q23 -20 21 -30 Q38 -8 34 14 Q32 46 0 50 Z M0 41 Q-15 37 -14 22 Q-6 26 -2 8 Q15 20 13 30 Q11 39 0 41 Z")],
        Charge::FleurDeLis => vec![
            both("M7 10 C9 -14 20 -32 36 -28 C52 -23 50 2 34 4 C39 -5 37 -14 30 -14 C22 -14 20 0 20 10 Z"),
            both("M7 18 L19 18 C19 28 26 34 35 29 C31 45 10 42 7 18 Z"),
            path("M0 -50 C17 -30 17 -8 7 10 L-7 10 C-17 -8 -17 -30 0 -50 Z"),
            path("M-7 18 L7 18 C7 32 5 42 0 50 C-5 42 -7 32 -7 18 Z"),
            path("M-24 9 L24 9 L24 19 L-24 19 Z"),
        ],
        Charge::Grapes => {
            let rows = [(-22.0, 4), (-8.0, 5), (6.0, 4), (20.0, 3), (33.0, 2), (44.0, 1)];
            let berries = rows.into_iter().flat_map(|(y, n)| (0..n).map(move |k| circle(15.0 * (k as f64 - (n - 1) as f64 / 2.0), y, 8.6)));
            [path("M-3 -26 L-6 -50 L2 -50 L3 -26 Z"), path("M2 -34 Q8 -52 24 -46 Q34 -50 40 -38 Q32 -24 20 -28 Q10 -22 2 -34 Z")].into_iter().chain(berries).collect()
        }
        Charge::Hammer => vec![path("M-5 -24 L5 -24 L6 50 L-6 50 Z"), path("M-32 -44 L18 -44 L40 -32 L18 -20 L-32 -20 Z")],
        Charge::Horn => vec![
            path("M-40 -30 Q-6 -62 26 -14 L22 -12 Q-6 -54 -37 -26 Z"),
            path("M-49 -30 L-38 -34 C-32 -2 -8 10 18 -6 L12 -18 L50 -22 L40 24 L32 14 C-6 46 -46 18 -49 -30 Z M-36 2 L-26 -7 L-23 -4 L-33 5 Z M8 2 L20 23 L16 25 L4 4 Z"),
        ],
        Charge::Horseshoe => {
            let nails = [(-33.0, 12.0), (-35.0, -6.0), (-29.0, -24.0), (33.0, 12.0), (35.0, -6.0), (29.0, -24.0)];
            vec![path("M-14 48 L-32 44 C-56 -10 -38 -48 0 -48 C38 -48 56 -10 32 44 L14 48 C36 0 25 -28 0 -28 C-25 -28 -36 0 -14 48 Z").into_iter().chain(nails.into_iter().flat_map(|(x, y)| circle(x, y, 2.6))).collect()]
        }
        Charge::Key => vec![path("M-6 -12 L6 -12 L6 50 L-6 50 Z"), path("M6 22 L28 22 L28 30 L17 30 L17 36 L28 36 L28 45 L6 45 Z"), ring(0.0, -29.0, 21.0, 10.0)],
        Charge::Leaf => vec![path("M-2 50 L-2 34 Q-14 39 -16 28 Q-29 26 -25 14 Q-37 6 -27 -4 Q-35 -17 -21 -20 Q-24 -36 -9 -34 Q-5 -46 0 -49 Q5 -46 9 -34 Q24 -36 21 -20 Q35 -17 27 -4 Q37 6 25 14 Q29 26 16 28 Q14 39 2 34 L2 50 Z M-1.3 28 L0 -34 L1.3 28 Z")],
        Charge::Lozenge => vec![path("M0 -46 L30 0 L0 46 L-30 0 Z")],
        Charge::Mountain => vec![path("M-50 38 L-27 -8 L-15 12 L3 -38 L22 10 L32 -8 L50 38 Z"), path("M3 -38 L11.5 -16 L6 -20 L2 -13 L-1 -20 L-5 -16 Z")],
        Charge::Pick => vec![path("M-5 -40 L5 -40 L6 50 L-6 50 Z"), path("M-49 -12 Q0 -66 49 -12 Q0 -38 -49 -12 Z")],
        Charge::PineTree => vec![path("M-5 26 L5 26 L5 50 L-5 50 Z"), path("M0 -50 L17 -24 L9 -24 L26 2 L15 2 L34 32 L-34 32 L-15 2 L-26 2 L-9 -24 L-17 -24 Z")],
        Charge::Rose => {
            let at = |k: usize, r: f64, by: f64| turn(dvec2(0.0, -r), TAU * (k as f64 + by) / 5.0);
            let sepal = |k: usize| vec![[(-5.0, 30.0), (0.0, 49.0), (5.0, 30.0)].map(|(x, y): (f64, f64)| turn(dvec2(x, -y), TAU * (k as f64 + 0.5) / 5.0)).to_vec()];
            let petals = (0..5).map(|k| circle(at(k, 26.0, 0.0).x, at(k, 26.0, 0.0).y, 19.0));
            (0..5).map(sepal).chain(petals).chain([circle(0.0, 0.0, 12.0)]).collect()
        }
        Charge::Roundel => vec![circle(0.0, 0.0, 38.0)],
        Charge::Sheaf => {
            let ear = |k: i32| vec![path("M-2 8 L-2 -22 Q-9 -34 0 -50 Q9 -34 2 -22 L2 8 Z")[0].iter().map(|&p| turn(p, k as f64 * 0.27)).collect()];
            let mut out = vec![path("M-9 6 L-24 48 L-12 44 L-6 50 L0 45 L6 50 L12 44 L24 48 L9 6 Z")];
            out.extend([-3, 3, -2, 2, -1, 1, 0].map(ear));
            out.push(path("M-15 4 L15 4 L15 13 L-15 13 Z"));
            out
        }
        Charge::Shell => vec![
            path("M-15 32 L15 32 L22 46 L-22 46 Z"),
            path("M-12 38 Q-54 12 -47 -14 L-40 -22 L-37 -32 L-26 -36 L-20 -44 L-8 -43 L0 -48 L8 -43 L20 -44 L26 -36 L37 -32 L40 -22 L47 -14 Q54 12 12 38 Z M-1 30 L-2.6 -38 L2.6 -38 L1 30 Z M-5 30 L-22 -32 L-17 -35 L-3 30 Z M5 30 L22 -32 L17 -35 L3 30 Z M-8 30 L-39 -14 L-35 -19 L-6 30 Z M8 30 L39 -14 L35 -19 L6 30 Z"),
        ],
        Charge::Ship => vec![
            path("M-2.5 22 L-2.5 -48 L2.5 -48 L2.5 22 Z"),
            path("M2.5 -50 L26 -44 L2.5 -38 Z"),
            path("M-28 -33 L28 -33 Q38 -12 28 10 Q0 18 -28 10 Q-18 -12 -28 -33 Z"),
            path("M-50 6 L-34 10 L-34 20 Q0 26 34 20 L34 10 L50 6 Q46 42 22 46 L-22 46 Q-46 42 -50 6 Z M-38 28 Q0 36 38 28 L37 31 Q0 39 -37 31 Z"),
        ],
        Charge::Sickle => vec![path("M-4 14 C-46 4 -42 -50 8 -50 C36 -50 46 -26 46 -14 C36 -34 22 -39 6 -37 C-22 -34 -20 -2 4 8 Z"), path("M-9 10 L5 5 L13 44 Q6 52 -2 47 Z")],
        Charge::Star => vec![star(5, 49.0, 19.0)],
        Charge::Sun => vec![star(16, 50.0, 28.0), circle(0.0, 0.0, 23.0)],
        Charge::Sword => vec![path("M-7 18 L-7 -38 L0 -50 L7 -38 L7 18 Z M-1.2 14 L-1.2 -32 L1.2 -32 L1.2 14 Z"), path("M-4.5 22 L4.5 22 L4.5 40 L-4.5 40 Z"), path("M-26 13 L26 13 L26 23 L-26 23 Z"), circle(0.0, 43.0, 7.5)],
        Charge::Tower => vec![path("M-26 48 L-22 -18 L-31 -24 L-31 -48 L-19 -48 L-19 -38 L-6 -38 L-6 -48 L6 -48 L6 -38 L19 -38 L19 -48 L31 -48 L31 -24 L22 -18 L26 48 Z M-9 48 L-9 24 Q-9 12 0 12 Q9 12 9 24 L9 48 Z M-4 -12 L4 -12 L4 2 L-4 2 Z")],
        Charge::Tree => {
            let crown = [(-24.0, 0.0, 16.0), (24.0, 0.0, 16.0), (-19.0, -20.0, 16.0), (19.0, -20.0, 16.0), (0.0, -32.0, 17.0), (-9.0, 4.0, 14.0), (10.0, 4.0, 14.0), (0.0, -12.0, 17.0)];
            [path("M-5 8 L5 8 L8 38 Q14 46 26 49 L-26 49 Q-14 46 -8 38 Z")].into_iter().chain(crown.map(|(x, y, r)| circle(x, y, r))).collect()
        }
        Charge::Trefoil => vec![path("M-3 0 L3 0 Q4 30 16 46 L8 50 Q-4 30 -3 0 Z"), circle(-19.0, 5.0, 17.0), circle(19.0, 5.0, 17.0), circle(0.0, -26.0, 18.0)],
        Charge::Wheel => {
            let spoke = |k: usize| vec![[(-3.0, 8.0), (-3.0, 40.0), (3.0, 40.0), (3.0, 8.0)].map(|(x, y): (f64, f64)| turn(dvec2(x, -y), TAU * k as f64 / 8.0)).to_vec()];
            (0..8).map(spoke).chain([ring(0.0, 0.0, 48.0, 37.0), ring(0.0, 0.0, 13.0, 5.0)]).collect()
        }
    }
}

/// `p` turned by `angle`, clockwise as y is down.
pub fn turn(p: DVec2, angle: f64) -> DVec2 {
    let (s, c) = angle.sin_cos_det();
    dvec2(p.x * c - p.y * s, p.x * s + p.y * c)
}

pub fn circle(x: f64, y: f64, r: f64) -> Contours {
    let n = (12.0 + r * 0.9) as usize;
    vec![(0..n).map(|k| dvec2(x, y) + turn(dvec2(0.0, -r), TAU * k as f64 / n as f64)).collect()]
}

fn ring(x: f64, y: f64, outer: f64, inner: f64) -> Contours {
    [circle(x, y, outer), circle(x, y, inner)].concat()
}

fn star(points: usize, outer: f64, inner: f64) -> Contours {
    let corner = |k: usize| turn(dvec2(0.0, if k.is_multiple_of(2) { -outer } else { -inner }), PI * k as f64 / points as f64);
    vec![(0..2 * points).map(corner).collect()]
}

/// The path and its mirror image.
fn both(d: &str) -> Contours {
    let right = path(d);
    let left = right.iter().map(|c| c.iter().map(|p| dvec2(-p.x, p.y)).collect());
    let left: Contours = left.collect();
    [right, left].concat()
}

/// Closed lines from SVG path data. Panics on anything but M, L, Q, C and Z: the texts are ours.
fn path(d: &str) -> Contours {
    let mut out: Contours = Vec::new();
    let spaced: String = d.chars().flat_map(|c| if c.is_ascii_alphabetic() { vec![' ', c, ' '] } else { vec![if c == ',' { ' ' } else { c }] }).collect();
    let mut words = spaced.split_whitespace().peekable();
    let mut command = "";
    while let Some(w) = words.peek().copied() {
        if w.starts_with(|c: char| c.is_ascii_alphabetic()) {
            command = w;
            words.next();
            if command == "Z" {
                continue;
            }
        }
        let mut point = || {
            let mut number = || words.next().and_then(|n| n.parse::<f64>().ok()).expect("a number in a path");
            dvec2(number(), number())
        };
        let last = out.last().and_then(|c| c.last()).copied();
        match command {
            "M" => {
                let p = point();
                out.push(vec![p]);
            }
            "L" => {
                let p = point();
                out.last_mut().expect("a path begins with M").push(p);
            }
            "Q" | "C" => {
                let (a, first) = (last.expect("a path begins with M"), point());
                // With one handle it is the same as with two, each two thirds of the way to it.
                let (b, c, d) = if command == "C" {
                    (first, point(), point())
                } else {
                    let d = point();
                    (a.lerp(first, 2.0 / 3.0), d.lerp(first, 2.0 / 3.0), d)
                };
                let on = |t: f64| a * ((1.0 - t) * (1.0 - t) * (1.0 - t)) + b * (3.0 * t * (1.0 - t) * (1.0 - t)) + c * (3.0 * t * t * (1.0 - t)) + d * (t * t * t);
                out.last_mut().expect("a path begins with M").extend((1..=STEPS).map(|k| on(k as f64 / STEPS as f64)));
            }
            _ => panic!("a path with {command}"),
        }
    }
    out
}

/// Straight pieces per curve.
const STEPS: usize = 10;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_fit_into_their_square() {
        for c in Charge::ALL {
            let points: Vec<DVec2> = parts(c).into_iter().flatten().flatten().collect();
            let high = points.iter().map(|p| p.abs().max_element()).fold(0.0, f64::max);
            assert!((38.0..=53.0).contains(&high), "{c:?}: {high}");
            assert!(points.iter().all(|p| p.is_finite()));
        }
        // A quadratic curve, written as a cubic one: its middle is where it should be.
        let q = &path("M0 0 Q10 20 20 0 Z")[0];
        assert!((q[STEPS / 2] - dvec2(10.0, 10.0)).length() < 1e-9);
    }
}
