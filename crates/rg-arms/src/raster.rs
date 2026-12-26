//! Shapes to pixels.

use crate::draw::Shape;
use crate::{Arms, Rgb, shapes, shield_line};
use glam::{DVec2, dvec2};

/// Samples per pixel, in each direction.
const FINE: usize = 4;
pub const INK: Rgb = [30, 26, 24];
/// Width of the lines, in units of the shield (which is 100 wide).
pub const LINE: f64 = 1.1;
pub const RIM: f64 = 2.4;
/// The part of the plane that a picture shows: a little more than the shield.
pub const HALF: DVec2 = dvec2(52.0, 62.0);

/// An RGBA picture (not premultiplied), transparent around the shield. `width` pixels wide, the
/// height is returned.
pub fn raster(a: &Arms, width: usize) -> (usize, Vec<u8>) {
    let height = (width as f64 * HALF.y / HALF.x).round() as usize;
    let (w, h) = (width * FINE, height * FINE);
    let to = |p: DVec2| (p + HALF) * (w as f64 / (2.0 * HALF.x));
    let mut plane: Vec<Option<Rgb>> = vec![None; w * h];
    let mut paint = |lines: &[Vec<DVec2>], colour: Rgb| fill(lines, w, h, |i| plane[i] = Some(colour));
    // On small pictures the thin lines would be most of what one sees of a charge.
    let is_small = width < 64;
    for Shape { lines, fill, inked } in shapes(a) {
        let lines: Vec<Vec<DVec2>> = lines.iter().map(|l| l.iter().map(|p| to(*p)).collect()).collect();
        paint(&lines, fill);
        if inked && !is_small {
            strokes(&lines, LINE * w as f64 / (2.0 * HALF.x)).iter().for_each(|s| paint(std::slice::from_ref(s), INK));
        }
    }
    let rim: Vec<Vec<DVec2>> = vec![shield_line(a.shield).into_iter().map(to).collect()];
    let mut is_in = vec![false; w * h];
    fill(&rim, w, h, |i| is_in[i] = true);
    for (p, is_in) in plane.iter_mut().zip(is_in) {
        *p = p.filter(|_| is_in);
    }
    for s in strokes(&rim, RIM * w as f64 / (2.0 * HALF.x)) {
        fill(&[s], w, h, |i| plane[i] = Some(INK));
    }
    let mut out = Vec::with_capacity(width * height * 4);
    for y in 0..height {
        for x in 0..width {
            let samples = (0..FINE * FINE).filter_map(|k| plane[(y * FINE + k / FINE) * w + x * FINE + k % FINE]);
            let (mut sum, mut n) = ([0u32; 3], 0u32);
            for s in samples {
                (0..3).for_each(|c| sum[c] += s[c] as u32);
                n += 1;
            }
            out.extend(sum.map(|s| (s / n.max(1)) as u8));
            out.push((255 * n / (FINE * FINE) as u32) as u8);
        }
    }
    (height, out)
}

/// Calls `put` for every sample inside an odd number of the lines.
fn fill(lines: &[Vec<DVec2>], w: usize, h: usize, mut put: impl FnMut(usize)) {
    let points = || lines.iter().flatten();
    let (low, high) = (points().map(|p| p.y).fold(f64::INFINITY, f64::min), points().map(|p| p.y).fold(f64::NEG_INFINITY, f64::max));
    let mut cuts: Vec<f64> = Vec::new();
    for y in low.max(0.0) as usize..(high.max(0.0).ceil() as usize).min(h) {
        let at = y as f64 + 0.5;
        cuts.clear();
        for line in lines {
            for (k, a) in line.iter().enumerate() {
                let b = line[(k + 1) % line.len()];
                if (a.y > at) != (b.y > at) {
                    cuts.push(a.x + (at - a.y) / (b.y - a.y) * (b.x - a.x));
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        for c in cuts.chunks_exact(2) {
            let (from, to) = ((c[0] - 0.5).ceil().max(0.0) as usize, ((c[1] - 0.5).ceil().max(0.0) as usize).min(w));
            (from..to).for_each(|x| put(y * w + x));
        }
    }
}

/// Lines of this width as boxes, a little longer than each piece so that corners close.
fn strokes(lines: &[Vec<DVec2>], width: f64) -> Vec<Vec<DVec2>> {
    let mut out = Vec::new();
    for line in lines {
        for (k, &a) in line.iter().enumerate() {
            let b = line[(k + 1) % line.len()];
            let Some(along) = (b - a).try_normalize() else { continue };
            let (along, across) = (along * width * 0.3, along.perp() * width * 0.5);
            out.push(vec![a - along - across, b + along - across, b + along + across, a - along + across]);
        }
    }
    out
}
