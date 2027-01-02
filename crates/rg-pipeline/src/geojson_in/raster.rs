//! Land areas as a picture of the whole world, which is what the coast mask is made of.

use super::{LonLat, Polygon};

pub const WIDTH: usize = 4096;
pub const HEIGHT: usize = WIDTH / 2;
/// Scan lines per row of pixels.
const FINE: usize = 4;

/// Each pixel's share of land, 0..1; row 0 is the north, column 0 begins at 180° W. Each area is
/// drawn by itself and added, so that neighbors (Azgaar's cells) close up without a seam and areas
/// that overlap aren't cut out of each other.
pub fn coverage(land: &[Polygon]) -> Vec<f32> {
    let mut out = vec![0f32; WIDTH * HEIGHT];
    let px = |p: LonLat| ((p[0] + 180.0) / 360.0 * WIDTH as f64, (90.0 - p[1]) / 180.0 * (HEIGHT * FINE) as f64);
    let mut cuts: Vec<(u32, f64)> = Vec::new();
    for poly in land {
        cuts.clear();
        for ring in poly {
            for k in 0..ring.len() {
                let (a, b) = (px(ring[k]), px(ring[(k + 1) % ring.len()]));
                let (top, low) = if a.1 < b.1 { (a, b) } else { (b, a) };
                // Scan lines lie in the middle of their strip.
                let first = (top.1 - 0.5).ceil().max(0.0) as usize;
                let end = ((low.1 - 0.5).ceil().max(0.0) as usize).min(HEIGHT * FINE);
                for y in first..end {
                    let t = (y as f64 + 0.5 - top.1) / (low.1 - top.1);
                    cuts.push((y as u32, top.0 + t * (low.0 - top.0)));
                }
            }
        }
        cuts.sort_by(|p, q| p.0.cmp(&q.0).then(p.1.total_cmp(&q.1)));
        // Inside is between the first and second cut of a line, the third and fourth…
        for pair in cuts.chunks_exact(2).filter(|p| p[0].0 == p[1].0) {
            let row = pair[0].0 as usize / FINE * WIDTH;
            fill(&mut out[row..row + WIDTH], pair[0].1, pair[1].1);
        }
    }
    out.iter_mut().for_each(|c| *c = c.min(1.0));
    out
}

/// Add one scan line's stretch, which may run past the edges of the map.
fn fill(row: &mut [f32], from: f64, to: f64) {
    let w = WIDTH as f64;
    let to = to.min(from + w);
    let mut add = |from: f64, to: f64| {
        for (x, pixel) in row.iter_mut().enumerate().take(to.ceil() as usize).skip(from.floor() as usize) {
            let share = to.min(x as f64 + 1.0) - from.max(x as f64);
            *pixel += (share.max(0.0) / FINE as f64) as f32;
        }
    };
    let turns = (from / w).floor() * w;
    let (from, to) = (from - turns, to - turns);
    add(from, to.min(w));
    if to > w {
        add(0.0, to - w);
    }
}

pub fn png(coverage: &[f32]) -> Result<Vec<u8>, String> {
    let bytes: Vec<u8> = coverage.iter().map(|c| (c * 255.0).round() as u8).collect();
    let mut out = Vec::new();
    let mut enc = png::Encoder::new(&mut out, WIDTH as u32, HEIGHT as u32);
    enc.set_color(png::ColorType::Grayscale);
    enc.set_depth(png::BitDepth::Eight);
    enc.write_header().and_then(|mut w| w.write_image_data(&bytes)).map_err(|e| format!("The coast can't be kept: {e}"))?;
    Ok(out)
}
