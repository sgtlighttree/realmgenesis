//! Land mask and blurring on the climate grid.

use crate::grid::LatLonGrid;

/// Separable box blur: longitude wraps, latitude clamps at the poles. `radius` is in cells.
pub fn box_blur(src: &[f32], w: usize, h: usize, radius: usize) -> Vec<f32> {
    if radius == 0 {
        return src.to_vec();
    }
    let r = radius;
    let norm = 1.0 / (2 * r + 1) as f32;
    // Horizontal pass (wrapping): copy each row with `r` wrapped cells on both sides, then slide.
    let mut tmp = vec![0.0f32; w * h];
    let mut ext = vec![0.0f32; w + 2 * r];
    for y in 0..h {
        let row = &src[y * w..(y + 1) * w];
        for (k, e) in ext.iter_mut().enumerate() {
            *e = row[(k + w * (r / w + 1) - r) % w];
        }
        let mut sum: f32 = ext[..2 * r + 1].iter().sum();
        for x in 0..w {
            tmp[y * w + x] = sum * norm;
            if x + 1 < w {
                sum += ext[x + 2 * r + 1] - ext[x];
            }
        }
    }
    // Vertical pass (clamped), done row by row so memory access stays sequential.
    let mut out = vec![0.0f32; w * h];
    let mut sum = vec![0.0f32; w];
    let row_of = |j: isize| j.clamp(0, h as isize - 1) as usize;
    for j in -(r as isize)..=(r as isize) {
        let src_row = &tmp[row_of(j) * w..][..w];
        for (s, v) in sum.iter_mut().zip(src_row) {
            *s += v;
        }
    }
    for y in 0..h {
        for (o, s) in out[y * w..(y + 1) * w].iter_mut().zip(&sum) {
            *o = s * norm;
        }
        let add = &tmp[row_of(y as isize + r as isize + 1) * w..][..w];
        let sub = &tmp[row_of(y as isize - r as isize) * w..][..w];
        for ((s, a), b) in sum.iter_mut().zip(add).zip(sub) {
            *s += a - b;
        }
    }
    out
}

/// Land mask from a height grid: `height >= 0` is land.
pub fn land_mask(height_m: &LatLonGrid<f32>) -> Vec<bool> {
    height_m.data.iter().map(|&h| h >= 0.0).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn box_blur_preserves_constants_and_mean() {
        let (w, h) = (16usize, 8usize);
        let flat = vec![3.0f32; w * h];
        assert!(box_blur(&flat, w, h, 2).iter().all(|v| (v - 3.0).abs() < 1e-5));
        let mut spike = vec![0.0f32; w * h];
        spike[4 * w + 8] = 25.0;
        let b = box_blur(&spike, w, h, 2);
        assert!((b.iter().sum::<f32>() - 25.0).abs() < 1e-3);
    }
}
