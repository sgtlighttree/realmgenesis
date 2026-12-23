//! A map's own rivers (s10): where each cell's water goes, traced on the map's pixels.
//!
//! A cell is wider than most valleys. Its average dams them, and its lowest ground says nothing
//! about the ridge between two cells: on a map of the Philippines the Bicol river cut through
//! the hills to the wrong sea and Lake Lanao drained south. So the rivers are found at the
//! map's own detail first and only then handed to the cells, by the effective area method
//! (Yamazaki et al. 2009): a cell's river leaves through the pixel with the most water in the
//! cell's inner circle, and goes to the first inner circle it enters downstream. Water only
//! grows downstream, so the cells form a tree like the pixels do.
use crate::grid::Grid;
use crate::mask::{Placement, RasterMask};
use crate::util::par_map;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// No answer: off the map, at sea, or the river leaves the map.
pub const UNKNOWN: u32 = u32::MAX;
/// Set on the answer where the river reaches the sea: the node there may still count as land,
/// if the bay is narrower than a cell.
pub const AT_SEA: u32 = 1 << 31;
/// A map this coarse (pixels per cell) shows no valley narrower than a cell.
const MIN_CELL_PX: f64 = 2.0;

/// A pixel waiting in the flood: the lowest water first, then the one that came first, which
/// takes the short way across flats.
struct Wet {
    level: f32,
    turn: u32,
    pixel: u32,
}

impl Ord for Wet {
    fn cmp(&self, o: &Self) -> Ordering {
        o.level.total_cmp(&self.level).then(o.turn.cmp(&self.turn))
    }
}
impl PartialOrd for Wet {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl PartialEq for Wet {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Wet {}

/// Per grid node: the node its river goes to next (with [`AT_SEA`] if it ends there), or [`UNKNOWN`].
/// `None` if the map is too coarse to know better than the cells do.
pub fn downstream(m: &RasterMask, grid: &Grid, radius_m: f64) -> Option<Vec<u32>> {
    let spacing = grid.spacing_rad();
    if spacing * radius_m < MIN_CELL_PX * m.pixel_m(radius_m) {
        return None;
    }
    let (w, h) = (m.w as usize, m.h as usize);
    let wrap = matches!(m.place, Placement::WorldEquirect);
    let grey = |i: usize| if m.adjust.invert { 1.0 - m.data[i] } else { m.data[i] };
    let land = |i: usize| grey(i) > m.adjust.threshold;
    let neighbors = |i: usize| {
        let (x, y) = ((i % w) as i64, (i / w) as i64);
        (0..9).filter(|k| *k != 4).filter_map(move |k| {
            let (mut x, y) = (x + k % 3 - 1, y + k / 3 - 1);
            if wrap {
                x = x.rem_euclid(w as i64);
            }
            ((0..w as i64).contains(&x) && (0..h as i64).contains(&y)).then(|| y as usize * w + x as usize)
        })
    };

    // Flood the land from the sea and from the map's edge: every pixel drains to the one that
    // flooded it.
    let mut to = vec![UNKNOWN; w * h];
    let mut order: Vec<u32> = Vec::new();
    let mut heap = BinaryHeap::new();
    let mut turn = 0;
    for (i, to) in to.iter_mut().enumerate() {
        let (x, y) = (i % w, i / w);
        let edge = !wrap && (x == 0 || y == 0 || x + 1 == w || y + 1 == h);
        if (!land(i) && neighbors(i).any(land)) || (land(i) && edge) {
            *to = i as u32;
            heap.push(Wet { level: grey(i), turn, pixel: i as u32 });
            turn += 1;
        }
    }
    while let Some(Wet { level, pixel, .. }) = heap.pop() {
        order.push(pixel);
        for j in neighbors(pixel as usize) {
            if land(j) && to[j] == UNKNOWN {
                to[j] = pixel;
                heap.push(Wet { level: level.max(grey(j)), turn, pixel: j as u32 });
                turn += 1;
            }
        }
    }
    // Pixels upstream of each, itself included.
    let mut water = vec![1u32; w * h];
    for &i in order.iter().rev() {
        let r = to[i as usize];
        if r != i {
            water[r as usize] += water[i as usize];
        }
    }

    // The cell whose inner circle holds each pixel.
    let inner: Vec<u32> = par_map(w * h, |i| {
        if to[i] == UNKNOWN || !land(i) {
            return UNKNOWN;
        }
        let d = m.dir_of_pixel((i % w) as f64, (i / w) as f64, radius_m);
        let a = grid.nearest_node(d);
        if (d - grid.dir[a]).length() < 0.5 * spacing { a as u32 } else { UNKNOWN }
    });
    let mut outlet = vec![UNKNOWN; grid.n];
    for (i, &a) in inner.iter().enumerate().filter(|(_, a)| **a != UNKNOWN) {
        let best = &mut outlet[a as usize];
        if *best == UNKNOWN || water[i] > water[*best as usize] {
            *best = i as u32;
        }
    }
    Some(par_map(grid.n, |a| {
        if outlet[a] == UNKNOWN {
            return UNKNOWN;
        }
        let mut i = outlet[a] as usize;
        loop {
            let next = to[i] as usize;
            if next == i {
                return UNKNOWN; // off the map's edge
            }
            i = next;
            if !land(i) {
                return grid.nearest_node(m.dir_of_pixel((i % w) as f64, (i / w) as f64, radius_m)) as u32 | AT_SEA;
            }
            if inner[i] != UNKNOWN && inner[i] != a as u32 {
                return inner[i];
            }
        }
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mask::{Channel, Elevation, MaskAdjust};
    use std::sync::Arc;

    /// A low plain behind a ridge narrower than a cell: its water goes round to the open north,
    /// not through the ridge to the near sea in the west.
    #[test]
    fn rivers_go_round_a_narrow_ridge() {
        let (w, h) = (160usize, 160usize);
        let data: Vec<f32> = (0..w * h)
            .map(|i| {
                let (x, y) = (i % w, i / w);
                match (x, y) {
                    (0..20, _) | (_, 0..10) | (140.., _) | (_, 150..) => 0.0, // sea
                    (24..28, _) | (28.., 146..) => 0.8,                       // the ridge
                    _ => 0.2 + 0.0002 * y as f32 + 0.0005 * (x as f32 - 45.0).abs(),
                }
            })
            .collect();
        let place = Placement::Patch { center_deg: [0.0, 0.0], km_per_px: 5.0, rotation_deg: 0.0, projection: Default::default() };
        let adjust = MaskAdjust { threshold: 0.1, invert: false };
        let m = RasterMask {
            data: Arc::new(data),
            w: w as u32,
            h: h as u32,
            place,
            adjust,
            decode: Default::default(),
            channel_used: Channel::Brightness,
            enabled: true,
            name: String::new(),
            source: Arc::new(vec![]),
            source_kind: String::new(),
            step: 1,
            elevation: Some(Elevation::default()),
            heights: None,
            lakes: None,
        };
        let (grid, r) = (Grid::new(128), 6.371e6);
        let down = downstream(&m, &grid, r).unwrap();
        let at = |x: f64, y: f64| grid.nearest_node(m.dir_of_pixel(x, y, r));
        let mut a = at(45.0, 120.0);
        for _ in 0..200 {
            let next = down[a];
            assert_ne!(next, UNKNOWN);
            a = (next & !AT_SEA) as usize;
            if next & AT_SEA != 0 {
                break;
            }
        }
        let (_, y) = m.pixel(grid.dir[a], r).unwrap();
        assert!(y < 25.0, "ends at the northern sea, not at row {y}");
        assert!(downstream(&m, &Grid::new(1024), r).is_none(), "5 km pixels say nothing about 10 km cells");
    }
}
