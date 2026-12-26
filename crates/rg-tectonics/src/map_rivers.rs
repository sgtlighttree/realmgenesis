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
/// The rivers are traced on at least this many pixels across a cell; a coarser map is
/// enlarged (smoothly) first.
const MIN_CELL_PX: f64 = 2.0;
/// A map that would have to grow past this many pixels has far less detail than the grid.
const MAX_PIXELS: usize = 90_000_000;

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

/// Per grid node: the node its river goes to next, always a neighbour (with [`AT_SEA`]: the node
/// where it meets the sea, wherever that is), or [`UNKNOWN`]. `None` if the map is far coarser
/// than the grid.
pub fn downstream(m: &RasterMask, grid: &Grid, radius_m: f64) -> Option<Vec<u32>> {
    let spacing = grid.spacing_rad();
    let cell_px = spacing * radius_m / m.pixel_m(radius_m);
    let fine = (MIN_CELL_PX / cell_px).ceil().max(1.0) as usize; // enlarge by this
    let (w, h) = (m.w as usize * fine, m.h as usize * fine);
    if w * h > MAX_PIXELS {
        return None;
    }
    let wrap = matches!(m.place, Placement::WorldEquirect);
    // Pixel `i`'s position on the map as it came.
    let on_map = |i: usize| (((i % w) as f64 + 0.5) / fine as f64 - 0.5, ((i / w) as f64 + 0.5) / fine as f64 - 0.5);
    let enlarged = (fine > 1).then(|| {
        let raw = |x: i64, y: i64| {
            let x = if wrap { x.rem_euclid(m.w as i64) } else { x.clamp(0, m.w as i64 - 1) };
            m.data[y.clamp(0, m.h as i64 - 1) as usize * m.w as usize + x as usize]
        };
        par_map(w * h, |i| {
            let (x, y) = on_map(i);
            let (x0, y0) = (x.floor(), y.floor());
            let (fx, fy) = ((x - x0) as f32, (y - y0) as f32);
            let (x0, y0) = (x0 as i64, y0 as i64);
            let row = |y: i64| raw(x0, y) * (1.0 - fx) + raw(x0 + 1, y) * fx;
            row(y0) * (1.0 - fy) + row(y0 + 1) * fy
        })
    });
    let data: &[f32] = enlarged.as_deref().unwrap_or(&m.data);
    let grey = |i: usize| if m.adjust.invert { 1.0 - data[i] } else { data[i] };
    let land = |i: usize| grey(i) > m.adjust.threshold;
    let cell = |i: usize| {
        let (x, y) = on_map(i);
        let d = m.dir_of_pixel(x, y, radius_m);
        (grid.nearest_node(d), d)
    };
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
        let (a, d) = cell(i);
        if (d - grid.dir[a]).length() < 0.5 * spacing { a as u32 } else { UNKNOWN }
    });
    let mut outlet = vec![UNKNOWN; grid.n];
    for (i, &a) in inner.iter().enumerate().filter(|(_, a)| **a != UNKNOWN) {
        let best = &mut outlet[a as usize];
        if *best == UNKNOWN || water[i] > water[*best as usize] {
            *best = i as u32;
        }
    }
    // Follow the water from each cell's outlet: (next cell, the cell it crossed on the way there
    // if the two don't touch, water where it entered).
    let next: Vec<(u32, u32, u32)> = par_map(grid.n, |a| {
        let nothing = (UNKNOWN, UNKNOWN, 0);
        if outlet[a] == UNKNOWN {
            return nothing;
        }
        let touches = |a: usize, b: usize| a == b || grid.neighbors(a).contains(&(b as u32));
        let mut i = outlet[a] as usize;
        let mut between = UNKNOWN;
        loop {
            let to = to[i] as usize;
            if to == i {
                return nothing; // off the map's edge
            }
            i = to;
            let here = cell(i).0;
            if !land(i) {
                return (here as u32 | AT_SEA, UNKNOWN, 0);
            }
            if inner[i] != UNKNOWN && inner[i] != a as u32 {
                return (inner[i], if touches(a, here) { UNKNOWN } else { between }, water[i]);
            }
            if here != a && touches(a, here) {
                between = here as u32;
            }
        }
    });
    let mut down: Vec<u32> = next.iter().map(|n| n.0).collect();
    // A river that only clips the corner of the cell between two others still has to cross it. The
    // cell takes the biggest such river, unless its own is bigger, and passes it on. Each cell
    // still carries less water than the next, so there are no circles.
    let mut carries: Vec<u32> = outlet.iter().map(|&i| if i == UNKNOWN { 0 } else { water[i as usize] }).collect();
    for &(to, between, amount) in next.iter().filter(|n| n.1 != UNKNOWN) {
        let b = between as usize;
        if amount > carries[b] && grid.neighbors(b).contains(&to) {
            (carries[b], down[b]) = (amount, to);
        }
    }
    let own = |a: usize| outlet[a] != UNKNOWN && carries[a] == water[outlet[a] as usize];
    for (a, n) in next.iter().enumerate().filter(|(a, n)| n.1 != UNKNOWN && own(*a)) {
        down[a] = n.1;
    }
    Some(down)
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
        assert!((0..grid.n).all(|a| down[a] >= AT_SEA || grid.neighbors(a).contains(&down[a])), "rivers don't jump");
        assert!(downstream(&m, &Grid::new(512), r).is_some(), "a map as coarse as the grid still helps");
    }
}
