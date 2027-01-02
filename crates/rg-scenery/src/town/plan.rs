//! Helpers for laying out a town: a raster of its ground, and who already stands where.
//! Everything is in metres east and north of the town's middle.

use crate::land::{soft, Land};
use crate::Frame;
use glam::DVec2;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// The ground around the town on a square raster.
pub struct Raster {
    pub n: i32,
    pub cell: f64,
    pub half: f64,
    pub height: Vec<f32>,
    pub water: Vec<bool>,
}

impl Raster {
    pub fn new(frame: &Frame, land: &dyn Land, half: f64, cell: f64) -> Self {
        let n = (2.0 * half / cell).ceil() as i32 + 1;
        let mut r = Self { n, cell, half, height: Vec::new(), water: Vec::new() };
        for k in 0..n * n {
            let d = frame.dir(r.at(k as usize));
            r.height.push(land.height_m(d) as f32);
            r.water.push(land.water(d));
        }
        r
    }

    pub fn at(&self, k: usize) -> DVec2 {
        let (i, j) = (k as i32 % self.n, k as i32 / self.n);
        DVec2::new(i as f64 * self.cell - self.half, j as f64 * self.cell - self.half)
    }

    pub fn cell_of(&self, p: DVec2) -> Option<usize> {
        let q = (p + self.half) / self.cell + 0.5;
        let (i, j) = (q.x.floor() as i32, q.y.floor() as i32);
        (i >= 0 && j >= 0 && i < self.n && j < self.n).then(|| (j * self.n + i) as usize)
    }

    /// A field of the raster between its points.
    pub fn smooth(&self, field: &[f32], p: DVec2) -> f64 {
        let q = ((p + self.half) / self.cell).clamp(DVec2::ZERO, DVec2::splat(self.n as f64 - 1.001));
        let (i, j) = (q.x as i32, q.y as i32);
        let f = q - DVec2::new(i as f64, j as f64);
        let v = |a: i32, b: i32| field[((j + b) * self.n + i + a) as usize] as f64;
        (v(0, 0) * (1.0 - f.x) + v(1, 0) * f.x) * (1.0 - f.y) + (v(0, 1) * (1.0 - f.x) + v(1, 1) * f.x) * f.y
    }

    pub fn height(&self, p: DVec2) -> f64 {
        self.smooth(&self.height, p)
    }

    pub fn wet(&self, p: DVec2) -> bool {
        self.cell_of(p).is_none_or(|k| self.water[k])
    }

    /// Metres up for each metre along, over this distance.
    pub fn slope(&self, p: DVec2) -> f64 {
        let e = self.cell;
        let x = self.height(p + DVec2::X * e) - self.height(p - DVec2::X * e);
        let y = self.height(p + DVec2::Y * e) - self.height(p - DVec2::Y * e);
        DVec2::new(x, y).length() / (2.0 * e)
    }

    /// How hard every cell is to reach from `start`, and the cell one comes from. Slopes cost,
    /// water costs a lot, and on `easy` cells (roads) one gets along well.
    pub fn travel(&self, start: usize, easy: &[bool], seed: u32) -> (Vec<f32>, Vec<u32>) {
        const STEPS: [(i32, i32); 16] = [
            (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1),
            (2, 1), (2, -1), (-2, 1), (-2, -1), (1, 2), (1, -2), (-1, 2), (-1, -2),
        ];
        let all = (self.n * self.n) as usize;
        let rough: Vec<f32> = (0..all)
            .map(|k| {
                let p = self.at(k);
                let s = self.slope(p) * 9.0;
                let noise = soft(p, 230.0, seed) + 0.6 * soft(p, 90.0, seed ^ 5);
                let c = 1.0 + 0.55 * noise + s * s;
                (if self.water[k] { 7.0 } else if easy[k] { c * 0.5 } else { c }).max(0.3) as f32
            })
            .collect();
        let mut cost = vec![f32::MAX; all];
        let mut from = vec![u32::MAX; all];
        let mut open = BinaryHeap::new();
        cost[start] = 0.0;
        open.push(Reverse((0u32, start as u32)));
        while let Some(Reverse((c, k))) = open.pop() {
            let k = k as usize;
            if c > (cost[k] * 64.0) as u32 {
                continue;
            }
            let (i, j) = (k as i32 % self.n, k as i32 / self.n);
            for (dx, dy) in STEPS {
                let (x, y) = (i + dx, j + dy);
                if x < 0 || y < 0 || x >= self.n || y >= self.n {
                    continue;
                }
                let to = (y * self.n + x) as usize;
                let far = ((dx * dx + dy * dy) as f32).sqrt() * self.cell as f32;
                let next = cost[k] + far * 0.5 * (rough[k] + rough[to]);
                if next < cost[to] {
                    cost[to] = next;
                    from[to] = k as u32;
                    open.push(Reverse(((next * 64.0) as u32, to as u32)));
                }
            }
        }
        (cost, from)
    }
}

/// A rectangle on the ground: middle, unit vector along x, half sizes.
#[derive(Clone, Copy, Debug)]
pub struct Plot {
    pub at: DVec2,
    pub x: DVec2,
    pub half: DVec2,
}

impl Plot {
    pub fn corners(&self) -> [DVec2; 4] {
        let (x, y) = (self.x * self.half.x, self.x.perp() * self.half.y);
        [self.at - x - y, self.at + x - y, self.at + x + y, self.at - x + y]
    }

    pub fn distance(&self, p: DVec2) -> f64 {
        let d = p - self.at;
        let q = DVec2::new(d.dot(self.x).abs(), d.dot(self.x.perp()).abs()) - self.half;
        q.max(DVec2::ZERO).length() + q.max_element().min(0.0)
    }

    pub fn overlaps(&self, o: &Plot) -> bool {
        let apart = |a: &Plot, b: &Plot| {
            [(a.x, a.half.x), (a.x.perp(), a.half.y)].into_iter().any(|(axis, half)| {
                let reach = b.half.x * axis.dot(b.x).abs() + b.half.y * axis.dot(b.x.perp()).abs();
                (b.at - a.at).dot(axis).abs() >= half + reach
            })
        };
        !apart(self, o) && !apart(o, self)
    }
}

/// A round spot that belongs to a street (or a square, or something else to keep free).
#[derive(Clone, Copy, Debug)]
pub struct Dot {
    pub at: DVec2,
    pub r: f64,
    pub street: u32,
}

/// Who stands where: dots and plots in squares of 32 m, each in every square it may touch.
pub struct Taken {
    n: i32,
    half: f64,
    dots: Vec<Vec<Dot>>,
    plots: Vec<Vec<Plot>>,
}

const SQUARE: f64 = 32.0;

impl Taken {
    pub fn new(half: f64) -> Self {
        let n = (2.0 * half / SQUARE).ceil() as i32 + 1;
        let empty = (n * n) as usize;
        Self { n, half, dots: vec![Vec::new(); empty], plots: vec![Vec::new(); empty] }
    }

    fn squares(&self, lo: DVec2, hi: DVec2) -> impl Iterator<Item = usize> + use<> {
        let n = self.n;
        let c = |v: f64| (((v + self.half) / SQUARE) as i32).clamp(0, n - 1);
        let (x0, x1, y0, y1) = (c(lo.x), c(hi.x), c(lo.y), c(hi.y));
        (y0..=y1).flat_map(move |y| (x0..=x1).map(move |x| (y * n + x) as usize))
    }

    pub fn dot(&mut self, d: Dot) {
        for k in self.squares(d.at, d.at) {
            self.dots[k].push(d);
        }
    }

    pub fn plot(&mut self, p: Plot) {
        let r = p.half.length();
        for k in self.squares(p.at - r, p.at + r) {
            self.plots[k].push(p);
        }
    }

    /// Dots whose middle is this near.
    pub fn dots_near(&self, p: DVec2, r: f64) -> impl Iterator<Item = &Dot> {
        self.squares(p - r, p + r).flat_map(|k| self.dots[k].iter()).filter(move |d| d.at.distance_squared(p) < r * r)
    }

    pub fn free(&self, p: &Plot, margin: f64) -> bool {
        let r = p.half.length() + 12.0;
        if self.dots_near(p.at, r + 14.0).any(|d| p.distance(d.at) < d.r + margin) {
            return false;
        }
        let small = Plot { half: p.half - 0.08, ..*p };
        !self.squares(p.at - r, p.at + r).any(|k| self.plots[k].iter().any(|o| o.overlaps(&small)))
    }

    pub fn no_plot(&self, p: &Plot) -> bool {
        let r = p.half.length();
        !self.squares(p.at - r, p.at + r).any(|k| self.plots[k].iter().any(|o| o.overlaps(p)))
    }

    /// Which way the nearest plot within a square lies.
    pub fn nearest_plot(&self, p: DVec2) -> Option<DVec2> {
        let near = self.squares(p - 12.0, p + 12.0).flat_map(|k| self.plots[k].iter());
        near.min_by(|a, b| a.at.distance_squared(p).total_cmp(&b.at.distance_squared(p))).map(|o| o.x)
    }

    pub fn open(&self, p: DVec2, margin: f64) -> bool {
        !self.dots_near(p, margin + 14.0).any(|d| d.at.distance(p) < d.r + margin)
            && !self.squares(p - margin, p + margin).any(|k| self.plots[k].iter().any(|o| o.distance(p) < margin))
    }
}

/// Points at even distances along a line; the last one is the line's end.
pub fn even(line: &[DVec2], step: f64) -> Vec<DVec2> {
    let long: f64 = line.windows(2).map(|w| w[0].distance(w[1])).sum();
    let count = (long / step).round().max(1.0) as usize;
    let step = long / count as f64;
    let (mut out, mut seg, mut before) = (vec![line[0]], 0, 0.0);
    for k in 1..count {
        let want = k as f64 * step;
        while seg + 2 < line.len() && before + line[seg].distance(line[seg + 1]) < want {
            before += line[seg].distance(line[seg + 1]);
            seg += 1;
        }
        let d = line[seg].distance(line[seg + 1]).max(1e-9);
        out.push(line[seg].lerp(line[seg + 1], (want - before) / d));
    }
    out.push(line[line.len() - 1]);
    out
}

/// The line without its wiggles; its ends stay.
pub fn smooth_line(line: &mut [DVec2], rounds: usize) {
    for _ in 0..rounds {
        let old = line.to_vec();
        for k in 1..line.len().saturating_sub(1) {
            line[k] = old[k] * 0.5 + (old[k - 1] + old[k + 1]) * 0.25;
        }
    }
}
