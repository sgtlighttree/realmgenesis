//! Which parts of the page are taken, and by what. Names, symbols and the legend look here before
//! they settle.

use super::page::Page;
use glam::DVec2;

/// Points between two marks.
const STEP: f64 = 1.0;

/// What is there. Several can be at one place.
pub const COAST: u16 = 1;
pub const RIVER: u16 = 2;
pub const BORDER: u16 = 4;
pub const ROAD: u16 = 8;
pub const TOWN: u16 = 16;
pub const NAME: u16 = 32;
pub const PEAK: u16 = 64;
pub const HILL: u16 = 128;
/// Title, legend, compass.
pub const BOX: u16 = 256;
/// The first piece of a river, which a mountain may cover.
pub const SOURCE: u16 = 512;
pub const LANDMARK: u16 = 1024;

#[derive(Clone)]
pub struct Marks {
    cols: usize,
    rows: usize,
    data: Vec<u16>,
}

/// A text or a drawing: a box, perhaps turned.
#[derive(Clone, Copy, Debug)]
pub struct Box {
    pub middle: DVec2,
    pub half: DVec2,
    /// Direction of its long side.
    pub along: DVec2,
}

impl Box {
    pub fn upright(middle: DVec2, size: DVec2) -> Self {
        Self { middle, half: size * 0.5, along: DVec2::X }
    }

    pub fn wider(self, by: f64) -> Self {
        Self { half: self.half + by, ..self }
    }

    /// Points all over it, close enough together to meet every mark.
    pub fn points(&self) -> impl Iterator<Item = DVec2> + '_ {
        let [nx, ny] = (self.half * 2.0 / STEP).ceil().to_array().map(|v| v.max(1.0) as usize);
        (0..=nx).flat_map(move |x| {
            (0..=ny).map(move |y| {
                let q = (DVec2::new(x as f64 / nx as f64, y as f64 / ny as f64) * 2.0 - 1.0) * self.half;
                self.middle + self.along * q.x + self.along.perp() * q.y
            })
        })
    }

    pub fn corners(&self) -> [DVec2; 4] {
        [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)].map(|(x, y)| self.middle + self.along * self.half.x * x + self.along.perp() * self.half.y * y)
    }
}

impl Marks {
    pub fn new(page: &Page) -> Self {
        let [cols, rows] = (page.size / STEP).ceil().to_array().map(|v| v as usize + 1);
        Self { cols, rows, data: vec![0; cols * rows] }
    }

    fn index(&self, p: DVec2) -> Option<usize> {
        let q = (p / STEP).round();
        let there = q.x >= 0.0 && q.y >= 0.0 && q.x < self.cols as f64 && q.y < self.rows as f64;
        there.then(|| q.y as usize * self.cols + q.x as usize)
    }

    pub fn at(&self, p: DVec2) -> u16 {
        self.index(p).map_or(0, |k| self.data[k])
    }

    pub fn dot(&mut self, p: DVec2, what: u16) {
        if let Some(k) = self.index(p) {
            self.data[k] |= what;
        }
    }

    pub fn line(&mut self, line: &[DVec2], what: u16) {
        for p in super::trace::even(line, STEP * 0.7) {
            self.dot(p, what);
        }
    }

    pub fn fill(&mut self, b: &Box, what: u16) {
        for p in b.points().collect::<Vec<_>>() {
            self.dot(p, what);
        }
    }

    pub fn meets(&self, b: &Box, what: u16) -> bool {
        b.points().any(|p| self.at(p) & what != 0)
    }
}
