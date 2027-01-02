//! What the scenery has to know about the ground, and the numbers it throws.

use glam::{DVec2, DVec3};
use rg_noise::{gradient3, pcg3d, salt};

/// The ground, asked by direction from the planet's middle.
pub trait Land {
    /// Metres above the sea, without exaggeration.
    fn height_m(&self, d: DVec3) -> f64;
    /// Sea, lake or river.
    fn water(&self, d: DVec3) -> bool;
    /// How much of the ground trees cover, 0 to 1.
    fn woods(&self, d: DVec3) -> f32;
    fn climate(&self, d: DVec3) -> Climate;
}

/// Which trees grow there.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Climate {
    /// Spruce, pine and birch.
    Cold,
    /// Oaks and beeches, some firs.
    Mild,
    /// Cypresses, pines and olives.
    DrySummer,
    /// Rainforest and palms.
    Hot,
    /// Grass with acacias.
    Savanna,
    Desert,
    /// Above or beyond the trees: rocks and low bushes.
    Bare,
}

/// Numbers that look random but are always the same for the same seed.
#[derive(Clone, Debug)]
pub struct Dice {
    seed: u32,
    stream: u32,
    count: u32,
}

impl Dice {
    pub fn new(seed: u64, stream: u32) -> Self {
        Self { seed: salt(seed, stream), stream, count: 0 }
    }

    /// 0 to 1.
    pub fn roll(&mut self) -> f64 {
        self.count += 1;
        pcg3d(self.seed, self.stream, self.count).0 as f64 / (u32::MAX as f64 + 1.0)
    }

    pub fn between(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.roll()
    }

    pub fn chance(&mut self, p: f64) -> bool {
        self.roll() < p
    }

    pub fn pick<T: Copy>(&mut self, of: &[T]) -> T {
        of[(self.roll() * of.len() as f64) as usize]
    }
}

/// Soft noise on a plane, about -1 to 1, with hills of this size.
pub fn soft(p: DVec2, size: f64, salt: u32) -> f64 {
    gradient3(DVec3::new(p.x / size, p.y / size, 0.37), salt)
}

/// A color a little lighter or darker, and a little warmer or cooler.
pub fn vary(c: [u8; 3], by: f64, dice: &mut Dice) -> [u8; 4] {
    let light = 1.0 + by * dice.between(-1.0, 1.0);
    let warm = 0.5 * by * dice.between(-1.0, 1.0);
    let s = |v: u8, f: f64| (v as f64 * f).clamp(0.0, 255.0) as u8;
    [s(c[0], light + warm), s(c[1], light), s(c[2], light - warm), 255]
}
