//! Seeded randomness for names. Integers only, so every platform draws the same names.

/// A small generator (SplitMix64) seeded from a list of numbers.
///
/// Names are never drawn from one long stream. Each name builds its own `Rng` from
/// (world seed, culture, feature, attempt), which is what makes the order of calls irrelevant.
#[derive(Clone, Debug)]
pub struct Rng(u64);

fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

const STEP: u64 = 0x9e37_79b9_7f4a_7c15;

impl Rng {
    /// Folds the parts into one state. `[1, 2]` and `[2, 1]` give different streams.
    pub fn from_key(parts: &[u64]) -> Rng {
        let mut h = STEP;
        for &p in parts {
            h = mix(h.wrapping_add(STEP) ^ mix(p.wrapping_add(STEP)));
        }
        Rng(h)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(STEP);
        mix(self.0)
    }

    /// A number in `0..n`. The tiny modulo bias does not matter here.
    pub fn below(&mut self, n: u32) -> u32 {
        ((self.next_u64() >> 32) % n.max(1) as u64) as u32
    }

    /// True `percent` times out of 100.
    pub fn chance(&mut self, percent: u32) -> bool {
        self.below(100) < percent
    }

    /// Picks one item by integer weight. Items of weight 0 are never picked.
    /// Panics when the weights are all 0: that is a bug in a table.
    pub fn pick<'a, T>(&mut self, items: &'a [(T, u32)]) -> &'a T {
        let total: u32 = items.iter().map(|i| i.1).sum();
        assert!(total > 0, "weighted table without weight");
        let mut roll = self.below(total);
        for (item, weight) in items {
            if roll < *weight {
                return item;
            }
            roll -= weight;
        }
        unreachable!("the roll is below the total weight")
    }
}
