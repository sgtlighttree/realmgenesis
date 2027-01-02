//! The simple way: heights changed directly, without erosion. For the first climate, for Draft
//! (where nothing erodes) and for the preview while drawing.

use super::relief::Shaped;
use super::{ByHand, ReliefKind};
use crate::util::{lerp, par_map, smoothstep};
use glam::DVec3;

/// The edits of one world, ready to be asked for heights.
pub struct Rough<'a> {
    reliefs: Vec<Shaped<'a>>,
    /// Drawn coasts: they decide what is land, so no stroke adds any.
    keep_coast: bool,
}

impl<'a> Rough<'a> {
    pub fn new(by_hand: &'a ByHand, seed: u64, radius_m: f64, keep_coast: bool) -> Self {
        Self { reliefs: by_hand.reliefs(seed).map(|(id, r)| Shaped::new(r, id, seed, radius_m)).collect(), keep_coast }
    }

    /// The height of `d` with the edits on it. `h` is the height without them, m (below 0 is sea).
    pub fn at(&self, d: DVec3, h: f64) -> f64 {
        let mut h = h;
        for s in &self.reliefs {
            if h <= 0.0 && (self.keep_coast || s.relief.kind == ReliefKind::Basin) {
                continue;
            }
            let Some(w) = s.at(d) else { continue };
            let want = s.relief.height_m;
            let (top, share) = match s.relief.kind {
                ReliefKind::Range => (0.9 * want * w.pattern / w.profile, w.profile),
                ReliefKind::Plateau => (want, w.profile),
                // Low land stays land.
                ReliefKind::Basin => (want.max(5.0), w.profile),
            };
            h = if h > 0.0 {
                lerp(h, top, share)
            } else {
                // From deep sea a plain blend would leave only the crest above water.
                lerp(h, top * share, smoothstep(0.0, 0.5, share))
            };
        }
        h
    }

    /// Whether `d` can be touched at all. Quick.
    pub fn may_reach(&self, d: DVec3) -> bool {
        self.may_reach_within(d, 0.0)
    }

    /// Whether anything within `far_m` of `d` can be touched. Quick.
    pub fn may_reach_within(&self, d: DVec3, far_m: f64) -> bool {
        self.reliefs.iter().any(|s| s.line.may_reach(d, s.reach_m() + far_m))
    }
}

/// The heights of `dirs` with the edits, m. For the tectonic surface. `import`: how much an
/// imported heightmap decides each place; there the import wins.
pub fn add_relief(by_hand: &ByHand, seed: u64, radius_m: f64, keep_coast: bool, dirs: &[DVec3], h: &[f32], import: Option<&[f32]>) -> Vec<f32> {
    let rough = Rough::new(by_hand, seed, radius_m, keep_coast);
    par_map(dirs.len(), |a| {
        let (d, was) = (dirs[a], h[a]);
        let free = 1.0 - import.map_or(0.0, |w| w[a]).clamp(0.0, 1.0);
        if free == 0.0 || !rough.may_reach(d) {
            return was;
        }
        let now = was + (rough.at(d, was as f64) as f32 - was) * free;
        if now == was {
            was
        } else if now > 0.0 {
            now.max(1.0) // above 0 is what makes land, so never close to it
        } else {
            now.min(-1.0)
        }
    })
}
