//! The author's own wishes for the land that appears on zooming in (`docs/design/terrain-controls.md`):
//! more or less of what the solve makes anyway. All at 0 is the land as it comes, bit for bit.

use rg_geo::DetMath;
use serde::{Deserialize, Serialize};

/// Each from -100 to 100 (`steps` and `floors` from 0), 0 = natural. Whole numbers, so that files hold them exactly.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default)]
pub struct LandShape {
    /// How much hard and soft layers of rock differ: even rock, or long ridges and valleys.
    pub layers: i8,
    /// How unevenly the ground was pushed up: one even upland, or massifs with basins between and straight valleys along the breaks.
    pub blocks: i8,
    /// Flat-lying hard layers, which make cliffs, steps and table mountains. Never below 0.
    pub steps: i8,
    /// Gentle, rounded slopes, or steep ones with sharp crests.
    pub slopes: i8,
    /// Few side valleys and broad slopes, or land cut up into many.
    pub valleys: i8,
    /// Wide, flat floors along the rivers. Never below 0: most valleys have narrow ones already.
    pub floors: i8,
    /// How much the glaciers of the ice ages have dug.
    pub ice: i8,
    /// Plains without or with valleys and hills.
    pub lowlands: i8,
}

impl LandShape {
    pub fn is_natural(&self) -> bool {
        *self == Self::default()
    }

    /// Within the limits, whatever a file says.
    pub fn sound(self) -> Self {
        let within = |v: i8| v.clamp(-100, 100);
        Self {
            layers: within(self.layers),
            blocks: within(self.blocks),
            steps: self.steps.clamp(0, 100),
            slopes: within(self.slopes),
            valleys: within(self.valleys),
            floors: self.floors.clamp(0, 100),
            ice: within(self.ice),
            lowlands: within(self.lowlands),
        }
    }
}

/// So many times as much of something: `low` at -100, exactly 1 at 0, `high` at 100, even steps for the
/// eye in between.
pub(crate) fn times(v: i8, low: f64, high: f64) -> f64 {
    match v {
        0 => 1.0,
        v if v < 0 => low.powf_det(-v as f64 / 100.0),
        v => high.powf_det(v as f64 / 100.0),
    }
}

/// The same with nothing at all at -100.
pub(crate) fn from_none(v: i8, high: f64) -> f64 {
    match v {
        0 => 1.0,
        v if v < 0 => 1.0 + v as f64 / 100.0,
        v => 1.0 + (high - 1.0) * v as f64 / 100.0,
    }
}
