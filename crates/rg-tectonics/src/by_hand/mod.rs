//! Mountains, plateaus and basins by hand (`docs/design/terrain-by-hand.md`).
//!
//! What the author wants, as lines on the globe. No cells and no pixels in here, so every detail
//! preset reads the same line. `rg-erosion` turns it into uplift (`rg_erosion::by_hand`); this
//! crate only knows the shapes and a rough version of the result, for the first climate, for Draft
//! and for the preview while drawing.

pub mod lake;
pub mod landmass;
pub mod line;
pub mod relief;
pub mod river;
pub mod rough;

use glam::DVec3;
pub use landmass::Move;
pub use line::Line;
use serde::{Deserialize, Serialize};

/// All edits of a world, in the order they were made. Where two overlap, the later one decides.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ByHand {
    pub edits: Vec<Edit>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Edit {
    /// Its number in this world; never used twice.
    pub id: u32,
    /// The seed it was made on: it applies only there, as coast strokes do. None = on every seed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seed: Option<u64>,
    /// Switched off in the list: kept but not applied.
    #[serde(default = "yes")]
    pub enabled: bool,
    pub shape: Shape,
}

fn yes() -> bool {
    true
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Shape {
    Relief(Relief),
    River(River),
    Lake(Lake),
    /// A landmass taken elsewhere. It stands in the same list, because what was drawn on that land
    /// before goes along.
    Move(Move),
}

impl Shape {
    pub fn path(&self) -> &[DVec3] {
        match self {
            Shape::Relief(r) => &r.path,
            Shape::River(r) => &r.path,
            Shape::Lake(l) => &l.path,
            Shape::Move(m) => std::slice::from_ref(&m.to),
        }
    }
}

/// A river from its source to the sea (or the other way round). Where the line stops on land, it
/// finds its own way from there. It has water of its own, so that it shows from its source on.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct River {
    pub path: Vec<DVec3>,
}

/// Ground raised or lowered along a line.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Relief {
    pub kind: ReliefKind,
    /// Places on the globe (unit vectors); one alone makes a round patch.
    pub path: Vec<DVec3>,
    /// From one side to the other, km.
    pub width_km: f64,
    /// Metres above the sea: of a range's tops along its crest, or of the middle of a plateau or
    /// basin. As an average over ~30 km; single peaks stand higher.
    pub height_m: f64,
    #[serde(default)]
    pub age: Age,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ReliefKind {
    Range,
    Plateau,
    /// Low land. It never becomes sea.
    Basin,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Age {
    /// Still rising: sharp, with deep valleys (the Alps, the Himalaya).
    #[default]
    Young,
    /// Long at rest: worn and rounded (the Urals, the Appalachians).
    Old,
}

/// A lake along a line. It is always full and flows out, however dry the climate is.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Lake {
    pub path: Vec<DVec3>,
    pub width_km: f64,
    /// In its middle, m.
    pub depth_m: f64,
}

/// Smaller lakes than this hardly have a cell of their own, and maps leave them out.
pub const NARROWEST_LAKE_KM: f64 = 80.0;
pub const WIDEST_LAKE_KM: f64 = 1000.0;
/// Lake Baikal is 1,640 m deep.
pub const DEEPEST_LAKE_M: f64 = 2000.0;

/// Every lake and stroke takes its time, on every grid.
pub const MOST_EDITS: usize = 2000;

/// The highest a range or plateau can be asked to stand, m. As an average over a whole cell the
/// crust model holds no more (`rg_erosion::transient::crust_holds`).
pub const HIGHEST_M: f64 = 6000.0;
/// The narrowest a stroke can be, km: the crust is worked out on cells of 31 km at every preset.
pub const NARROWEST_KM: f64 = 60.0;
pub const WIDEST_KM: f64 = 3000.0;

impl Edit {
    /// Does it apply to a world with this seed?
    pub fn applies(&self, seed: u64) -> bool {
        self.enabled && self.seed.is_none_or(|s| s == seed)
    }

    /// What is wrong with it, in words for the author. Damaged files and agents can bring anything.
    pub fn check(&self) -> Result<(), String> {
        let path = self.shape.path();
        if path.is_empty() || path.len() > 20_000 {
            return Err("The stroke needs between 1 and 20,000 points.".into());
        }
        if path.iter().any(|p| !p.is_finite() || (p.length() - 1.0).abs() > 1e-3) {
            return Err("The stroke has a point that isn't on the globe.".into());
        }
        let long: f64 = path.windows(2).map(|w| (w[1] - w[0]).length()).sum();
        if long > 60.0 {
            return Err("The stroke is longer than ten times around the globe.".into());
        }
        let r = match &self.shape {
            Shape::Relief(r) => r,
            Shape::River(_) if path.len() < 2 => return Err("A river needs at least two points.".into()),
            Shape::River(_) => return Ok(()),
            Shape::Move(m) => return m.check(),
            Shape::Lake(l) => {
                if !(NARROWEST_LAKE_KM..=WIDEST_LAKE_KM).contains(&l.width_km) {
                    return Err(format!("The width of a lake has to be between {NARROWEST_LAKE_KM} and {WIDEST_LAKE_KM} km."));
                }
                if !(5.0..=DEEPEST_LAKE_M).contains(&l.depth_m) {
                    return Err(format!("The depth of a lake has to be between 5 and {DEEPEST_LAKE_M} m."));
                }
                return Ok(());
            }
        };
        if !(NARROWEST_KM..=WIDEST_KM).contains(&r.width_km) {
            return Err(format!("The width has to be between {NARROWEST_KM} and {WIDEST_KM} km."));
        }
        if !(0.0..=HIGHEST_M).contains(&r.height_m) {
            return Err(format!("The height has to be between 0 and {HIGHEST_M} m."));
        }
        Ok(())
    }
}

impl ByHand {
    pub fn is_empty(&self) -> bool {
        self.edits.is_empty()
    }

    /// The edits that count on this world. Broken ones are left out.
    pub fn on(&self, seed: u64) -> impl Iterator<Item = &Edit> {
        self.edits.iter().take(MOST_EDITS).filter(move |e| e.applies(seed) && e.check().is_ok())
    }

    /// Whether anything is different on this world because of them.
    pub fn any_on(&self, seed: u64) -> bool {
        self.on(seed).next().is_some()
    }

    /// Adds a shape for this seed and returns its number.
    pub fn add(&mut self, shape: Shape, seed: u64) -> Result<u32, String> {
        if self.edits.len() >= MOST_EDITS {
            return Err(format!("A world can hold {MOST_EDITS} drawings. Delete some first."));
        }
        let last = self.edits.iter().map(|e| e.id).max().unwrap_or(0);
        let id = last.checked_add(1).ok_or("This world's strokes have run out of numbers.")?;
        let edit = Edit { id, seed: Some(seed), enabled: true, shape };
        edit.check()?;
        self.edits.push(edit);
        Ok(id)
    }

    pub fn remove(&mut self, id: u32) {
        self.edits.retain(|e| e.id != id);
    }

    /// Relief on this world, each with its number (for the noise in it).
    pub fn reliefs(&self, seed: u64) -> impl Iterator<Item = (u32, &Relief)> {
        self.on(seed).filter_map(|e| match &e.shape {
            Shape::Relief(r) => Some((e.id, r)),
            _ => None,
        })
    }

    /// Rivers on this world, in the order they were drawn.
    pub fn rivers(&self, seed: u64) -> impl Iterator<Item = &River> {
        self.on(seed).filter_map(|e| match &e.shape {
            Shape::River(r) => Some(r),
            _ => None,
        })
    }

    /// Lakes on this world, in the order they were drawn.
    pub fn lakes(&self, seed: u64) -> impl Iterator<Item = &Lake> {
        self.on(seed).filter_map(|e| match &e.shape {
            Shape::Lake(l) => Some(l),
            _ => None,
        })
    }
}
