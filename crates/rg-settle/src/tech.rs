//! What each technology level can feed and how urban it is. Sources and checks:
//! `docs/design/settlements.md` §2.

use crate::TechLevel;

/// People per km² that perfect land (habitability 1) feeds with medieval farming. Chosen so the
/// best real regions around 1300 fit under it: Italy 41.5, Belgium 41.7, France 29.4 per km²
/// (Capasso & Malanima 2007, table 1); Norfolk 168 per square mile = 65 per km² (Campbell 2008,
/// table 14).
const MEDIEVAL_CAPACITY: f64 = 60.0;

/// Average people per km² of land that the default population gives an Earth-like planet with
/// medieval technology: HYDE 3.2's world total (323 M in 1000, 503 M in 1500; about 400 M in
/// 1300 between them) over the ~130 M km² of land its own densities imply.
pub const MEDIEVAL_WORLD_DENSITY: f64 = 3.1;

/// Share of the planet's carrying capacity that the default population fills. The same for
/// every technology level: Earth was mostly far below its ceiling. Calibrated on seeds 1–3 to
/// give `MEDIEVAL_WORLD_DENSITY`.
pub const DEFAULT_FILL: f64 = 0.135;

impl TechLevel {
    /// World population of the level's date relative to 1300 (HYDE 3.2, table 6): 19 M in
    /// 5000 BCE, 232 M in 1 CE, 592 M in 1700, 1271 M in 1850, over ~400 M.
    fn relative_capacity(self) -> f64 {
        match self {
            TechLevel::EarlyFarming => 19.0 / 400.0,
            TechLevel::Classical => 232.0 / 400.0,
            TechLevel::Medieval => 1.0,
            TechLevel::EarlyModern => 592.0 / 400.0,
            TechLevel::EarlyIndustrial => 1271.0 / 400.0,
        }
    }

    /// People per km² that perfect land feeds.
    pub fn best_land_per_km2(self) -> f64 {
        MEDIEVAL_CAPACITY * self.relative_capacity()
    }

    /// Share of people living in the listed settlements at settlement density 1: the world's
    /// urban share at the level's date (HYDE 3.5 through Our World in Data).
    pub fn urban_share(self) -> f64 {
        match self {
            TechLevel::EarlyFarming => 0.0014,
            TechLevel::Classical => 0.024,
            TechLevel::Medieval => 0.060,
            TechLevel::EarlyModern => 0.071,
            TechLevel::EarlyIndustrial => 0.10,
        }
    }
}
