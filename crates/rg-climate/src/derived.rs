//! What a place's twelve months of warmth and rain mean: snow, ice, how dry it is, how long
//! things grow. For maps; the model itself doesn't use any of it.

use crate::water::thornthwaite_monthly_mm;
use rg_geo::DetMath;

const DAYS: [f32; 12] = [31.0, 28.0, 31.0, 30.0, 31.0, 30.0, 31.0, 31.0, 30.0, 31.0, 30.0, 31.0];

/// All rain above this monthly mean, °C. This and the next two numbers, and the rules for snow
/// that falls and melts: McCabe & Markstrom 2007, "A monthly water-balance model driven by a
/// graphical user interface", USGS Open-File Report 2007-1088.
const ALL_RAIN_C: f32 = 3.3;
/// All snow below this, °C, in lowlands and in the mountains. They switch at 1,000 m; here the one
/// becomes the other between 500 and 1,500 m, or the map would show a line at 1,000.
const ALL_SNOW_C: [f32; 2] = [-10.0, -1.0];
/// At most this share of the snow on the ground melts in a month.
const MOST_MELTS: f32 = 0.5;

/// 1: all of the month's rain falls as snow.
fn snow_share(temp_c: f32, height_m: f32) -> f32 {
    ((ALL_RAIN_C - temp_c) / (ALL_RAIN_C - all_snow_c(height_m))).clamp(0.0, 1.0)
}

fn all_snow_c(height_m: f32) -> f32 {
    let up = ((height_m - 500.0) / 1000.0).clamp(0.0, 1.0);
    ALL_SNOW_C[0] + (ALL_SNOW_C[1] - ALL_SNOW_C[0]) * up
}

/// Snow that lies on the ground at the end of each month, mm of water. Where it outlasts the
/// summer it would grow from year to year: this is after three years.
pub fn snow_on_ground_mm(temp_c: &[f32; 12], precip_mm: &[f32; 12], height_m: f32) -> [f32; 12] {
    let mut out = [0.0; 12];
    let mut lying = 0.0f32;
    for month in 0..36 {
        let (t, p) = (temp_c[month % 12], precip_mm[month % 12]);
        lying += p * snow_share(t, height_m);
        lying *= 1.0 - (1.0 - snow_share(t, height_m)) * MOST_MELTS;
        // Without this a trace would stay all summer: only half of it goes in a month. A warm month
        // takes about 3 mm for each day and degree (our choice, a low value for a degree-day factor).
        lying = (lying - 90.0 * (t - ALL_RAIN_C).max(0.0)).max(0.0);
        out[month % 12] = lying;
    }
    out
}

/// Snow counts as lying from this much water on, mm: about 3 cm of settled snow.
pub const SNOW_LIES_MM: f32 = 10.0;

/// Months of the year with snow on the ground, with part of a month where it is about to come or
/// go, so that maps don't show steps.
pub fn snow_months(on_ground_mm: &[f32; 12]) -> f32 {
    on_ground_mm.iter().map(|mm| (mm / SNOW_LIES_MM).min(1.0)).sum()
}

/// Share of the sea under ice at a month's mean air temperature: as in the climate model, where
/// ice ends evaporation (`physics`).
pub fn sea_ice(temp_c: f32) -> f32 {
    ((-temp_c - 2.0) / 6.0).clamp(0.0, 1.0)
}

/// Share of a place's sea from which it counts as ice-covered, as the U.S. National Snow and Ice
/// Data Center counts it (nsidc.org, "ice extent").
const COUNTS_AS_ICE: f32 = 0.15;

/// Months of the year with ice on the sea.
pub fn ice_months(temp_c: &[f32; 12]) -> f32 {
    temp_c.iter().map(|&t| (sea_ice(t) / (2.0 * COUNTS_AS_ICE)).min(1.0)).sum()
}

/// Rain of a year against what sun and warmth could evaporate (P/PET). Below 0.05 a place is
/// hyper-arid, below 0.2 arid, 0.5 semi-arid, 0.65 dry subhumid (UNEP 1992, World Atlas of
/// Desertification). Where nothing evaporates it is wet, however little falls: 10 at most.
pub fn aridity(temp_c: &[f32; 12], precip_mm: &[f32; 12], lat_rad: f64, tilt_deg: f64) -> f32 {
    let could: f64 = thornthwaite_monthly_mm(temp_c, lat_rad, tilt_deg).iter().sum();
    let rain: f64 = precip_mm.iter().map(|&p| p as f64).sum();
    (rain / could.max(1.0)).min(10.0) as f32
}

/// Water that the soil can keep for plants, mm (McCabe & Markstrom 2007, as above).
const SOIL_MM: f64 = 150.0;
/// Nothing grows in a month colder than this, °C (FAO, agro-ecological zones).
const GROWS_FROM_C: f32 = 5.0;

/// Days of the year on which it is warm enough and wet enough for crops without watering: a month
/// counts if it has 5 °C, and rain and soil give at least half of what could evaporate (the idea
/// is FAO's "length of growing period", fao.org/4/T8300E). Months near a limit count in part.
pub fn growing_days(temp_c: &[f32; 12], precip_mm: &[f32; 12], lat_rad: f64, tilt_deg: f64) -> f32 {
    let could = thornthwaite_monthly_mm(temp_c, lat_rad, tilt_deg);
    let mut soil = 0.5 * SOIL_MM;
    let mut days = 0.0;
    // Two years: the first one fills the soil.
    for month in 0..24 {
        let m = month % 12;
        let (rain, could) = (precip_mm[m] as f64, could[m]);
        let used = if rain >= could {
            soil = (soil + rain - could).min(SOIL_MM);
            could
        } else {
            // The drier the soil, the less it gives.
            let gives = ((could - rain) * soil / SOIL_MM).min(soil);
            soil -= gives;
            rain + gives
        };
        if month >= 12 {
            let wet = if could > 0.0 { ((used / could - 0.35) / 0.3).clamp(0.0, 1.0) as f32 } else { 1.0 };
            let warm = ((temp_c[m] - GROWS_FROM_C + 2.0) / 4.0).clamp(0.0, 1.0);
            days += DAYS[m] * wet.min(warm);
        }
    }
    days
}

/// What wild plants grow in a year, tonnes of dry matter on a hectare: the "Miami model" (Lieth
/// 1975, "Modeling the primary productivity of the world"; we took the numbers from the R package
/// soilassessment, function `NPPmodel`, not from the book). Warmth and rain each allow so much, and
/// the scarcer one decides. It knows neither soils nor watering, and is known to give too much where
/// no trees grow.
pub fn plant_growth_t_ha(temp_c: &[f32; 12], precip_mm: &[f32; 12]) -> f32 {
    let warmth = temp_c.iter().sum::<f32>() / 12.0;
    let rain: f32 = precip_mm.iter().sum();
    let by_warmth = 3000.0 / (1.0 + (1.315 - 0.119 * warmth).exp_det());
    let by_rain = 3000.0 * (1.0 - (-0.000664 * rain).exp_det());
    // From grams on a square meter.
    by_warmth.min(by_rain) / 100.0
}

#[cfg(test)]
mod tests {
    use super::*;

    // Monthly normals, rounded, of the kinds of places meant; not of a certain station.
    const COOL_WET: [f32; 12] = [3.0, 3.0, 6.0, 9.0, 13.0, 16.0, 18.0, 18.0, 15.0, 11.0, 7.0, 4.0];
    const HARSH: [f32; 12] = [-20.0, -17.0, -8.0, 2.0, 10.0, 16.0, 19.0, 16.0, 9.0, 1.0, -9.0, -17.0];
    const HOT: [f32; 12] = [27.0; 12];

    #[test]
    fn snow_comes_and_goes() {
        let mild = snow_on_ground_mm(&COOL_WET, &[60.0; 12], 50.0);
        assert!(mild[6] == 0.0 && mild[0] < 30.0, "{mild:?}");
        let harsh = snow_on_ground_mm(&HARSH, &[30.0; 12], 200.0);
        assert!(harsh[1] > 80.0 && harsh[7] == 0.0, "{harsh:?}");
        assert!((4.0..7.5).contains(&snow_months(&harsh)), "{}", snow_months(&harsh));
        assert_eq!(snow_months(&snow_on_ground_mm(&[-5.0; 12], &[30.0; 12], 3000.0)), 12.0);
        assert_eq!(snow_months(&snow_on_ground_mm(&HOT, &[200.0; 12], 0.0)), 0.0);
    }

    #[test]
    fn plants_need_warmth_and_rain() {
        assert!(plant_growth_t_ha(&HOT, &[3.0; 12]) < 1.0);
        assert!(plant_growth_t_ha(&[-25.0; 12], &[60.0; 12]) < 1.0);
        assert!((20.0..30.0).contains(&plant_growth_t_ha(&HOT, &[250.0; 12])));
        assert!((8.0..15.0).contains(&plant_growth_t_ha(&COOL_WET, &[60.0; 12])));
    }

    #[test]
    fn deserts_are_dry_and_nothing_grows_there() {
        let at = 20f64.to_radians();
        assert!(aridity(&HOT, &[3.0; 12], at, 23.44) < 0.05);
        assert!(aridity(&HOT, &[250.0; 12], at, 23.44) > 1.0);
        assert!(aridity(&[-30.0; 12], &[5.0; 12], at, 23.44) > 1.0);
        assert!(growing_days(&HOT, &[3.0; 12], at, 23.44) < 5.0);
        assert!(growing_days(&HOT, &[250.0; 12], at, 23.44) > 360.0);
        // Steppe with a harsh winter: May to September, about.
        let n = growing_days(&HARSH, &[40.0; 12], 52f64.to_radians(), 23.44);
        assert!((110.0..190.0).contains(&n), "{n}");
        // A whole year without rain, then four wet months: they and what the soil keeps.
        let wet = std::array::from_fn(|m| if (5..9).contains(&m) { 250.0 } else { 0.0 });
        let n = growing_days(&HOT, &wet, at, 23.44);
        assert!((115.0..200.0).contains(&n), "{n}");
    }
}
