//! The whole model on a crude Earth and on odd planets.

use rg_geo::DetMath;
use crate::physics::{Tune, climate, climate_to};
use crate::{ClimateFields, ClimateInput, Koppen, LatLonGrid, PlanetParams};
use crate::synthetic::earth_like_height;

fn earth_run() -> (LatLonGrid<f32>, ClimateFields) {
    let height = earth_like_height(360, 180);
    let fields = climate(&PlanetParams::default(), &ClimateInput { height_m: height.clone(), crest_m: None });
    (height, fields)
}

fn cell(f: &ClimateFields, lon: f64, lat: f64) -> usize {
    let x = (((lon + 180.0) / 360.0 * f.width as f64) as u32).min(f.width - 1);
    let y = (((90.0 - lat) / 180.0 * f.height as f64) as u32).min(f.height - 1);
    f.index(x, y)
}

fn class_at(f: &ClimateFields, lon: f64, lat: f64) -> String {
    Koppen::from_u8(f.koppen.data[cell(f, lon, lat)]).map_or("ocean".to_string(), |k| k.code().to_string())
}

fn annual_t(f: &ClimateFields, i: usize) -> f32 {
    f.temp_c[i].iter().sum::<f32>() / 12.0
}

fn annual_p(f: &ClimateFields, i: usize) -> f32 {
    f.precip_mm[i].iter().sum()
}

#[test]
fn earth_like_planet_is_plausible() {
    let start = std::time::Instant::now();
    let (height, f) = earth_run();
    let elapsed = start.elapsed();
    println!("360x180 (incl. building the test planet): {elapsed:?}");
    // About 1.6 s in release on four cores. Tests run in parallel on a shared machine, so this
    // bound only guards against order-of-magnitude regressions.
    let budget_ms = if cfg!(debug_assertions) { 200_000 } else { 15_000 };
    assert!(elapsed.as_millis() < budget_ms, "too slow: {elapsed:?}");
    assert_eq!((f.width, f.height), (360, 180));

    // Equatorial rainforest: hot, very wet, class A.
    let congo = cell(&f, 22.0, 0.0);
    assert!(annual_t(&f, congo) > 24.0 && annual_p(&f, congo) > 900.0);
    assert!(class_at(&f, 22.0, 0.0).starts_with('A'));
    let amazon = class_at(&f, -60.0, -3.0);
    assert!(amazon == "Af" || amazon == "Am", "Amazon is {amazon}");

    // Hot deserts on the subtropical ridge, including a west coast.
    for &(lon, lat) in &[(10.0, 24.0), (-8.0, 22.0), (133.0, -25.0), (17.0, -25.0)] {
        let c = class_at(&f, lon, lat);
        assert!(c.starts_with('B'), "({lon},{lat}) should be arid, got {c}");
        assert!(annual_p(&f, cell(&f, lon, lat)) < 400.0, "({lon},{lat}) gets {} mm", annual_p(&f, cell(&f, lon, lat)));
    }

    // Mediterranean climates on west coasts at 35-40 degrees: dry summer, wet winter.
    for &(lon, lat) in &[(-5.0, 38.0), (-121.0, 36.0)] {
        let c = class_at(&f, lon, lat);
        assert!(c.starts_with("Cs"), "({lon},{lat}) should be Mediterranean, got {c}");
        let i = cell(&f, lon, lat);
        assert!(f.precip_mm[i][6] < 0.35 * f.precip_mm[i][0], "dry summer expected");
    }

    // Cold high latitudes.
    let siberia = class_at(&f, 100.0, 65.0);
    assert!(siberia.starts_with('D'), "Siberia is {siberia}");
    assert!(annual_t(&f, cell(&f, 100.0, 65.0)) < -2.0);
    assert_eq!(class_at(&f, 0.0, -80.0), "EF");
    assert!(["EF", "ET"].contains(&class_at(&f, -40.0, 72.0).as_str()));

    // Seasons: northern land is warmest in July, southern in January, and mid-latitude
    // continental interiors swing far more than the nearby ocean.
    let chicago = cell(&f, -90.0, 42.0);
    assert!(f.temp_c[chicago][6] > f.temp_c[chicago][0] + 15.0);
    let outback = cell(&f, 133.0, -30.0);
    assert!(f.temp_c[outback][0] > f.temp_c[outback][6] + 8.0);
    let atlantic = cell(&f, -40.0, 42.0);
    let swing = |i: usize| f.temp_c[i][6] - f.temp_c[i][0];
    assert!(swing(chicago) > 2.0 * swing(atlantic), "continentality: {} vs {}", swing(chicago), swing(atlantic));

    // Rain shadow: the windward (west) side of the Rockies is much wetter than the lee.
    assert!(annual_p(&f, cell(&f, -124.0, 45.0)) > 2.5 * annual_p(&f, cell(&f, -105.0, 46.0)));

    // Lapse rate: Tibet is far colder than lowland at the same latitude.
    assert!(annual_t(&f, cell(&f, 88.0, 33.0)) < annual_t(&f, cell(&f, 118.0, 33.0)) - 10.0);

    // Zonal structure over the ocean: warm equator, cooler poleward, both hemispheres.
    let ocean_mean = |lat: f64| -> f32 {
        let y = ((90.0 - lat) / 180.0 * f.height as f64) as u32;
        let mut sum = 0.0;
        let mut n = 0.0;
        for x in 0..f.width {
            if *height.get(x, y) < 0.0 {
                sum += annual_t(&f, f.index(x, y));
                n += 1.0;
            }
        }
        sum / n
    };
    let (eq, n30, n60, s30, s60) = (ocean_mean(0.0), ocean_mean(30.0), ocean_mean(60.0), ocean_mean(-30.0), ocean_mean(-60.0));
    assert!((24.0..32.0).contains(&eq), "equatorial ocean {eq}");
    assert!(eq > n30 && n30 > n60 && eq > s30 && s30 > s60, "{eq} {n30} {n60} {s30} {s60}");

    // Köppen raster: zero over ocean, a real class over land.
    for (i, &h) in height.data.iter().enumerate() {
        assert_eq!(f.koppen.data[i] == 0, h < 0.0);
    }
}

#[test]
fn winds_follow_the_three_cell_pattern() {
    let (height, f) = earth_run();
    let mean_u = |lat: f64| -> f32 {
        let y = ((90.0 - lat) / 180.0 * f.height as f64) as u32;
        let (mut sum, mut n) = (0.0, 0.0);
        for x in 0..f.width {
            if *height.get(x, y) < 0.0 {
                let i = f.index(x, y);
                sum += f.wind_u[i].iter().sum::<f32>() / 12.0;
                n += 1.0;
            }
        }
        sum / n
    };
    assert!(mean_u(15.0) < -2.0, "trades");
    assert!(mean_u(-15.0) < -2.0, "trades");
    assert!(mean_u(45.0) > 2.0 && mean_u(-45.0) > 2.0, "westerlies");
    assert!(mean_u(75.0) < 0.0, "polar easterlies");
}

#[test]
fn output_is_finite_in_range_and_deterministic() {
    let (_, a) = earth_run();
    let (_, b) = earth_run();
    assert_eq!(a.temp_c, b.temp_c);
    assert_eq!(a.precip_mm, b.precip_mm);
    assert_eq!(a.koppen, b.koppen);
    for i in 0..a.temp_c.len() {
        for m in 0..12 {
            assert!((-90.0..70.0).contains(&a.temp_c[i][m]), "T {}", a.temp_c[i][m]);
            assert!((0.0..1500.0).contains(&a.precip_mm[i][m]), "P {}", a.precip_mm[i][m]);
            assert!(a.wind_u[i][m].is_finite() && a.wind_v[i][m].is_finite());
        }
    }
}

#[test]
fn ocean_world_is_hemispherically_symmetric() {
    let height = LatLonGrid::filled(120, 60, -4000.0f32);
    let f = climate(&PlanetParams::default(), &ClimateInput { height_m: height, crest_m: None });
    assert!(f.koppen.data.iter().all(|&k| k == 0));
    for &lat in &[10.0, 30.0, 50.0, 70.0] {
        // Mirror rows exactly (cell() would round the two latitudes differently).
        let north = cell(&f, 0.0, lat);
        let south = f.index(f.width / 2, f.height - 1 - (north / f.width as usize) as u32);
        for m in 0..12 {
            let (tn, ts) = (f.temp_c[north][m], f.temp_c[south][(m + 6) % 12]);
            assert!((tn - ts).abs() < 2.0, "lat {lat} month {m}: {tn} vs {ts}");
        }
    }
}

#[test]
fn planet_parameters_do_what_they_say() {
    let height = earth_like_height(180, 90);
    let run = |p: PlanetParams| climate(&p, &ClimateInput { height_m: height.clone(), crest_m: None });
    let base = run(PlanetParams::default());
    let chicago = |f: &ClimateFields| {
        let i = cell(f, -90.0, 42.0);
        (f.temp_c[i][6] - f.temp_c[i][0], annual_t(f, i), annual_p(f, i))
    };
    let (swing0, t0, p0) = chicago(&base);

    // No tilt, no seasons.
    let flat = run(PlanetParams { axial_tilt_deg: 0.0, ..Default::default() });
    assert!(chicago(&flat).0.abs() < 3.0, "tilt 0 swing {}", chicago(&flat).0);
    // More tilt, bigger seasons.
    let tilted = run(PlanetParams { axial_tilt_deg: 40.0, ..Default::default() });
    assert!(chicago(&tilted).0 > swing0);
    // Offset and multiplier are plain shifts.
    let warm = run(PlanetParams { global_temp_offset_c: 5.0, ..Default::default() });
    assert!((chicago(&warm).1 - t0 - 5.0).abs() < 1e-3);
    let wet = run(PlanetParams { global_precip_mult: 2.0, ..Default::default() });
    assert!((chicago(&wet).2 / p0 - 2.0).abs() < 1e-3);
    // A dimmer sun is colder.
    let dim = run(PlanetParams { solar_constant_rel: 0.9, ..Default::default() });
    assert!(chicago(&dim).1 < t0 - 3.0);
    // Slower rotation widens the Hadley cell, so the subtropical desert belt moves poleward.
    let slow = run(PlanetParams { rotation_hours: 40.0, ..Default::default() });
    let dry_lat = |f: &ClimateFields| -> f64 {
        // Latitude of the driest cell in a north Pacific column (ocean from 5 to 54 N).
        let mut best = (f32::MAX, 0.0);
        for y in 0..f.height / 2 {
            let lat = 90.0 - (y as f64 + 0.5) * 2.0;
            if !(5.0..54.0).contains(&lat) {
                continue;
            }
            let x = 45; // longitude -135
            let p = annual_p(f, f.index(x, y));
            if p < best.0 {
                best = (p, lat);
            }
        }
        best.1
    };
    assert!(dry_lat(&slow) > dry_lat(&base) + 5.0, "dry belt {} vs {}", dry_lat(&slow), dry_lat(&base));
}

#[test]
fn works_at_other_resolutions_and_agrees_roughly() {
    let mut means = Vec::new();
    for &(w, h) in &[(72u32, 36u32), (180, 90), (360, 180)] {
        let height = earth_like_height(w, h);
        let f = climate(&PlanetParams::default(), &ClimateInput { height_m: height, crest_m: None });
        assert_eq!(f.temp_c.len(), (w * h) as usize);
        means.push(annual_t(&f, cell(&f, 22.0, 0.0)));
        assert!(f.temp_c.iter().all(|t| t.iter().all(|v| v.is_finite())));
    }
    assert!((means[0] - means[2]).abs() < 3.0 && (means[1] - means[2]).abs() < 2.0, "{means:?}");
}

#[test]
fn all_land_planet_does_not_break() {
    let height = LatLonGrid::filled(90, 45, 100.0f32);
    let f = climate(&PlanetParams::default(), &ClimateInput { height_m: height, crest_m: None });
    assert!(f.koppen.data.iter().all(|&k| k != 0));
    assert!(f.temp_c.iter().all(|t| t.iter().all(|v| v.is_finite())));
}

/// Change of each place's most different month: its mean, °C, and the share of the planet where
/// it is above 2 °C. Then the rms change of the yearly
/// rain, mm, over the planet.
fn change(a: &ClimateFields, b: &ClimateFields) -> (f32, f32, f32) {
    let (mut mean, mut much, mut rain, mut all) = (0.0f32, 0.0f32, 0.0f32, 0.0f32);
    for i in 0..a.temp_c.len() {
        let area = (((i / a.width as usize) as f32 + 0.5) / a.height as f32 * std::f32::consts::PI).sin_det();
        let warmer = (0..12).map(|m| (a.temp_c[i][m] - b.temp_c[i][m]).abs()).fold(0.0, f32::max);
        much += if warmer > 2.0 { area } else { 0.0 };
        mean += area * warmer;
        rain += area * (annual_p(a, i) - annual_p(b, i)).powi_det(2);
        all += area;
    }
    (mean / all, much / all, (rain / all).sqrt())
}

/// Heat, wind and rain must agree with each other when the model stops: they used to swing
/// between two climates (s10), so that one more round moved rain by 430 mm.
#[test]
fn one_more_round_changes_little() {
    let input = ClimateInput { height_m: earth_like_height(180, 90), crest_m: None };
    let run = |rounds| climate_to(&PlanetParams::default(), &input, &Tune::default(), rounds, crate::physics::CLOSE, None);
    let base = run(crate::physics::ROUNDS);
    for more in [1, 2, 5] {
        let (mean, much, rain) = change(&base, &run(crate::physics::ROUNDS + more));
        println!("{more} more: {mean} °C, over 2 °C on {much}, rain {rain} mm");
        assert!(mean < 0.3 && much < 0.02 && rain < 30.0, "{more} more rounds: {mean} °C, over 2 °C on {much}, rain {rain} mm");
    }
}

/// Rain is solved, not stopped halfway (s10: ten steps gave a small planet twice the rain).
#[test]
fn rain_is_solved_to_the_end() {
    for radius_m in [6.371e6, 3.0e6, 1.5e6] {
        let planet = PlanetParams { radius_m, ..Default::default() };
        for height_m in [earth_like_height(180, 90), LatLonGrid::filled(90, 45, 100.0f32)] {
            let input = ClimateInput { height_m, crest_m: None };
            let run = |close| climate_to(&planet, &input, &Tune::default(), 3, close, None);
            let (_, _, rain) = change(&run(crate::physics::CLOSE), &run(0.0));
            println!("radius {radius_m}: {rain} mm");
            assert!(rain < 25.0, "radius {radius_m}: {rain} mm from the solution");
        }
    }
}

/// The far side of a small planet's sea is as dry as a large one's (s10: 8,000 mm a year at
/// the pole of a 1,500 km planet).
#[test]
fn small_planets_do_not_drown_their_poles() {
    let mut height = LatLonGrid::filled(120, 60, -3000.0f32);
    height.data[..240].fill(100.0);
    let pole = |radius_m: f64| {
        let f = climate(&PlanetParams { radius_m, ..Default::default() }, &ClimateInput { height_m: height.clone(), crest_m: None });
        (annual_t(&f, 10), annual_p(&f, 10))
    };
    let (large, small) = (pole(6.371e6), pole(1.5e6));
    println!("pole: {large:?} against {small:?}");
    assert!(small.1 < 4.0 * large.1 + 100.0, "{small:?} against {large:?}");
}

/// Lying on its side a planet's poles get the most sun, and the equator the least.
#[test]
fn a_planet_on_its_side_has_warm_poles() {
    for height_m in [100.0f32, -3000.0] {
        let input = ClimateInput { height_m: LatLonGrid::filled(120, 60, height_m), crest_m: None };
        let f = climate(&PlanetParams { axial_tilt_deg: 90.0, ..Default::default() }, &input);
        let at = |y: usize| annual_t(&f, y * 120 + 60);
        println!("height {height_m}: pole {} middle {} equator {}", at(1), at(15), at(30));
        assert!(at(1) > at(30) + 3.0, "pole {} equator {}", at(1), at(30));
    }
}
