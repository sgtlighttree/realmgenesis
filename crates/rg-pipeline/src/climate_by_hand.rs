//! Climate by hand (`docs/design/layers-and-climate-by-hand.md`): what an app or an agent calls.
//! The strokes live in `WorldParams::climate_by_hand`. Generating builds them in; [`apply`] gives
//! them to a finished world, whose land then stays as it is.

use crate::{run_climate, PlanetParams, World, WorldParams};
use rg_climate::by_hand::{cover, repaint};
pub use rg_climate::by_hand::{dir_of, Change, ClimateEdit, ClimateEdits, Season, RAIN_TIMES, WARMER_C, WIDTH_KM};
use rg_climate::{ClimateFields, Koppen};
use rg_geo::{CubeField, DetMath};
use std::borrow::Cow;

/// Give a finished world this planet and these strokes. If only paint differs from what it has,
/// this takes milliseconds; a new planet or another current runs the model (about 2 s, twice that
/// on worlds finer than Normal). True if the model ran. People then are behind, as after
/// `rerun_climate`.
pub fn apply(world: &mut World, planet: &PlanetParams, edits: &ClimateEdits) -> bool {
    let planet = PlanetParams { radius_m: world.params.tectonics.radius_m, ..*planet };
    let (seed, radius_m) = (world.params.tectonics.seed, planet.radius_m);
    let runs = planet != world.params.planet || edits.causes(seed) != world.params.climate_by_hand.causes(seed);
    world.params.climate_by_hand = edits.clone();
    if runs {
        crate::rerun_climate(world, &planet);
        return true;
    }
    repaint(&mut world.climate, edits, seed, radius_m);
    if let Some(n) = &mut world.normal {
        repaint(&mut n.climate, edits, seed, radius_m);
    }
    if let Some(a) = &mut world.alive {
        a.behind = true;
    }
    false
}

/// Give the world the climate of `made`, the same world after [`apply`] on another thread.
pub fn take(world: &mut World, made: World) {
    (world.params.planet, world.params.climate_by_hand) = (made.params.planet, made.params.climate_by_hand);
    (world.climate_heights, world.climate) = (made.climate_heights, made.climate);
    world.timings.climate_ms = made.timings.climate_ms;
    if let (Some(n), Some(m)) = (&mut world.normal, made.normal) {
        (n.climate_heights, n.climate) = (m.climate_heights, m.climate);
    }
    if let Some(a) = &mut world.alive {
        a.behind = true;
    }
}

/// Do strokes wait that should shape the land, or did the land get some that are gone? Only a new
/// "Generate" brings the two together.
pub fn land_is_behind(world: &World) -> bool {
    let seed = world.params.tectonics.seed;
    !world.eroded_by_hand.on(seed).eq(world.params.climate_by_hand.for_land().on(seed))
}

/// What strokes would do, before they are applied.
pub struct Preview {
    /// To draw the climate layers with (`layers::climate_images_of`). Paint is exact. Of a
    /// current only the warmer or colder water shows: what it does to the coasts needs the model.
    pub climate: ClimateFields,
    /// The cells of the climate's grid that get another climate than the world has now.
    pub touched: Vec<Touched>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Touched {
    /// Middle of the cell, degrees. A cell is `180 / climate.height` degrees wide.
    pub lat: f64,
    pub lon: f64,
    /// Mean of the year.
    pub warmer_c: f32,
    /// Rain and snow of the year, times what they are now.
    pub rain: f32,
}

/// How the world would look with `wanted` instead of its own strokes: quick enough to call while
/// one is being drawn.
pub fn preview(world: &World, wanted: &ClimateEdits) -> Preview {
    let (seed, radius_m) = (world.params.tectonics.seed, world.params.tectonics.radius_m);
    let now = &world.climate;
    let mut climate = now.clone();
    repaint(&mut climate, wanted, seed, radius_m);
    let (w, h) = (now.width as usize, now.height as usize);
    let (has, wants) = (world.params.climate_by_hand.causes(seed), wanted.causes(seed));
    let come = wants.iter().filter(|e| !has.contains(e)).map(|e| (e, 1.0));
    let go = has.iter().filter(|e| !wants.contains(e)).map(|e| (e, -1.0));
    for (e, sign) in come.chain(go) {
        let Change::Current { warmer_c } = e.change else { continue };
        for (i, share, _) in cover(e, radius_m, w, h) {
            if now.koppen.data[i] == 0 {
                climate.temp_c[i].iter_mut().for_each(|t| *t += sign * share * warmer_c);
            }
        }
    }
    let year = |v: &[f32; 12]| v.iter().sum::<f32>();
    let touched = (0..w * h)
        .filter(|&i| climate.temp_c[i] != now.temp_c[i] || climate.precip_mm[i] != now.precip_mm[i])
        .map(|i| Touched {
            lat: 90.0 - ((i / w) as f64 + 0.5) * 180.0 / h as f64,
            lon: ((i % w) as f64 + 0.5) * 360.0 / w as f64 - 180.0,
            warmer_c: (year(&climate.temp_c[i]) - year(&now.temp_c[i])) / 12.0,
            rain: year(&climate.precip_mm[i]) / year(&now.precip_mm[i]).max(0.01),
        })
        .collect();
    Preview { climate, touched }
}

/// What a stroke did in the finished world, for its row in the list.
#[derive(Clone, Copy, Debug)]
pub struct CameOut {
    /// The stroke's number.
    pub id: u32,
    /// On the land in the middle of the stroke; of a current: on the coasts within 500 km of it.
    /// None: no land there.
    pub land: Option<Here>,
    pub sea: Option<Here>,
}

/// Two numbers each: without any stroke, and as it is now. So where strokes overlap, each of them
/// tells what they do together.
#[derive(Clone, Copy, Debug)]
pub struct Here {
    /// Mean of the year, °C.
    pub temp_c: [f32; 2],
    /// Rain and snow of a year, mm.
    pub rain_mm: [f32; 2],
    /// The climate zone with most of the area; None at sea.
    pub zone: [Option<Koppen>; 2],
    /// Share of the area that is in another climate zone now.
    pub rezoned: f32,
}

/// What each stroke of this world came out as. With paint alone this takes milliseconds; with a
/// current the model runs once without it (about 2 s), so call it away from the window's thread.
pub fn came_out(world: &World) -> Vec<CameOut> {
    let seed = world.params.tectonics.seed;
    let edits = &world.params.climate_by_hand;
    if !edits.any_on(seed) {
        return Vec::new();
    }
    let now = &world.climate;
    let nature = with_strokes(&world.params, &world.tectonics.height_m, now, &ClimateEdits::default());
    let (w, h) = (now.width as usize, now.height as usize);
    let of = |e: &ClimateEdit, land: bool| {
        // A current's coasts lie beside it.
        let coast = land && !e.is_paint();
        let wide = if coast { ClimateEdit { width_km: e.width_km + 1000.0, ..e.clone() } } else { e.clone() };
        let mut cells = cover(&wide, world.params.tectonics.radius_m, w, h);
        cells.retain(|c| (now.koppen.data[c.0] != 0) == land);
        let most = cells.iter().map(|c| c.1).fold(0.0, f32::max);
        // The middle of it; of a stroke narrower than a cell, or a coast, what there is.
        let from = if coast { 0.0 } else { most.min(0.9) };
        cells.retain(|c| c.1 >= from);
        measure(&nature, now, &cells.iter().map(|c| c.0).collect::<Vec<_>>())
    };
    edits.on(seed).map(|e| CameOut { id: e.id, land: of(e, true), sea: of(e, false) }).collect()
}

fn measure(before: &ClimateFields, now: &ClimateFields, cells: &[usize]) -> Option<Here> {
    let (w, h) = (now.width as usize, now.height as f64);
    let area = |i: usize| ((0.5 - ((i / w) as f64 + 0.5) / h) * std::f64::consts::PI).cos_det() as f32;
    let all: f32 = cells.iter().map(|&i| area(i)).sum();
    if cells.is_empty() {
        return None;
    }
    let mean = |v: &[[f32; 12]]| cells.iter().map(|&i| area(i) * v[i].iter().sum::<f32>()).sum::<f32>() / all;
    let zone = |c: &ClimateFields| {
        let mut of = [0.0f32; 256];
        cells.iter().for_each(|&i| of[c.koppen.data[i] as usize] += area(i));
        Koppen::from_u8((0..256).max_by(|&a, &b| of[a].total_cmp(&of[b])).unwrap_or(0) as u8)
    };
    let moved = cells.iter().filter(|&&i| before.koppen.data[i] != now.koppen.data[i]).fold(0.0, |sum, &i| sum + area(i));
    Some(Here {
        temp_c: [mean(&before.temp_c) / 12.0, mean(&now.temp_c) / 12.0],
        rain_mm: [mean(&before.precip_mm), mean(&now.precip_mm)],
        zone: [zone(before), zone(now)],
        rezoned: moved / all,
    })
}

/// `climate` (over `height_m`, with the strokes of `params`) as it is with other strokes. Runs the
/// model only if a current differs.
pub(crate) fn with_strokes<'a>(params: &WorldParams, height_m: &CubeField<f32>, climate: &'a ClimateFields, wanted: &ClimateEdits) -> Cow<'a, ClimateFields> {
    let (seed, has) = (params.tectonics.seed, &params.climate_by_hand);
    if has.on(seed).eq(wanted.on(seed)) {
        return Cow::Borrowed(climate);
    }
    if has.causes(seed) != wanted.causes(seed) {
        return Cow::Owned(run_climate(params, wanted, height_m).1);
    }
    let mut out = climate.clone();
    repaint(&mut out, wanted, seed, params.tectonics.radius_m);
    Cow::Owned(out)
}

/// The climate that shapes the land: fjords are cut by the ice of this one.
pub(crate) fn for_land<'a>(params: &WorldParams, height_m: &CubeField<f32>, climate: &'a ClimateFields) -> Cow<'a, ClimateFields> {
    with_strokes(params, height_m, climate, &params.climate_by_hand.for_land())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{file, generate};

    fn params() -> WorldParams {
        let mut p = WorldParams::default();
        (p.tectonics.seed, p.tectonics.res, p.erosion.canonical_res) = (1, 96, 64);
        p
    }

    /// The cell of land with most land around it, as a place.
    fn inland(w: &World) -> glam::DVec3 {
        let c = &w.climate;
        let (cw, ch) = (c.width as usize, c.height as usize);
        let land = |x: usize, y: usize| c.koppen.data[y * cw + x % cw] != 0;
        let around = |x: usize, y: usize| (0..=16).flat_map(|b| (0..=16).map(move |a| (a, b))).filter(|&(a, b)| land(x + cw + a - 8, y + b - 8)).count();
        let (x, y) = (30..ch - 30).flat_map(|y| (0..cw).map(move |x| (x, y))).max_by_key(|&(x, y)| around(x, y)).unwrap();
        dir_of([90.0 - (y as f64 + 0.5) * 180.0 / ch as f64, (x as f64 + 0.5) * 360.0 / cw as f64 - 180.0])
    }

    #[test]
    fn paint_changes_the_climate_and_not_the_land() {
        let plain = generate(&params());
        let at = inland(&plain);
        let mut p = params();
        let id = p.climate_by_hand.add(vec![at], 1500.0, Change::Paint { warmer_c: -12.0, rain: 2.0, season: Season::AllYear }, 1).unwrap();
        let made = generate(&p);
        assert!(plain.tectonics.height_m.data == made.tectonics.height_m.data, "the land moved");
        let (a, b) = (plain.hydrology.as_ref().unwrap(), made.hydrology.as_ref().unwrap());
        assert!(a.drainage_km2.data == b.drainage_km2.data && a.fjords.len() == b.fjords.len());

        let out = came_out(&made);
        let here = out[0].land.unwrap();
        assert!(out[0].id == id && (here.temp_c[1] - here.temp_c[0] + 12.0).abs() < 0.2, "{here:?}");
        assert!((here.rain_mm[1] / here.rain_mm[0] - 2.0).abs() < 0.05 && here.rezoned > 0.5, "{here:?}");

        // Painting on the finished world, the preview, and the file: all the same climate.
        let mut painted = plain.clone();
        assert_eq!(preview(&painted, &p.climate_by_hand).climate.temp_c, made.climate.temp_c);
        assert!(!apply(&mut painted, &p.planet, &p.climate_by_hand), "the model ran");
        let same = |a: &World, b: &World| {
            let same = |a: &ClimateFields, b: &ClimateFields| a.temp_c == b.temp_c && a.precip_mm == b.precip_mm && a.koppen == b.koppen && a.current_u == b.current_u && a.before_paint == b.before_paint;
            same(&a.climate, &b.climate) && same(&a.normal.as_ref().unwrap().climate, &b.normal.as_ref().unwrap().climate)
        };
        assert!(same(&painted, &made));
        let mut read = file::from_file(&file::to_file(&painted)).unwrap();
        assert!(same(&read, &made) && read.params.climate_by_hand == p.climate_by_hand && !land_is_behind(&read));
        // And off again, after it came from a file.
        apply(&mut read, &p.planet, &ClimateEdits::default());
        assert!(same(&read, &plain) && came_out(&read).is_empty());

        // Asked to shape the land, it waits for "Generate".
        p.climate_by_hand.shapes_land = true;
        apply(&mut painted, &p.planet, &p.climate_by_hand);
        assert!(land_is_behind(&painted));
        let made = generate(&p);
        assert!(!land_is_behind(&made) && made.tectonics.height_m.data != plain.tectonics.height_m.data);
        let read = file::from_file(&file::to_file(&made)).unwrap();
        assert_eq!(read.eroded_by_hand, p.climate_by_hand);
    }

    #[test]
    fn strokes_of_another_seed_do_nothing() {
        let plain = generate(&params());
        let mut p = params();
        p.climate_by_hand.add(vec![inland(&plain)], 1500.0, Change::Paint { warmer_c: -12.0, rain: 2.0, season: Season::AllYear }, 2).unwrap();
        assert!(preview(&plain, &p.climate_by_hand).touched.is_empty());
        assert_eq!(generate(&p).climate.temp_c, plain.climate.temp_c);
    }
}
