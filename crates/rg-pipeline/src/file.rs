//! `World` ↔ world file. Everything committed is stored as data, never re-derived on load
//! (ARCHITECTURE §5): loading a file reproduces the world exactly, even if the generators
//! change later.

use crate::{Timings, World, WorldParams};
use rg_climate::{ClimateFields, LatLonGrid, PlanetParams};
use rg_geo::CubeField;
use rg_tectonics::{Plate, TectonicSnapshot, TectonicsParams};
use rg_world::{Chunk, WorldFile};
use serde_json::json;

/// Version of the chunk set below. Bump on any change to names or meanings.
/// 2 (s01): erosion params + hydrology chunks. Schema-1 files still load (no hydrology).
/// 3 (s01): macro height may be finer than tectonics (`snapshot.height_res`) and is read
/// with the drained interpolant (`macro_interp`); erosion seed, Rho8, lithology, roughness.
/// Older files load; their macro is now read with the drained interpolant too (streamed
/// detail is not under the contract yet: `DETAIL_GENERATOR_VERSION` = 0).
/// 4 (s01): `hydrology.uplift_mm_yr` (optional chunk; older files load without it).
/// 5 (s05, R3): `tectonics.active_share`, a `conditioning` header (absent = procedural),
/// optional chunks `tectonics.margin` (u8) and `tectonics.convergence_mm_yr` (f32, read by
/// erosion's uplift). Older files load without them (no Margins layer; uplift falls back to
/// the plates' rotations).
/// 6 (s10): `erosion.params` holds every erosion setting, `land` and `ages` included.
/// 7: `alive.*` chunks (towns, cultures, states, names; alive-world.md §2.5), and `normal.*`
/// (`World::normal`). Both optional.
/// 8: `eroded_under` and `close_ups` in the header, `close_up.*` chunks. Both optional.
/// 9: `by_hand` in the header (mountains drawn by the author). Optional.
/// 10: `climate_by_hand` and `eroded_by_hand` in the header (climate painted by the author),
/// `maps` in the header (finished maps the author keeps),
/// `shape` in the header (what close-ups have more or less of; also in each of `close_ups`),
/// chunks `climate.current_u/v` (empty currents when absent) and `climate.unpainted_*`. Optional.
pub const WORLD_SCHEMA: u32 = 10;

pub fn to_file(w: &World) -> WorldFile {
    let t = &w.params.tectonics;
    let plates: Vec<_> = w
        .tectonics
        .plates
        .iter()
        .map(|pl| json!({"pole": [pl.euler_pole.x, pl.euler_pole.y, pl.euler_pole.z], "omega": pl.omega, "continental": pl.continental}))
        .collect();
    let mut header = json!({
        "app": "RealmGenesis",
        "schema": WORLD_SCHEMA,
        "face_warp": rg_geo::cube::FACE_WARP_ID,
        "tectonics": {
            "seed": t.seed, "res": t.res, "radius_m": t.radius_m, "plate_count": t.plate_count,
            "land_fraction": t.land_fraction, "continent_count_hint": t.continent_count_hint,
            "mountain_scale": t.mountain_scale, "roughness": t.roughness,
            "active_share": t.active_share,
            "inland_seas": t.inland_seas,
        },
        "planet": planet_header(&w.params.planet),
        "eroded_under": planet_header(&w.eroded_under),
        "snapshot": {
            "sea_level_offset_m": w.tectonics.sea_level_offset_m,
            // The committed macro height can be finer than the other tectonic fields.
            "height_res": w.tectonics.height_m.res,
            "macro_interp": rg_geo::field::MACRO_INTERP_ID,
            "land_fraction": w.tectonics.land_fraction,
            "plates": plates,
        },
        "climate": {"width": w.climate.width, "height": w.climate.height, "model": "physics"},
        "erosion": {
            "params": serde_json::to_value(&w.params.erosion).expect("plain numbers"),
            "hydrology_res": w.hydrology.as_ref().map(|h| h.drainage_km2.res),
            "height_scale": w.hydrology.as_ref().and_then(|h| h.height_scale),
        },
    });
    // R3: how the coasts were made (R3.2 adds imports; absent in older files = procedural).
    header["conditioning"] = crate::import::conditioning_header(&t.conditioning);
    // Only written if there is something, so other worlds' files stay as they are.
    if !t.by_hand.is_empty() {
        header["by_hand"] = serde_json::to_value(&t.by_hand).expect("plain numbers");
    }
    for (name, edits) in [("climate_by_hand", &w.params.climate_by_hand), ("eroded_by_hand", &w.eroded_by_hand)] {
        if *edits != Default::default() {
            header[name] = serde_json::to_value(edits).expect("plain numbers");
        }
    }
    if !w.params.maps.is_empty() {
        header["maps"] = serde_json::to_value(&w.params.maps).expect("plain numbers");
    }
    if !w.params.shape.is_natural() {
        header["shape"] = serde_json::to_value(w.params.shape).expect("plain numbers");
    }
    header["alive"] = serde_json::to_value(&w.params.alive).expect("plain numbers");
    // A file without people has settings and edits too, so they carry the version themselves.
    header["alive"]["version"] = crate::alive::VERSION.into();
    if let Some(n) = &w.normal {
        header["normal"] = json!({"height_res": n.height_m.res, "plates_res": n.plates.as_ref().map(|p| p.crust.res), "hydrology_res": n.hydrology.drainage_km2.res});
    }
    header["close_ups"] = crate::close_up::header(w);
    WorldFile {
        header,
        chunks: vec![
            Chunk::f32s("tectonics.height_m", &w.tectonics.height_m.data),
            Chunk::u16s("tectonics.plate_id", &w.tectonics.plate_id.data),
            Chunk::u8s("tectonics.crust", &w.tectonics.crust.data),
            Chunk::u8s("tectonics.boundary", &w.tectonics.boundary.data),
        ]
        .into_iter()
        .chain(w.tectonics.margin.as_ref().map(|m| Chunk::u8s("tectonics.margin", &m.data)))
        .chain(crate::import::source_chunks(&t.conditioning))
        .chain(w.tectonics.convergence_mm_yr.as_ref().map(|c| Chunk::f32s("tectonics.convergence_mm_yr", &c.data)))
        .chain(climate_chunks("", &w.climate_heights, &w.climate))
        .chain(w.hydrology.iter().flat_map(|h| hydrology_chunks("", h)))
        .chain(w.normal.iter().flat_map(|n| {
            let mut chunks = vec![Chunk::f32s("normal.height_m", &n.height_m.data)];
            if let Some(p) = &n.plates {
                chunks.push(Chunk::u16s("normal.plate_id", &p.plate_id.data));
                chunks.push(Chunk::u8s("normal.crust", &p.crust.data));
                chunks.push(Chunk::u8s("normal.boundary", &p.boundary.data));
            }
            chunks.extend(climate_chunks("normal.", &n.climate_heights, &n.climate));
            chunks.extend(hydrology_chunks("normal.", &n.hydrology));
            chunks
        }))
        .chain(crate::alive::to_chunks(w))
        .chain(crate::close_up::to_chunks(w))
        .collect(),
    }
}

fn planet_header(p: &PlanetParams) -> serde_json::Value {
    json!({
        "axial_tilt_deg": p.axial_tilt_deg, "rotation_hours": p.rotation_hours,
        "solar_constant_rel": p.solar_constant_rel, "global_temp_offset_c": p.global_temp_offset_c,
        "global_precip_mult": p.global_precip_mult,
    })
}

fn read_planet(h: &serde_json::Value, radius_m: f64) -> Result<PlanetParams, String> {
    let num = |k: &str| h[k].as_f64().ok_or(format!("missing {k}"));
    Ok(PlanetParams {
        radius_m,
        axial_tilt_deg: num("axial_tilt_deg")?,
        rotation_hours: num("rotation_hours")?,
        solar_constant_rel: num("solar_constant_rel")?,
        global_temp_offset_c: num("global_temp_offset_c")?,
        global_precip_mult: num("global_precip_mult")?,
    })
}

/// `prefix` tells the climate and rivers of `World::normal` from the world's own.
fn climate_chunks(prefix: &str, heights: &LatLonGrid<f32>, c: &ClimateFields) -> Vec<Chunk> {
    let months = |name: &str, v: &[[f32; 12]]| Chunk::f32s(&format!("{prefix}climate.{name}"), v.as_flattened());
    let mut out = vec![
        Chunk::f32s(&format!("{prefix}climate.heights"), &heights.data),
        months("temp_c", &c.temp_c),
        months("precip_mm", &c.precip_mm),
        months("wind_u", &c.wind_u),
        months("wind_v", &c.wind_v),
        Chunk::u8s(&format!("{prefix}climate.koppen"), &c.koppen.data),
    ];
    // Empty in a world from an older file.
    if !c.current_u.is_empty() {
        out.push(Chunk::f32s(&format!("{prefix}climate.current_u"), &c.current_u));
        out.push(Chunk::f32s(&format!("{prefix}climate.current_v"), &c.current_v));
    }
    if let Some(b) = &c.before_paint {
        out.push(months("unpainted_temp_c", &b.temp_c));
        out.push(months("unpainted_precip_mm", &b.precip_mm));
    }
    out
}

fn hydrology_chunks(prefix: &str, h: &crate::Hydrology) -> Vec<Chunk> {
    let floats = |name: &str, v: &[f32]| Chunk::f32s(&format!("{prefix}hydrology.{name}"), v);
    let mut out = vec![
        floats("drainage_km2", &h.drainage_km2.data),
        floats("flow_dir", h.flow_dir.data.as_flattened()),
        floats("lake_depth_m", &h.lake_depth_m.data),
    ];
    out.extend(h.uplift_mm_yr.as_ref().map(|u| floats("uplift_mm_yr", &u.data)));
    let rivers = h.rivers.iter();
    let rivers = rivers.flat_map(|r| [r.from.x as f32, r.from.y as f32, r.from.z as f32, r.to.x as f32, r.to.y as f32, r.to.z as f32, r.area_km2]);
    out.push(floats("rivers", &rivers.collect::<Vec<f32>>()));
    if !h.fjords.is_empty() {
        let fjords = h.fjords.iter().flat_map(|r| [r.from.x as f32, r.from.y as f32, r.from.z as f32, r.to.x as f32, r.to.y as f32, r.to.z as f32, r.width_m[0], r.width_m[1], r.depth_m[0], r.depth_m[1]]);
        out.push(floats("fjords", &fjords.collect::<Vec<f32>>()));
    }
    out
}

pub fn from_file(f: &WorldFile) -> Result<World, String> {
    let h = &f.header;
    let schema = h["schema"].as_u64().unwrap_or(0);
    if !(1..=WORLD_SCHEMA as u64).contains(&schema) {
        return Err(format!("world schema {schema} isn't supported (this build reads 1..={WORLD_SCHEMA})"));
    }
    let num = |v: &serde_json::Value, k: &str| v[k].as_f64().ok_or(format!("missing {k}"));
    let th = &h["tectonics"];
    let tectonics = TectonicsParams {
        seed: th["seed"].as_u64().ok_or("missing seed")?,
        res: num(th, "res")? as u32,
        radius_m: num(th, "radius_m")?,
        plate_count: num(th, "plate_count")? as u32,
        land_fraction: num(th, "land_fraction")? as f32,
        continent_count_hint: num(th, "continent_count_hint")? as u32,
        mountain_scale: num(th, "mountain_scale")? as f32,
        roughness: num(th, "roughness")? as f32,
        // Schema < 5 predates R3; regenerating such a world uses today's default.
        active_share: th["active_share"].as_f64().unwrap_or(0.25) as f32,
        inland_seas: th["inland_seas"].as_f64().unwrap_or(0.15) as f32,
        conditioning: crate::import::conditioning_from_file(&h["conditioning"], f)?,
        by_hand: match h.get("by_hand") {
            Some(v) => serde_json::from_value(v.clone()).map_err(|e| format!("mountains by hand: {e}"))?,
            None => Default::default(),
        },
    };
    let climate_edits = |name: &str| match h.get(name) {
        Some(v) => serde_json::from_value(v.clone()).map_err(|e| format!("climate by hand: {e}")),
        None => Ok(rg_climate::by_hand::ClimateEdits::default()),
    };
    let mut maps: Vec<crate::looks::KeptMap> = match h.get("maps") {
        Some(v) => serde_json::from_value(v.clone()).map_err(|e| format!("finished maps: {e}"))?,
        None => Vec::new(),
    };
    maps.retain(|m| m.is_sound());
    let shape: rg_regional::LandShape = match h.get("shape") {
        Some(v) => serde_json::from_value(v.clone()).map_err(|e| format!("shape of the land: {e}"))?,
        None => Default::default(),
    };
    let planet = read_planet(&h["planet"], tectonics.radius_m)?;
    // Not written before schema 8: then the climate wasn't changed later, most likely.
    let eroded_under = h.get("eroded_under").map_or(Ok(planet), |v| read_planet(v, tectonics.radius_m))?;
    let get = |name: &str| f.chunk(name).ok_or(format!("missing chunk {name}"));
    let res = tectonics.res;
    let cube_u8 = |name: &str| -> Result<CubeField<u8>, String> {
        let data = get(name)?.bytes.clone();
        check_len(name, data.len(), 6 * (res as usize + 1).pow(2))?;
        Ok(CubeField { res, data })
    };
    let plate_data = get("tectonics.plate_id")?.as_u16s().ok_or("plate_id: wrong type")?;
    check_len("tectonics.plate_id", plate_data.len(), 6 * (res as usize + 1).pow(2))?;
    let sh = &h["snapshot"];
    let plates = sh["plates"]
        .as_array()
        .ok_or("missing plates")?
        .iter()
        .map(|p| {
            let pole = p["pole"].as_array().ok_or("bad plate")?;
            let v = |i: usize| pole.get(i).and_then(|x| x.as_f64()).ok_or("bad pole");
            Ok(Plate {
                euler_pole: glam::DVec3::new(v(0)?, v(1)?, v(2)?),
                omega: p["omega"].as_f64().ok_or("bad omega")?,
                continental: p["continental"].as_bool().unwrap_or(false),
            })
        })
        .collect::<Result<Vec<_>, &str>>()?;
    let height_res = sh["height_res"].as_u64().map_or(res, |r| r as u32);
    let height_data = get("tectonics.height_m")?.as_f32s().ok_or("tectonics.height_m: wrong type")?;
    check_len("tectonics.height_m", height_data.len(), 6 * (height_res as usize + 1).pow(2))?;
    let snapshot = TectonicSnapshot {
        height_m: CubeField { res: height_res, data: height_data },
        plate_id: CubeField { res, data: plate_data },
        crust: cube_u8("tectonics.crust")?,
        boundary: cube_u8("tectonics.boundary")?,
        margin: if f.chunk("tectonics.margin").is_some() { Some(cube_u8("tectonics.margin")?) } else { None },
        land_cover: None,
        convergence_mm_yr: match f.chunk("tectonics.convergence_mm_yr") {
            Some(c) => {
                let data = c.as_f32s().ok_or("tectonics.convergence_mm_yr: wrong type")?;
                check_len("tectonics.convergence_mm_yr", data.len(), 6 * (res as usize + 1).pow(2))?;
                Some(CubeField { res, data })
            }
            None => None,
        },
        plates,
        sea_level_offset_m: num(sh, "sea_level_offset_m")? as f32,
        land_fraction: num(sh, "land_fraction")? as f32,
        dynamic_topo_m: None,
        pin: None,
        guided: None,
        guided_tolerance: None,
        valley_m: None,
        map_lake: None,
        map_downstream: None,
        untouched_m: None,
        moved: None,
        not_moved: Vec::new(),
    };
    let ch = &h["climate"];
    let (cw, chh) = (num(ch, "width")? as u32, num(ch, "height")? as u32);
    let (climate_heights, climate) = read_climate(f, "", cw, chh)?;
    let eh = &h["erosion"];
    // Files before schema 6 listed these settings one by one; they load with today's defaults
    // (their heights are stored, so only generating them again differs).
    let erosion = if schema >= 6 {
        serde_json::from_value(eh["params"].clone()).map_err(|e| format!("erosion settings: {e}"))?
    } else {
        let mut p = rg_erosion::ErosionParams::default();
        p.ages.glacier_cut = 0.0;
        p
    };
    let hydrology = match eh["hydrology_res"].as_u64() {
        Some(res) if schema >= 2 => Some(crate::Hydrology { height_scale: eh["height_scale"].as_f64(), ..read_hydrology(f, "", res as u32)? }),
        _ => None,
    };
    let alive_params = match h.get("alive") {
        Some(v) => crate::alive::check_version(v).and_then(|()| serde_json::from_value(v.clone()).map_err(|e| format!("people settings: {e}")))?,
        None => Default::default(), // schema < 7
    };
    let normal = match h.get("normal") {
        Some(n) => {
            let res = num(n, "height_res")? as u32;
            let height = floats(f, "normal.height_m", 6 * (res as usize + 1).pow(2))?;
            let (climate_heights, climate) = read_climate(f, "normal.", cw, chh)?;
            let hydrology = read_hydrology(f, "normal.", num(n, "hydrology_res")? as u32)?;
            let plates = match n["plates_res"].as_u64() {
                Some(res) => {
                    let (res, count) = (res as u32, 6 * (res as usize + 1).pow(2));
                    let bytes = |name: &str| -> Result<CubeField<u8>, String> {
                        let data = f.chunk(name).ok_or(format!("missing chunk {name}"))?.bytes.clone();
                        check_len(name, data.len(), count)?;
                        Ok(CubeField { res, data })
                    };
                    let id = f.chunk("normal.plate_id").and_then(|c| c.as_u16s()).ok_or("missing chunk normal.plate_id")?;
                    check_len("normal.plate_id", id.len(), count)?;
                    Some(crate::PlateMap { plate_id: CubeField { res, data: id.to_vec() }, crust: bytes("normal.crust")?, boundary: bytes("normal.boundary")? })
                }
                None => None,
            };
            Some(Box::new(crate::Ground { height_m: CubeField { res, data: height }, hydrology, climate_heights, climate, plates }))
        }
        None => None,
    };
    Ok(World {
        hydrology,
        normal,
        alive: crate::alive::from_chunks(f)?,
        eroded_under,
        eroded_by_hand: climate_edits("eroded_by_hand")?,
        close_ups: crate::close_up::from_file(f, tectonics.radius_m)?,
        history: None,
        params: WorldParams { tectonics, erosion, planet, alive: alive_params, climate_by_hand: climate_edits("climate_by_hand")?, maps, shape: shape.sound() },
        tectonics: snapshot,
        climate_heights,
        climate,
        timings: Timings::default(),
    })
}

/// `n` floats from the chunk `name`.
fn floats(f: &WorldFile, name: &str, n: usize) -> Result<Vec<f32>, String> {
    let c = f.chunk(name).ok_or(format!("missing chunk {name}"))?;
    let v = c.as_f32s().ok_or(format!("{name}: wrong type"))?;
    check_len(name, v.len(), n)?;
    Ok(v)
}

fn read_climate(f: &WorldFile, prefix: &str, width: u32, height: u32) -> Result<(LatLonGrid<f32>, ClimateFields), String> {
    let n = (width * height) as usize;
    let months = |name: &str| -> Result<Vec<[f32; 12]>, String> { Ok(floats(f, &format!("{prefix}climate.{name}"), n * 12)?.as_chunks::<12>().0.to_vec()) };
    let koppen = f.chunk(&format!("{prefix}climate.koppen")).ok_or(format!("missing chunk {prefix}climate.koppen"))?.bytes.clone();
    check_len("climate.koppen", koppen.len(), n)?;
    let has = |name: &str| f.chunk(&format!("{prefix}climate.{name}")).is_some();
    let currents = |name: &str| if has(name) { floats(f, &format!("{prefix}climate.{name}"), n) } else { Ok(Vec::new()) };
    let before_paint = if has("unpainted_temp_c") {
        Some(Box::new(rg_climate::Months { temp_c: months("unpainted_temp_c")?, precip_mm: months("unpainted_precip_mm")? }))
    } else {
        None
    };
    let climate = ClimateFields {
        width,
        height,
        temp_c: months("temp_c")?,
        precip_mm: months("precip_mm")?,
        koppen: LatLonGrid::from_vec(width, height, koppen),
        wind_u: months("wind_u")?,
        wind_v: months("wind_v")?,
        current_u: currents("current_u")?,
        current_v: currents("current_v")?,
        before_paint,
    };
    Ok((LatLonGrid::from_vec(width, height, floats(f, &format!("{prefix}climate.heights"), n)?), climate))
}

/// Without `height_scale`, which is in the header.
fn read_hydrology(f: &WorldFile, prefix: &str, res: u32) -> Result<crate::Hydrology, String> {
    let samples = 6 * (res as usize + 1).pow(2);
    let name = |n: &str| format!("{prefix}hydrology.{n}");
    let field = |n: &str| -> Result<CubeField<f32>, String> { Ok(CubeField { res, data: floats(f, &name(n), samples)? }) };
    let rivers = f.chunk(&name("rivers")).ok_or(format!("missing chunk {prefix}hydrology.rivers"))?.as_f32s().ok_or("rivers: wrong type")?;
    let v3 = |a: &[f32]| glam::DVec3::new(a[0] as f64, a[1] as f64, a[2] as f64);
    let river = |r: &[f32; 7]| rg_erosion::RiverSegment { from: v3(&r[0..3]), to: v3(&r[3..6]), area_km2: r[6] };
    let fjords = match f.chunk(&name("fjords")) {
        Some(c) => c.as_f32s().ok_or("fjords: wrong type")?,
        None => Vec::new(), // none, or a file from before there were any
    };
    let fjord = |r: &[f32; 10]| rg_erosion::fjords::FjordReach { from: v3(&r[0..3]), to: v3(&r[3..6]), width_m: [r[6], r[7]], depth_m: [r[8], r[9]] };
    Ok(crate::Hydrology {
        drainage_km2: field("drainage_km2")?,
        flow_dir: CubeField { res, data: floats(f, &name("flow_dir"), samples * 3)?.as_chunks::<3>().0.to_vec() },
        lake_depth_m: field("lake_depth_m")?,
        uplift_mm_yr: if f.chunk(&name("uplift_mm_yr")).is_some() { Some(field("uplift_mm_yr")?) } else { None },
        height_scale: None,
        rivers: rivers.as_chunks::<7>().0.iter().map(river).collect(),
        fjords: fjords.as_chunks::<10>().0.iter().map(fjord).collect(),
        stats: Default::default(),
    })
}

fn check_len(name: &str, got: usize, want: usize) -> Result<(), String> {
    if got == want { Ok(()) } else { Err(format!("{name}: {got} values, expected {want}")) }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Worlds saved before there was glacier wear stay without it, whatever the default is.
    #[test]
    fn old_worlds_have_no_glacier_wear() {
        let p: rg_erosion::ErosionParams = serde_json::from_str(r#"{ "ages": {} }"#).unwrap();
        assert_eq!(p.ages.glacier_cut, 0.0);
    }

    #[test]
    fn save_load_save_is_byte_identical() {
        let mut params = WorldParams::default();
        params.tectonics.res = 32;
        params.tectonics.seed = 7;
        let look = crate::looks::Look::built_in().remove(0);
        let mut plan = crate::looks::MapPlan::new("The North", crate::looks::Extent::Region { middle_deg: [60.0, 12.0], width_km: 900.0 }, look);
        plan.names.write("Here be dragons", crate::looks::by_hand::Style::Sea, [61.0, 13.5]).unwrap();
        params.maps.push(crate::looks::KeptMap { id: 3, seed: 7, plan });
        let w = crate::generate(&params);
        let mut a = Vec::new();
        to_file(&w).write_to(&mut a).unwrap();
        let loaded = from_file(&WorldFile::read_from(&a[..]).unwrap()).unwrap();
        assert_eq!(loaded.params.maps, params.maps);
        let mut b = Vec::new();
        to_file(&loaded).write_to(&mut b).unwrap();
        if let Some(i) = a.iter().zip(&b).position(|(x, y)| x != y) {
            let lo = i.saturating_sub(60);
            panic!(
                "first difference at byte {i}:\n a: {}\n b: {}",
                String::from_utf8_lossy(&a[lo..(i + 60).min(a.len())]),
                String::from_utf8_lossy(&b[lo..(i + 60).min(b.len())])
            );
        }
        assert!(a.len() == b.len(), "length {} vs {}", a.len(), b.len());
        assert!(loaded.tectonics.height_m.data == w.tectonics.height_m.data);
    }

    /// The macro surface can be committed finer than tectonics; the file must keep it, and
    /// all erosion params, exactly.
    #[test]
    fn finer_erosion_grid_round_trips() {
        let mut params = WorldParams::default();
        params.tectonics.res = 24;
        params.erosion.res = 40;
        params.erosion.steps = 5;
        params.erosion.belt_width_km = 300.0;
        params.erosion.canonical_res = 0; // not a seed scanner: erode this tiny world (s04)
        let w = crate::generate(&params);
        assert_eq!(w.tectonics.height_m.res, 40);
        assert_eq!(w.tectonics.plate_id.res, 24);
        let mut a = Vec::new();
        to_file(&w).write_to(&mut a).unwrap();
        let loaded = from_file(&WorldFile::read_from(&a[..]).unwrap()).unwrap();
        assert_eq!(loaded.tectonics.height_m.res, 40);
        assert!(loaded.tectonics.height_m.data == w.tectonics.height_m.data);
        assert_eq!(loaded.params.erosion, w.params.erosion);
    }

    /// Golden determinism: generating twice gives byte-identical files.
    #[test]
    fn generation_is_deterministic() {
        let mut params = WorldParams::default();
        params.tectonics.res = 32;
        let (mut a, mut b) = (Vec::new(), Vec::new());
        to_file(&crate::generate(&params)).write_to(&mut a).unwrap();
        to_file(&crate::generate(&params)).write_to(&mut b).unwrap();
        assert!(a == b, "two generations differ");
    }
}
