//! Draw a finished map (`docs/design/map-looks.md`):
//! `cargo run -p rg-pipeline --release --example finished_map -- <world.rgworld> <folder> <lat,lon,width_km | world | world:projection> [look | all | own look.json] [pixels] [title]`
//! A projection by its key (`rg_geo::ProjectionKind::key`), such as `world:winkel-tripel`; `world:goode:0,30` with 30° E in the middle.
//! `RG_CLOSE_UP=<lat,lon,km>` makes a close-up there first.
#[path = "common/mod.rs"]
mod common;

use rg_geo::{MapProjection, ProjectionKind, Window};
use rg_pipeline::close_up;
use rg_pipeline::grid::{Cells, Grid};
use rg_pipeline::looks::{self, Extent, Look, MapPlan, export};
use std::sync::Arc;

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [source, folder, extent, rest @ ..] = a.as_slice() else {
        return Err("usage: finished_map <seed | world.rgworld> <folder> <lat,lon,width_km | world | world:projection> [look | all] [pixels] [title]".into());
    };
    let mut world = match source.parse::<u64>() {
        Ok(seed) => common::world(seed),
        Err(_) => {
            let bytes = std::fs::read(source).map_err(|e| format!("{source}: {e}"))?;
            rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).map_err(|e| e.to_string())?)?
        }
    };
    if let Ok(at) = std::env::var("RG_CLOSE_UP") {
        let v: Vec<f64> = at.split(',').filter_map(|x| x.trim().parse().ok()).collect();
        let [lat, lon, km] = v[..] else { return Err("RG_CLOSE_UP must be lat,lon,km".into()) };
        let window = Window::new(lat, lon, km * 1000.0, close_up::SAMPLES, world.params.tectonics.radius_m);
        world.close_ups.clear();
        let ready = close_up::prepare(&world, &|_| true).ok_or("no close-ups here")?;
        let made = close_up::make(&world, &ready, window, &|_| true).ok_or("no close-up made")?;
        world.close_ups.push(Arc::new(made));
    }
    let mut projection = MapProjection::default();
    let extent = if extent.starts_with("world") {
        let mut parts = extent.split(':').skip(1);
        if let Some(key) = parts.next() {
            projection = MapProjection::new(ProjectionKind::from_key(key).ok_or(format!("no projection is called {key}"))?);
        }
        if let Some((lat, lon)) = parts.next().and_then(|m| m.split_once(',')) {
            projection.middle_deg = [lat, lon].map(|v| v.trim().parse().unwrap_or(0.0));
        }
        Extent::World
    } else {
        let v: Vec<f64> = extent.split(',').filter_map(|x| x.trim().parse().ok()).collect();
        let [lat, lon, width_km] = v[..] else { return Err("the place must be lat,lon,width_km".into()) };
        Extent::Region { middle_deg: [lat, lon], width_km }
    };
    let wanted = rest.first().map_or("all", |s| s.as_str());
    let pixels = rest.get(1).and_then(|s| s.parse().ok()).unwrap_or(2400);
    let title = rest.get(2).map_or("A Finished Map", |s| s.as_str());
    // A fourth word "hex" or "squares" lays a grid over it.
    let grid = rest.get(3).map(|s| if s == "hex" { Cells::HexFlat } else { Cells::Squares }).zip(match extent {
        Extent::Region { width_km, .. } => Some(width_km),
        Extent::World => None,
    });
    let grid = grid.map(|(cells, wide)| Grid::fitting(cells, wide));
    // An own look from its file; its fonts from `RG_FONTS`, a folder.
    let looks = if wanted.ends_with(".json") {
        for f in std::env::var("RG_FONTS").iter().flat_map(std::fs::read_dir).flatten().flatten() {
            looks::fonts::add(&f.file_name().to_string_lossy(), std::fs::read(f.path()).map_err(|e| e.to_string())?)?;
        }
        vec![looks::OwnLook::from_text(&std::fs::read_to_string(wanted).map_err(|e| format!("{wanted}: {e}"))?)?.look]
    } else {
        Look::built_in().into_iter().filter(|l| wanted == "all" || l.name.replace(' ', "").eq_ignore_ascii_case(wanted)).collect()
    };
    for look in looks {
        let t = std::time::Instant::now();
        let name = look.name.to_lowercase().replace(' ', "-");
        let files = export(&world, &MapPlan { projection, grid, ..MapPlan::new(title, extent, look) }, Some(pixels), folder.as_ref(), &name)?;
        for f in &files[..2] {
            println!("{:7.2} MB  {}", std::fs::metadata(f).map_or(0, |m| m.len()) as f64 / 1e6, f.display());
        }
        println!("{:.1} s", t.elapsed().as_secs_f64());
    }
    Ok(())
}
