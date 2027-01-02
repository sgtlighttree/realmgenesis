//! Export a world's coasts, lakes, rivers and contours (`docs/design/exports-vector.md`):
//! `cargo run -p rg-pipeline --release --example export_vector -- <seed | world.rgworld> <folder> [lat,lon,width_km,height_km]`
//! The last argument adds a regional map. With a seed, the world is generated (`RG_*` overrides
//! and cache as in `probe_realism`).
#[path = "common/mod.rs"]
mod common;

use rg_pipeline::vector::{export_vectors, RegionalMap, VectorOptions};

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [source, folder, rest @ ..] = a.as_slice() else {
        return Err("usage: export_vector <seed | world.rgworld> <folder> [lat,lon,width_km,height_km]".into());
    };
    let world = match source.parse::<u64>() {
        Ok(seed) => common::world(seed),
        Err(_) => {
            let bytes = std::fs::read(source).map_err(|e| format!("{source}: {e}"))?;
            let file = rg_world::WorldFile::read_from(&bytes[..]).map_err(|e| e.to_string())?;
            rg_pipeline::file::from_file(&file)?
        }
    };
    let region = match rest.first() {
        None => None,
        Some(text) => {
            let v: Vec<f64> = text.split(',').filter_map(|x| x.trim().parse().ok()).collect();
            let [lat, lon, width, height] = v[..] else { return Err("the region must be lat,lon,width_km,height_km".into()) };
            Some(RegionalMap { centre_deg: [lat, lon], size_km: [width, height] })
        }
    };
    let options = VectorOptions { region, ..Default::default() };
    let name = format!("world-{}", world.params.tectonics.seed);
    let t = std::time::Instant::now();
    for f in export_vectors(&world, &options, &[], folder.as_ref(), &name, &|_| true)? {
        let mb = std::fs::metadata(&f).map_or(0, |m| m.len()) as f64 / 1e6;
        println!("{mb:8.2} MB  {}", f.display());
    }
    println!("{:.1} s", t.elapsed().as_secs_f64());
    Ok(())
}
