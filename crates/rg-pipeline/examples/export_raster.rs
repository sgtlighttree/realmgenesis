//! Export a world's rasters (`docs/design/exports-raster.md`):
//! `cargo run -p rg-pipeline --release --example export_raster -- <seed | world.rgworld> <folder> [width]`
//! With a seed, the world is generated (`RG_*` overrides and cache as in `probe_realism`).
#[path = "common/mod.rs"]
mod common;

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [source, folder, rest @ ..] = a.as_slice() else {
        return Err("usage: export_raster <seed | world.rgworld> <folder> [width]".into());
    };
    let world = match source.parse::<u64>() {
        Ok(seed) => common::world(seed),
        Err(_) => {
            let bytes = std::fs::read(source).map_err(|e| format!("{source}: {e}"))?;
            let file = rg_world::WorldFile::read_from(&bytes[..]).map_err(|e| e.to_string())?;
            rg_pipeline::file::from_file(&file)?
        }
    };
    let width = rest.first().map_or(Ok(8192), |w| w.parse()).map_err(|_| "width must be a number")?;
    let name = format!("world-{}", world.params.tectonics.seed);
    let t = std::time::Instant::now();
    for f in rg_pipeline::export_raster::export_rasters(&world, width, Default::default(), folder.as_ref(), &name, &|_| true)? {
        let mb = std::fs::metadata(&f).map_or(0, |m| m.len()) as f64 / 1e6;
        println!("{mb:8.1} MB  {}", f.display());
    }
    println!("{:.1} s", t.elapsed().as_secs_f64());
    Ok(())
}
