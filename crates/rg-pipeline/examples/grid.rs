//! A regional map with a grid of hexes or squares, as SVG:
//! `cargo run -p rg-pipeline --release --example grid -- <world.rgworld> <lat> <lon> <wide_km> <high_km> <cell_km> <hex | pointed | square> <out.svg>`
use rg_pipeline::grid::{add_to, Cells, Grid};
use rg_pipeline::vector::{export_region, RegionalMap};
use std::path::Path;

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [source, lat, lon, wide, high, cell, shape, out] = a.as_slice() else {
        return Err("usage: grid <world.rgworld> <lat> <lon> <wide_km> <high_km> <cell_km> <hex | pointed | square> <out.svg>".into());
    };
    let number = |s: &String| s.parse::<f64>().map_err(|_| format!("{s} is not a number"));
    let bytes = std::fs::read(source).map_err(|e| format!("{source}: {e}"))?;
    let world = rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).map_err(|e| e.to_string())?)?;
    let size_km = [number(wide)?, number(high)?];
    let cells = match shape.as_str() {
        "hex" => Cells::HexFlat,
        "pointed" => Cells::HexPointed,
        _ => Cells::Squares,
    };
    let grid = Grid { cells, size_km: number(cell)?, ..Default::default() };
    let out = Path::new(out);
    let name = out.file_stem().and_then(|n| n.to_str()).ok_or("the picture needs a name")?;
    let file = export_region(&world, RegionalMap { centre_deg: [number(lat)?, number(lon)?], size_km }, out.parent().unwrap_or(Path::new(".")), name, &|_| true)?;
    let map = std::fs::read_to_string(&file).map_err(|e| e.to_string())?;
    std::fs::write(&file, add_to(&map, size_km, &grid)?).map_err(|e| e.to_string())?;
    println!("{} ({})", file.display(), grid.legend());
    Ok(())
}
