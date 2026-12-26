//! A landscape for a game engine:
//! `cargo run -p rg-pipeline --release --example export_game -- <world.rgworld> <folder> <godot|unity|unreal|mesh> <close-up number | lat,lon,km> [points] [width in the game, m] [heights ×]`

use rg_geo::Window;
use rg_pipeline::export_game::{export, Engine, Source, What};
use std::path::Path;

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [source, folder, engine, which, rest @ ..] = a.as_slice() else { return Err("usage: export_game <world.rgworld> <folder> <godot|unity|unreal|mesh> <close-up | lat,lon,km> [points] [width_m] [taller]".into()) };
    let bytes = std::fs::read(source).map_err(|e| format!("{source}: {e}"))?;
    let world = rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).map_err(|e| e.to_string())?)?;
    let engine = Engine::ALL.into_iter().find(|e| e.word() == engine).ok_or("the engines are godot, unity, unreal and mesh")?;
    let place: Vec<f64> = which.split(',').map(|v| v.parse().map_err(|_| "a close-up's number, or lat,lon,km")).collect::<Result<_, _>>()?;
    let from = match place[..] {
        [k] => Source::CloseUp(world.close_ups.get(k as usize).ok_or("no such close-up")?),
        [lat, lon, km] => Source::Region(Window::new(lat, lon, km * 1000.0, 1024, world.params.tectonics.radius_m)),
        _ => return Err("a close-up's number, or lat,lon,km".into()),
    };
    let mut what = What::usual(from, engine);
    let number = |k: usize| rest.get(k).map(|v| v.parse::<f64>().map_err(|e| format!("{v}: {e}"))).transpose();
    what.points = number(0)?.map_or(what.points, |v| v as usize);
    what.width_m = number(1)?.unwrap_or(what.width_m);
    what.taller = number(2)?.unwrap_or(what.taller);
    let t = std::time::Instant::now();
    let made = export(&world, &what, engine, Path::new(folder), "landscape", &|share| {
        print!("\r{:3.0}%", 100.0 * share);
        true
    })?;
    println!("\n{} in {:.1} s", made.display(), t.elapsed().as_secs_f64());
    Ok(())
}
