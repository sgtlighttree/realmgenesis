//! The gazetteer of a saved world with roads:
//! `gazetteer <world.rgworld> <out.json> [state <id> | town <id> <km>]`
//! `RG_SETTLE=1`: settle the people anew first.

use rg_pipeline::alive::{Scope, gazetteer};

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let number = |t: &str| t.parse::<f64>().map_err(|e| format!("{t}: {e}"));
    let (world, out, scope) = match args[..] {
        [w, o] => (w, o, Scope::World),
        [w, o, "state", id] => (w, o, Scope::State(number(id)? as u32)),
        [w, o, "town", id, km] => (w, o, Scope::Around { town: number(id)? as u32, km: number(km)? }),
        _ => return Err("usage: gazetteer <world.rgworld> <out.json> [state <id> | town <id> <km>]".into()),
    };
    let file = std::fs::File::open(world).map_err(|e| e.to_string())?;
    let file = rg_world::WorldFile::read_from(std::io::BufReader::new(file)).map_err(|e| e.to_string())?;
    let mut world = rg_pipeline::file::from_file(&file)?;
    if std::env::var_os("RG_SETTLE").is_some() {
        world.alive = rg_pipeline::alive::populate(&world, &|_| true);
    }
    let start = std::time::Instant::now();
    let text = gazetteer(&world, scope, 0.0).ok_or("nobody lives there")?;
    println!("{} KB in {:.2} s", text.len() / 1000, start.elapsed().as_secs_f64());
    std::fs::write(out, text).map_err(|e| e.to_string())
}
