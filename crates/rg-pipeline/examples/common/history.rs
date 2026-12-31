//! A world with the history of its crust, kept between runs of the examples that bake.
use super::common::{self, env};
use rg_erosion::refine_aged::AgedLand;
use rg_geo::CubeField;
use rg_pipeline::regional::{crust_history, CrustHistory};
use rg_pipeline::World;
use rg_world::{Chunk, WorldFile};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// The world and its history: from `RG_WORLD`, or generated (and kept in `RG_CACHE`).
pub fn load(seed: u64) -> (World, CrustHistory) {
    let read = |path: &Path| std::fs::read(path).ok().and_then(|b| WorldFile::read_from(&b[..]).ok());
    let world_at = std::env::var("RG_WORLD").ok().map(PathBuf::from);
    let kept = std::env::var("RG_CACHE").ok().map(|d| PathBuf::from(d).join(format!("s{seed}-r{}", env::<u32>("RG_RES").unwrap_or(0))));
    let from = world_at.clone().or(kept.as_ref().map(|k| k.with_extension("world")));
    let world = from.and_then(|p| read(&p)).map(|f| rg_pipeline::file::from_file(&f).expect("a world file"));
    if world.is_none() && world_at.is_some() {
        panic!("RG_WORLD can't be read");
    }
    let world = world.unwrap_or_else(|| {
        let w = common::world(seed);
        if let Some(k) = &kept {
            let mut buf = Vec::new();
            rg_pipeline::file::to_file(&w).write_to(&mut buf).unwrap();
            std::fs::create_dir_all(k.parent().unwrap()).unwrap();
            std::fs::write(k.with_extension("world"), buf).unwrap();
        }
        w
    });
    let kept = kept.filter(|_| world_at.is_none()).map(|k| k.with_extension("history"));
    if let Some(h) = kept.as_ref().and_then(|p| read(p)) {
        return (world, history_from(&h));
    }
    let t = Instant::now();
    let h = crust_history(&world, &|_| true).expect("only land with ages can be baked");
    eprintln!("history made again in {:.1} s", t.elapsed().as_secs_f64());
    if let Some(path) = kept {
        let mut buf = Vec::new();
        history_file(&h).write_to(&mut buf).unwrap();
        std::fs::write(path, buf).unwrap();
    }
    (world, h)
}

/// The history as a file, only for this example's cache.
fn history_file(h: &CrustHistory) -> WorldFile {
    let a = &h.aged;
    let bits = |v: &[bool]| v.iter().map(|&b| b as u8).collect::<Vec<u8>>();
    WorldFile {
        header: serde_json::json!({ "res": a.res, "runoff_res": h.runoff.res, "edges_yr": a.edges_yr }),
        chunks: vec![
            Chunk::u8s("ocean", &bits(&a.ocean)),
            Chunk::u8s("closed", &bits(&a.closed)),
            Chunk::f32s("height_m", &a.height_m),
            Chunk::f32s("uplift", &a.uplift),
            Chunk::f32s("softness", &a.softness),
            Chunk::f32s("start_m", &a.start_m),
            Chunk::f32s("late_yr", &a.late_yr),
            Chunk::f32s("ice_speed", &a.ice_speed),
            Chunk::f32s("grain", &a.grain.concat()),
            Chunk::f32s("inland_sea_m", &a.inland_sea_m),
            Chunk::f32s("bare_m", &a.bare_m),
            Chunk::f32s("runoff", &h.runoff.data),
        ],
    }
}

fn history_from(f: &WorldFile) -> CrustHistory {
    let floats = |name: &str| f.chunk(name).and_then(Chunk::as_f32s).expect("a history file");
    let bits = |name: &str| f.chunk(name).expect("a history file").bytes.iter().map(|&b| b != 0).collect();
    CrustHistory {
        aged: AgedLand {
            res: f.header["res"].as_u64().unwrap() as u32,
            ocean: bits("ocean"),
            closed: bits("closed"),
            height_m: floats("height_m"),
            edges_yr: f.header["edges_yr"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect(),
            uplift: floats("uplift"),
            softness: floats("softness"),
            start_m: floats("start_m"),
            late_yr: floats("late_yr"),
            ice_speed: floats("ice_speed"),
            grain: floats("grain").chunks_exact(4).map(|c| [c[0], c[1], c[2], c[3]]).collect(),
            inland_sea_m: floats("inland_sea_m"),
            bare_m: floats("bare_m"),
            rivers: Vec::new(),
            lakes: Vec::new(),
        },
        runoff: CubeField { res: f.header["runoff_res"].as_u64().unwrap() as u32, data: floats("runoff") },
    }
}
