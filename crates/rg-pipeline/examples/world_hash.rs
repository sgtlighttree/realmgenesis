//! Fingerprint of a world's committed fields, to prove a change left a preset untouched
//! (s04 gate: "Normal is byte-identical after the canonical/refine change").
//!
//! `cargo run -p rg-pipeline --release --example world_hash -- <seed>` (generates, `RG_*`
//! overrides as in `common/mod.rs`, honours `RG_NO_CACHE`), or `-- --file <path.rgw>`.
//!
//! `-- --same` makes three small worlds with their people and prints a fingerprint of every part of
//! their files. The output must be the same on every system; CI compares them.
#[path = "common/mod.rs"]
mod common;

use rg_geo::DetMath;
use rg_pipeline::World;
use rg_pipeline::alive::{populate, settle_again};
use rg_tectonics::mask::{self, Stroke, StrokeOp};

fn fnv(bytes: impl Iterator<Item = u8>) -> u64 {
    bytes.fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ b as u64).wrapping_mul(0x0100_0000_01b3))
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a[0] == "--same" {
        return same();
    }
    let w = if a[0] == "--file" {
        let bytes = std::fs::read(&a[1]).unwrap();
        let f = rg_world::WorldFile::read_from(&bytes[..]).unwrap();
        rg_pipeline::file::from_file(&f).unwrap()
    } else {
        common::world(a[0].parse().unwrap())
    };
    let f32s = |v: &[f32]| fnv(v.iter().flat_map(|x| x.to_bits().to_le_bytes()));
    println!("height_m   {:016x} (res {})", f32s(&w.tectonics.height_m.data), w.tectonics.height_m.res);
    if let Some(h) = &w.hydrology {
        println!("drainage   {:016x}", f32s(&h.drainage_km2.data));
        println!("lake_depth {:016x}", f32s(&h.lake_depth_m.data));
        println!("rivers     {}", h.rivers.len());
    }
}

fn same() {
    for seed in [1, 7] {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.seed = seed;
        p.tectonics.res = 96;
        p.erosion.canonical_res = 64; // so that the finer ground is made too
        let mut w = rg_pipeline::generate(&p);
        w.alive = populate(&w, &|_| true);
        print_all(&w);
    }
    print_all(&edited_world());
}

/// The ways that the other two don't take: no finer ground, a cold planet, a coast drawn by hand,
/// and people with edits.
fn edited_world() -> World {
    let mut p = rg_pipeline::WorldParams::default();
    p.tectonics.seed = 3;
    p.tectonics.res = 64;
    p.erosion.canonical_res = 64;
    p.planet.global_temp_offset_c = -6.0;
    p.planet.axial_tilt_deg = 35.0;
    let line = |points: [(f64, f64); 3]| points.map(|(lat, lon)| mask::dir_of(lat, lon)).to_vec();
    p.tectonics.conditioning.strokes = vec![
        Stroke::new(line([(10.0, -20.0), (25.0, 0.0), (12.0, 30.0)]), 900.0, StrokeOp::Land),
        Stroke::new(line([(-5.0, 90.0), (-20.0, 100.0), (-40.0, 95.0)]), 700.0, StrokeOp::Sea),
    ];
    let mut w = rg_pipeline::generate(&p);
    w.alive = populate(&w, &|_| true);

    let a = w.alive.as_ref().unwrap();
    let mut alive = w.params.alive.clone();
    let seat = a.realms.states[0].id.0;
    let near = a.society.settlements.iter().find(|t| t.id.0 == seat).unwrap().dir;
    let (x, y) = near.any_orthonormal_pair();
    // The first place around it that a town can move to.
    let moved = (0..200).any(|i| {
        let (s, c) = (i as f64 * 0.7).sin_cos_det();
        alive.edits.move_town(&w, seat, (near + (x * c + y * s) * (0.02 + 0.001 * i as f64)).normalize()).is_ok()
    });
    assert!(moved);
    if let Some(city) = a.religions.iter().find_map(|r| r.id.city()).filter(|&c| c != seat) {
        alive.edits.set_religion(&w, city, false);
    }
    w.alive = settle_again(&w, &alive, &|_| true);
    w.params.alive = alive;
    w
}

/// A fingerprint of each part of its file, and of each vector file.
fn print_all(w: &World) {
    let seed = w.params.tectonics.seed;
    let file = rg_pipeline::file::to_file(w);
    println!("seed {seed} header {:016x}", fnv(file.header.to_string().into_bytes().into_iter()));
    for c in &file.chunks {
        println!("seed {seed} {} {:016x} ({} bytes)", c.name, fnv(c.bytes.iter().copied()), c.bytes.len());
    }
    let folder = std::env::temp_dir().join(format!("rg-same-{}-{seed}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut files = rg_pipeline::vector::export_vectors(w, &Default::default(), &[], &folder, "world", &|_| true).unwrap();
    files.sort();
    for f in files {
        println!("seed {seed} {} {:016x}", f.file_name().unwrap().to_string_lossy(), fnv(std::fs::read(&f).unwrap().into_iter()));
    }
    std::fs::remove_dir_all(&folder).unwrap();
}
