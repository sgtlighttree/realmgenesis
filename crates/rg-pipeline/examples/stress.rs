//! Small worlds with random settings from the whole range of the app's sliders, each taken through
//! what a user does with it: people, another climate, a close-up, save and open, maps. Prints whatever goes wrong
//! with the number that repeats it.
//!
//! `cargo run --release -p rg-pipeline --example stress -- <first> <count> [res]`

use rg_names::rng::Rng;
use rg_pipeline::alive::{populate, settle_again};
use rg_pipeline::vector::{world_layers, RegionalMap, VectorOptions};
use rg_pipeline::{close_up, file, generate, rerun_climate, WorldParams};
use rg_world::WorldFile;
use std::panic::{catch_unwind, AssertUnwindSafe};

struct Dice(Rng);

impl Dice {
    /// Often one of the ends, where things break.
    fn between(&mut self, a: f64, b: f64) -> f64 {
        match self.0.next_u64() % 8 {
            0 => a,
            1 => b,
            _ => a + (b - a) * (self.0.next_u64() >> 11) as f64 / (1u64 << 53) as f64,
        }
    }
}

fn params(n: u64, res: u32) -> WorldParams {
    let mut d = Dice(Rng::from_key(&[n]));
    let mut p = WorldParams::default();
    let t = &mut p.tectonics;
    t.seed = n;
    t.res = res;
    t.radius_m = d.between(1500.0, 12000.0) * 1000.0;
    t.plate_count = d.between(4.0, 30.0) as u32;
    t.land_fraction = d.between(0.05, 0.7) as f32;
    t.continent_count_hint = d.between(1.0, 12.0) as u32;
    t.mountain_scale = d.between(0.3, 2.0) as f32;
    t.roughness = d.between(0.3, 2.0) as f32;
    t.active_share = d.between(0.0, 0.6) as f32;
    t.inland_seas = d.between(0.0, 1.0) as f32;
    let e = &mut p.erosion;
    e.canonical_res = res; // or it would be a Draft without rivers
    e.river_min_area_km2 = d.between(2_000.0, 200_000.0);
    e.fjords.colder_c = d.between(0.0, 12.0);
    e.ages.quiet_myr = d.between(0.0, 150.0);
    e.ages.belt_width = d.between(0.4, 2.0);
    e.ages.plateaus = d.between(0.0, 2.0);
    e.ages.glacier_cut = d.between(0.0, 2.0);
    climate(&mut p, &mut d);
    let a = &mut p.alive;
    a.settle.settlement_density = d.between(0.0, 3.0);
    a.settle.tech = {
        use rg_settle::TechLevel::*;
        [EarlyFarming, Classical, Medieval, EarlyModern, EarlyIndustrial][d.0.next_u64() as usize % 5]
    };
    a.realms.cultures = Some(d.between(0.0, 60.0) as u32).filter(|&n| n > 0);
    a.realms.lesser_states = d.between(0.0, 4.0);
    a.realms.reach = d.between(0.2, 3.0);
    p
}

fn climate(p: &mut WorldParams, d: &mut Dice) {
    p.planet.radius_m = p.tectonics.radius_m;
    p.planet.axial_tilt_deg = d.between(0.0, 60.0);
    p.planet.rotation_hours = d.between(6.0, 96.0);
    p.planet.solar_constant_rel = d.between(0.7, 1.3);
    p.planet.global_temp_offset_c = d.between(-15.0, 15.0);
    p.planet.global_precip_mult = d.between(0.3, 2.5);
}

fn bytes(w: &rg_pipeline::World) -> Vec<u8> {
    let mut out = Vec::new();
    file::to_file(w).write_to(&mut out).expect("can be written");
    out
}

fn live(n: u64, res: u32) -> String {
    let mut p = params(n, res);
    let mut w = generate(&p);
    let bad = w.tectonics.height_m.data.iter().filter(|h| !h.is_finite()).count();
    assert!(bad == 0, "{bad} heights aren't numbers");
    w.alive = populate(&w, &|_| true);
    assert!(w.alive.is_some(), "nobody was asked to stop");
    let first = w.alive.as_ref().map_or(0, |a| a.society.settlements.len());

    climate(&mut p, &mut Dice(Rng::from_key(&[n ^ 0xC11A])));
    rerun_climate(&mut w, &p.planet);
    w.alive = settle_again(&w, &w.params.alive.clone(), &|_| true);
    let then = w.alive.as_ref().map_or(0, |a| a.society.settlements.len());

    let mut d = Dice(Rng::from_key(&[n ^ 0x3A9]));
    let mut region = RegionalMap { centre_deg: [d.between(-90.0, 90.0), d.between(-180.0, 180.0)], size_km: [d.between(200.0, 2000.0), d.between(200.0, 2000.0)] };
    // Every third world gets a close-up of some land, and its map is of that place.
    let ground = rg_pipeline::terrain_sampler(&w);
    let place = (0..200).map(|_| [d.between(-90.0, 90.0), d.between(-180.0, 180.0)]).find(|p| {
        let [lat, lon] = p.map(f64::to_radians);
        ground.macro_height(glam::DVec3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())) > 0.0
    });
    if let Some([lat, lon]) = place.filter(|_| n % 3 == 0 && close_up::can_have(&w)) {
        let size_km = close_up::SIZES_KM[d.0.next_u64() as usize % 3];
        let window = rg_geo::Window::new(lat, lon, size_km * 1000.0, close_up::SAMPLES, p.tectonics.radius_m);
        let prepared = close_up::prepare(&w, &|_| true).expect("nobody stopped it");
        let c = close_up::make(&w, &prepared, window, &|_| true).expect("nobody stopped it");
        assert!(c.height_m.iter().all(|h| h.is_finite()), "heights of the close-up aren't numbers");
        w.close_ups.push(std::sync::Arc::new(c));
        region = RegionalMap { centre_deg: [lat, lon], size_km: [1.5 * size_km; 2] };
    }

    let saved = bytes(&w);
    let opened = file::from_file(&WorldFile::read_from(&saved[..]).expect("can be read")).expect("can be opened");
    assert!(bytes(&opened) == saved, "saved, opened and saved again, it is another file");

    let layers = world_layers(&opened, &VectorOptions { spacing_km: 60.0, ..Default::default() });
    let dir = std::env::temp_dir().join(format!("rg-stress-{}", std::process::id()));
    rg_pipeline::vector::export_region(&opened, region, &dir, "map", &|_| true).expect("a map");
    std::fs::remove_dir_all(&dir).expect("its own folder");
    format!("{first} towns, then {then}; {} features", layers.iter().map(|l| l.features.len()).sum::<usize>())
}

fn main() {
    let arg = |k: usize, or: u64| std::env::args().nth(k).map_or(or, |v| v.parse().expect("a number"));
    let (first, count, res) = (arg(1, 0), arg(2, 20), arg(3, 48) as u32);
    let mut wrong = Vec::new();
    for n in first..first + count {
        let t = std::time::Instant::now();
        match catch_unwind(AssertUnwindSafe(|| live(n, res))) {
            Ok(text) => println!("{n}: {text} ({:.1?})", t.elapsed()),
            Err(_) => {
                println!("{n}: PANIC, see above");
                wrong.push(n);
            }
        }
    }
    println!("{} of {count} went wrong: {wrong:?}", wrong.len());
}
