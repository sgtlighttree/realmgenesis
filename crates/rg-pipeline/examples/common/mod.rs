//! Shared by the probe examples: build (or load from the probe cache) the world for a seed,
//! with the `RG_*` generation overrides.
#![allow(dead_code)]
use rg_pipeline::{generate, World, WorldParams};
use rg_world::WorldFile;

pub fn env<T: std::str::FromStr>(k: &str) -> Option<T> {
    std::env::var(k).ok().and_then(|v| v.parse().ok())
}

pub fn world(seed: u64) -> World {
    let mut p = WorldParams::default();
    p.tectonics.seed = seed;
    if let Some(r) = env("RG_RES") {
        p.tectonics.res = r;
    }
    if let Some(r) = env("RG_EROSION_RES") {
        p.erosion.res = r;
    }
    if let Some(s) = env("RG_EROSION_STEPS") {
        p.erosion.steps = s;
    }
    if let Some(v) = env("RG_K_VAR") {
        p.erosion.k_variability = v;
    }
    if let Some(v) = env("RG_ROUGH") {
        p.erosion.initial_roughness_m = v;
    }
    if let Some(v) = env("RG_LINEAR") {
        p.erosion.linear_mean_m = v;
    }
    if let Some(v) = env::<u8>("RG_RHO8") {
        p.erosion.rho8 = v != 0;
    }
    if let Some(v) = env("RG_LITH_KM") {
        p.erosion.lithology_scale_km = v;
    }
    if let Some(v) = env::<u8>("RG_CONV_SCALE") {
        p.erosion.scale_by_convergence_rate = v != 0;
    }
    if let Some(v) = env::<u8>("RG_EROSION") {
        p.erosion.enabled = v != 0;
    }
    if let Some(v) = env("RG_PLATEAU") {
        p.erosion.plateau_runoff_mm = v;
    }
    if let Some(v) = env::<u8>("RG_LAKES") {
        p.erosion.lakes = v != 0;
    }
    if let Some(v) = env("RG_MATURITY") {
        p.erosion.duration_myr = v;
    }
    if let Some(v) = env("RG_JITTER") {
        p.erosion.node_jitter = v;
    }
    if let Some(v) = env("RG_ROUGH_WL") {
        p.erosion.roughness_wavelength_km = v;
    }
    if let Some(v) = env("RG_CONV_SMOOTH") {
        p.erosion.convergence_smoothing_km = v;
    }
    if let Some(v) = env("RG_ACTIVE_SHARE") {
        p.tectonics.active_share = v;
    }
    if let Some(v) = env("RG_CANON") {
        p.erosion.canonical_res = v;
    }
    if let Some(v) = env("RG_REFINE_MYR") {
        p.erosion.refine_myr = v;
    }
    if let Some(v) = env("RG_REFINE_STEPS") {
        p.erosion.refine_steps = v;
    }
    // An imported coast mask (`RG_MASK=<png|svg>`, optional `RG_MASK_PATCH=lat,lon,km_per_px[,rot]`,
    // `RG_MASK_THRESHOLD`, `RG_MASK_INVERT=1`), as in the app. Not cached: the key can't see the file.
    if let Ok(path) = std::env::var("RG_MASK") {
        use rg_pipeline::mask::{Placement, Projection, MaskAdjust, DecodeOpts};
        let v: Vec<f64> = std::env::var("RG_MASK_PATCH")
            .map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect())
            .unwrap_or_default();
        let place = if v.len() >= 3 {
            // `RG_MASK_PROJ=equirect`: plate carrée about the centre (s08).
            let projection = if std::env::var("RG_MASK_PROJ").is_ok_and(|v| v == "equirect") { Projection::Equirect } else { Projection::Azimuthal };
            Placement::Patch { center_deg: [v[0], v[1]], km_per_px: v[2], rotation_deg: v.get(3).copied().unwrap_or(0.0), projection }
        } else {
            Placement::WorldEquirect
        };
        let adjust = MaskAdjust {
            threshold: env("RG_MASK_THRESHOLD").unwrap_or(0.5),
            invert: env::<u8>("RG_MASK_INVERT").is_some_and(|v| v != 0),
        };
        let p_path = std::path::Path::new(&path);
        let kind = p_path.extension().and_then(|e| e.to_str()).unwrap_or("png").to_ascii_lowercase();
        let bytes = std::fs::read(p_path).expect("RG_MASK: read");
        // s07: `RG_MASK_HEIGHT=max_m[,smooth_px[,freedom[,tolerance]]]` imports it as a heightmap
        // layer (freedom 0 = exact, 1 = guided).
        let hv: Vec<f32> = std::env::var("RG_MASK_HEIGHT").map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect()).unwrap_or_default();
        let elevation = (!hv.is_empty()).then(|| rg_pipeline::mask::Elevation {
            max_m: hv[0],
            smooth_px: hv.get(1).copied().unwrap_or(0.0),
            freedom: hv.get(2).copied().unwrap_or(0.0).clamp(0.0, 1.0),
            tolerance: hv.get(3).copied().unwrap_or(rg_pipeline::mask::DEFAULT_TOLERANCE),
            ..Default::default()
        });
        let mut m = rg_pipeline::import::layer_from_bytes(bytes, &kind, place, DecodeOpts::default(), adjust, elevation, None).expect("RG_MASK");
        let sea_floor = env::<u8>("RG_MASK_SEAFLOOR").map_or_else(|| rg_pipeline::import::has_bathymetry(&m), |v| v != 0);
        if let Some(e) = m.elevation.as_mut() {
            e.sea_floor = sea_floor;
        }
        m.build_heights();
        eprintln!("mask {}x{} step {} ({:?}) elevation {:?}", m.w, m.h, m.step, m.channel_used, m.elevation);
        p.tectonics.conditioning.masks = vec![std::sync::Arc::new(m)];
        p.tectonics.conditioning.strict = true;
        p.tectonics.conditioning.outside_procedural = env::<u8>("RG_MASK_OUTSIDE").is_none_or(|v| v != 0);
        p.tectonics.conditioning.islands &= p.tectonics.conditioning.outside_procedural;
        let w = generate(&p);
        if !hv.is_empty() {
            // How far the committed surface is from the import on pinned land.
            let t = rg_tectonics::generate(&p.tectonics);
            let pin = t.pin.as_ref().unwrap();
            let lake = &w.hydrology.as_ref().unwrap().lake_depth_m;
            let (mut n, mut sx, mut sy, mut sxx, mut syy, mut sxy, mut big) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            for (k, _, _, _, d) in t.height_m.iter_samples() {
                let (a, b) = (t.height_m.data[k] as f64, w.tectonics.height_m.sample(d) as f64);
                if a <= 0.0 || pin.data[k] < 1.0 || lake.sample(d) > 0.0 {
                    continue;
                }
                n += 1.0;
                (sx, sy, sxx, syy, sxy) = (sx + a, sy + b, sxx + a * a, syy + b * b, sxy + a * b);
                if (a - b).abs() > 0.01 * hv[0] as f64 {
                    big += 1.0;
                }
            }
            // s10: the feathered edge (pin 0.5..1) against the blended surface it started from.
            let mut edge: Vec<f64> = t
                .height_m
                .iter_samples()
                .filter(|&(k, _, _, _, d)| t.height_m.data[k] > 0.0 && (0.5..1.0).contains(&pin.data[k]) && lake.sample(d) <= 0.0)
                .map(|(k, _, _, _, d)| (t.height_m.data[k] - w.tectonics.height_m.sample(d)).abs() as f64)
                .collect();
            edge.sort_by(f64::total_cmp);
            if let Some(max) = edge.last() {
                eprintln!("feathered edge: n {}, off by median {:.0} m, max {max:.0} m", edge.len(), edge[edge.len() / 2]);
            }
            let r = (n * sxy - sx * sy) / ((n * sxx - sx * sx).sqrt() * (n * syy - sy * sy).sqrt());
            eprintln!("heightmap vs committed (pinned land, no lakes): n {n}, r {r:.4}, off >1% {:.2}%", 100.0 * big / n.max(1.0));
        }
        return w;
    }
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/probe-cache");
    let path = dir.join(format!(
        // `r3`: the generator changed (s05, fitted plates); older entries don't match.
        "r3-as{}-s{seed}-t{}-c{}-rf{}x{}-e{}-n{}-k{}-r{}-l{}-rho{}-lin{}-cv{}-cs{}-j{}-rw{}-en{}-dur{}-lk{}-pp{}-g{}-b{}.rgw",
        p.tectonics.active_share,
        p.tectonics.res,
        p.erosion.canonical_res,
        p.erosion.refine_myr,
        p.erosion.refine_steps,
        p.erosion.res,
        p.erosion.steps,
        p.erosion.k_variability,
        p.erosion.initial_roughness_m,
        p.erosion.lithology_scale_km,
        p.erosion.rho8 as u8,
        p.erosion.linear_mean_m,
        p.erosion.scale_by_convergence_rate as u8,
        p.erosion.convergence_smoothing_km,
        p.erosion.node_jitter,
        p.erosion.roughness_wavelength_km,
        p.erosion.enabled as u8,
        p.erosion.duration_myr,
        p.erosion.lakes as u8,
        p.erosion.plateau_runoff_mm,
        rg_pipeline::file::WORLD_SCHEMA,
        build_stamp()
    ));
    if env::<u8>("RG_NO_CACHE").is_none()
        && let Ok(bytes) = std::fs::read(&path)
        && let Ok(f) = WorldFile::read_from(&bytes[..])
        && let Ok(w) = rg_pipeline::file::from_file(&f)
    {
        eprintln!("loaded {}", path.display());
        return w;
    }
    let t0 = std::time::Instant::now();
    let w = generate(&p);
    eprintln!(
        "generate {:.1} s (tectonics {:.0} ms, erosion {:.0} ms, macro res {})",
        t0.elapsed().as_secs_f64(),
        w.timings.tectonics_ms,
        w.timings.erosion_ms,
        w.tectonics.height_m.res
    );
    // `RG_NO_CACHE` skips the write too: the key doesn't list every env override, so a
    // world made with an unlisted one must never be cached under the plain key (s04).
    if env::<u8>("RG_NO_CACHE").is_some() {
        return w;
    }
    let _ = std::fs::create_dir_all(&dir);
    let mut buf = Vec::new();
    rg_pipeline::file::to_file(&w).write_to(&mut buf).unwrap();
    let _ = std::fs::write(&path, buf);
    w
}


/// Build time of this probe binary, so a rebuilt generator never reads a stale cached world.
fn build_stamp() -> u64 {
    std::env::current_exe()
        .and_then(std::fs::metadata)
        .and_then(|m| m.modified())
        .ok()
        .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
        .map_or(0, |d| d.as_secs())
}
