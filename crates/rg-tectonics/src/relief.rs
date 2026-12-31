//! Step 3: turn crust + plate boundaries into heights (metres, before the sea-level shift).
//!
//! Every node's height is built from layers, all measured as *distance to the nearest
//! boundary of some kind* and shaped by smooth bell/easing profiles:
//!
//! 1. **Base.** Continental crust rises from a ~-130 m shelf edge to a few hundred metres
//!    inland. Oceanic crust sits on a continental shelf/slope near coasts and otherwise follows
//!    the seafloor age-depth law: the ocean gets deeper (like sqrt of age) away from the
//!    spreading ridge (GDH1, Stein & Stein 1992). Ages, the sea floor's grain and its volcanoes
//!    come from `seafloor.rs`.
//! 2. **Collision** (continent meets continent): a broad plateau with a high range along the
//!    suture, and a shallow foreland basin beyond (Himalaya / Tibet / Ganges).
//! 3. **Subduction**: on the diving plate a deep trench and a slight outer bulge; on the
//!    overriding plate either a coastal cordillera + high plateau (Andes) or a chain of
//!    volcanic island arcs with a back-arc basin (Japan, Aleutians).
//! 4. **Continental rift**: a lowered valley with raised shoulders (East Africa).
//! 5. **Old belts**: eroded, lower and broader ranges inside continents (Urals/Appalachians).
//! 6. **Detail**: fBm everywhere, plus sharp ridged noise where the tectonic uplift is high.
//!    Amplitude follows context: rough in mountains, smooth on cratons and abyssal plains.

use rg_geo::DetMath;
use crate::Params;
use crate::crust::Crust;
use crate::grid::Grid;
use crate::plates::{BoundaryNode, Kind, PlateModel};
use crate::seafloor;
use glam::DVec3;
use crate::util::*;
use rg_noise::salt;
use std::f64::consts::PI;

pub const STREAM_RELIEF: u32 = 40;

/// GDH1 seafloor depth (metres, positive down) at age `t` Myr.
pub fn gdh1_depth(t: f64) -> f64 {
    if t < 20.0 { 2500.0 + 350.0 * t.sqrt() } else { 5651.0 - 2473.0 * (-0.0278 * t).exp_det() }
}

/// Standard deviation of residual ocean depth (depth minus the age–depth law), m: mantle
/// dynamic topography and swells reach ±1 km over ~1000 km wavelengths (Hoggard et al.
/// 2016, Nature Geoscience). Calibrated with `probe_bathymetry` against Earth's depth bands.
pub const DYNAMIC_TOPO_STD_M: f64 = 350.0;
/// Share of the ocean floor that is oceanic plateau (Harris et al. 2014: 184 plateaus,
/// 18.5 M km², 5.11% of the oceans), and how far plateaus stand above the floor (Ontong
/// Java, Kerguelen, Shatsky: tops at 1.5–3 km in 5 km deep basins).
pub const PLATEAU_AREA: f64 = 0.051;
/// Continental residual (dynamic) topography std, m: a little below the oceanic value, as
/// thick continental lithosphere damps it (cf. Hoggard et al. 2016; not a fitted value).
pub const CONT_DYNAMIC_TOPO_STD_M: f64 = 300.0;
pub const PLATEAU_LIFT_M: f64 = 2200.0;

fn mean_sd(v: &[f64]) -> (f64, f64) {
    let n = v.len().max(1) as f64;
    let m = v.iter().sum::<f64>() / n;
    (m, (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / n).sqrt())
}

/// Oldest seafloor, Myr (older crust has been subducted).
pub const SEAFLOOR_MAX_AGE_MYR: f64 = 180.0;

/// Area–age calibration of the seafloor. Distance-from-ridge ages depend on where the
/// procedural ridges happen to sit, so their distribution is arbitrary; Earth's is close to
/// triangular, area falling linearly with age to ~180 Myr (Parsons 1982; mean ~60 Myr, near
/// the ~62 Myr of modern age grids). Oceanic nodes are ranked by raw age (area-weighted)
/// and given the age at that rank: `F(t) = 1 − (1 − t/T)²`, so `t = T·(1 − √(1 − F))`.
/// Monotonic, so ridges, flanks and the oldest basins stay where tectonics put them.
/// Continental nodes keep their raw age (capped), only used near margins.
pub fn earth_seafloor_age(grid: &Grid, cont: &[bool], raw: &[f64]) -> Vec<f64> {
    let t_max = SEAFLOOR_MAX_AGE_MYR;
    let mut out: Vec<f64> = raw.iter().map(|&t| t.min(t_max)).collect();
    let mut ocean: Vec<usize> = (0..grid.n).filter(|&a| !cont[a]).collect();
    ocean.sort_by(|&x, &y| raw[x].total_cmp(&raw[y]).then(x.cmp(&y)));
    let total: f64 = ocean.iter().map(|&a| grid.weight[a] as f64).sum();
    let mut below = 0.0;
    for &a in &ocean {
        let w = grid.weight[a] as f64;
        let f = ((below + 0.5 * w) / total.max(1e-300)).clamp(0.0, 1.0);
        below += w;
        out[a] = t_max * (1.0 - (1.0 - f).sqrt());
    }
    out
}

/// Isostatic lift of the seafloor per metre of sediment: a sediment load displaces water but
/// also depresses the crust, so the water gets shallower by `(ρm − ρs)/(ρm − ρw)` ≈ 0.49 of
/// the sediment thickness (ρm 3300, ρs 2200 compacted mean, ρw 1030 kg/m³).
pub const SEDIMENT_LIFT: f64 = (3300.0 - 2200.0) / (3300.0 - 1030.0);

/// Total sediment thickness on oceanic crust, m, from crustal age (Myr) and distance from
/// the continent–ocean boundary (m, positive offshore). Fitted to GlobSed (Straume et al.
/// 2019, Table 3): **404 m** mean on oceanic crust > 200 km offshore (pelagic rain; zero at
/// the ridge), and **~2,050 m** mean within 200 km (the terrigenous wedge of the continental
/// rise: 7.6×10⁷ km³ over ~3.7×10⁷ km²).
/// - Pelagic: `S·(1 − exp(−t/50 Myr))`, saturating because old crust drifts under
///   unproductive gyres and below the carbonate compensation depth (old Pacific crust carries
///   only a few hundred metres). S = 680 m gives the 404 m mean over the triangular age
///   distribution. (Linear in age over-lifted the oldest floor: a cliff at 5.5 km, s01.)
/// - Wedge: `A·exp(−x/L)` with L = 100 km; its 0–200 km mean is `0.432·A`, so A = 4,700 m
///   at the boundary.
pub fn sediment_m(age_myr: f64, offshore_m: f64) -> f64 {
    let pelagic = 680.0 * (1.0 - (-age_myr / 50.0).exp_det());
    let wedge = 4700.0 * (-offshore_m.max(0.0) / 100_000.0).exp_det();
    pelagic + wedge
}

/// Everything `compose` computes, kept in layers so `finish` can rebuild the sea floor near
/// the coast once the sea level (and therefore the coast) is known.
pub struct Composed {
    /// Per node: `[tect, det_land, det_sea, raw]`, all metres.
    /// * `tect`: sum of the tectonic features (trench, arc, cordillera, ...).
    /// * `det_land`, `det_sea`: detail noise in its "land" flavour and its "sea floor" flavour.
    /// * `raw`: height before the sea-level shift. Good enough to decide land vs sea.
    pub parts: Vec<[f32; 4]>,
    /// Oceanic basin height from the age-depth law (negative metres), for every node.
    pub basin: Vec<f32>,
    /// Slowly varying 0..1 noise used to vary shelf widths.
    pub margin_w: Vec<f32>,
    /// Continental dynamic (residual) topography to build during erosion, m per node:
    /// broad sags and swells ~1000–3000 km across (Africa's basin-and-swell; Hoggard et al.
    /// 2016), from the same mantle field as the sea-floor residual.
    pub dyn_topo: Vec<f32>,
}

impl Composed {
    /// The raw (pre sea level) heights as one array.
    pub fn raw(&self) -> Vec<f32> {
        self.parts.iter().map(|p| p[3]).collect()
    }
}

/// How far a trench lowers the diving plate, metres (< 0: the gentle outer rise): a narrow
/// flexural V (Earth: ~50–100 km wide, > 7 km only along the deepest tens of km; > 7 km is
/// 0.13% of the ocean floor). A 75 km Gaussian gave 6–8× too much > 7 km floor (s01).
fn trench_m(dist: f64, s: f64, fade: f64) -> f64 {
    (1700.0 * fade + 1100.0 * s) * bell(dist - 30_000.0, 40_000.0) - 250.0 * fade * bell(dist - 170_000.0, 70_000.0)
}

pub fn compose(grid: &Grid, p: &Params, crust: &Crust, pm: &PlateModel) -> Composed {
    compose_floor(grid, p, crust, crust, pm, &pm.bnodes)
}

/// [`compose`] with only some of the plate borders. `seas`: the crust whose sea floor sets the ages and
/// depths; where that has a continent and `crust` doesn't, the floor is made after the same measure,
/// so it joins the sea around it (`moved`).
pub fn compose_floor(grid: &Grid, p: &Params, crust: &Crust, seas: &Crust, pm: &PlateModel, borders: &[BoundaryNode]) -> Composed {
    let n = grid.n;
    let r = p.radius_m;
    let mscale = p.mountain_scale as f64;
    let rough = p.roughness as f64;

    // --- per-node attribute tables for boundary nodes
    let mut strength = vec![0f32; n];
    let mut sub_plate = vec![0u16; n];
    let mut fade = vec![1f32; n];
    let mut arc_of = vec![0u16; n];
    let mut arc_trench = Vec::new();
    let (mut cc, mut sub, mut rift) = (Vec::new(), Vec::new(), Vec::new());
    for b in borders {
        let a = b.node as usize;
        strength[a] = b.strength;
        sub_plate[a] = b.sub_plate;
        fade[a] = b.fade;
        match b.kind {
            Kind::Collision => cc.push(b.node),
            Kind::Subduction => match b.arc {
                Some(i) => {
                    arc_of[a] = i;
                    arc_trench.push(b.node);
                }
                None => sub.push(b.node),
            },
            Kind::Rift => rift.push(b.node),
            Kind::Ridge | Kind::Transform => {}
        }
    }
    let m_to_rad = |m: f64| (m / r) as f32;
    // Three independent searches; they run side by side on native targets.
    let ((near_cc, near_sub), near_rift) = join(
        || {
            join(
                || grid.nearest_source(&cc, m_to_rad(1_900_000.0)),
                || grid.nearest_source(&sub, m_to_rad(1_300_000.0)),
            )
        },
        || grid.nearest_source(&rift, m_to_rad(600_000.0)),
    );
    let near_arc = grid.nearest_source(&arc_trench, m_to_rad(900_000.0));

    // --- smooth fields (coarse grid)
    let s_reg = salt(p.seed, STREAM_RELIEF);
    let regional = grid.coarse(64, |d| fbm(d, s_reg, 2.0, 3, 0.5) as f32);
    let old_belts = grid.coarse(64, |d| {
        let q = d + warp3(d, s_reg.wrapping_add(9), 1.6, 2) * 0.25;
        ridged(q, s_reg.wrapping_add(1), 2.3, 3, 0.5) as f32
    });
    let band_warp = grid.coarse(64, |d| fbm01(d, s_reg.wrapping_add(2), 5.0, 2) as f32);
    let swell = grid.coarse(64, |d| fbm(d, s_reg.wrapping_add(3), 2.5, 3, 0.5) as f32);
    let plateau_n = grid.coarse(64, |d| fbm(d, s_reg.wrapping_add(5), 3.2, 3, 0.5) as f32);
    let margin_w = grid.coarse_field(64, |d| (0.5 + 2.2 * fbm(d, s_reg.wrapping_add(4), 6.0, 3, 0.6)).clamp(0.0, 1.0) as f32);

    // --- fine noise
    let s_det = salt(p.seed, STREAM_RELIEF + 1);
    let s_rid = salt(p.seed, STREAM_RELIEF + 2);
    let s_abyss = salt(p.seed, STREAM_RELIEF + 3);
    let s_arc = salt(p.seed, STREAM_RELIEF + 4);
    let oct = ((grid.res as f64).log2_det().floor() as i32 - 3).clamp(3, 6) as u32;

    let half_pi = 0.0;
    let _ = half_pi;
    // Oceanic basin depth from seafloor age, everywhere. Where two ridges' influence zones
    // meet, the nearest-ridge distance has a crease; a smoothing pass softens it.
    // 1. Raw age, from the ridges and their spreading rates.
    let floor = pm.ridges.floor(grid, p);
    // 2. Calibrate to Earth's area–age distribution (see `earth_seafloor_age`).
    let mut age = earth_seafloor_age(grid, &seas.cont, &floor.raw_age);
    if (0..n).any(|a| seas.cont[a] && !crust.cont[a]) {
        let mut known: Vec<usize> = (0..n).filter(|&a| !seas.cont[a]).collect();
        known.sort_by(|&x, &y| floor.raw_age[x].total_cmp(&floor.raw_age[y]).then(x.cmp(&y)));
        for a in (0..n).filter(|&a| seas.cont[a] && !crust.cont[a]) {
            let k = known.partition_point(|&b| floor.raw_age[b] < floor.raw_age[a]);
            age[a] = known.get(k).or(known.last()).map_or(age[a], |&b| age[b]);
        }
    }
    // 3. Depth: GDH1 subsidence, minus the isostatic lift of the sediment pile.
    // 4. Residual depth (mantle dynamic topography): the swell noise standardised to
    //    DYNAMIC_TOPO_STD_M over the ocean. 5. Oceanic plateaus (LIPs) on the top
    //    PLATEAU_AREA of an independent noise field.
    let ocean_nodes: Vec<usize> = (0..n).filter(|&a| !seas.cont[a]).collect();
    let swell_v: Vec<f64> = ocean_nodes.iter().map(|&a| grid.lookup(&swell, a) as f64).collect();
    let (sw_mean, sw_sd) = mean_sd(&swell_v);
    // Oceanic plateaus: the top of a noise field, ragged at the edge and uneven on top.
    let s_lip = s_reg.wrapping_add(11);
    let lip: Vec<f32> = par_map(n, |a| {
        let d = grid.dir[a];
        (fbm(d + warp3(d, s_lip.wrapping_add(1), 5.0, 3) * 0.22, s_lip, 3.6, 3, 0.5) + 0.10 * fbm(d, s_lip.wrapping_add(2), 34.0, oct.min(4), 0.6)) as f32
    });
    let mut lip_v: Vec<f32> = ocean_nodes.iter().map(|&a| lip[a]).collect();
    lip_v.sort_by(f32::total_cmp);
    let lip_lo = lip_v.get(((lip_v.len() as f64) * (1.0 - PLATEAU_AREA)) as usize).copied().unwrap_or(f32::MAX) as f64;
    let lip_hi = lip_v.last().copied().unwrap_or(f32::MAX) as f64;
    let mut basin_out: Vec<f32> = par_map(n, |a| {
        let t = age[a];
        let residual = DYNAMIC_TOPO_STD_M * (grid.lookup(&swell, a) as f64 - sw_mean) / sw_sd.max(1e-9);
        // Steep at the foot, still rising towards the middle; no two equally high.
        let over = ((lip[a] as f64 - lip_lo) / (lip_hi - lip_lo).max(1e-9)).max(0.0);
        let uneven = 1.0 + 0.9 * fbm(grid.dir[a], s_lip.wrapping_add(3), 9.0, 3, 0.55);
        let lift = PLATEAU_LIFT_M * (0.45 * smoothstep(0.0, 0.12, over) + 0.9 * smoothstep(0.0, 0.8, over)) * uneven;
        let water = gdh1_depth(t) - residual - lift;
        let sed = sediment_m(t, -(crust.edge_m[a] as f64));
        -((water - SEDIMENT_LIFT * sed) as f32)
    });
    for _ in 0..1 {
        basin_out = par_map(n, |a| {
            let nb = grid.neighbors(a);
            let sum: f32 = nb.iter().map(|&b| basin_out[b as usize]).sum();
            0.5 * basin_out[a] + 0.5 * sum / nb.len() as f32
        });
    }

    let dyn_topo: Vec<f32> = (0..n).map(|a| (CONT_DYNAMIC_TOPO_STD_M * (grid.lookup(&swell, a) as f64 - sw_mean) / sw_sd.max(1e-9)) as f32).collect();

    let volcanoes = seafloor::volcanoes(grid, p, crust, pm, &basin_out);

    // The per-node work below depends only on read-only tables, so it runs in parallel.
    let parts: Vec<[f32; 4]> = par_map(n, |a| {
        let d = grid.dir[a];
        let e = crust.edge_m[a] as f64;
        let cont = crust.cont[a];
        let reg = grid.lookup(&regional, a) as f64;
        let bw = 0.8 + 0.4 * grid.lookup(&band_warp, a) as f64;

        let basin = basin_out[a] as f64;

        // ---------- base
        let h = if cont {
            let ease = smoothstep(0.0, 300_000.0, crust.inside_m.as_ref().map_or(e, |m| m[a] as f64));
            let interior = 1200.0 + 450.0 * reg + 500.0 * smoothstep(300_000.0, 1_600_000.0, e);
            // Continental dynamic topography: the same mantle-driven residual as on the sea
            // floor (one field across the margin), giving broad interior sags and swells
            // ~1000–3000 km across (Africa's basin-and-swell; Hoggard et al. 2016). Faded in
            // from the coast so shorelines stay put. Applied as a static offset: as an uplift
            // *rate* it raised endorheic land a little (2.3 → 3.6%) but pushed hypsometry off
            // Earth's (> 4 km 2.0 → 3.9%); hypsometry is the resolution-robust check (s01).
            match &crust.coast_m {
                // Strict (R3.1b): ramp up from the mask coast, so the coast sits at ~0 by
                // construction (the crust edge is 100–250 km offshore there).
                Some(cm) if cm[a] > 0.0 => 1.0 + (interior + dyn_topo[a] as f64) * smoothstep(0.0, 300_000.0, cm[a] as f64),
                Some(_) => -130.0,
                None => -130.0 + (interior + dyn_topo[a] as f64) * ease,
            }
        } else {
            basin
        };

        // ---------- tectonic layers
        let mut tect = 0.0f64;
        let mut uplift = 0.0f64; // positive contributions (for the ridged-detail mask)
        let mut range_src = u32::MAX; // boundary node that built the dominant mountain range

        if near_cc.src[a] != u32::MAX {
            let src = near_cc.src[a] as usize;
            let dist = near_cc.dist_rad[a] as f64 * r * bw;
            let s = strength[src] as f64 * mscale;
            let plateau = 2000.0 * s * (1.0 - smoothstep(120_000.0, 750_000.0, dist));
            let range = 2500.0 * s * bell(dist, 140_000.0);
            let foreland = -300.0 * s * bell(dist - 650_000.0, 160_000.0);
            let w = 0.35 + 0.65 * smoothstep(-100_000.0, 100_000.0, e);
            tect += (plateau + range + foreland) * w;
            uplift += (plateau + range).max(0.0) * w;
            range_src = near_cc.src[a];
        }

        if near_sub.src[a] != u32::MAX {
            let src = near_sub.src[a] as usize;
            let dist = near_sub.dist_rad[a] as f64 * r * bw;
            let s = strength[src] as f64 * mscale.max(0.3);
            let diving = pm.plate_of[a] == sub_plate[src];
            let on_arc = pm.arcs.iter().any(|(id, _)| *id == pm.plate_of[a]);
            if diving {
                let ocean_w = 1.0 - smoothstep(-50_000.0, 50_000.0, e);
                let fade = fade[src] as f64;
                tect -= trench_m(dist, s, fade) * ocean_w;
            } else if !on_arc {
                let w = 0.4 + 0.6 * smoothstep(-80_000.0, 80_000.0, e);
                let cordillera = 2900.0 * s * bell(dist - 170_000.0, 100_000.0);
                let altiplano = 1100.0 * s * (1.0 - smoothstep(120_000.0, 650_000.0, dist));
                tect += (cordillera + altiplano) * w;
                uplift += (cordillera + altiplano) * w;
                range_src = near_sub.src[a];
            }
        }

        if near_arc.src[a] != u32::MAX {
            let src = near_arc.src[a] as usize;
            let dist = near_arc.dist_rad[a] as f64 * r * bw;
            let s = strength[src] as f64 * mscale.max(0.3);
            let (id, arc) = &pm.arcs[arc_of[src] as usize];
            // Nothing is left at the straight side, so its two plates meet without a step.
            let w = smoothstep(0.0, 150_000.0, arc.past_chord(d) * r) * (1.0 - smoothstep(-50_000.0, 50_000.0, e));
            let fade = fade[src] as f64;
            if pm.plate_of[a] == *id {
                // A broad submarine ridge carrying a broken chain of volcanoes, some of which
                // reach the surface (Izu-Bonin, the Aleutians).
                let chain = 0.2 + 1.2 * smoothstep(0.42, 0.72, fbm01(grid.dir[src], s_arc, 22.0, 2));
                let ridge = 1500.0 * fade * bell(dist - 180_000.0, 110_000.0) + 5000.0 * s * chain * bell(dist - 160_000.0, 45_000.0);
                tect += (ridge - 500.0 * fade * bell(dist - 380_000.0, 130_000.0)) * w;
                uplift += ridge * w;
            } else {
                tect -= trench_m(dist, s, fade) * w;
            }
        }

        if near_rift.src[a] != u32::MAX && cont {
            let src = near_rift.src[a] as usize;
            let dist = near_rift.dist_rad[a] as f64 * r * bw;
            let s = strength[src] as f64;
            tect += -800.0 * s * bell(dist, 60_000.0) + 450.0 * s * bell(dist - 150_000.0, 70_000.0);
        }

        // Hotspot volcanoes (mostly on the sea floor).
        let hot = volcanoes[a] as f64;
        tect += hot * if cont { 0.15 } else { 1.0 };

        // Old, eroded belts: wide and lower than active ranges.
        let belt = smoothstep(0.58, 0.9, grid.lookup(&old_belts, a) as f64) * smoothstep(0.0, 250_000.0, e);
        tect += 1300.0 * mscale * belt;
        let belt_uplift = 0.5 * belt * mscale;

        // ---------- detail
        let relief_w = ((uplift - 500.0) / 2200.0).clamp(0.0, 1.0).max(belt_uplift.min(0.7));
        let land_like = cont || uplift > 300.0;
        let (mut det_land, mut det_sea) = (0.0f64, 0.0f64);
        if land_like {
            let craton = smoothstep(500_000.0, 1_400_000.0, e) * (1.0 - relief_w);
            let soft = fbm(d, s_det, 12.0, oct, 0.55);
            det_land = rough * 850.0 * soft * (0.3 + 0.7 * (1.0 - craton));
            // Tablelands with steep edges, and low rolling uplands.
            let table = smoothstep(0.12, 0.3, grid.lookup(&plateau_n, a) as f64) * smoothstep(0.0, 300_000.0, e);
            det_land += 650.0 * table * (1.0 - 0.5 * craton);
            det_land += rough * 450.0 * (ridged(d, s_det.wrapping_add(77), 5.0, oct - 1, 0.6) - 0.35)
                * (1.0 - 0.6 * craton);
            if relief_w > 0.02 {
                // Stretch the noise lookup across the belt so ridges run along it.
                let q = if range_src != u32::MAX {
                    let sd = grid.dir[range_src as usize];
                    sd + (d - sd) * 4.0
                } else {
                    d
                };
                let rd = ridged(q, s_rid, 8.0, oct, 0.6);
                det_land += rough * relief_w * 2100.0 * (rd - 0.32);
            }
        } else {
            let sediment = sediment_m(age[a], -(crust.edge_m[a] as f64));
            det_sea = pm.ridges.grain(grid, p, &floor, a, age[a], sediment) + rough * 80.0 * fbm(d, s_abyss, 14.0, oct, 0.6);
        }

        [tect as f32, det_land as f32, det_sea as f32, (h + tect + det_land + det_sea) as f32]
    });
    Composed { parts, basin: basin_out, margin_w, dyn_topo }
}

/// Bays and capes narrower than about this don't show in the edge of the shelf, m.
const SHELF_BENDS_M: f64 = 90_000.0;

/// How far out a place on the sea floor counts as, m, for one `far_m` from the coast. The edge of
/// a shelf is the old edge of the continent and bends less than the coast does: far out in front
/// of a bay, close to a cape. By plain distance it copied every cape as a round halo. `land`: the
/// share of land around; `rough`: noise that cuts the edge (about -0.5 to 0.5).
fn shelf_distance(far_m: f64, land: f64, rough: f64) -> f64 {
    // Along a straight coast this is the distance: the share of land falls off like a bell's side.
    let land = land.clamp(0.002, 0.998);
    let even_m = SHELF_BENDS_M / 1.7 * ((1.0 - land) / land).ln_det();
    // Further out there is no land around to go by.
    let near = 1.0 - smoothstep(1.2 * SHELF_BENDS_M, 2.8 * SHELF_BENDS_M, far_m);
    let m = lerp(far_m, 0.25 * far_m + 0.75 * even_m, near);
    m.clamp(0.3 * far_m, 2.5 * far_m) * (1.6 * rough).exp_det()
}

/// Height of sea floor at `depth` (m, positive) that is raised by `rise`, m. It can lose only part
/// of its depth, 60% on a shelf and nearly all in the deep, so a shelf always slopes away from the
/// coast. (Cut off at -1 m instead, nearly half of all shelf was one flat sheet.)
fn raise_sea_floor(depth: f64, rise: f64) -> f64 {
    let most = depth * lerp(0.6, 0.97, smoothstep(300.0, 1500.0, depth));
    let knee = 0.5 * most;
    let rise = if rise > knee { most - (most - knee) * (-(rise - knee) / (most - knee)).exp_det() } else { rise };
    rise - depth
}

/// The seas that are cut off from the ocean. Rivers fill such basins (the Tarim, Kazakhstan's
/// lowlands). Left alone, our worlds had 9-26 of them over 50,000 km² each, 2-7% of the land's
/// area (Earth: 2 and 1%).
pub struct InlandSeas {
    /// Seas left in place.
    stays: Vec<bool>,
    /// Seas turned into land.
    pub filled: Vec<bool>,
    /// Near a filled sea: water that turns up here as the sea level rises is filled too.
    around: Vec<bool>,
    /// The heights before any filling.
    before: Vec<f32>,
}

impl InlandSeas {
    pub fn new(c: &Composed) -> Self {
        Self { stays: vec![false; c.parts.len()], filled: vec![false; c.parts.len()], around: vec![false; c.parts.len()], before: c.raw() }
    }

    /// Lift most cut-off seas above the sea `level`; true if there were any. `normal` is this
    /// world on a coarser grid: then its seas stay and its filled seas are filled, whatever the
    /// noise says.
    pub fn fill(&mut self, grid: &Grid, p: &Params, c: &mut Composed, level: f32, normal: Option<crate::Normal>) -> bool {
        let mut found = false;
        for a in (0..grid.n).filter(|&a| c.parts[a][3] <= level) {
            // On a finer grid a strait may join such a sea to the ocean. It is filled all the same.
            let fill = self.filled[a] || normal.is_some_and(|n| n.filled_seas.sample(grid.dir[a]) > 0.5);
            self.filled[a] = fill;
            found = found || fill;
        }
        // Connected parts of the sea, largest first: the first is the world ocean.
        let mut seen: Vec<bool> = (0..grid.n).map(|a| c.parts[a][3] > level || self.filled[a]).collect();
        let mut seas: Vec<Vec<u32>> = Vec::new();
        for s in 0..grid.n {
            if std::mem::replace(&mut seen[s], true) {
                continue;
            }
            let mut found = vec![s as u32];
            let mut at = 0;
            while at < found.len() {
                for &b in grid.neighbors(found[at] as usize) {
                    if !std::mem::replace(&mut seen[b as usize], true) {
                        found.push(b);
                    }
                }
                at += 1;
            }
            seas.push(found);
        }
        seas.sort_by_key(|s| std::cmp::Reverse(s.len()));
        // Which seas stay comes from a smooth noise, so a sea whose middle lies a little elsewhere on
        // another grid mostly draws the same. The share asked for is the
        // share of the globe where the noise is below `keep`.
        let draw = |d: DVec3| fbm(d, salt(p.seed, STREAM_RELIEF + 5), 10.0, 1, 0.5);
        let keep = match p.inland_seas as f64 {
            share if share <= 0.0 => f64::NEG_INFINITY,
            share if share >= 1.0 => f64::INFINITY,
            share => {
                const POINTS: usize = 4000;
                let mut all: Vec<f64> = (0..POINTS).map(|k| draw(spiral_point(k, POINTS))).collect();
                all.sort_unstable_by(f64::total_cmp);
                all[(share * POINTS as f64) as usize]
            }
        };
        let mut ocean = vec![false; grid.n];
        seas.first().into_iter().flatten().for_each(|&a| ocean[a as usize] = true);
        for sea in seas.iter().skip(1) {
            let middle = sea.iter().map(|&a| grid.dir[a as usize]).sum::<DVec3>().normalize_or(grid.dir[sea[0] as usize]);
            let share = |of: &dyn Fn(usize) -> bool| sea.iter().filter(|&&a| of(a as usize)).count() as f64 / sea.len() as f64;
            let wanted = match normal {
                Some(n) => share(&|a| n.height_m.sample(grid.dir[a]) <= 0.0) > 0.5,
                None => draw(middle) < keep && share(&|a| self.around[a]) == 0.0,
            };
            // A few nodes of a kept sea don't save a large new one that the rising level joined to it.
            let stay = share(&|a| self.stays[a]) > 0.3 || wanted;
            found = found || !stay;
            for &a in sea {
                self.stays[a as usize] = stay;
                self.filled[a as usize] = !stay;
            }
        }
        if !found {
            return false;
        }
        // The shores rise with them, less and less over `SHORE_KM`. Otherwise the sea level, which
        // ends up a little higher, floods them and leaves a ring-shaped lake.
        let far = SHORE_KM * 1000.0 / p.radius_m as f32;
        let filled: Vec<u32> = (0..grid.n as u32).filter(|&a| self.filled[a as usize]).collect();
        let near = grid.nearest_source(&filled, 2.0 * far);
        for (a, &in_ocean) in ocean.iter().enumerate() {
            // From the first heights each time: filling a filled sea again would leave steps.
            c.parts[a][3] = self.before[a];
            self.around[a] = near.src[a] != u32::MAX;
            let lift = FILLED_M * (1.0 - near.dist_rad[a] / far);
            if near.src[a] == u32::MAX || lift <= 0.0 || !self.filled[a] && (self.stays[a] || in_ocean) {
                continue;
            }
            let h = self.before[a] - level;
            // Keeps some of its shape: on dead flat ground rivers have no way to go.
            let shape = if h < 0.0 { 0.4 * lift * h / (300.0 - h) } else { 0.2 * h };
            c.parts[a][3] = (level + lift + shape).max(level + h);
        }
        true
    }
}

/// Point `k` of `n` spread evenly over the sphere (golden-angle spiral).
fn spiral_point(k: usize, n: usize) -> DVec3 {
    let z = 1.0 - (2 * k + 1) as f64 / n as f64;
    let (s, c) = (k as f64 * PI * (3.0 - 5f64.sqrt())).sin_cos_det();
    let r = (1.0 - z * z).sqrt();
    DVec3::new(r * c, r * s, z)
}

/// Height of a filled inland sea, m: enough to stay dry when the sea level is found again. (The
/// erosion works out its own heights on land.)
const FILLED_M: f32 = 150.0;
/// How far inland its shores rise with it, km. A distance, not a number of nodes: finer presets
/// would leave a moat around the filled sea.
const SHORE_KM: f32 = 125.0;

/// Heights over the sea level, m: positive is land. Where coasts are drawn (`strict`), the drawing
/// decides what is.
pub fn shore(grid: &Grid, p: &Params, crust: &Crust, c: &Composed, offset: f32, strict: bool) -> Vec<f32> {
    let r = p.radius_m;
    let cond = &p.conditioning;
    let guard_m = (cond.islands_guard_km * 1000.0) as f32;
    // Islands only on oceanic crust (arcs, hotspots). Strict heights aren't shifted to a
    // solved sea level, so the continental shelf is still above zero past the guard and
    // used to stand up as a ring of "barrier islands" around every coast (s06, Matt).
    // Sea ("erase") strokes clear islands too: painted water stays open water.
    let erased = |a: usize| {
        cond.strokes.iter().any(|st| st.applies(p.seed) && st.op == crate::mask::StrokeOp::Sea && st.weight(grid.dir[a], r) > 0.0)
    };
    let island = |a: usize, h: f32| -> bool {
        cond.islands
            && h > 0.0
            && !crust.cont[a]
            && crust.coast_m.as_ref().is_some_and(|cm| cm[a] < -guard_m)
            && !erased(a)
    };
    c.parts
        .iter()
        .enumerate()
        .map(|(a, p)| {
            let h = p[3] - offset;
            if !strict {
                h
            } else if crust.land[a] {
                h.max(1.0)
            } else if island(a, h) {
                h
            } else {
                h.min(-1.0)
            }
        })
        .collect()
}

/// Rebuild the sea floor near coasts. `h0`: see [`shore`].
///
/// Before the sea-level solve nobody knows where the coast is, so `compose` only sketches
/// the ocean. Now we know: shelves and slopes are measured from the real coastline. Shelves
/// are wide on passive margins and narrow on active ones; islands on oceanic crust get only
/// a small apron. Land is untouched, and submerged nodes stay submerged, so the land fraction
/// found by the sea-level solve is preserved exactly.
///
/// **Strict** (R3.1b): the land/sea split is the mask's (`crust.land`). Land nodes are lifted
/// to ≥ 1 m; sea nodes are pushed to ≤ −1 m ([`raise_sea_floor`] keeps an arc or hotspot crest
/// a shallow bank rather than a flat sheet). With `islands`, tectonic islands on oceanic crust may stand above sea level
/// farther than `islands_guard_km` from the drawn coast.
/// **Heightmap layers** (s07, `imported`): inside a layer the import replaces the composed
/// land height, blended by the pin weight (the feather at a patch edge), and bypasses the
/// soft peak limit; the map's sea floor, when it has one, blends with the bathymetry above
/// the same way. The strict coast signs still hold.
pub fn finish(grid: &Grid, p: &Params, crust: &Crust, c: &Composed, h0: &[f32], strict: bool, imported: Option<&crate::mask::Imported>) -> Vec<f32> {
    let n = grid.n;
    let r = p.radius_m;
    let mut coast: Vec<u32> = Vec::new();
    for a in 0..n {
        if h0[a] > 0.0 && grid.neighbors(a).iter().any(|&b| h0[b as usize] <= 0.0) {
            coast.push(a as u32);
        }
    }
    let near = grid.nearest_source(&coast, PI as f32);
    let half_cell = 0.5 * grid.spacing_rad() * r;
    let land_around = crate::util::smooth_field(grid, |a| (h0[a] > 0.0) as u8 as f64, SHELF_BENDS_M, r);
    par_map(n, |a| {
        let mut h = h0[a] as f64;
        if h0[a] <= 0.0 {
            let dc = (near.dist_rad[a] as f64 * r - half_cell).max(0.0);
            let src = near.src[a];
            let cont_src = src != u32::MAX && crust.cont[src as usize];
            let dc = shelf_distance(dc, land_around.sample_smooth(grid.dir[a]), fbm(grid.dir[a], salt(p.seed, 93), r / 420_000.0, 5, 0.6));
            let act = crust.activity[a] as f64;
            let var = 0.7 + 0.6 * c.margin_w[a] as f64;
            // Mean widths on Earth: 88 km on passive margins, 31 km on active ones (Harris et al. 2014).
            // They differ a lot from place to place (0 to 1,000 km), so this isn't one even rim.
            let shelf_w = lerp(88_000.0, 31_000.0, act) * 0.75 * (2.6 * (c.margin_w[a] as f64 - 0.5)).exp_det() * if cont_src { 1.0 } else { 0.25 };
            let slope_w = lerp(260_000.0, 100_000.0, act) * var * if cont_src { 1.0 } else { 0.5 };
            // Seas on continental crust stay shallow (Hudson Bay, the Baltic).
            let on_land = if crust.cont[a] && !strict { smoothstep(300_000.0, 600_000.0, crust.edge_m[a] as f64) } else { 0.0 };
            let basin_depth = lerp((-(c.basin[a] as f64)).max(330.0), 200.0, on_land);
            let depth = if dc < shelf_w {
                8.0 + 122.0 * (dc / shelf_w).powf_det(1.3)
            } else {
                let t = smoothstep(shelf_w, shelf_w + slope_w, dc);
                lerp(130.0, basin_depth, t.powf_det(0.9))
            };
            let det = if crust.cont[a] {
                0.3 * c.parts[a][1] as f64
            } else {
                // What spreading left lies buried where the sea is shallow: a ridge's rift valley
                // that ran up onto a shelf stopped there like a scratch.
                let bare = 0.1 + 0.9 * smoothstep(200.0, 2200.0, depth);
                bare * c.parts[a][2] as f64 + 0.5 * c.parts[a][1] as f64
            };
            h = raise_sea_floor(depth, c.parts[a][0] as f64 + det).min(-1.0);
        }
        // Soft limits so extremes stay Earth-like (peaks <~ 8.8 km, trenches >~ -11 km).
        if h > 3800.0 {
            h = 3800.0 + 5000.0 * ((h - 3800.0) / 5000.0).tanh_det();
        }
        if h < -7000.0 {
            h = -7000.0 - 4000.0 * ((-7000.0 - h) / 4000.0).tanh_det();
        }
        if let Some(im) = imported.filter(|im| im.pin[a] > 0.0) {
            let (w, ih) = (im.pin[a] as f64, im.h[a] as f64);
            if h0[a] > 0.0 {
                // Land per the mask; a smoothed import can dip below the coast grey here.
                let ih = if ih.is_nan() { 1.0 } else { ih.max(1.0) };
                h = w * ih + (1.0 - w) * h;
            } else if !ih.is_nan() {
                h = (w * ih.min(-1.0) + (1.0 - w) * h).min(-1.0);
            }
        }
        if strict && h0[a] > 0.0 {
            h = h.max(1.0);
        }
        h as f32
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The share of land around that a straight coast has at `m` from it: half at the shore.
    fn land_at(m: f64) -> f64 {
        1.0 / (1.0 + (1.7 * m / SHELF_BENDS_M).exp_det())
    }

    /// Off a straight coast the shelf goes by distance; at the same distance it reaches further
    /// out in front of a bay (more land around) than off a cape (less).
    #[test]
    fn shelves_fill_bays_and_leave_capes() {
        for far in [20_000.0, 60_000.0, 100_000.0] {
            let along = shelf_distance(far, land_at(far), 0.0);
            assert!((along - far).abs() < 0.02 * far, "straight coast: {along:.0} m for {far:.0} m");
            let (bay, cape) = (shelf_distance(far, land_at(far) + 0.15, 0.0), shelf_distance(far, land_at(far) * 0.5, 0.0));
            assert!(bay < 0.85 * far && cape > 1.2 * far, "at {far:.0} m: bay {bay:.0}, cape {cape:.0}");
        }
        assert_eq!(shelf_distance(0.0, 0.1, 0.3), 0.0, "the shore is the shore");
        let far = 900_000.0;
        assert_eq!(shelf_distance(far, 0.0, 0.0), far, "far out the land around doesn't count");
    }
}
