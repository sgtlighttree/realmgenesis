//! A made-up planet with one continent and a closed lake, small enough to bake in a second.

use rg_geo::DetMath;
use crate::planet::Crossing;
use crate::{bake, closer, Bake, Coarse, BakeParams, FjordBed, IceAge, LandShape, Planet, PlanetInput, Window};
use glam::DVec3;
use rg_erosion::refine_aged::AgedLand;
use rg_erosion::{priority_flood_fill, ErosionParams, Network};
use rg_geo::CubeField;
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::fbm;

/// Cells of ~12 km, as at Ultra on Earth.
const RADIUS_M: f64 = 500_000.0;
const RES: u32 = 64;

struct World {
    height: CubeField<f32>,
    drainage: CubeField<f32>,
    flow: CubeField<[f32; 3]>,
    lake: CubeField<f32>,
    aged: AgedLand,
    erosion: ErosionParams,
}

/// Longitude and latitude 0 is the middle of the continent, which is about 700 km across.
fn world() -> World {
    let g = Grid::new(RES);
    let n = g.n;
    let mut h: Vec<f64> = g
        .dir
        .iter()
        .map(|&d| {
            let inland = 0.7 - d.angle_between(DVec3::X) + 0.15 * fbm(d, salt(1, 1), 3.0, 3, 0.5);
            1500.0 * inland + if inland > 0.0 { 300.0 * fbm(d, salt(1, 2), 12.0, 2, 0.5) + 20.0 } else { 0.0 }
        })
        .collect();
    let ocean: Vec<bool> = h.iter().map(|&h| h <= 0.0).collect();
    // A closed lake 200 m deep at 12° N, 12° E.
    let at = DVec3::new(12f64.to_radians().cos_det().powi_det(2), 12f64.to_radians().cos_det() * 12f64.to_radians().sin_det(), 12f64.to_radians().sin_det());
    let lake: Vec<bool> = (0..n).map(|i| !ocean[i] && g.dir[i].angle_between(at) < 0.045).collect();
    assert!(lake.iter().filter(|&&l| l).count() >= 4);
    let level = (0..n).filter(|&i| lake[i]).map(|i| h[i]).fold(f64::MAX, f64::min) - 50.0;
    let sink: Vec<bool> = (0..n).map(|i| ocean[i] || lake[i]).collect();
    (0..n).filter(|&i| lake[i]).for_each(|i| h[i] = level);
    priority_flood_fill(&g, &mut h, &sink);
    let mut net = Network::new(n);
    net.route(&g, &h, &sink);
    net.build_stack();
    let area: Vec<f64> = g.weight.iter().map(|&w| w as f64 * 4.0 * std::f64::consts::PI * RADIUS_M * RADIUS_M).collect();
    net.accumulate(&area, &sink);
    (0..n).filter(|&i| lake[i]).for_each(|i| h[i] = level - 200.0);
    let field = |v: &dyn Fn(usize) -> f32| CubeField { res: RES, data: g.sample_node.iter().map(|&a| v(a as usize)).collect() };
    let edges_yr = vec![0.0, 10.0e6, 40.0e6];
    World {
        height: field(&|i| h[i] as f32),
        drainage: field(&|i| (net.area[i] * 1.0e-6) as f32),
        lake: field(&|i| if lake[i] { 200.0 } else { 0.0 }),
        flow: CubeField {
            res: RES,
            data: g
                .sample_node
                .iter()
                .map(|&a| {
                    let (here, there) = (g.dir[a as usize], g.dir[net.receiver[a as usize] as usize]);
                    let d = there - here;
                    (d - here * d.dot(here)).normalize_or_zero().as_vec3().to_array()
                })
                .collect(),
        },
        aged: AgedLand {
            res: RES,
            height_m: h.iter().map(|&h| h as f32).collect(),
            uplift: (0..2 * n).map(|k| if ocean[k / 2] { 0.0 } else { 2.0e-4 }).collect(),
            softness: vec![1.0; n],
            start_m: vec![100.0; n],
            late_yr: vec![0.0; n],
            ice_speed: vec![1.0; n],
            grain: vec![[0.0; 4]; n],
            closed: vec![false; n],
            inland_sea_m: vec![f32::NAN; n],
            bare_m: h.iter().map(|&h| h as f32).collect(),
            rivers: Vec::new(),
            lakes: Vec::new(),
            ocean,
            edges_yr,
        },
        erosion: ErosionParams { seed: 5, ..Default::default() },
    }
}

fn planet(w: &World) -> Planet<'_> {
    with_ice(w, None)
}

fn with_ice<'a>(w: &'a World, ice: Option<IceAge<'a>>) -> Planet<'a> {
    Planet::new(PlanetInput { radius_m: RADIUS_M, height_m: &w.height, drainage_km2: &w.drainage, flow_dir: &w.flow, lake_depth_m: &w.lake, lakes: w.lake.clone(), runoff: None, history: &w.aged, erosion: &w.erosion, ice, fjords: Vec::new() })
}

fn inland() -> Window {
    Window::new(-3.0, 4.0, 120_000.0, 161, RADIUS_M)
}

fn coast() -> Window {
    Window::new(0.0, 40.0, 120_000.0, 161, RADIUS_M)
}

/// Between the high middle and the coast: glaciers with a snow line at 300 m end here.
fn valleys() -> Window {
    Window::new(0.0, 25.0, 120_000.0, 241, RADIUS_M)
}

fn with_lake() -> Window {
    Window::new(11.0, 11.0, 120_000.0, 161, RADIUS_M)
}

fn baked(p: &Planet, w: Window) -> Bake {
    bake(p, &w, &BakeParams::default(), &|_, _| true).unwrap()
}

/// The planet's displayed surface at every sample of the window.
fn surface(p: &Planet, w: &Window) -> Vec<f32> {
    (0..w.n * w.n).map(|i| p.surface.macro_height(w.dir((i % w.n) as f64, (i / w.n) as f64)) as f32).collect()
}

#[test]
fn places_and_directions_are_inverse() {
    for (lat, lon) in [(0.0, 0.0), (45.0, 45.0), (-89.9, 10.0), (35.2, -135.0)] {
        let w = Window::new(lat, lon, 300_000.0, 101, 6_371_000.0);
        for (x, y) in [(0.0, 0.0), (100.0, 37.0), (12.25, 99.5)] {
            let (a, b) = w.place(w.dir(x, y)).unwrap();
            assert!((a - x).abs() < 1e-6 && (b - y).abs() < 1e-6, "{a} {b}");
        }
        let g = crate::window::grid(&w);
        let area: f64 = g.weight.iter().map(|&w| w as f64).sum::<f64>() * 4.0 * std::f64::consts::PI * 6_371.0f64.powi_det(2);
        assert!((area / 303.0f64.powi_det(2) - 1.0).abs() < 2e-3, "{area}"); // samples cover n cells
        // North is up.
        assert!(w.dir(50.0, 0.0).z > w.dir(50.0, 100.0).z);
    }
}

#[test]
fn the_edge_and_the_large_scale_are_the_planets() {
    let world = world();
    let p = planet(&world);
    for w in [inland(), coast(), with_lake()] {
        let (b, s) = (baked(&p, w), surface(&p, &w));
        for i in (0..w.n * w.n).filter(|&i| w.from_edge(i) == 0) {
            assert_eq!(b.height_m[i], s[i], "edge sample {i}");
        }
        // Means over blocks of 32 cells = 24 km = two planet cells.
        let mut worst = 0.0f64;
        for by in 0..5 {
            for bx in 0..5 {
                let cells: Vec<usize> = (0..32 * 32).map(|k| (by * 32 + k / 32) * w.n + bx * 32 + k % 32).filter(|&i| s[i] > 0.0).collect();
                if cells.len() > 300 {
                    let off = cells.iter().map(|&i| (b.height_m[i] - s[i]) as f64).sum::<f64>() / cells.len() as f64;
                    worst = worst.max(off.abs());
                }
            }
        }
        let relief = s.iter().fold(0.0f32, |a, &v| a.max(v)) as f64;
        assert!(worst < 0.08 * relief, "a block is off by {worst:.0} m where the planet reaches {relief:.0} m");
        // It isn't just the planet's surface again.
        let new = b.height_m.iter().zip(&s).map(|(a, b)| (a - b).abs() as f64).sum::<f64>() / s.len() as f64;
        assert!(new > 5.0, "only {new:.1} m of detail");
    }
}

#[test]
fn coasts_are_the_planets() {
    let world = world();
    let p = planet(&world);
    let w = coast();
    let (b, s) = (baked(&p, w), surface(&p, &w));
    assert!(s.iter().filter(|&&h| h <= 0.0).count() > 1000, "the window should hold a coast");
    let is_sea = |i: usize| b.height_m[i] <= 0.0 && !b.lake_level_m[i].is_finite();
    assert!((0..s.len()).all(|i| is_sea(i) == (s[i] <= 0.0)));
    // Away from the coast the sea is deep: no ridges where a cell ends.
    let cell = (0.6 * p.cell_m() / w.cell_m()).ceil() as usize;
    let alone = |i: &usize| {
        let (x, y) = (i % w.n, i / w.n);
        let inside = |c: usize| c >= cell && c + cell < w.n;
        inside(x) && inside(y) && (y - cell..=y + cell).all(|v| (x - cell..=x + cell).all(|u| is_sea(v * w.n + u)))
    };
    let ridge = (0..s.len()).filter(alone).map(|i| b.height_m[i]).fold(f32::MIN, f32::max) as f64;
    let shallowest = p.nodes_near(&w, p.cell_m()).into_iter().filter(|&a| p.is_sea(a)).map(|a| p.surface.macro_height(p.rivers.dir[a])).fold(f64::MIN, f64::max);
    assert!(ridge < 0.5 * shallowest, "{ridge} m away from the coast, but the shallowest cell has {shallowest} m");
}

#[test]
fn rivers_carry_their_water_across_the_edge() {
    let world = world();
    let p = planet(&world);
    let w = inland();
    let b = baked(&p, w);
    let (entering, leaving): (Vec<Crossing>, Vec<Crossing>) = b.crossings.iter().copied().partition(|c| c.to.is_none());
    assert!(!entering.is_empty() && !leaving.is_empty());
    for c in &entering {
        assert!(b.drainage_km2[c.at] as f64 >= 0.999 * c.drainage_m2 * 1e-6, "a river lost its water at the edge");
    }
    // What comes in and what falls inside leaves again.
    let own = crate::window::grid(&w).weight.iter().map(|&v| v as f64).sum::<f64>() * 4.0 * std::f64::consts::PI * (RADIUS_M * 1e-3).powi_det(2);
    let inflow = entering.iter().map(|c| c.drainage_m2 * 1e-6).sum::<f64>();
    let out: f64 = (0..w.n * w.n).filter(|&i| b.receiver[i] as usize == i).map(|i| b.drainage_km2[i] as f64).sum();
    assert!((out / (own + inflow) - 1.0).abs() < 1e-3, "{out} km² leave, {own} + {inflow} arrive");
    // The biggest river leaves where the planet says, about as big as the planet says.
    let big = leaving.iter().max_by(|a, b| a.drainage_m2.total_cmp(&b.drainage_m2)).unwrap();
    let ratio = b.drainage_km2[big.at] as f64 / (big.drainage_m2 * 1e-6);
    assert!((0.7..1.4).contains(&ratio), "the main river leaves with {ratio:.2} of the planet's drainage");
}

/// A river that came in, went out over a corner and came in again ended at the edge with all its water.
#[test]
fn rivers_that_cut_a_corner_outside_go_on() {
    let world = world();
    let p = planet(&world);
    let mut baked_some = 0;
    for k in 0..60 {
        let w = Window::new(-12.0 + 0.4 * k as f64, 20.0, 120_000.0, 161, RADIUS_M);
        let near = p.nodes_near(&w, 2.0 * p.cell_m());
        let (all, kept) = (p.links_over_the_edge(&w, &near), p.crossings(&w, &near));
        // Where a river comes in with the water of one that had just gone out.
        let Some(c) = kept.iter().find(|c| c.to.is_none() && all.iter().any(|a| a.at == c.at && a.from == c.from && a.drainage_m2 > c.drainage_m2)) else { continue };
        let b = baked(&p, w);
        let (mut at, mut furthest) = (c.at, 0);
        while b.receiver[at] as usize != at {
            at = b.receiver[at] as usize;
            furthest = furthest.max(w.from_edge(at));
        }
        assert!(furthest as f64 * w.cell_m() > p.cell_m(), "window {k}: the river ends {furthest} samples from the edge");
        baked_some += 1;
        if baked_some == 3 {
            break;
        }
    }
    assert!(baked_some > 0, "no such river found");
}

#[test]
fn rivers_run_downhill() {
    let world = world();
    let (low, high) = (snow_line(300.0), snow_line(700.0));
    let ice = |line| Some(IceAge { snow_line_m: line, fjords: true });
    for (w, ice) in [(inland(), None), (coast(), None), (with_lake(), None), (coast(), ice(&low)), (with_lake(), ice(&low)), (valleys(), ice(&high))] {
        let b = baked(&with_ice(&world, ice), w);
        for i in (0..w.n * w.n).filter(|&i| b.from_band(i) && b.height_m[i] > 0.0) {
            let r = b.receiver[i] as usize;
            let water = |k: usize| if b.lake_level_m[k].is_finite() { b.lake_level_m[k] } else { b.height_m[k].max(0.0) };
            assert!(!b.from_band(r) || water(r) <= water(i), "climbs from {} to {}", water(i), water(r));
        }
    }
}

#[test]
fn a_closed_lake_stays_where_it_was() {
    let world = world();
    let p = planet(&world);
    let w = with_lake();
    let (b, s) = (baked(&p, w), surface(&p, &w));
    let wet: Vec<usize> = (0..s.len()).filter(|&i| b.lake_level_m[i].is_finite()).collect();
    let dirs = crate::window::grid(&w).dir;
    assert!((0..s.len()).all(|i| b.lake_level_m[i].is_finite() == (rg_terrain::lake_share(&world.lake, dirs[i]) > 0.0)), "the shore is the globe's");
    assert!(wet.len() > 500, "{} lake samples", wet.len());
    for &i in &wet {
        assert_eq!(b.lake_level_m[i], b.lake_level_m[wet[0]], "one lake, one level");
        assert_eq!(b.height_m[i], s[i].min(b.lake_level_m[i] - 1.0), "the bed is the planet's, but under water");
        assert!(b.height_m[i] < b.lake_level_m[i]);
    }
}

#[test]
fn the_same_window_gives_the_same_bytes() {
    let world = world();
    let line = snow_line(300.0);
    let p = with_ice(&world, Some(IceAge { snow_line_m: &line, fjords: true }));
    let (a, b) = (baked(&p, coast()), baked(&p, coast()));
    let bits = |v: &[f32]| v.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&a.height_m), bits(&b.height_m));
    assert_eq!(bits(&a.drainage_km2), bits(&b.drainage_km2));
    assert_eq!(a.receiver, b.receiver);
}

/// The same snow line everywhere.
fn snow_line(m: f32) -> CubeField<f32> {
    CubeField { res: 4, data: vec![m; CubeField::<f32>::new(4).data.len()] }
}

#[test]
fn without_glaciers_the_ground_is_the_same() {
    let world = world();
    let line = snow_line(9000.0);
    let warm = with_ice(&world, Some(IceAge { snow_line_m: &line, fjords: true }));
    let (a, b) = (baked(&planet(&world), inland()), baked(&warm, inland()));
    assert!(a.height_m.iter().zip(&b.height_m).all(|(a, b)| a.to_bits() == b.to_bits()));
}

#[test]
fn glaciers_leave_lakes_and_fjords() {
    let world = world();
    // The valleys are shallow here, so it takes a low snow line for ice that digs: on the coast one
    // below the sea, as in Antarctica.
    let (low, high) = (snow_line(-300.0), snow_line(300.0));
    let (rivers, ice) = (baked(&planet(&world), valleys()), baked(&with_ice(&world, Some(IceAge { snow_line_m: &high, fjords: true })), valleys()));
    let lakes = |b: &Bake| b.lake_level_m.iter().filter(|l| l.is_finite()).count();
    assert_eq!(lakes(&rivers), 0);
    assert!(lakes(&ice) > 200, "{} lake samples", lakes(&ice));
    for i in (0..ice.height_m.len()).filter(|&i| ice.lake_level_m[i].is_finite()) {
        assert!(ice.height_m[i] < ice.lake_level_m[i] && ice.from_band(i));
    }
    let mean = |b: &Bake| b.height_m.iter().map(|&h| h.max(0.0) as f64).sum::<f64>() / b.height_m.len() as f64;
    assert!((mean(&ice) - mean(&rivers)).abs() < 5.0, "{} and {}", mean(&ice), mean(&rivers));

    let icy = |fjords| with_ice(&world, Some(IceAge { snow_line_m: &low, fjords }));
    let sea = |b: &Bake| (0..b.height_m.len()).filter(|&i| b.height_m[i] < 0.0 && !b.lake_level_m[i].is_finite()).count();
    let (rivers, open, shut) = (baked(&planet(&world), coast()), baked(&icy(true), coast()), baked(&icy(false), coast()));
    assert!(sea(&open) > sea(&rivers) + 20, "{} and {} sea samples", sea(&open), sea(&rivers));
    assert_eq!(sea(&shut), sea(&rivers), "a coast that must stay as drawn");

    // The country keeps its height, walls hold, and a fjord is open to the sea.
    let shore = Window::new(0.0, 36.0, 120_000.0, 301, RADIUS_M);
    let grid = crate::window::grid(&shore);
    let was = surface(&planet(&world), &shore);
    let rivers = baked(&planet(&world), shore);
    for fjords in [true, false] {
        let b = baked(&icy(fjords), shore);
        if !fjords {
            assert!((mean(&b) - mean(&rivers)).abs() < 5.0, "{} and {}", mean(&b), mean(&rivers));
        }
        let mut steep = 0;
        for i in (0..was.len()).filter(|&i| b.from_band(i)) {
            for &j in grid.neighbors(i) {
                let far = (grid.dir[i] - grid.dir[j as usize]).length() * RADIUS_M;
                let up = b.height_m[j as usize] - b.height_m[i].max(0.0);
                steep += (up as f64 > 1.1 * 1300.0 * (far / 11_000.0).powf_det(0.6)) as u32;
            }
        }
        assert!(steep < 100, "{steep} walls too steep");
        let mut open: Vec<usize> = (0..was.len()).filter(|&i| was[i] <= 0.0).collect();
        let mut seen: Vec<bool> = was.iter().map(|&h| h <= 0.0).collect();
        while let Some(i) = open.pop() {
            for &j in grid.neighbors(i) {
                let j = j as usize;
                if b.height_m[j] < 0.0 && !b.lake_level_m[j].is_finite() && !seen[j] {
                    seen[j] = true;
                    open.push(j);
                }
            }
        }
        let shut = (0..was.len()).filter(|&i| b.height_m[i] < 0.0 && !b.lake_level_m[i].is_finite() && !seen[i]).count();
        assert_eq!(shut, 0, "fjord samples without a way to the sea");
    }
}

#[test]
fn glaciers_leave_closed_lakes_and_dry_basins_alone() {
    let mut world = world();
    let low = snow_line(300.0);
    let lakes = |world: &World, ice| baked(&with_ice(world, ice), with_lake()).lake_level_m;
    let ice = Some(IceAge { snow_line_m: &low, fjords: true });
    let (before, after) = (lakes(&world, None), lakes(&world, ice));
    let old = before.iter().find(|l| l.is_finite()).unwrap();
    let count = |v: &[f32], level: f32| v.iter().filter(|&&l| (l - level).abs() < 1.0).count();
    assert_eq!(count(&before, *old), count(&after, *old));
    world.lake.data.iter_mut().for_each(|v| *v = 0.0);
    // The end nodes of the dry basin, where the lake was.
    let dry = lakes(&world, ice);
    let wet = (0..dry.len()).filter(|&i| before[i].is_finite() && dry[i].is_finite()).count();
    assert!(wet < 30, "{wet} lake samples on the floor of a dry basin");
}

#[test]
fn a_fjord_of_the_globe_is_water_that_rivers_flow_into() {
    let (world, w) = (world(), coast());
    let plain = baked(&planet(&world), w);
    // Along the middle row, from the sea 40 km inland.
    let row = w.n / 2 * w.n;
    let sea = |x: usize| plain.height_m[row + x] <= 0.0;
    let shore = (1..w.n).find(|&x| sea(x) != sea(x - 1)).expect("a coast");
    let inland = |km: f64| shore as f64 + if sea(shore) { -1.0 } else { 1.0 } * km * 1000.0 / w.cell_m();
    let point = |km: f64| FjordBed { dir: w.dir(inland(km), (w.n / 2) as f64), half_m: 2_000.0, depth_m: 400.0 };
    let line = (-1..=8).map(|k| point(5.0 * k as f64)).collect();
    let mut p = planet(&world);
    p.input.fjords = vec![line];
    let b = baked(&p, w);
    assert!(plain.fjord.iter().all(|f| !f));
    let km2 = b.fjord.iter().filter(|&&f| f).count() as f64 * (w.cell_m() / 1000.0).powi_det(2);
    println!("{km2:.0} km2 of fjord");
    assert!((100.0..240.0).contains(&km2), "{km2} km2, 40 km long and 4 km wide");
    assert!((0..b.fjord.len()).all(|i| !b.fjord[i] || b.height_m[i] < 0.0));
    let middle = row + inland(20.0) as usize;
    assert!(b.fjord[middle] && b.height_m[middle] < -300.0);
    let into = (0..b.fjord.len()).filter(|&i| !b.fjord[i] && b.fjord[b.receiver[i] as usize]).map(|i| b.drainage_km2[i]).fold(0.0, f32::max);
    println!("largest river into it: {into:.0} km2");
    assert!(into > 20.0);
}

/// In the finest close-ups large rivers once ran right back out over the edge where they came in.
#[test]
fn a_large_river_stays_in_a_finer_window() {
    let w = world();
    let p = planet(&w);
    let of = Window { size_m: 150_000.0, n: 256, ..inland() };
    let (n, step) = (of.n, of.cell_m());
    // A wide, almost flat valley: the river runs east along row 128, and turns south-east halfway.
    let bed = |x: usize| 128 + x.saturating_sub(128) / 2;
    let height_m: Vec<f32> = (0..n * n).map(|i| (300.0 - 0.0001 * step * (i % n) as f64 + 0.01 * step * bed(i % n).abs_diff(i / n) as f64) as f32).collect();
    let km2 = step * step * 1.0e-6;
    // It comes with 9000 km², and every column flows into it.
    let river = |x: usize| 9_000.0 + (n * (x + 1)) as f64 * km2;
    let (mut drainage, mut receiver) = (vec![km2 as f32; n * n], vec![0; n * n]);
    for x in 0..n {
        for y in 0..n {
            let (i, to) = (y * n + x, bed(x));
            drainage[i] = if y == to { river(x) as f32 } else { (km2 * if y < to { y + 1 } else { n - y } as f64) as f32 };
            receiver[i] = if y != to { if y < to { i + n } else { i - n } } else if x + 1 < n { bed(x + 1) * n + x + 1 } else { i } as u32;
        }
    }
    let coarse = Coarse {
        window: of,
        shape: LandShape::default(),
        height_m: &height_m,
        lake_level_m: &vec![f32::NAN; n * n],
        sea: vec![false; n * n],
        fjord: vec![false; n * n],
        drainage_km2: &drainage,
        receiver: &receiver,
        rivers: vec![(0..n).map(|x| (of.dir(x as f64, bed(x) as f64), height_m[bed(x) * n + x] as f64, river(x))).collect()],
        least_km2: 200.0,
    };
    for at in [(128.0, 128.0), (110.0, 140.0), (150.0, 120.0), (128.0, 150.0)] {
        let near = Window { centre: of.dir(at.0, at.1), size_m: 50_000.0, ..of };
        let b = closer(&p, &coarse, &near, &|_, _| true).unwrap();
        for x in 0..n {
            let Some((u, v)) = near.place(of.dir(x as f64, bed(x) as f64)).filter(|p| p.0.min(p.1) > 26.0 && p.0.max(p.1) < 229.0) else { continue };
            let around = (0..441).map(|j| (v as usize + j / 21 - 10) * near.n + u as usize + j % 21 - 10);
            let most = around.map(|i| b.drainage_km2[i]).fold(0.0, f32::max);
            // Side streams join a little earlier or later than in the coarser land.
            assert!((0.9..1.1).contains(&(most as f64 / river(x))), "{most} km² instead of {} at {u:.0} {v:.0} of the window at {at:?}", river(x));
        }
    }
}

#[test]
fn rock_and_uplift_pass_smoothly_from_cell_to_cell() {
    /// The history knows the land less well than the heights do, so there is land in cells whose
    /// corners are all sea, as on real planets.
    const COARSE: u32 = 16;
    let mut w = world();
    let g = Grid::new(COARSE);
    let old = &w.aged;
    let ocean: Vec<bool> = g.dir.iter().map(|&d| w.height.sample(d) <= 0.0).collect();
    let v: Vec<f32> = g.dir.iter().map(|&d| fbm(d, 77, 9.0, 3, 0.5) as f32).collect();
    let only_land = |f: &dyn Fn(usize) -> f32| -> Vec<f32> { (0..g.n).map(|a| if ocean[a] { 0.0 } else { f(a) }).collect() };
    let aged = AgedLand {
        res: COARSE,
        height_m: g.dir.iter().map(|&d| w.height.sample(d)).collect(),
        uplift: (0..2 * g.n).map(|k| if ocean[k / 2] { 0.0 } else { 2.0e-4 * (1.0 + v[k / 2]) }).collect(),
        softness: only_land(&|a| 1.0 + 0.5 * v[a]),
        start_m: only_land(&|_| 100.0),
        late_yr: vec![0.0; g.n],
        ice_speed: vec![1.0; g.n],
        grain: (0..g.n).map(|a| if ocean[a] { [0.0; 4] } else { [0.0, 0.0, 0.8, (g.dir[a].z * RADIUS_M) as f32] }).collect(),
        closed: vec![false; g.n],
        inland_sea_m: vec![f32::NAN; g.n],
        bare_m: vec![0.0; g.n],
        rivers: Vec::new(),
        lakes: Vec::new(),
        edges_yr: old.edges_yr.clone(),
        ocean,
    };
    w.aged = aged;
    let p = planet(&w);
    // Nothing may jump where one cell of the history ends and the next begins, coasts above all.
    let mut coasts = 0;
    let face = rg_geo::CubeFace::from_dir(DVec3::X).0;
    for (i, j) in (0..COARSE).flat_map(|i| (0..8 * COARSE).map(move |j| (i, j))) {
        let at = |x: f64| face.uv_to_dir(x / COARSE as f64 * 2.0 - 1.0, (j as f64 + 0.37) / (4 * COARSE) as f64 - 1.0);
        let read = |d: DVec3| {
            let f = crate::fabric::Fabric::at(&p, d, 100.0, &LandShape::default());
            let mut up = [0.0; 2];
            p.uplift(d, 0.0, 100.0, &mut up);
            [f.soft, f.lift, f.head, up[0] * 1.0e4, p.erodibility(d, 0.0, 200.0).0.ln_det()]
        };
        let (a, b) = (at(i as f64 - 1e-5), at(i as f64 + 1e-5));
        let height = p.surface.macro_height(a);
        if height <= 0.0 {
            continue;
        }
        coasts += (height < 100.0) as usize;
        for (a, b) in read(a).into_iter().zip(read(b)) {
            assert!((a - b).abs() < 0.01, "cell {i}, {j}: {a} beside {b}");
        }
    }
    assert!(coasts > 20, "only {coasts} places near the coast");
}

/// Every trait of the land at both ends, and some together.
fn shapes() -> Vec<LandShape> {
    let ends: [fn(&mut LandShape, i8); 8] =
        [|s, v| s.layers = v, |s, v| s.blocks = v, |s, v| s.steps = v, |s, v| s.slopes = v, |s, v| s.valleys = v, |s, v| s.floors = v, |s, v| s.ice = v, |s, v| s.lowlands = v];
    let mut all: Vec<LandShape> = Vec::new();
    for set in ends {
        for v in [-100, 100] {
            let mut s = LandShape::default();
            set(&mut s, v);
            all.push(s.sound());
        }
    }
    let most = |v| LandShape { layers: v, blocks: v, steps: v, slopes: v, valleys: v, floors: v, ice: v, lowlands: v }.sound();
    all.extend([most(100), most(-100)]);
    all.retain(|s| !s.is_natural());
    all
}

fn shaped(p: &Planet, w: Window, shape: LandShape) -> Bake {
    bake(p, &w, &BakeParams { shape, ..Default::default() }, &|_, _| true).unwrap()
}

/// Whatever the author wants: coasts, lakes, rivers across the edge and heights over a planet cell are the
/// planet's, and rivers fall.
#[test]
fn the_planet_stays_true_in_any_shape() {
    let world = world();
    let low = snow_line(300.0);
    let p = with_ice(&world, Some(IceAge { snow_line_m: &low, fjords: true }));
    let all = shapes();
    for w in [coast(), with_lake()] {
        let (natural, s) = (baked(&p, w), surface(&p, &w));
        let is_sea = |b: &Bake, i: usize| b.height_m[i] <= 0.0 && !b.lake_level_m[i].is_finite();
        let relief = s.iter().fold(0.0f32, |a, &v| a.max(v)) as f64;
        // The lake is in low ground, where only these make a difference.
        let inland = w.n == with_lake().n && w.centre == with_lake().centre;
        for &shape in all.iter().filter(|s| !inland || s.lowlands != 0 || s.ice != 0 || s.floors != 0) {
            let b = shaped(&p, w, shape);
            assert!(b.height_m.iter().all(|h| h.is_finite()), "{shape:?}");
            for (i, planets) in s.iter().enumerate() {
                if w.from_edge(i) == 0 {
                    assert_eq!(b.height_m[i], *planets, "{shape:?}: edge sample {i}");
                }
                assert!(!is_sea(&natural, i) || natural.fjord[i] || is_sea(&b, i), "{shape:?}: land in the planet's sea");
                assert!(!is_sea(&b, i) || b.fjord[i] || is_sea(&natural, i), "{shape:?}: the coast has moved");
            }
            assert_eq!((b.crossings.len(), b.crossings.iter().map(|c| c.at).max()), (natural.crossings.len(), natural.crossings.iter().map(|c| c.at).max()));
            let fjords = |b: &Bake| b.fjord.iter().filter(|f| **f).count();
            assert!(shape.slopes != 0 || shape.ice <= 0 || shape.valleys != 0 || fjords(&b) <= fjords(&natural) + 40, "{shape:?}: {} of fjord, {} usually", fjords(&b), fjords(&natural));
            for by in 0..5 {
                for bx in 0..5 {
                    let cells: Vec<usize> = (0..32 * 32).map(|k| (by * 32 + k / 32) * w.n + bx * 32 + k % 32).filter(|&i| s[i] > 0.0 && b.height_m[i] > 0.0).collect();
                    let off = cells.iter().map(|&i| (b.height_m[i] - s[i]) as f64).sum::<f64>() / cells.len().max(1) as f64;
                    // As much as natural land for one trait; everything at its most at once a little more.
                    let most = if shape == all[all.len() - 2] { 0.12 } else { 0.08 };
                    assert!(cells.len() < 300 || off.abs() < most * relief, "{shape:?}: a block is off by {off:.0} m where the planet reaches {relief:.0} m");
                }
            }
            // Lakes one below the other may differ by some centimeters the wrong way.
            let water = |k: usize| if b.lake_level_m[k].is_finite() { b.lake_level_m[k] } else { b.height_m[k].max(0.0) };
            for i in (0..s.len()).filter(|&i| b.from_band(i) && b.height_m[i] > 0.0) {
                let r = b.receiver[i] as usize;
                assert!(!b.from_band(r) || water(r) <= water(i) + 0.3, "{shape:?}: climbs from {} to {}", water(i), water(r));
            }
        }
    }
}

/// Each trait changes what its name says.
#[test]
fn each_trait_does_what_it_says() {
    let world = world();
    let low = snow_line(300.0);
    let p = with_ice(&world, Some(IceAge { snow_line_m: &low, fjords: true }));
    let w = valleys();
    let slopes = |b: &Bake| {
        let up = |i: usize| ((b.height_m[i + 1] - b.height_m[i - 1]) as f64).hypot_det((b.height_m[i + w.n] - b.height_m[i - w.n]) as f64) / (2.0 * w.cell_m());
        let mut all: Vec<f64> = (0..w.n * w.n).filter(|&i| b.from_band(i)).map(up).collect();
        all.sort_by(f64::total_cmp);
        all
    };
    let middle = |b: &Bake| { let s = slopes(b); s[s.len() / 2] };
    let steep = |b: &Bake| { let s = slopes(b); s[s.len() * 95 / 100] };
    let flat = |b: &Bake| slopes(b).iter().filter(|s| **s < 0.01).count();
    let lakes = |b: &Bake| b.lake_level_m.iter().filter(|l| l.is_finite()).count();
    let of = |set: &dyn Fn(&mut LandShape, i8), v: i8| {
        let mut s = LandShape::default();
        set(&mut s, v);
        shaped(&p, w, s)
    };
    let natural = baked(&p, w);
    let (gentle, sharp) = (of(&|s, v| s.slopes = v, -100), of(&|s, v| s.slopes = v, 100));
    assert!(1.3 * middle(&gentle) < middle(&natural) && 1.2 * middle(&natural) < middle(&sharp), "{} {} {}", middle(&gentle), middle(&natural), middle(&sharp));
    let (few, many) = (of(&|s, v| s.valleys = v, -100), of(&|s, v| s.valleys = v, 100));
    assert!(middle(&few) < middle(&natural) && middle(&natural) < middle(&many));
    assert!(flat(&of(&|s, v| s.floors = v, 100)) > flat(&natural) + 300);
    assert!(steep(&of(&|s, v| s.steps = v, 100)) > 1.1 * steep(&natural));
    assert_eq!(lakes(&of(&|s, v| s.ice = v, -100)), 0);
    assert!(lakes(&of(&|s, v| s.ice = v, 100)) > lakes(&natural));
}

/// Numbers from a file can be anything.
#[test]
fn shapes_stay_within_their_limits() {
    let wild = LandShape { layers: -128, steps: -5, floors: -100, ice: 127, ..Default::default() }.sound();
    assert_eq!(wild, LandShape { layers: -100, steps: 0, floors: 0, ice: 100, ..Default::default() });
}
