use super::*;
use crate::alive::rg_routes::CrossingKind;
use crate::alive::tests::peopled_world;
use crate::close_up::display_sampler;
use glam::DVec2;
use rg_scenery::{Frame, kit::id};
use std::collections::HashSet;

struct Known {
    world: World,
    sampler: TerrainSampler,
    scenery: Scenery,
}

fn known() -> &'static Known {
    static MADE: OnceLock<Known> = OnceLock::new();
    MADE.get_or_init(|| {
        let world = peopled_world();
        Known { sampler: display_sampler(&world), scenery: Scenery::new(&world), world }
    })
}

/// Tiles all over the land, and those at towns and bridges.
fn tiles() -> Vec<TileId> {
    let k = known();
    let a = k.world.alive.as_ref().unwrap();
    let towns = a.society.settlements.iter().map(|t| t.dir);
    let roads = a.routes.crossings.iter().map(|c| c.at);
    let all = (0..100u32).map(|i| {
        let (x, y, z) = rg_noise::pcg3d(i, 7, 1);
        let c = |v: u32| v as f64 / u32::MAX as f64 - 0.5;
        DVec3::new(c(x), c(y), c(z)).normalize()
    });
    towns.step_by(60).chain(roads.step_by(20)).chain(all).map(tile_at).collect()
}

fn scene(tile: TileId, detail: Detail) -> Scene {
    let k = known();
    k.scenery.scene(&k.world, &k.sampler, tile, detail)
}

/// Only the roads, without fields and the floor of the woods.
fn roads_on(tile: TileId) -> Scene {
    let k = known();
    let mut s = Scene::default();
    roads::lay(&k.scenery.land(&k.world, &k.sampler, tile), &[], Detail::Near, &mut s);
    s
}

fn is_tree(model: u32) -> bool {
    (id::FIR..=id::CYPRESS).contains(&model) || (id::FAR_TREES..=id::FAR_FIRS).contains(&model)
}

#[test]
fn the_same_bytes_twice() {
    let k = known();
    let again = Scenery::new(&k.world);
    for tile in tiles().into_iter().step_by(11) {
        for detail in [Detail::Near, Detail::Far] {
            let (a, b) = (scene(tile, detail), again.scene(&k.world, &k.sampler, tile, detail));
            assert!(a == b, "{tile:?}");
        }
    }
}

#[test]
fn nothing_stands_in_water_or_on_a_road() {
    let k = known();
    let water = Water { world: &k.world, sampler: &k.sampler };
    let (mut trees, mut roads) = (0, 0);
    for tile in tiles() {
        let (land, s) = (k.scenery.land(&k.world, &k.sampler, tile), scene(tile, Detail::Near));
        let near_town = !k.scenery.towns_on(tile).is_empty();
        assert!(s.pieces.windows(2).all(|w| w[0].model <= w[1].model), "one range for each model");
        for p in &s.pieces {
            let at = DVec2::new(p.at[0] as f64, p.at[1] as f64);
            assert!(p.ground_m.is_finite() && p.at.iter().chain(&p.size).all(|v| v.is_finite()));
            assert_eq!(tile_at(land.frame.dir(at)), tile, "a piece belongs to the tile its middle is on");
            // (A town's own trees stand beside its streets, which are not where the world's roads are.)
            if is_tree(p.model) && !near_town {
                trees += 1;
                assert!(!water.at(land.frame.dir(at)), "{p:?} on {tile:?} stands in water");
                assert!(land.to_river(at) > 1.0 && land.to_road(at) > 1.0, "{p:?} on {tile:?}: {} m from a river, {} m from a road", land.to_river(at), land.to_road(at));
            }
        }
        roads += roads_on(tile).covers.len() / 3;
    }
    assert!(trees > 5_000 && roads > 100, "{trees} trees, {roads} triangles of roads: too few to tell");
}

#[test]
fn roads_go_on_from_tile_to_tile() {
    // What lies on four neighbouring tiles covers as much ground as the road does there.
    let k = known();
    let a = k.world.alive.as_ref().unwrap();
    let r = k.world.params.tectonics.radius_m;
    let mut seen = 0;
    for road in a.routes.roads.iter().filter(|r| r.line.len() > 6).step_by(40) {
        let middle = Frame::new(road.line[3], r);
        let tiles: HashSet<TileId> = (-8..=8).flat_map(|y| (-8..=8).map(move |x| DVec2::new(x as f64, y as f64) * 300.0)).map(|p| tile_at(middle.dir(p))).collect();
        let area = |p: [DVec2; 3]| 0.5 * (p[1] - p[0]).perp_dot(p[2] - p[0]);
        let mut laid = 0.0;
        for tile in tiles {
            let own = Frame::of_tile(tile, r);
            for c in roads_on(tile).covers.as_chunks::<3>().0 {
                let p = c.map(|c| middle.at(own.dir(DVec2::new(c.at[0] as f64, c.at[1] as f64))));
                assert!(area(p) > -0.01, "upside down");
                if p.iter().all(|p| p.length() < 2000.0) {
                    laid += area(p);
                }
            }
        }
        let near = k.scenery.roads.near(&middle, 2e3);
        let wet = !k.scenery.rivers.near(&middle, 2.2e3).is_empty();
        let water = Water { world: &k.world, sampler: &k.sampler };
        // How much there should be: every stretch as far as it is within 2 km, in small parts.
        let (mut due, mut dry) = (0.0, true);
        for w in &near {
            let (a, b) = (w.stretch.a, w.stretch.b);
            for i in 0..200 {
                let p = a.lerp(b, (i as f64 + 0.5) / 200.0);
                if p.length() < 2000.0 {
                    due += a.distance(b) / 200.0 * 2.0 * w.stretch.half(0.5);
                    dry &= !water.at(middle.dir(p));
                }
            }
        }
        if wet || !dry || due < 3000.0 {
            continue;
        }
        assert!((laid / due - 1.0).abs() < 0.05, "{laid} m² of roads for {due}: {near:?}");
        seen += 1;
    }
    assert!(seen >= 3, "only {seen} roads");
}

#[test]
fn deserts_and_tundra_have_no_woods() {
    let k = known();
    let mut seen = [0; 2];
    for i in 0..4000u32 {
        let (x, y, z) = rg_noise::pcg3d(i, 3, 5);
        let c = |v: u32| v as f64 / u32::MAX as f64 - 0.5;
        let d = DVec3::new(c(x), c(y), c(z)).normalize();
        if k.sampler.land_share(d) <= 0.2 {
            continue;
        }
        let h = k.sampler.macro_height(d) as f32;
        let koppen = {
            use rg_geo::DetMath;
            let (lat, lon) = (d.z.asin_det(), d.y.atan2_det(d.x));
            crate::layers::ClimateSample::at(&k.world, lat, lon, h).koppen(lat)
        };
        use rg_climate::Koppen::*;
        let which = match koppen {
            ET | EF => 0,
            BWh | BWk => 1,
            _ => continue,
        };
        assert_eq!(Climate::at(&k.world, d, h, 0.0).trees(), 0.0);
        if seen[which] < 12 {
            seen[which] += 1;
            let trees = scene(tile_at(d), Detail::Near).pieces.iter().filter(|p| is_tree(p.model)).count();
            assert!(trees < 300, "{trees} trees in {koppen:?}");
        }
    }
    assert!(seen.iter().all(|s| *s > 2), "{seen:?}");
}

#[test]
fn bridges_cross_their_rivers() {
    let k = known();
    let mut bridges = 0;
    let places = k.world.alive.as_ref().unwrap().routes.crossings.iter().flat_map(|c| {
        // The river as it is drawn is up to some tens of kilometres aside.
        let frame = Frame::new(c.at, k.scenery.radius_m);
        let (roads, rivers) = (k.scenery.roads.near(&frame, 50e3), k.scenery.rivers.near(&frame, 50e3));
        let meet: Vec<TileId> = roads.iter().flat_map(|road| rivers.iter().filter_map(|river| roads::crossing(road, river))).map(|(at, _, _)| tile_at(frame.dir(at))).collect();
        meet
    });
    let places: HashSet<TileId> = places.collect();
    assert!(places.len() > 10, "{}", places.len());
    for tile in places {
        let land = k.scenery.land(&k.world, &k.sampler, tile);
        for b in land.bridges.iter().filter(|b| b.kind != CrossingKind::Ferry) {
            bridges += 1;
            assert!(land.to_river(b.at) < 1e-6 && land.to_river(b.at + b.along * b.half_m) > 0.0 && land.to_river(b.at - b.along * b.half_m) > 0.0, "{b:?}");
        }
    }
    // This small world has mostly rivers too wide for a bridge.
    assert!(bridges > 0);
}

#[test]
fn a_town_on_the_edge_of_a_tile_is_whole() {
    let k = known();
    let settlements = &k.world.alive.as_ref().unwrap().society.settlements;
    let water = Water { world: &k.world, sampler: &k.sampler };
    let mut whole = 0;
    for i in (0..settlements.len()).rev().step_by(settlements.len() / 6) {
        let b = k.scenery.town(&k.world, &k.sampler, i);
        let scenes: Vec<(TileId, Scene)> = b.town.tiles(LEVEL).into_iter().map(|t| (t, scene(t, Detail::Near))).collect();
        assert!(scenes.len() > 1);
        for s in b.town.stands.iter().filter(|s| s.near && s.model <= id::LONGHOUSE) {
            let d = b.town.frame.dir(s.at);
            assert!(!water.at(d), "a house in the water");
            // On its own tile, and there just once.
            let (tile, there) = scenes.iter().find(|t| t.0 == tile_at(d)).expect("the town knows its tiles");
            let at = Frame::of_tile(*tile, k.scenery.radius_m).at(d);
            let same = |p: &&rg_scenery::Piece| p.model == s.model && DVec2::new(p.at[0] as f64, p.at[1] as f64).distance(at) < 0.01;
            assert_eq!(there.pieces.iter().filter(same).count(), 1);
        }
        whole += 1;
    }
    assert!(whole >= 2, "{whole}");
}

#[test]
fn towns_are_known() {
    let k = known();
    let a = k.world.alive.as_ref().unwrap();
    let water = Water { world: &k.world, sampler: &k.sampler };
    let (mut with_roads, mut all) = (0, 0);
    for (i, t) in a.society.settlements.iter().enumerate() {
        assert!(k.scenery.towns_on(tile_at(t.dir)).contains(&i));
        if i % 20 != 19 {
            continue;
        }
        let b = k.scenery.town(&k.world, &k.sampler, i);
        assert!(!water.at(b.town.frame.up), "a town in the water");
        assert!(b.town.reach_m <= k.scenery.towns[i].reach_m, "{} people take more room than thought", t.population);
        with_roads += !b.site.roads.is_empty() as usize;
        all += 1;
    }
    assert!(with_roads * 10 > all * 7, "{with_roads} of {all}");
}

#[test]
fn a_state_builds_as_the_user_says() {
    let mut world = peopled_world();
    let a = world.alive.as_ref().unwrap();
    let seat = a.realms.states[0].id.0;
    let index = |world: &World, id: u32| world.alive.as_ref().unwrap().society.settlements.iter().position(|t| t.id.0 == id).unwrap();
    // A small town of the same state, and one of another.
    let of = |k: usize| a.society.settlements.iter().rev().find(|t| a.realms.states.get(a.realms.state.nearest(t.dir) as usize).is_some_and(|s| s.id == a.realms.states[k].id)).unwrap().id.0;
    let (town, other) = (of(0), of(1));
    let style = |world: &World, id: u32| {
        let s = Scenery::new(world);
        s.town(world, &known().sampler, index(world, id)).site.style
    };
    let before = [town, other].map(|id| style(&world, id));
    let set = |world: &mut World, id: u32, state: bool, style: Option<rg_scenery::Style>| {
        let style = style.map(|s| (s, 0.5));
        let mut edits = world.params.alive.edits.clone();
        edits.set_buildings(world, id, state, style).unwrap();
        crate::alive::set_names(world, &edits);
    };
    set(&mut world, seat, true, Some(rg_scenery::Style::TreeCity));
    assert_eq!([town, other].map(|id| style(&world, id)), [rg_scenery::Style::TreeCity, before[1]]);
    // What a town chose itself counts more.
    set(&mut world, town, false, Some(rg_scenery::Style::Flat));
    assert_eq!(style(&world, town), rg_scenery::Style::Flat);
    set(&mut world, town, false, None);
    set(&mut world, seat, true, None);
    assert_eq!(style(&world, town), before[0]);
    assert!(world.params.alive.edits.buildings.is_empty());
    assert!(world.params.alive.edits.clone().set_buildings(&world, u32::MAX, false, None).is_err());
}
