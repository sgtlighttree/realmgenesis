//! Small made-up files, and our own export coming back.

use super::*;
use crate::alive::tests::peopled_world;
use crate::alive::{self, atlas};
use crate::vector::{VectorOptions, geojson::geojson, ground_layers, rivers::river_layer};
use crate::{World, WorldParams};
use std::sync::Arc;

fn file(features: &str) -> String {
    format!(r#"{{"type":"FeatureCollection","features":[{features}]}}"#)
}

fn feature(props: &str, kind: &str, coordinates: &str) -> String {
    format!(r#"{{"type":"Feature","properties":{props},"geometry":{{"type":"{kind}","coordinates":{coordinates}}}}}"#)
}

fn found(name: &str, features: &[String]) -> Found {
    read(file(&features.join(",")).as_bytes(), name).unwrap()
}

/// Land at this longitude and latitude?
fn at(c: &[f32], lon: f64, lat: f64) -> f32 {
    let (x, y) = ((lon + 180.0) / 360.0 * raster::WIDTH as f64, (90.0 - lat) / 180.0 * raster::HEIGHT as f64);
    c[y as usize * raster::WIDTH + x as usize]
}

#[test]
fn land_with_holes_over_180_and_around_the_pole() {
    let f = found("land.geojson", &[
        feature("{}", "MultiPolygon", "[[[[0,0],[20,0],[20,20],[0,20],[0,0]],[[5,5],[15,5],[15,15],[5,15],[5,5]]],[[[30,0],[40,0],[40,10],[30,10],[30,0]]]]"),
        // Overlaps the one before: still land.
        feature("{}", "Polygon", "[[[35,0],[45,0],[45,10],[35,10],[35,0]]]"),
        // Not cut at 180°, in both spellings.
        feature("{}", "Polygon", "[[[170,-10],[-170,-10],[-170,10],[170,10],[170,-10]]]"),
        feature("{}", "Polygon", "[[[170,40],[190,40],[190,50],[170,50],[170,40]]]"),
        // Around the south pole without the edge along it, and around the north pole with it.
        feature("{}", "Polygon", "[[[-180,-70],[-90,-70],[0,-70],[90,-70],[180,-70]]]"),
        feature("{}", "Polygon", "[[[-180,80],[0,80],[180,80],[180,90],[-180,90],[-180,80]]]"),
    ]);
    assert_eq!((f.land.len(), f.guessed_land, f.left_out.len()), (7, 0, 0));
    let c = raster::coverage(&f.land);
    for (lon, lat) in [(2.0, 2.0), (37.0, 5.0), (43.0, 5.0), (175.0, 0.0), (-175.0, 0.0), (179.99, 0.0), (175.0, 45.0), (-175.0, 45.0), (10.0, -80.0), (-170.0, -89.0), (10.0, 85.0), (179.0, 89.9)] {
        assert!(at(&c, lon, lat) > 0.99, "{lon} {lat}");
    }
    for (lon, lat) in [(10.0, 10.0), (25.0, 5.0), (0.0, 45.0), (160.0, 0.0), (-160.0, 0.0), (0.0, -60.0), (10.0, 75.0)] {
        assert!(at(&c, lon, lat) < 0.01, "{lon} {lat}");
    }
}

/// The names as in `saveGeoJson…` of Azgaar's export.ts, commit 8ff82a0.
#[test]
fn azgaars_files_are_known_by_their_columns() {
    let cell = |kind: &str, x: i32| {
        let props = format!(r#"{{"id":{x},"height":120,"biome":4,"type":"{kind}","population":900,"state":1,"province":0,"culture":2,"religion":1,"neighbors":[1,2]}}"#);
        feature(&props, "Polygon", &format!("[[[{x},0],[{},0],[{},5],[{x},5],[{x},0]]]", x + 1, x + 1))
    };
    let cells = found("Ossia Cells 2026-12-31.geojson", &[cell("island", 10), cell("island", 11), cell("lake", 12), cell("ocean", 13)]);
    assert_eq!((cells.land.len(), cells.guessed_land), (3, 0));
    let c = raster::coverage(&cells.land);
    assert!(at(&c, 11.0, 2.0) > 0.99 && at(&c, 10.99, 2.0) > 0.99 && at(&c, 13.5, 2.0) < 0.01, "no seam between cells");

    let river = r#"{"id":1,"source":5,"mouth":9,"parent":1,"basin":1,"widthFactor":1.2,"sourceWidth":0.1,"discharge":300,"name":"Orva","type":"River","group":null}"#;
    let rivers = found("x.geojson", &[feature(river, "LineString", "[[10,2],[11,3],[13,2]]"), "null".into()]);
    assert_eq!((rivers.rivers.len(), &rivers.rivers[0].name[..]), (1, "Orva"));
    assert_eq!(rivers.left_out[0].count, 1);

    let mark = |kind: &str, name: &str| feature(&format!(r#"{{"id":1,"type":"{kind}","icon":"x","x":5,"y":6,"name":"{name}","note":"<b>Old</b> &amp; cold"}}"#), "Point", "[10.5,2]");
    let marks = found("Sea of Lakes Markers.geojson", &[mark("volcanoes", "Mount Ash"), mark("hot-springs", ""), mark("sea-monsters", "Ket"), mark("sacred-mountains", "Ull"), mark("bridges", "B")]);
    let kinds: Vec<LandmarkKind> = marks.landmarks.iter().map(|m| m.kind).collect();
    use LandmarkKind::*;
    assert_eq!(kinds, [Volcano, HotSpring, Other, Other, Bridge]);
    assert_eq!(marks.landmarks[0].note, "Old & cold");

    let routes = found("Ossia Routes.geojson", &[feature(r#"{"id":1,"group":"roads","name":null}"#, "LineString", "[[1,1],[2,2]]")]);
    let zones = found("z.geojson", &[feature(r##"{"id":1,"name":"Plague","type":"Disease","color":"#fff","cells":[1]}"##, "Polygon", "[[[0,0],[1,0],[1,1],[0,0]]]")]);
    assert!(routes.is_empty() && zones.is_empty());
    assert_eq!([&routes.left_out[0].what[..], &zones.left_out[0].what[..]], ["Roads and routes", "Zones"]);
}

#[test]
fn what_cannot_be_read_is_said() {
    let bad = |text: &str| read(text.as_bytes(), "a.geojson").unwrap_err();
    assert!(bad("{\"a\":").contains("damaged"));
    assert!(bad("{\"info\":1}").contains("not GeoJSON"));
    assert!(bad("[1,2]").contains("GeoJSON"));
    let crs = |name: &str| format!(r#"{{"type":"FeatureCollection","crs":{{"type":"name","properties":{{"name":"{name}"}}}},"features":[]}}"#);
    assert!(bad(&crs("urn:ogc:def:crs:EPSG::3857")).contains("WGS 84"));
    for good in ["urn:ogc:def:crs:OGC:1.3:CRS84", "EPSG:4326", "urn:ogc:def:crs:EPSG::4326"] {
        assert!(read(crs(good).as_bytes(), "").is_ok());
    }
    let far = feature("{}", "Polygon", "[[[500000,4000000],[510000,4000000],[500000,4100000],[500000,4000000]]]");
    assert!(bad(&file(&far)).contains("degrees"));
    // One bad thing among good ones is counted.
    let f = found("land.json", &[feature("{}", "Polygon", "[[[0,0],[9,0],[9,9],[0,0]]]"), far, feature("{}", "Point", "[1,null]"), feature("{}", "LineString", "[[1,1],[2,2]]"), feature("null", "Point", "[1,1]")]);
    let counts: Vec<(&str, usize)> = f.left_out.iter().map(|l| (&l.what[..], l.count)).collect();
    assert_eq!(f.land.len(), 1);
    assert_eq!(counts, [("Lines", 1), ("Points", 1), ("Things off the globe", 2)]);
    // A bare shape, and a byte order mark in front.
    let bare = "\u{feff}{\"type\":\"Polygon\",\"coordinates\":[[[0,0],[9,0,55],[9,9],[0,0]]]}";
    assert_eq!(read(bare.as_bytes(), "x.json").unwrap().guessed_land, 1);
}

#[test]
fn rivers_run_to_the_sea_and_small_things_are_counted() {
    let mut f = found("land.geojson", &[feature("{}", "Polygon", "[[[0,0],[30,0],[30,30],[0,30],[0,0]]]")]);
    f.add(found("rivers.geojson", &[
        feature(r#"{"name":"Upstream"}"#, "LineString", "[[31,10],[25,10],[15,12]]"),
        feature(r#"{"name":"River 7"}"#, "LineString", "[[10,10],[5,5],[-1,5]]"),
        feature("{}", "LineString", "[[10,10],[10.2,10]]"),
    ]));
    f.add(found("lakes.geojson", &[
        // 556 by 111 km, and 22 by 22 km.
        feature(r#"{"name":"Long Water","depth":90}"#, "Polygon", "[[[10,20],[15,20],[15,21],[10,21],[10,20]]]"),
        feature("{}", "Polygon", "[[[20,20],[20.2,20],[20.2,20.2],[20,20.2],[20,20]]]"),
    ]));
    f.add(found("towns.geojson", &[
        feature(r#"{"Name":"Ab","population":"12 500","capital":"yes"}"#, "Point", "[20,15]"),
        feature(r#"{"Name":"Beside","population":10}"#, "Point", "[20.01,15]"),
        feature(r#"{"Name":"Wet","population":10}"#, "Point", "[-20,15]"),
    ]));
    let mut p = WorldParams::default();
    let report = bring_in(&f, Choice::all(&f), &mut p, None).unwrap();
    let t = &p.tectonics;
    assert!(report.ground && t.conditioning.strict && t.conditioning.masks.len() == 1);
    let rivers: Vec<_> = t.by_hand.rivers(t.seed).collect();
    assert_eq!(rivers.len(), 2);
    for r in rivers {
        let mouth = r.path[r.path.len() - 1];
        assert!(mouth.angle_between(dir([31.0, 10.0])) < 1e-9 || mouth.angle_between(dir([-1.0, 5.0])) < 1e-9);
    }
    let lakes: Vec<_> = t.by_hand.lakes(t.seed).collect();
    assert_eq!((lakes.len(), lakes[0].depth_m), (1, 90.0));
    let long = lakes[0].path[0].angle_between(*lakes[0].path.last().unwrap()) * 6371.0;
    assert!((long + lakes[0].width_km - 522.0).abs() < 25.0 && (100.0..125.0).contains(&lakes[0].width_km), "{long} {}", lakes[0].width_km);
    let e = &p.alive.edits;
    assert_eq!((e.towns.len(), e.states.len()), (2, 1));
    assert_eq!(e.towns.iter().filter_map(|t| t.town.population).collect::<std::collections::BTreeSet<_>>(), [10, 12_500].into());
    let names: Vec<&str> = e.names.iter().map(|n| &n.text[..]).collect();
    assert!(names.contains(&"Upstream") && names.contains(&"Long Water") && names.contains(&"Ab") && !names.iter().any(|n| n.contains('7')));
    let left: Vec<&str> = report.left_out.iter().map(|l| &l.what[..]).collect();
    assert_eq!(left, ["Small lakes", "Short rivers", "Towns beside another"]);
    assert!(report.notes[0].contains("1 town lies in the sea"));
    // The same file again changes nothing about the people.
    let before = p.alive.edits.clone();
    bring_in(&f, Choice { land: false, lakes: false, rivers: false, ..Choice::all(&f) }, &mut p, None).unwrap();
    assert!(p.alive.edits.towns.len() == before.towns.len() && p.alive.edits.names.len() == before.names.len());
}

/// Every layer of our export, as a file of its own.
fn exported(w: &World) -> Found {
    let a = w.alive.as_ref().unwrap();
    let options = VectorOptions { spacing_km: 30.0, contours_m: vec![1000.0], region: None, north_deg: 0.0 };
    let mut layers = ground_layers(w, &options);
    let notes = alive::notes(w);
    let land = layers[0].features.iter().filter_map(|f| if let crate::vector::Shape::Area(r) = &f.shape { Some(r.clone()) } else { None }).collect();
    layers.push(river_layer(w));
    layers.push(atlas::areas(a, &notes, rg_names::Kind::State, Arc::new(land)));
    layers.extend(atlas::borders(a, rg_names::Kind::State));
    layers.extend(atlas::ways(w, a));
    layers.push(atlas::towns(a, &notes, 1.0, 0.0));
    layers.push(atlas::landmarks(a, 1.0, 0.0));
    layers.push(atlas::places(a, &notes));
    let mut all = Found::default();
    for l in &layers {
        let file = format!("world_{}.geojson", l.name.to_lowercase().replace(' ', "-"));
        all.add(read(geojson(l).as_bytes(), &file).unwrap());
    }
    all
}

/// Our own export comes back into the same world: nothing moves, and all of it is by hand now.
#[test]
fn our_export_comes_back() {
    let w = peopled_world();
    let a = w.alive.as_ref().unwrap();
    let f = exported(&w);
    assert_eq!((f.towns.len(), f.states.len()), (a.society.settlements.len(), a.realms.states.len()));
    assert_eq!((f.landmarks.len(), f.names.len(), f.guessed_land), (a.sights().count(), a.nature.len(), 0));
    let left: Vec<&str> = f.left_out.iter().map(|l| &l.what[..]).collect();
    println!("{left:?}");
    assert!(left.iter().all(|l| ["Contour lines", "Border lines", "Roads and routes"].contains(l)), "{left:?}");

    let people = Choice { land: false, lakes: false, rivers: false, ..Choice::all(&f) };
    let mut p = w.params.clone();
    let report = bring_in(&f, people, &mut p, Some(&w)).unwrap();
    println!("{report:#?}");
    assert!(!report.ground);
    let b = alive::settle_again(&w, &p.alive, &|_| true).unwrap();
    assert_eq!(a.society.settlements.len(), b.society.settlements.len());
    let places = |a: &alive::Alive| a.society.settlements.iter().map(|t| (t.id, t.population)).collect::<std::collections::BTreeSet<_>>();
    assert_eq!(places(a), places(&b));
    for kind in [rg_names::Kind::Settlement, rg_names::Kind::State] {
        for n in a.names.iter().filter(|n| n.kind == kind) {
            assert_eq!(b.name(kind, n.id as u32).map(|n| &n.text), Some(&n.name.text));
        }
    }
    for q in &a.nature {
        let title = |a: &alive::Alive| q.what.title(&a.name(q.what.kind(), q.id).unwrap().text);
        assert_eq!(title(a), title(&b));
    }
    // Who holds the land: the same state nearly everywhere.
    let mut same = [0, 0];
    for (k, _, _, _, d) in a.realms.state.iter_samples() {
        if rg_terrain::is_land(&w.tectonics.height_m, d) && a.realms.state.data[k] != rg_realms::NOBODY {
            let id = |a: &alive::Alive| a.state_at(d).map(|s| s.id);
            same[usize::from(id(a) == id(&b))] += 1;
        }
    }
    println!("cells of other states: {same:?}");
    // Landmarks that come from the terrain are all there. Those at roads and harbors are found again,
    // so they can be elsewhere: (gone, under another name, all) for each kind.
    let mut kinds: std::collections::BTreeMap<LandmarkKind, [usize; 3]> = Default::default();
    for l in a.sights() {
        let n = kinds.entry(l.kind).or_default();
        n[2] += 1;
        match b.landmark(l.key()) {
            None => n[0] += 1,
            Some(m) => n[1] += usize::from(b.landmark_title(m) != a.landmark_title(l)),
        }
    }
    println!("landmarks: {kinds:?}");
    assert!(same[1] as f64 > 0.97 * (same[0] + same[1]) as f64, "{same:?}");
    use LandmarkKind::*;
    for (kind, [gone, other, _]) in kinds {
        assert!(other == 0 && (gone == 0 || [Pass, Bridge, Ferry, Lighthouse].contains(&kind)), "{kind:?}: {gone} {other}");
    }
}

/// The land of our export is the same land, as a mask.
#[test]
fn our_land_comes_back() {
    let w = peopled_world();
    let f = exported(&w);
    let c = raster::coverage(&f.land);
    let mut same = [0.0, 0.0];
    for y in (0..raster::HEIGHT).step_by(8) {
        for x in (0..raster::WIDTH).step_by(8) {
            let p = [(x as f64 + 0.5) / raster::WIDTH as f64 * 360.0 - 180.0, 90.0 - (y as f64 + 0.5) / raster::HEIGHT as f64 * 180.0];
            let is_land = rg_terrain::is_land(&w.tectonics.height_m, dir(p));
            same[usize::from(is_land == (c[y * raster::WIDTH + x] >= 0.5))] += rg_geo::DetMath::cos_det(p[1].to_radians());
        }
    }
    println!("share of the map that differs: {:.5}", same[0] / (same[0] + same[1]));
    assert!(same[0] < 0.01 * same[1], "{same:?}");
}
