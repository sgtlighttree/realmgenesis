use super::*;
use crate::close_up::tests::with_rivers;
use crate::close_up::SAMPLES;
use std::collections::BTreeMap;

/// The made-up close-up (land at 100 m, sea at -20 m in the south, valleys at 60 m) with a lake.
fn with_lake() -> CloseUp {
    let mut c = with_rivers();
    for y in 100..140 {
        for x in 700..760 {
            c.height_m[y * SAMPLES + x] = 40.0;
            c.lake_level_m[y * SAMPLES + x] = 90.0;
        }
    }
    c
}

fn folder(test: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rg-game-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// The smallest export of the made-up close-up: all its files, those in folders by their last name.
fn files_of(engine: Engine, c: &CloseUp) -> BTreeMap<String, Vec<u8>> {
    let world = crate::alive::tests::small_world();
    let dir = folder(engine.word());
    let what = What { points: engine.sizes()[0], width_m: 1000.0, taller: 2.0, ..What::usual(Source::CloseUp(c), engine) };
    let last = std::cell::Cell::new(0.0);
    let made = export(&world, &what, engine, &dir, "x", &|share| {
        assert!(share >= last.get() && share <= 1.0, "{share} after {}", last.get());
        last.set(share);
        true
    })
    .unwrap();
    assert_eq!((last.get(), made.clone()), (1.0, dir.join(format!("x_{}", engine.word()))));
    let mut out = BTreeMap::new();
    let mut folders = vec![made];
    while let Some(f) = folders.pop() {
        for e in std::fs::read_dir(f).unwrap().map(|e| e.unwrap().path()) {
            if e.is_dir() {
                folders.push(e);
            } else {
                out.insert(e.file_name().unwrap().to_string_lossy().into_owned(), std::fs::read(&e).unwrap());
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(out.keys().all(|k| !k.ends_with(".part")));
    out
}

fn read_png(bytes: &[u8]) -> (png::OutputInfo, Vec<u8>) {
    let mut r = png::Decoder::new(std::io::Cursor::new(bytes)).read_info().unwrap();
    let mut buf = vec![0; r.output_buffer_size().unwrap()];
    let info = r.next_frame(&mut buf).unwrap();
    (info, buf)
}

fn numbers_of(files: &BTreeMap<String, Vec<u8>>) -> serde_json::Value {
    serde_json::from_slice(&files["terrain.json"]).unwrap()
}

/// Heights in the game per meter in the world, for these tests.
fn scale(c: &CloseUp) -> f64 {
    2.0 * 1000.0 / c.window.size_m
}

/// Point of the export that lies on the close-up's own point.
fn at(n: usize, x: usize, y: usize) -> usize {
    let to = |v: usize| (v as f64 * (n - 1) as f64 / (SAMPLES - 1) as f64).round() as usize;
    to(y) * n + to(x)
}

#[test]
fn unreal_gets_its_heights_and_layers() {
    let c = with_lake();
    let f = files_of(Engine::Unreal, &c);
    let info = numbers_of(&f);
    let n = 505;
    let (png, heights) = read_png(&f["heights.png"]);
    assert_eq!((png.width, png.height, png.bit_depth, png.color_type), (505, 505, png::BitDepth::Sixteen, png::ColorType::Grayscale));
    let z = info["z_scale"].as_f64().unwrap();
    // As Unreal reads it: at Z scale 100 a grey step is 1/128 m.
    let meters = |of: &[u8], i: usize| (u16::from_be_bytes([of[2 * i], of[2 * i + 1]]) as f64 - 32_768.0) * z / 12_800.0;
    let near = |a: f64, world_m: f64| assert!((a - world_m * scale(&c)).abs() < 0.001, "{a} for {world_m} m");
    near(meters(&heights, at(n, 100, 50)), 100.0);
    near(meters(&heights, at(n, 100, 1000)), -20.0);
    near(meters(&heights, at(n, 730, 120)), 90.0);
    let beds = read_png(&f["heights_lake_beds.png"]).1;
    near(meters(&beds, at(n, 730, 120)), 40.0);
    // Two decimals are enough to type it in.
    assert!((z * 100.0 - (z * 100.0).round()).abs() < 1e-9);
    assert!((info["xy_scale"].as_f64().unwrap() - 100_000.0 / 504.0).abs() < 1e-9);
    let layers: Vec<Vec<u8>> = Cover::ALL.iter().map(|k| read_png(&f[&format!("layer_{}.png", k.word())]).1).collect();
    assert!((0..n * n).all(|i| layers.iter().map(|l| l[i] as u32).sum::<u32>() == 255));
    let words = String::from_utf8(f["README.txt"].clone()).unwrap();
    assert!(words.contains(&format!("Z {z}")) && words.contains("4 x 4 components"), "{words}");
}

#[test]
fn unity_gets_the_south_first() {
    let c = with_lake();
    let f = files_of(Engine::Unity, &c);
    let info = numbers_of(&f);
    let n = 513;
    let (low, high) = (info["lowest_m"].as_f64().unwrap(), info["highest_m"].as_f64().unwrap());
    let raw = &f["heights.raw"];
    assert_eq!(raw.len(), 2 * n * n);
    let grey = |of: &[u8], i: usize| u16::from_le_bytes([of[2 * i], of[2 * i + 1]]);
    let meters = |of: &[u8], i: usize| low + grey(of, i) as f64 / 65_535.0 * (high - low);
    let flipped = |i: usize| (n - 1 - i / n) * n + i % n;
    let near = |a: f64, world_m: f64| assert!((a - world_m * scale(&c)).abs() < 0.001, "{a} for {world_m} m");
    // The first row is the sea in the south.
    near(meters(raw, 0), -20.0);
    near(meters(raw, flipped(at(n, 100, 50))), 100.0);
    near(meters(raw, flipped(at(n, 730, 120))), 40.0);
    let lakes = &f["lakes.raw"];
    near(meters(lakes, flipped(at(n, 730, 120))), 90.0);
    assert_eq!((grey(lakes, 0), grey(lakes, flipped(at(n, 100, 50)))), (0, 0));
    let (a, b) = (read_png(&f["covers_1.png"]), read_png(&f["covers_2.png"]));
    assert_eq!(a.0.color_type, png::ColorType::Rgba);
    assert!((0..n * n).all(|i| a.1[4 * i..4 * i + 4].iter().chain(&b.1[4 * i..4 * i + 4]).map(|&v| v as u32).sum::<u32>() == 255));
    assert!(f["RealmGenesisTerrain.cs"].len() > 1000);
}

#[test]
fn godot_gets_its_heights_and_textures() {
    let c = with_lake();
    let f = files_of(Engine::Godot, &c);
    let info = numbers_of(&f);
    let n = 512;
    let (low, high) = (info["lowest_m"].as_f64().unwrap(), info["highest_m"].as_f64().unwrap());
    let raw = &f["heights.r16"];
    let meters = |i: usize| low + u16::from_le_bytes([raw[2 * i], raw[2 * i + 1]]) as f64 / 65_535.0 * (high - low);
    // The first row is the land in the north.
    assert!((meters(0) - 100.0 * scale(&c)).abs() < 0.001);
    assert!((meters(n * n - 1) + 20.0 * scale(&c)).abs() < 0.001);
    let at_corner = |i: usize| u32::from_le_bytes(f["control.bin"][4 * i..4 * i + 4].try_into().unwrap());
    // Under the sea lies the bed, and no hole or other flag is set.
    assert_eq!(at_corner(n * n - 1) >> 27, Cover::Bed as u32);
    assert!((0..n * n).all(|i| at_corner(i) & 0x3FFF == 0));
    assert_eq!(info["region_points"], 256);
}

#[test]
fn control_blends_the_two_largest() {
    let c = control(&[100, 0, 0, 0, 50, 0, 105, 0]);
    assert_eq!((c >> 27, c >> 22 & 31, c >> 14 & 255), (6, 0, 255 * 100 / 205));
    let one = control(&[0, 0, 255, 0, 0, 0, 0, 0]);
    assert_eq!((one >> 27, one >> 14 & 255), (2, 0));
}

/// The parts of a `.glb`: its text and its numbers.
pub(crate) fn open_glb(bytes: &[u8]) -> (serde_json::Value, &[u8]) {
    let word = |at: usize| u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
    assert_eq!((&bytes[..4], word(4), word(8)), (&b"glTF"[..], 2, bytes.len()));
    let text = word(12);
    assert_eq!((&bytes[16..20], &bytes[24 + text..28 + text], text % 4), (&b"JSON"[..], &b"BIN\0"[..], 0));
    let bin = &bytes[28 + text..];
    assert_eq!(word(20 + text), bin.len());
    (serde_json::from_slice(&bytes[20..20 + text]).unwrap(), bin)
}

#[test]
fn the_mesh_stands_the_right_way_up() {
    let c = with_lake();
    let f = files_of(Engine::Mesh, &c);
    let (gltf, bin) = open_glb(&f["x.glb"]);
    let names: Vec<&str> = gltf["meshes"].as_array().unwrap().iter().map(|m| m["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["Ground", "Sea", "Lakes"]);
    let part = |accessor: &serde_json::Value| {
        let a = &gltf["accessors"][accessor.as_u64().unwrap() as usize];
        let v = &gltf["bufferViews"][a["bufferView"].as_u64().unwrap() as usize];
        let from = v["byteOffset"].as_u64().unwrap() as usize;
        &bin[from..from + v["byteLength"].as_u64().unwrap() as usize]
    };
    for (k, name) in names.iter().enumerate() {
        let p = &gltf["meshes"][k]["primitives"][0];
        let floats: Vec<f32> = part(&p["attributes"]["POSITION"]).as_chunks::<4>().0.iter().map(|b| f32::from_le_bytes(*b)).collect();
        let points: Vec<glam::Vec3> = floats.as_chunks::<3>().0.iter().map(|&v| v.into()).collect();
        let corners: Vec<usize> = part(&p["indices"]).as_chunks::<4>().0.iter().map(|b| u32::from_le_bytes(*b) as usize).collect();
        assert!(corners.len() >= 6 && corners.iter().all(|&i| i < points.len()), "{name}");
        // Every front faces up.
        for t in corners.as_chunks::<3>().0 {
            let [a, b, c] = t.map(|i| points[i]);
            assert!((b - a).cross(c - a).y > 0.0, "{name}");
        }
        let s = scale(&c) as f32;
        let near = |a: f32, b: f32| assert!((a - b).abs() < 0.001, "{name}: {a} for {b}");
        match *name {
            "Ground" => {
                assert_eq!(points.len(), MESH_POINTS * MESH_POINTS);
                // The first point is the north-west: -x, -z. The last lies in the southern sea.
                near(points[0].x, -500.0);
                near(points[0].z, -500.0);
                near(points[0].y, 100.0 * s);
                near(points[points.len() - 1].y, -20.0 * s);
            }
            "Sea" => near(points[0].y, 0.0),
            _ => {
                points.iter().for_each(|p| near(p.y, 90.0 * s));
                // Over the lake, in the north-east.
                assert!(points.iter().all(|p| p.x > 150.0 && p.x < 260.0 && p.z < -350.0));
            }
        }
    }
    let picture = |k: usize| {
        let v = &gltf["bufferViews"][gltf["images"][k]["bufferView"].as_u64().unwrap() as usize];
        let from = v["byteOffset"].as_u64().unwrap() as usize;
        read_png(&bin[from..from + v["byteLength"].as_u64().unwrap() as usize]).0
    };
    assert_eq!((picture(0).width, picture(1).width), (513, 513));
}

#[test]
fn stopping_leaves_nothing_behind() {
    let world = crate::alive::tests::small_world();
    let c = with_rivers();
    for after in [0.3, 0.8] {
        let dir = folder("stop");
        let what = What { points: 505, ..What::usual(Source::CloseUp(&c), Engine::Unreal) };
        let e = export(&world, &what, Engine::Unreal, &dir, "x", &|share| share < after).unwrap_err();
        assert_eq!(e, "export stopped");
        assert!(!dir.join("x_unreal").exists());
        let _ = std::fs::remove_dir_all(&dir);
    }
    let wrong = What { points: 500, ..What::usual(Source::CloseUp(&c), Engine::Unreal) };
    assert!(export(&world, &wrong, Engine::Unreal, &folder("wrong"), "x", &|_| true).unwrap_err().contains("505"));
}
