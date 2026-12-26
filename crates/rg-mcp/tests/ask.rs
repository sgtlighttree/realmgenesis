//! An MCP client asks a small world.

use rg_pipeline::{World, WorldParams};
use rmcp::model::{CallToolRequestParams, ContentBlock};
use rmcp::service::{RoleClient, RunningService};
use rmcp::ServiceExt;
use serde_json::{json, Value};

/// The same for both tests, made once.
fn world() -> World {
    static MADE: std::sync::OnceLock<World> = std::sync::OnceLock::new();
    MADE.get_or_init(make).clone()
}

fn make() -> World {
    let mut p = WorldParams::default();
    p.tectonics.res = 48;
    p.tectonics.seed = 7;
    p.erosion.canonical_res = 48;
    let mut w = rg_pipeline::generate(&p);
    w.alive = rg_pipeline::alive::populate(&w, &|_| true);
    w
}

type Client = RunningService<RoleClient, ()>;

async fn client(w: World) -> Client {
    client_of(w, "there is no such file.rgworld".into()).await
}

async fn client_of(w: World, path: std::path::PathBuf) -> Client {
    let server = rg_mcp::server::Server::new(w, path);
    let (here, there) = tokio::io::duplex(1 << 16);
    tokio::spawn(async move { server.serve(there).await.unwrap().waiting().await });
    ().serve(here).await.unwrap()
}

/// The answer: is it an error, its text as JSON (or as it is), and its picture's size.
async fn ask(c: &Client, tool: &'static str, args: Value) -> (bool, Value, Option<[u32; 2]>) {
    let r = c.call_tool(CallToolRequestParams::new(tool).with_arguments(args.as_object().unwrap().clone())).await.unwrap();
    let (mut said, mut picture) = (Value::Null, None);
    for block in &r.content {
        match block {
            ContentBlock::Text(t) => said = serde_json::from_str(&t.text).unwrap_or_else(|_| json!(t.text)),
            ContentBlock::Image(i) => {
                use base64::Engine;
                let bytes = base64::engine::general_purpose::STANDARD.decode(&i.data).unwrap();
                let png = png::Decoder::new(std::io::Cursor::new(bytes)).read_info().unwrap();
                picture = Some([png.info().width, png.info().height]);
            }
            _ => panic!("unexpected content"),
        }
    }
    (r.is_error == Some(true), said, picture)
}

#[tokio::test]
async fn an_agent_finds_its_way() {
    let c = client(world()).await;
    assert_eq!(c.list_all_tools().await.unwrap().len(), 5);
    let (_, about, _) = ask(&c, "world", json!({})).await;
    assert!(about["counts"]["towns"].as_u64().unwrap() > 10 && about["largest_states"][0]["name"].is_string(), "{about}");

    // The largest port, all about it, and what is at its place.
    let (_, found, _) = ask(&c, "find", json!({ "kind": "town", "port": "sea", "limit": 1 })).await;
    let port = found["things"][0].clone();
    let id = port["id"].as_str().unwrap();
    let (_, all, _) = ask(&c, "describe", json!({ "ids": [id, "town:nonsense"] })).await;
    assert_eq!(all[0]["name"], port["name"]);
    let state = all[0]["state"].as_str().unwrap();
    assert!(all[0]["names"][state].is_string() && all[1]["error"].is_string(), "{all}");
    let (_, here, _) = ask(&c, "at", json!({ "places": [{ "id": id }, { "id": id, "km": 300.0, "towards": 90.0 }, { "lat": 95.0, "lon": 0.0 }] })).await;
    assert_eq!((&here[0]["nearest_towns"][0]["id"], &here[0]["nearest_towns"][0]["distance_km"]), (&port["id"], &json!(0.0)));
    assert!(here[1]["error"].is_null() && here[2]["error"].is_string());

    // The middle of a picture around it is that place again.
    let (_, seen, size) = ask(&c, "look", json!({ "at": { "id": id }, "width_km": 800.0, "height_km": 400.0 })).await;
    assert_eq!((size, seen["picture"].clone()), (Some([1024, 512]), json!(1)));
    let (_, near, _) = ask(&c, "find", json!({ "kind": "town", "near": { "picture": 1, "x": 512.0, "y": 256.0 }, "limit": 1 })).await;
    assert_eq!(near["things"][0]["id"], port["id"]);
    for layer in ["states", "rain"] {
        let (wrong, _, size) = ask(&c, "look", json!({ "layer": layer })).await;
        assert!(!wrong && size == Some([1536, 768]));
    }

    // Distances go to the nearest point: a sea port is at its sea and at home in its state.
    for (kind, most) in [("state", 0.0), ("sea", 200.0)] {
        let (_, near, _) = ask(&c, "find", json!({ "kind": kind, "near": { "id": id }, "limit": 1 })).await;
        assert!(near["things"][0]["distance_km"].as_f64().unwrap() <= most, "{near}");
    }
    let (_, here, _) = ask(&c, "at", json!({ "places": [{ "id": id }] })).await;
    assert!(here[0]["nearest_named_sea"].is_object() && here[0]["coast"]["about_km"].as_f64().unwrap() <= 250.0, "{here}");

    // Refusals say what is wrong.
    for (tool, args, says) in [
        ("look", json!({ "layer": "smell" }), "satellite"),
        ("look", json!({ "at": { "picture": 9, "x": 1.0, "y": 1.0 } }), "no picture 9"),
        ("look", json!({ "at": { "picture": 1, "x": 5000.0, "y": 1.0 } }), "1024"),
        ("look", json!({ "at": { "lat": 1.0, "lon": 1.0 }, "width_km": -5.0 }), ""),
        ("look", json!({ "at": { "lat": 1.0, "lon": 1.0 }, "width_km": 100.0, "height_km": 0.0001 }), ""),
        ("find", json!({ "kind": "dragon" }), "mountains"),
        ("find", json!({ "within_km": 10.0 }), "near"),
        ("find", json!({ "port": "harbour" }), "river"),
        ("find", json!({ "kind": "river", "min_population": 5 }), "min_population"),
        ("find", json!({ "name": "!!" }), "letters"),
        ("at", json!({ "places": [] }), "1 to 20"),
        ("find", json!({ "near": { "lat": 1.0 } }), "lon"),
        ("find", json!({ "near": { "name": "Nowhere at all" } }), "Nowhere at all"),
    ] {
        let (wrong, said, _) = ask(&c, tool, args.clone()).await;
        assert!(wrong && said.as_str().unwrap().contains(says), "{args}: {said}");
    }
}

#[tokio::test]
async fn a_world_that_is_saved_again_is_read_again() {
    let path = std::env::temp_dir().join(format!("rg-mcp-{}.rgworld", std::process::id()));
    let save = |w: &World| {
        let mut bytes = Vec::new();
        rg_pipeline::file::to_file(w).write_to(&mut bytes).unwrap();
        std::fs::write(&path, bytes).unwrap();
    };
    let mut w = world();
    save(&w);
    let c = client_of(w.clone(), path.clone()).await;
    assert!(ask(&c, "world", json!({})).await.1["counts"].is_object());
    w.alive = None;
    save(&w);
    // The last text says that it is new; the one before has the answer.
    let (_, said, _) = ask(&c, "world", json!({})).await;
    assert!(said.as_str().unwrap().contains("saved this world again"), "{said}");
    assert!(ask(&c, "world", json!({})).await.1["people"].as_str().unwrap().contains("nobody"));
    std::fs::remove_file(&path).unwrap();
}

#[tokio::test]
async fn an_empty_world_can_be_looked_at() {
    let mut w = world();
    w.alive = None;
    let c = client(w).await;
    let (_, about, _) = ask(&c, "world", json!({})).await;
    assert!(about["people"].as_str().unwrap().contains("nobody"));
    let (wrong, _, size) = ask(&c, "look", json!({ "at": { "lat": 80.0, "lon": 170.0 } })).await;
    assert!(!wrong && size == Some([1024, 1024]));
    let (_, here, _) = ask(&c, "at", json!({ "places": [{ "lat": 10.0, "lon": 20.0 }] })).await;
    assert!(here[0]["climate"]["koppen"].is_string() && here[0]["state"].is_null());
    assert!(ask(&c, "find", json!({})).await.0 && ask(&c, "look", json!({ "layer": "states" })).await.0);
}
