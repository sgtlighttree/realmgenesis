//! Climate layers with their legends, winds and currents as lines, and climate by hand
//! (`docs/design/layers-and-climate-by-hand.md`):
//!
//! `cargo run -p rg-pipeline --release --example climate -- <seed | world.rgworld> <folder> layers [wide]`
//! `... over`: layers over other layers.
//! `... -- <seed> <folder> hand <strokes.json> [lat lon km]`: a world before and after strokes
//! (`ClimateEdits` as JSON), how long it takes, and what came out.
#[path = "common/mod.rs"]
mod common;

use rg_pipeline::climate_by_hand::{apply, came_out, preview, ClimateEdits, Here};
use rg_pipeline::layers::Over;
use rg_pipeline::legend::{legend, Legend};
use rg_pipeline::picture::{ground, ground_with, View};
use rg_pipeline::vector::{self, svg_out, MapLayer, RegionalMap};
use rg_pipeline::{flow_lines, looks, Layer, When, World};
use std::fmt::Write;
use std::time::Instant;

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [seed, folder, what, rest @ ..] = a.as_slice() else {
        return Err("usage: climate <seed> <folder> layers [wide] | over [wide] | hand <strokes.json> [lat lon km]".into());
    };
    let world = match seed.parse() {
        Ok(seed) => common::world(seed),
        Err(_) => {
            let bytes = std::fs::read(seed).map_err(|e| format!("{seed}: {e}"))?;
            rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).map_err(|e| e.to_string())?)?
        }
    };
    std::fs::create_dir_all(folder).map_err(|e| e.to_string())?;
    match what.as_str() {
        "layers" => layers(&world, folder, rest.first().and_then(|s| s.parse().ok()).unwrap_or(1400)),
        "over" => over(&world, folder, rest.first().and_then(|s| s.parse().ok()).unwrap_or(1400)),
        "hand" => hand(world, folder, rest),
        _ => Err(format!("{what}: layers, over or hand")),
    }
}

fn layers(world: &World, folder: &str, wide: u32) -> Result<(), String> {
    let view = View { map: None, world: Default::default(), long_side: wide };
    let (jan, jul) = (When::Month(0), When::Month(6));
    let all = [
        Layer::Temperature(When::Year), Layer::Temperature(jan), Layer::Rain(When::Year), Layer::Rain(jan), Layer::Rain(jul),
        Layer::Snow(When::Year), Layer::Snow(jan), Layer::Snow(jul), Layer::Wind(When::Year), Layer::Wind(jan), Layer::Wind(jul),
        Layer::Currents, Layer::GrowingSeason, Layer::PlantGrowth, Layer::Dryness, Layer::Plain,
    ];
    for layer in all {
        let clock = Instant::now();
        let rgb = ground(world, &view, layer)?;
        let painted = clock.elapsed();
        let clock = Instant::now();
        let lines = match layer {
            Layer::Wind(when) => vec![flow_lines::wind_layer(&flow_lines::winds(world, when, 450.0))],
            Layer::Currents => flow_lines::current_layers(&flow_lines::currents(world, 350.0)),
            _ => Vec::new(),
        };
        println!("{:32} painted in {:.2} s, {} lines in {:.2} s", layer.label(), painted.as_secs_f64(), lines.iter().map(|l| l.features.len()).sum::<usize>(), clock.elapsed().as_secs_f64());
        let name: String = layer.label().to_lowercase().replace(" · ", "-").replace(' ', "-");
        save(&format!("{folder}/{name}.png"), &view, rgb, &lines, layer)?;
        if !lines.is_empty() {
            std::fs::write(format!("{folder}/{name}.svg"), svg_out::svg(&lines, &vector::world_sheet_in(view.world), layer.label())).map_err(|e| e.to_string())?;
        }
    }
    Ok(())
}

fn over(world: &World, folder: &str, wide: u32) -> Result<(), String> {
    let view = View { map: None, world: Default::default(), long_side: wide };
    let year = When::Year;
    let one = |layer, strength, water| vec![Over { layer, strength, water }];
    let all = [
        ("satellite-rain", Layer::Satellite, one(Layer::Rain(year), 0.5, false)),
        ("satellite-temperature-water", Layer::Satellite, one(Layer::Temperature(year), 0.5, true)),
        ("plain-koppen", Layer::Plain, one(Layer::Koppen, 0.6, false)),
        ("elevation-snow-dryness", Layer::Elevation, [one(Layer::Snow(year), 0.5, false), one(Layer::Dryness, 0.4, false)].concat()),
    ];
    for (name, base, over) in all {
        let clock = Instant::now();
        let rgb = ground_with(world, &view, base, &over)?;
        println!("{name}: {:.2} s", clock.elapsed().as_secs_f64());
        save(&format!("{folder}/over-{name}.png"), &view, rgb, &[], over[0].layer)?;
    }
    Ok(())
}

/// The ground, lines on it, and the legend below.
fn save(path: &str, view: &View, mut rgb: Vec<u8>, lines: &[MapLayer], layer: Layer) -> Result<(), String> {
    let [w, h] = view.size().map(|v| v as usize);
    if !lines.is_empty() {
        let sheet = svg_out::Sheet { ocean: None, long_side: w as f64, line: 1.0, ..vector::world_sheet_in(view.world) };
        for (g, l) in rgb.iter_mut().zip(&drawn(&svg_out::svg(lines, &sheet, ""), w as u32)?) {
            *g = (*g as u32 * *l as u32 / 255) as u8;
        }
    }
    let items: Vec<([u8; 3], String)> = match legend(layer) {
        Legend::Ramp { unit, ticks, colour_at, .. } => ticks.iter().map(|&t| (colour_at(t), format!("{t} {unit}"))).collect(),
        Legend::Swatches { items, .. } => items,
        Legend::Caption(words) => vec![([255; 3], words.into())],
    };
    let mut text = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"90\" viewBox=\"0 0 {w} 90\"><rect width=\"{w}\" height=\"90\" fill=\"#fff\"/><g font-family=\"Alegreya Sans\" font-size=\"15\" fill=\"#222\"><text x=\"10\" y=\"20\" font-weight=\"bold\">{}</text>", layer.label());
    let each = (w - 20) / items.len().div_ceil(2).max(1);
    for (k, (c, name)) in items.iter().enumerate() {
        let (x, y) = (10 + k / 2 * each, 32 + k % 2 * 26);
        write!(text, "<rect x=\"{x}\" y=\"{y}\" width=\"24\" height=\"18\" fill=\"rgb({},{},{})\" stroke=\"#888\" stroke-width=\"0.5\"/><text x=\"{}\" y=\"{}\">{name}</text>", c[0], c[1], c[2], x + 30, y + 14).unwrap();
    }
    text.push_str("</g></svg>");
    rgb.extend(drawn(&text, w as u32)?);
    write(path, w, h + 90, &rgb)
}

fn drawn(svg: &str, long: u32) -> Result<Vec<u8>, String> {
    let mut bytes = Vec::new();
    looks::png(svg, long, &mut bytes)?;
    let mut reader = png::Decoder::new(std::io::Cursor::new(bytes)).read_info().map_err(|e| e.to_string())?;
    let mut rgb = vec![0; reader.output_buffer_size().ok_or("too large")?];
    reader.next_frame(&mut rgb).map_err(|e| e.to_string())?;
    Ok(rgb)
}

fn write(path: &str, w: usize, h: usize, rgb: &[u8]) -> Result<(), String> {
    let mut out = png::Encoder::new(std::fs::File::create(path).map_err(|e| e.to_string())?, w as u32, h as u32);
    out.set_color(png::ColorType::Rgb);
    out.write_header().and_then(|mut w| w.write_image_data(rgb)).map_err(|e| e.to_string())
}

fn hand(mut world: World, folder: &str, rest: &[String]) -> Result<(), String> {
    let text = std::fs::read_to_string(rest.first().ok_or("which strokes?")?).map_err(|e| e.to_string())?;
    let edits: ClimateEdits = serde_json::from_str(&text).map_err(|e| e.to_string())?;
    for e in &edits.edits {
        e.check()?;
    }
    let place: Vec<f64> = rest[1..].iter().filter_map(|s| s.parse().ok()).collect();
    let map = if let [lat, lon, km] = place[..] { Some(RegionalMap { centre_deg: [lat, lon], size_km: [km, km] }) } else { None };
    let view = View { map, world: Default::default(), long_side: if map.is_some() { 700 } else { 1400 } };
    let planet = world.params.planet;
    let shown = [Layer::Satellite, Layer::Koppen, Layer::Temperature(When::Year), Layer::Rain(When::Year)];
    let paint = |w: &World| shown.iter().map(|&l| ground(w, &view, l)).collect::<Result<Vec<_>, _>>();

    let before = paint(&world)?;
    let clock = Instant::now();
    let p = preview(&world, &edits);
    println!("preview: {:.1} ms, {} cells", clock.elapsed().as_secs_f64() * 1000.0, p.touched.len());
    let clock = Instant::now();
    let ran = apply(&mut world, &planet, &edits);
    println!("applied in {:.1} ms{}", clock.elapsed().as_secs_f64() * 1000.0, if ran { ", the model ran" } else { "" });
    let clock = Instant::now();
    let out = came_out(&world);
    println!("told in {:.1} ms", clock.elapsed().as_secs_f64() * 1000.0);
    let say = |h: &Here| format!("{:.1} -> {:.1} °C, {:.0} -> {:.0} mm, {} -> {}, {:.0}% in another zone", h.temp_c[0], h.temp_c[1], h.rain_mm[0], h.rain_mm[1], zone(h.zone[0]), zone(h.zone[1]), 100.0 * h.rezoned);
    for o in &out {
        for (where_, here) in [("land", &o.land), ("sea", &o.sea)] {
            println!("stroke {} {where_}: {}", o.id, here.as_ref().map_or("none".into(), say));
        }
    }
    let after = paint(&world)?;
    let [w, h] = view.size().map(|v| v as usize);
    for ((layer, a), b) in shown.iter().zip(before).zip(after) {
        // Side by side, or a world map above the other.
        let rgb: Vec<u8> = if w == h { a.chunks(3 * w).zip(b.chunks(3 * w)).flat_map(|(a, b)| [a, b].concat()).collect() } else { [a, b].concat() };
        let name = layer.label().to_lowercase().replace(" · ", "-").replace(' ', "-").replace('ö', "o");
        let (w, h) = if w == h { (2 * w, h) } else { (w, 2 * h) };
        write(&format!("{folder}/hand-{name}.png"), w, h, &rgb)?;
    }
    Ok(())
}

fn zone(k: Option<rg_climate::Koppen>) -> &'static str {
    k.map_or("sea", |k| k.code())
}
