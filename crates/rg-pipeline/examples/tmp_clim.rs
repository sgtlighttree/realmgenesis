#[path = "common/mod.rs"]
mod common;
use std::io::Write;
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let w = common::world(a[0].parse().unwrap());
    let dump = |e: &str, v: Vec<f32>| std::fs::File::create(format!("{}{e}", a[1])).unwrap().write_all(bytemuck_like(&v).as_slice()).unwrap();
    let c = &w.climate;
    dump(".h", w.climate_heights.data.clone());
    dump(".p", (0..12).flat_map(|m| c.precip_mm.iter().map(move |p| p[m])).collect());
    dump(".t", (0..12).flat_map(|m| c.temp_c.iter().map(move |p| p[m])).collect());
    dump(".u", (0..12).flat_map(|m| c.wind_u.iter().map(move |p| p[m])).collect());
    dump(".v", (0..12).flat_map(|m| c.wind_v.iter().map(move |p| p[m])).collect());
}
fn bytemuck_like(v: &[f32]) -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() }
