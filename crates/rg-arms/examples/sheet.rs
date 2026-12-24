//! A sheet to look at: every charge, then arms by lot.
//! `cargo run --release -p rg-arms --example sheet -- <out.png> [<first number>]`

use rg_arms::{Arms, Charge, Charges, Facts, Field, Shield, Tincture, blazon, design, raster};

fn main() {
    let mut args = std::env::args().skip(1);
    let out = args.next().expect("a file");
    let first: u64 = args.next().map_or(0, |n| n.parse().expect("a number"));
    let (cell, across) = (150usize, 13usize);
    let one = |charge| Arms { shield: Shield::Heater, field: Field::Plain(Tincture::Argent), band: None, charges: Some(Charges { charge, count: 1, tincture: Tincture::Gules }), chief: None, bordure: None };
    let mut all: Vec<Arms> = Charge::ALL.map(one).to_vec();
    for k in first..first + 65 {
        let symbols = (0..3).map(|j| Charge::ALL[((k * 7 + j * 11) % 39) as usize]).collect();
        let mut facts = Facts { shield: Shield::ALL[(k / 13) as usize % 5], symbols, river: k % 3 == 0, forest: k % 7 == 0, overlord: None };
        if k % 6 == 5 {
            facts.overlord = Some(design(&facts, k + 500));
        }
        let a = design(&facts, k);
        println!("{k}: {}", blazon(&a));
        all.push(a);
    }
    let high = cell * 6 / 5;
    let rows = all.len().div_ceil(across);
    let (w, h) = (cell * across, high * rows);
    let mut sheet = vec![120u8; w * h * 3];
    for (k, a) in all.iter().enumerate() {
        let (x0, y0) = (k % across * cell + 8, k / across * high + 6);
        let width = cell - 16;
        let (height, px) = raster(a, width);
        for y in 0..height {
            for x in 0..width {
                let p = &px[4 * (y * width + x)..][..4];
                for c in 0..3 {
                    let s = &mut sheet[3 * ((y0 + y) * w + x0 + x) + c];
                    *s = ((*s as u32 * (255 - p[3] as u32) + p[c] as u32 * p[3] as u32) / 255) as u8;
                }
            }
        }
    }
    let mut e = png::Encoder::new(std::fs::File::create(out).expect("can't write"), w as u32, h as u32);
    e.set_color(png::ColorType::Rgb);
    e.write_header().expect("png").write_image_data(&sheet).expect("png");
}
