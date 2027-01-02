//! What the colours of a display layer mean, as plain data (no drawing). The app turns this
//! into a legend panel. Colours come from the same functions the bake uses.

use crate::layers::{self, Layer, When};
use crate::palette::{self, Rgb};
use crate::rocks::Rock;
use rg_climate::Koppen;

#[derive(Clone, Debug)]
pub enum Legend {
    /// A continuous colour ramp, drawn as a vertical bar (`max` at the top).
    Ramp { title: &'static str, unit: &'static str, min: f32, max: f32, ticks: Vec<f32>, colour_at: fn(f32) -> Rgb },
    /// Discrete classes: a swatch and a label each.
    Swatches { title: &'static str, items: Vec<(Rgb, String)> },
    /// A layer without a meaningful scale.
    Caption(&'static str),
}

pub fn legend(layer: Layer) -> Legend {
    match layer {
        Layer::Elevation => Legend::Ramp {
            title: "Elevation",
            unit: "m",
            min: -9000.0,
            max: 5500.0,
            ticks: vec![-9000.0, -6000.0, -3000.0, 0.0, 1600.0, 2800.0, 4200.0, 5500.0],
            colour_at: palette::elevation,
        },
        Layer::Temperature(_) => Legend::Ramp {
            title: layer.label(),
            unit: "°C",
            min: -45.0,
            max: 40.0,
            ticks: vec![-40.0, -30.0, -20.0, -10.0, 0.0, 10.0, 20.0, 30.0, 40.0],
            colour_at: palette::temperature,
        },
        Layer::Rain(when) => stops(layer.label(), if when == When::Year { &palette::RAIN_YEAR } else { &palette::RAIN_MONTH }, "mm"),
        Layer::Wind(_) => stops(layer.label(), &palette::WIND, "m/s"),
        Layer::Currents => {
            let speed = palette::CURRENT.iter().map(|&(v, c)| (c, format!("{} cm/s", (v * 1000.0).round() / 10.0)));
            let lines = [(crate::flow_lines::WARM, "warm current"), (crate::flow_lines::COLD, "cold current"), (crate::flow_lines::NEITHER, "neither")];
            Legend::Swatches { title: "Ocean currents, mean of the upper 500 m", items: speed.chain(lines.map(|(c, name)| (c, name.to_string()))).collect() }
        }
        Layer::GrowingSeason => Legend::Swatches { title: layer.label(), items: palette::GROWING.iter().map(|&(v, c)| (c, format!("{v} days"))).collect() },
        Layer::PlantGrowth => Legend::Swatches {
            title: "Wild plants, dry weight grown in a year",
            items: palette::PLANTS.iter().map(|&(v, c)| (c, if v == 25.0 { "25 t/ha and more".into() } else { format!("{v} t/ha") })).collect(),
        },
        Layer::Snow(when) => {
            let year = when == When::Year;
            let land: &[_] = if year { &palette::SNOW_MONTHS } else { &palette::SNOW };
            let snow = land.iter().map(|&(v, c)| {
                (c, match (v, year) {
                    (0.0, _) => "no snow".to_string(),
                    (_, true) => format!("snow for {v} months"),
                    (_, false) => format!("snow, {v} mm of water"),
                })
            });
            let ice = [0.0f32, 0.25, 0.5, 1.0].map(|share| {
                (palette::ramp(&palette::SEA_ICE, share), match (share, year) {
                    (0.0, _) => "open sea".to_string(),
                    (_, true) => format!("sea ice for {} months", 12.0 * share),
                    (_, false) => format!("sea, {:.0}% ice", 100.0 * share),
                })
            });
            Legend::Swatches { title: layer.label(), items: snow.chain(ice).collect() }
        }
        Layer::Dryness => {
            // From the middle of each class.
            let class = |a: f32, name: &str| (palette::ramp(&palette::DRYNESS, a), name.to_string());
            Legend::Swatches {
                title: "Dryness: rain against what could evaporate",
                items: vec![
                    class(0.04, "Desert, hardly any rain · under 5%"),
                    class(0.12, "Desert · 5 to 20%"),
                    class(0.35, "Half desert, steppe · 20 to 50%"),
                    class(0.57, "Rather dry · 50 to 65%"),
                    class(1.0, "Enough rain · 100%"),
                    class(2.0, "Wet · 200% and more"),
                    (layers::PLAIN_SEA, "Sea".to_string()),
                ],
            }
        }
        Layer::Food => Legend::Swatches {
            title: "People that a square kilometer can feed, with this world's farming",
            items: palette::FOOD.iter().map(|&(v, c)| (c, if v == 150.0 { "150 and more".into() } else { format!("{v}") })).collect(),
        },
        Layer::Rocks => Legend::Swatches { title: "Rocks", items: Rock::ALL.map(|r| (r.colour(), r.label().to_string())).to_vec() },
        Layer::Plain => Legend::Caption("Land and water without colors, for other things on top."),
        Layer::Koppen => {
            let mut items: Vec<(Rgb, String)> =
                Koppen::ALL.iter().map(|k| (k.color(), format!("{} {}", k.code(), koppen_name(*k)))).collect();
            items.push((layers::KOPPEN_OCEAN, "Ocean".to_string()));
            items.push((layers::KOPPEN_SEA_ICE, "Sea ice".to_string()));
            Legend::Swatches { title: "Köppen climate", items }
        }
        Layer::Satellite => {
            let land = |k: Koppen, name: &str| (layers::satellite_base(k), name.to_string());
            let items = vec![
                land(Koppen::Af, "Rainforest"),
                land(Koppen::Aw, "Savanna"),
                land(Koppen::BWh, "Hot desert"),
                land(Koppen::BWk, "Cold desert"),
                land(Koppen::BSh, "Steppe"),
                land(Koppen::Csa, "Mediterranean scrub"),
                land(Koppen::Cfb, "Temperate forest"),
                land(Koppen::Dfb, "Cool forest"),
                land(Koppen::Dfc, "Boreal forest"),
                land(Koppen::ET, "Tundra"),
                land(Koppen::EF, "Ice cap"),
                ([234, 238, 244], "Snow".to_string()),
                ([120, 112, 106], "Bare rock".to_string()),
                (palette::sat_ocean(-40.0), "Shallow sea".to_string()),
                (palette::sat_ocean(-4000.0), "Deep sea".to_string()),
            ];
            Legend::Swatches { title: "Satellite", items }
        }
        Layer::Margins => Legend::Swatches {
            title: "Coast margins",
            items: vec![
                (layers::MARGIN_ACTIVE, "Active: trench, cordillera or island arc".to_string()),
                (layers::MARGIN_PASSIVE, "Passive: wide shelf, no trench".to_string()),
                ([150, 20, 20], "Convergent boundary".to_string()),
                ([30, 70, 170], "Divergent boundary (ridge, rift)".to_string()),
            ],
        },
        Layer::HeightBands => Legend::Ramp {
            title: "Height, repeating every 200 m",
            unit: "m",
            min: 0.0,
            max: 200.0,
            ticks: vec![0.0, 50.0, 100.0, 150.0, 200.0],
            colour_at: palette::height_band,
        },
        Layer::States => Legend::Swatches {
            title: "States",
            items: vec![(layers::NOBODYS_LAND, "nobody's land".into())],
        },
        Layer::Cultures => Legend::Swatches {
            title: "Cultures",
            items: vec![(layers::NOBODYS_LAND, "nobody lives here".into())],
        },
        Layer::Religions => Legend::Swatches {
            title: "Religions",
            items: vec![
                ([173, 94, 94], "strong colors: founded in a city".into()),
                ([158, 128, 128], "pale: the old ways of a people".into()),
                (layers::NOBODYS_LAND, "nobody lives here".into()),
            ],
        },
        Layer::Plates => {
            Legend::Caption("Each plate has its own color. Red: plates collide. Blue: they drift apart. Green: they slide past each other.")
        }
    }
}

/// A swatch for each stop of a scale that goes on over the sea. The stops are far from even, so a
/// bar would squeeze the low ones.
fn stops(title: &'static str, scale: &[(f32, Rgb)], unit: &str) -> Legend {
    let last = scale.len() - 1;
    let sea = (palette::at_sea(scale[last / 2].1), "paler over the sea".to_string());
    let items = scale.iter().enumerate().map(|(k, (v, c))| (*c, format!("{v} {unit}{}", if k == last { " and more" } else { "" })));
    Legend::Swatches { title, items: items.chain([sea]).collect() }
}

/// Short plain-English name for each Köppen class.
fn koppen_name(k: Koppen) -> &'static str {
    use Koppen::*;
    match k {
        Af => "tropical rainforest",
        Am => "tropical monsoon",
        Aw => "tropical savanna",
        BWh => "hot desert",
        BWk => "cold desert",
        BSh => "hot steppe",
        BSk => "cold steppe",
        Csa => "hot-summer Mediterranean",
        Csb => "warm-summer Mediterranean",
        Csc => "cold-summer Mediterranean",
        Cwa => "humid subtropical, dry winter",
        Cwb => "subtropical highland",
        Cwc => "cold subtropical highland",
        Cfa => "humid subtropical",
        Cfb => "oceanic",
        Cfc => "subpolar oceanic",
        Dsa => "hot dry-summer continental",
        Dsb => "warm dry-summer continental",
        Dsc => "dry-summer subarctic",
        Dsd => "extreme dry-summer subarctic",
        Dwa => "hot continental, dry winter",
        Dwb => "warm continental, dry winter",
        Dwc => "subarctic, dry winter",
        Dwd => "extreme subarctic, dry winter",
        Dfa => "hot-summer continental",
        Dfb => "warm-summer continental",
        Dfc => "subarctic",
        Dfd => "extreme subarctic",
        ET => "tundra",
        EF => "ice cap",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_layer_has_a_legend() {
        let months = Layer::ALL.into_iter().filter(|l| l.when().is_some()).map(|l| l.at(When::Month(6)));
        for l in Layer::ALL.into_iter().chain(months) {
            match legend(l) {
                Legend::Ramp { min, max, ticks, .. } => {
                    assert!(min < max);
                    assert!(ticks.iter().all(|t| (min..=max).contains(t)));
                }
                Legend::Swatches { items, .. } => assert!(!items.is_empty()),
                Legend::Caption(c) => assert!(!c.is_empty()),
            }
        }
    }
}
