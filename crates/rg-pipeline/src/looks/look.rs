//! What a map looks like, as plain data: colours, lines, symbols, lettering, paper. An author can
//! change any of it and keep the result.

use super::fonts::{ALEGREYA_SANS, ALMENDRA, FELL, FELL_SC, Font};
use super::stamps::{Own, Stamp};
use super::symbols::Kind;
use serde::{Deserialize, Serialize};

/// sRGB.
pub type Rgb = [u8; 3];

/// A line. Widths are in points (1/72 inch) on the page.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Line {
    pub color: Rgb,
    pub width: f64,
    /// Lengths of dash, gap, dash, gap…; empty: a full line.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub dash: Vec<f64>,
}

impl Line {
    pub fn new(color: Rgb, width: f64) -> Self {
        Self { color, width, dash: Vec::new() }
    }

    pub(super) fn dash(self, dash: &[f64]) -> Self {
        Self { dash: dash.to_vec(), ..self }
    }
}

/// How one kind of name is written.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Lettering {
    pub font: Font,
    pub color: Rgb,
    /// In capitals.
    #[serde(default)]
    pub capitals: bool,
    /// Times the size that fits the thing.
    pub size: f64,
    /// Room between letters, in parts of the size.
    #[serde(default)]
    pub spacing: f64,
}

impl Lettering {
    pub(super) fn new(font: Font, color: Rgb) -> Self {
        Self { font, color, capitals: false, size: 1.0, spacing: 0.0 }
    }

    pub(super) fn capitals(self, spacing: f64) -> Self {
        Self { capitals: true, spacing, ..self }
    }

    pub(super) fn size(self, size: f64) -> Self {
        Self { size, ..self }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Letterings {
    pub title: Lettering,
    pub state: Lettering,
    pub province: Lettering,
    pub sea: Lettering,
    /// Lakes, rivers and fjords.
    pub water: Lettering,
    pub mountains: Lettering,
    pub town: Lettering,
    /// The seat of a state.
    pub seat: Lettering,
    pub landmark: Lettering,
    /// Scale, legend, degrees.
    pub small: Lettering,
}

impl Letterings {
    pub(super) fn all(&mut self) -> [&mut Lettering; 10] {
        [&mut self.title, &mut self.state, &mut self.province, &mut self.sea, &mut self.water, &mut self.mountains, &mut self.town, &mut self.seat, &mut self.landmark, &mut self.small]
    }
}

fn yes() -> bool {
    true
}

fn one() -> f64 {
    1.0
}

/// Drawn mountains, hills, trees and houses.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SymbolStyle {
    pub ink: Rgb,
    /// Width of the pen, points.
    pub pen: f64,
    /// 1 = a high mountain is about 9 mm wide on A3.
    pub size: f64,
    pub mountain: Rgb,
    pub mountain_shade: Rgb,
    pub hill: Rgb,
    pub hill_shade: Rgb,
    pub tree: Rgb,
    pub tree_shade: Rgb,
    pub tree_ink: Rgb,
    pub roof: Rgb,
    pub wall: Rgb,
    /// How much of the woods is drawn: 1 = everywhere they grow, 0 = no plants at all.
    pub woods: f64,
    /// Mountains and hills are drawn.
    #[serde(default = "yes")]
    pub heights: bool,
    /// The author's own drawings, in place of ours.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub own: Vec<Own>,
}

impl SymbolStyle {
    /// The author's own drawings of this kind; none: ours are drawn.
    pub fn stamps(&self, kind: Kind) -> &[Stamp] {
        self.own.iter().find(|o| o.kind == kind).map_or(&[], |o| &o.stamps)
    }

    pub fn stamps_mut(&mut self, kind: Kind) -> &mut Vec<Stamp> {
        let k = self.own.iter().position(|o| o.kind == kind).unwrap_or_else(|| {
            self.own.push(Own { kind, stamps: Vec::new() });
            self.own.len() - 1
        });
        &mut self.own[k].stamps
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Towns {
    /// Circles and squares.
    Marks,
    /// Houses and towers.
    Drawn,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum FrameStyle {
    /// A thin and a thick line.
    Lines,
    /// Black and white pieces between the degrees, as in an atlas.
    Degrees,
    /// Lines with ornaments in the corners.
    Ornate,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Compass {
    /// An arrow.
    Plain,
    /// A star with 16 points.
    Rose,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Look {
    pub name: String,
    pub paper: Rgb,
    /// Spots, fibres and darker edges, 0 = clean.
    #[serde(default)]
    pub age: f64,
    /// Colour of the land where there are no `heights`.
    pub land: Rgb,
    /// Colours by height, m, from low to high: each holds from its height upward.
    #[serde(default)]
    pub heights: Vec<(f64, Rgb)>,
    /// Light and shadow on the ground, 0..1.
    #[serde(default)]
    pub shading: f64,
    pub sea: Rgb,
    /// Colours by depth, m (below 0), from shallow to deep.
    #[serde(default)]
    pub depths: Vec<(f64, Rgb)>,
    pub coast: Line,
    /// Lines in the water along the coast, and how far the first one is from it, points.
    #[serde(default)]
    pub ripples: usize,
    #[serde(default)]
    pub ripple_step: f64,
    #[serde(default)]
    pub ripple: Rgb,
    /// A soft band of this colour in the sea along the coast, and how strong it is.
    #[serde(default)]
    pub shore: Option<(Rgb, f64)>,
    pub river: Line,
    pub lake: Rgb,
    pub lake_shore: Line,
    /// Colour over the whole of a state, 0..1.
    #[serde(default)]
    pub state_fill: f64,
    /// A band of the state's colour along the inside of its border, 0..1, and how wide, points.
    #[serde(default)]
    pub state_edge: f64,
    #[serde(default)]
    pub state_edge_width: f64,
    pub state_border: Line,
    pub province_border: Line,
    pub road: Line,
    pub small_road: Line,
    pub sea_route: Line,
    /// Latitudes and longitudes across the map.
    pub degrees: Option<Line>,
    /// None: no drawn mountains and trees.
    #[serde(default)]
    pub symbols: Option<SymbolStyle>,
    pub towns: Towns,
    pub town_ink: Rgb,
    pub letters: Letterings,
    /// All names on the map (not the title and the legend) this many times as large.
    #[serde(default = "one")]
    pub names_size: f64,
    /// The edge around names that keeps them readable, and how wide, points.
    pub halo: (Rgb, f64),
    pub frame: FrameStyle,
    pub frame_ink: Rgb,
    pub compass: Compass,
}

impl Look {
    /// Those that come with the program.
    pub fn built_in() -> Vec<Look> {
        vec![Self::parchment(), Self::atlas(), Self::ink(), Self::storybook(), Self::watercolor(), Self::sea_chart(), Self::midnight()]
    }

    /// A good school atlas: heights as colours, soft light, clear lettering.
    pub fn atlas() -> Self {
        let sans = || Font::new(ALEGREYA_SANS);
        let ink = [44, 42, 40];
        let blue = [38, 98, 146];
        Self {
            name: "Atlas".into(),
            paper: [253, 252, 248],
            age: 0.0,
            land: [196, 214, 164],
            heights: vec![
                (0.0, [176, 206, 150]),
                (100.0, [200, 219, 163]),
                (200.0, [226, 230, 178]),
                (500.0, [243, 231, 184]),
                (1000.0, [234, 206, 152]),
                (1500.0, [220, 178, 122]),
                (2000.0, [202, 151, 100]),
                (3000.0, [180, 128, 88]),
                (4000.0, [168, 128, 106]),
                (5000.0, [222, 214, 208]),
            ],
            shading: 0.75,
            sea: [214, 234, 243],
            depths: vec![(0.0, [214, 234, 243]), (-200.0, [190, 220, 236]), (-1000.0, [168, 206, 228]), (-3000.0, [148, 191, 219]), (-5000.0, [130, 176, 209])],
            coast: Line::new([58, 116, 158], 0.55),
            ripples: 0,
            ripple_step: 0.0,
            ripple: blue,
            shore: None,
            river: Line::new([54, 122, 174], 0.5),
            lake: [178, 214, 234],
            lake_shore: Line::new([54, 122, 174], 0.4),
            state_fill: 0.0,
            state_edge: 0.42,
            state_edge_width: 5.0,
            state_border: Line::new([150, 40, 74], 1.1).dash(&[6.0, 2.0, 1.2, 2.0]),
            province_border: Line::new([128, 84, 96], 0.45).dash(&[2.4, 1.6]),
            road: Line::new([196, 70, 48], 0.8),
            small_road: Line::new([176, 104, 76], 0.4),
            sea_route: Line::new([86, 138, 176], 0.4).dash(&[3.0, 2.0]),
            degrees: Some(Line::new([90, 130, 156], 0.25)),
            symbols: None,
            towns: Towns::Marks,
            town_ink: ink,
            letters: Letterings {
                title: Lettering::new(sans().weight(700), ink).size(0.9),
                state: Lettering::new(sans().weight(500), [92, 44, 62]).capitals(0.22),
                province: Lettering::new(sans(), [120, 90, 98]).capitals(0.12),
                sea: Lettering::new(sans().italic(), blue).capitals(0.2),
                water: Lettering::new(sans().italic(), blue),
                mountains: Lettering::new(sans().italic(), [96, 58, 30]).capitals(0.16),
                town: Lettering::new(sans(), ink),
                seat: Lettering::new(sans().weight(700), ink),
                landmark: Lettering::new(sans().italic(), [84, 70, 60]),
                small: Lettering::new(sans(), ink),
            },
            names_size: 1.0,
            halo: ([255, 255, 255], 1.4),
            frame: FrameStyle::Degrees,
            frame_ink: ink,
            compass: Compass::Plain,
        }
    }

    /// Drawn by hand on old paper.
    pub fn parchment() -> Self {
        let fell = || Font::new(FELL);
        let ink = [64, 40, 24];
        let sea_ink = [58, 82, 86];
        Self {
            name: "Parchment".into(),
            paper: [236, 219, 180],
            age: 0.7,
            land: [240, 226, 190],
            heights: Vec::new(),
            shading: 0.0,
            sea: [212, 205, 172],
            depths: Vec::new(),
            coast: Line::new([62, 38, 22], 1.0),
            ripples: 4,
            ripple_step: 2.2,
            ripple: [84, 90, 80],
            shore: Some(([112, 138, 130], 0.55)),
            river: Line::new([70, 96, 100], 0.6),
            lake: [198, 200, 172],
            lake_shore: Line::new([62, 58, 44], 0.6),
            state_fill: 0.10,
            state_edge: 0.5,
            state_edge_width: 7.0,
            state_border: Line::new([140, 44, 30], 0.9).dash(&[4.5, 2.4]),
            province_border: Line::new([140, 84, 60], 0.5).dash(&[0.6, 2.0]),
            road: Line::new([128, 74, 42], 0.75).dash(&[2.6, 1.5]),
            small_road: Line::new([140, 92, 58], 0.45).dash(&[1.3, 1.3]),
            sea_route: Line::new([92, 88, 70], 0.45).dash(&[2.5, 2.5]),
            degrees: None,
            symbols: Some(SymbolStyle {
                ink: [70, 43, 25],
                pen: 0.62,
                size: 1.0,
                mountain: [232, 210, 166],
                mountain_shade: [190, 152, 106],
                hill: [238, 222, 182],
                hill_shade: [214, 188, 142],
                tree: [184, 184, 126],
                tree_shade: [142, 146, 92],
                tree_ink: [68, 66, 36],
                roof: [168, 74, 48],
                wall: [246, 236, 206],
                woods: 0.75,
                heights: true,
                own: Vec::new(),
            }),
            towns: Towns::Drawn,
            town_ink: ink,
            letters: Letterings {
                title: Lettering::new(Font::new(FELL_SC), ink).size(1.1),
                state: Lettering::new(fell(), [112, 34, 24]).capitals(0.3),
                province: Lettering::new(fell().italic(), [126, 74, 52]).size(1.1),
                sea: Lettering::new(fell().italic(), sea_ink).size(1.15).capitals(0.0),
                water: Lettering::new(fell().italic(), sea_ink).size(1.08),
                mountains: Lettering::new(Font::new(FELL_SC), ink).size(1.05).capitals(0.0),
                town: Lettering::new(fell(), ink).size(1.08),
                seat: Lettering::new(Font::new(FELL_SC), ink).size(1.1),
                landmark: Lettering::new(fell().italic(), [104, 60, 40]),
                small: Lettering::new(fell(), ink),
            },
            names_size: 1.0,
            halo: ([240, 226, 190], 1.7),
            frame: FrameStyle::Ornate,
            frame_ink: ink,
            compass: Compass::Rose,
        }
    }

    /// Black on white, to print and colour by hand.
    pub fn ink() -> Self {
        let hand = || Font::new(ALMENDRA);
        let black = [18, 18, 20];
        let white = [255, 255, 255];
        Self {
            name: "Ink".into(),
            paper: white,
            age: 0.0,
            land: white,
            heights: Vec::new(),
            shading: 0.0,
            sea: white,
            depths: Vec::new(),
            coast: Line::new(black, 1.15),
            ripples: 6,
            ripple_step: 1.5,
            ripple: black,
            shore: None,
            river: Line::new(black, 0.5),
            lake: white,
            lake_shore: Line::new(black, 0.7),
            state_fill: 0.0,
            state_edge: 0.0,
            state_edge_width: 0.0,
            state_border: Line::new(black, 1.0).dash(&[5.0, 2.2, 0.01, 2.2]),
            province_border: Line::new(black, 0.55).dash(&[0.01, 2.0]),
            road: Line::new(black, 0.6).dash(&[2.2, 1.4]),
            small_road: Line::new(black, 0.4).dash(&[1.1, 1.3]),
            sea_route: Line::new(black, 0.35).dash(&[2.5, 3.0]),
            degrees: None,
            symbols: Some(SymbolStyle {
                ink: black,
                pen: 0.62,
                size: 1.0,
                mountain: white,
                mountain_shade: white,
                hill: white,
                hill_shade: white,
                tree: white,
                tree_shade: white,
                tree_ink: black,
                roof: white,
                wall: white,
                woods: 0.6,
                heights: true,
                own: Vec::new(),
            }),
            towns: Towns::Drawn,
            town_ink: black,
            letters: Letterings {
                title: Lettering::new(hand(), black).size(1.15),
                state: Lettering::new(hand(), black).capitals(0.3),
                province: Lettering::new(hand(), black).size(0.95),
                sea: Lettering::new(hand(), black).size(1.1),
                water: Lettering::new(hand(), black),
                mountains: Lettering::new(hand(), black).capitals(0.1),
                town: Lettering::new(hand(), black),
                seat: Lettering::new(hand(), black).capitals(0.04),
                landmark: Lettering::new(hand(), black).size(0.95),
                small: Lettering::new(hand(), black),
            },
            names_size: 1.0,
            halo: (white, 1.8),
            frame: FrameStyle::Lines,
            frame_ink: black,
            compass: Compass::Rose,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn looks_are_plain_data() {
        for look in Look::built_in() {
            let text = serde_json::to_string(&look).unwrap();
            assert_eq!(serde_json::from_str::<Look>(&text).unwrap(), look);
        }
    }
}
