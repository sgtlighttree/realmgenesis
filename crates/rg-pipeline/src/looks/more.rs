//! More looks that come with the program. Each begins as one of the first three and says what is
//! different.

use super::fonts::{ALEGREYA_SANS, ALMENDRA, FELL, FELL_SC, Font};
use super::look::{Compass, FrameStyle, Lettering, Letterings, Line, Look, SymbolStyle, Towns};

impl Look {
    /// The map in the front of a storybook: two inks, black and red, on cream paper.
    pub fn storybook() -> Self {
        let hand = || Font::new(ALMENDRA);
        let black = [34, 26, 24];
        let red = [168, 34, 26];
        let paper = [246, 238, 218];
        let ink = Self::ink();
        Self {
            name: "Storybook".into(),
            paper,
            age: 0.25,
            land: [249, 243, 226],
            sea: paper,
            coast: Line::new(black, 1.2),
            ripples: 5,
            ripple_step: 1.8,
            ripple: black,
            // Lighter than the coast: a large river is a broad line.
            river: Line::new([120, 106, 94], 0.5),
            lake: paper,
            lake_shore: Line::new(black, 0.7),
            state_edge: 0.0,
            state_border: Line::new(red, 1.15).dash(&[0.01, 2.6]),
            province_border: Line::new(red, 0.5).dash(&[0.01, 2.0]),
            road: Line::new(red, 0.65).dash(&[2.4, 1.6]),
            small_road: Line::new(red, 0.4).dash(&[1.2, 1.4]),
            sea_route: Line::new(red, 0.35).dash(&[2.5, 3.0]),
            symbols: Some(SymbolStyle {
                ink: black,
                pen: 0.7,
                size: 1.15,
                mountain: [249, 243, 226],
                mountain_shade: [226, 214, 188],
                hill: [249, 243, 226],
                hill_shade: [232, 222, 198],
                tree: [240, 232, 210],
                tree_shade: [214, 202, 176],
                tree_ink: black,
                roof: red,
                wall: [252, 248, 236],
                woods: 0.7,
                heights: true,
                own: Vec::new(),
            }),
            town_ink: black,
            letters: Letterings {
                title: Lettering::new(hand(), red).size(1.25),
                state: Lettering::new(hand(), red).capitals(0.3).size(1.1),
                province: Lettering::new(hand(), [140, 60, 46]),
                sea: Lettering::new(hand(), black).size(1.2),
                water: Lettering::new(hand(), black),
                mountains: Lettering::new(hand(), black).capitals(0.1),
                town: Lettering::new(hand(), black).size(1.05),
                seat: Lettering::new(hand(), red).size(1.1),
                landmark: Lettering::new(hand(), [92, 70, 60]),
                small: Lettering::new(hand(), black),
            },
            halo: ([248, 241, 222], 1.9),
            frame: FrameStyle::Ornate,
            frame_ink: black,
            ..ink
        }
    }

    /// Washes of colour on white paper, with thin brown lines.
    pub fn watercolor() -> Self {
        let fell = || Font::new(FELL);
        let brown = [84, 66, 54];
        let blue = [52, 104, 128];
        Self {
            name: "Watercolor".into(),
            paper: [251, 248, 240],
            age: 0.35,
            land: [214, 222, 176],
            heights: vec![
                (0.0, [206, 219, 170]),
                (150.0, [218, 225, 178]),
                (400.0, [231, 228, 184]),
                (800.0, [238, 220, 176]),
                (1400.0, [234, 204, 164]),
                (2200.0, [222, 188, 158]),
                (3200.0, [214, 190, 176]),
                (4500.0, [236, 230, 226]),
            ],
            shading: 0.25,
            sea: [196, 224, 226],
            depths: vec![(0.0, [196, 224, 226]), (-150.0, [176, 212, 220]), (-1500.0, [156, 199, 213]), (-4000.0, [140, 187, 206])],
            coast: Line::new([92, 84, 76], 0.7),
            ripples: 0,
            ripple_step: 0.0,
            ripple: blue,
            shore: Some(([92, 160, 178], 0.6)),
            river: Line::new([84, 146, 170], 0.75),
            lake: [172, 210, 220],
            lake_shore: Line::new([84, 132, 150], 0.5),
            state_fill: 0.0,
            state_edge: 0.45,
            state_edge_width: 8.0,
            state_border: Line::new([158, 74, 70], 0.8).dash(&[4.0, 2.2]),
            province_border: Line::new([160, 110, 100], 0.45).dash(&[0.6, 2.0]),
            road: Line::new([158, 104, 70], 0.7).dash(&[2.6, 1.5]),
            small_road: Line::new([168, 124, 92], 0.45).dash(&[1.3, 1.3]),
            sea_route: Line::new([92, 136, 150], 0.45).dash(&[2.5, 2.5]),
            degrees: None,
            symbols: Some(SymbolStyle {
                ink: brown,
                pen: 0.45,
                size: 0.95,
                mountain: [226, 208, 184],
                mountain_shade: [168, 146, 146],
                hill: [220, 218, 170],
                hill_shade: [180, 186, 134],
                tree: [150, 184, 122],
                tree_shade: [104, 148, 104],
                tree_ink: [78, 104, 74],
                roof: [196, 98, 76],
                wall: [250, 242, 228],
                woods: 0.7,
                heights: true,
                own: Vec::new(),
            }),
            towns: Towns::Drawn,
            town_ink: brown,
            letters: Letterings {
                title: Lettering::new(Font::new(FELL_SC), brown).size(1.1),
                state: Lettering::new(Font::new(FELL_SC), [142, 52, 54]).capitals(0.28),
                province: Lettering::new(fell().italic(), [140, 88, 80]).size(1.1),
                sea: Lettering::new(fell().italic(), blue).size(1.2),
                water: Lettering::new(fell().italic(), blue).size(1.08),
                mountains: Lettering::new(Font::new(FELL_SC), brown).size(1.05),
                town: Lettering::new(fell(), [54, 44, 38]).size(1.08),
                seat: Lettering::new(Font::new(FELL_SC), [54, 44, 38]).size(1.1),
                landmark: Lettering::new(fell().italic(), [118, 78, 62]),
                small: Lettering::new(fell(), brown),
            },
            names_size: 1.0,
            halo: ([246, 243, 226], 1.6),
            frame: FrameStyle::Lines,
            frame_ink: brown,
            compass: Compass::Rose,
        }
    }

    /// An engraved chart for sailors: buff land, white deep water, blue shallows.
    pub fn sea_chart() -> Self {
        let fell = || Font::new(FELL);
        let black = [40, 40, 44];
        let magenta = [160, 40, 106];
        let blue = [44, 88, 128];
        Self {
            name: "Sea Chart".into(),
            paper: [250, 247, 236],
            age: 0.3,
            land: [240, 222, 170],
            heights: vec![(0.0, [242, 225, 174]), (500.0, [237, 215, 160]), (1500.0, [230, 203, 146]), (3000.0, [222, 192, 136])],
            shading: 0.7,
            sea: [178, 212, 228],
            // Blue where a ship has to take care, as on real charts.
            depths: vec![(0.0, [178, 212, 228]), (-60.0, [204, 226, 234]), (-200.0, [230, 238, 236]), (-1000.0, [244, 245, 237]), (-4000.0, [250, 247, 236])],
            coast: Line::new(black, 0.9),
            ripples: 2,
            ripple_step: 1.5,
            ripple: [92, 128, 150],
            shore: None,
            river: Line::new([86, 108, 120], 0.5),
            lake: [204, 226, 234],
            lake_shore: Line::new(black, 0.45),
            state_fill: 0.0,
            state_edge: 0.0,
            state_edge_width: 0.0,
            state_border: Line::new(magenta, 0.9).dash(&[5.0, 2.0, 0.01, 2.0]),
            province_border: Line::new([170, 110, 130], 0.4).dash(&[2.0, 1.8]),
            road: Line::new([122, 92, 62], 0.55),
            small_road: Line::new([142, 114, 84], 0.35).dash(&[1.6, 1.2]),
            sea_route: Line::new([176, 92, 140], 0.6).dash(&[4.0, 2.4]),
            degrees: Some(Line::new([110, 118, 124], 0.3)),
            symbols: None,
            towns: Towns::Marks,
            town_ink: black,
            letters: Letterings {
                title: Lettering::new(Font::new(FELL_SC), black).size(1.05),
                state: Lettering::new(fell(), [112, 82, 50]).capitals(0.3),
                province: Lettering::new(fell().italic(), [134, 104, 74]).size(1.05),
                sea: Lettering::new(fell().italic(), blue).capitals(0.2).size(1.1),
                water: Lettering::new(fell().italic(), blue).size(1.08),
                mountains: Lettering::new(fell().italic(), [98, 78, 54]).size(1.05),
                town: Lettering::new(fell(), black).size(1.08),
                seat: Lettering::new(Font::new(FELL_SC), black).size(1.1),
                landmark: Lettering::new(fell().italic(), [90, 74, 60]),
                small: Lettering::new(Font::new(ALEGREYA_SANS), black),
            },
            names_size: 1.0,
            halo: ([250, 245, 228], 1.5),
            frame: FrameStyle::Degrees,
            frame_ink: black,
            compass: Compass::Rose,
        }
    }

    /// Gold ink on a midnight blue sheet.
    pub fn midnight() -> Self {
        let gold = [226, 192, 122];
        let pale = [242, 226, 188];
        let night = [16, 24, 46];
        let land = [31, 42, 72];
        let silver = [150, 178, 208];
        let fell = || Font::new(FELL);
        Self {
            name: "Midnight".into(),
            paper: night,
            age: 0.0,
            land,
            sea: night,
            coast: Line::new(gold, 0.95),
            ripples: 4,
            ripple_step: 2.0,
            ripple: [104, 104, 98],
            river: Line::new(silver, 0.55),
            lake: [22, 33, 60],
            lake_shore: Line::new(silver, 0.55),
            state_edge: 0.4,
            state_edge_width: 7.0,
            state_border: Line::new([232, 128, 96], 0.95).dash(&[4.5, 2.4]),
            province_border: Line::new([176, 124, 112], 0.5).dash(&[0.6, 2.0]),
            road: Line::new([204, 160, 104], 0.65).dash(&[2.4, 1.5]),
            small_road: Line::new([160, 130, 96], 0.42).dash(&[1.2, 1.3]),
            sea_route: Line::new([110, 130, 158], 0.45).dash(&[2.5, 2.8]),
            symbols: Some(SymbolStyle {
                ink: gold,
                pen: 0.55,
                size: 1.0,
                mountain: [46, 58, 90],
                mountain_shade: [22, 31, 56],
                hill: [38, 50, 82],
                hill_shade: [25, 35, 62],
                tree: [38, 64, 78],
                tree_shade: [24, 44, 60],
                tree_ink: [138, 158, 126],
                roof: [200, 106, 76],
                wall: [240, 220, 176],
                woods: 0.6,
                heights: true,
                own: Vec::new(),
            }),
            town_ink: pale,
            letters: Letterings {
                title: Lettering::new(Font::new(FELL_SC), gold).size(1.1),
                state: Lettering::new(fell(), gold).capitals(0.3),
                province: Lettering::new(fell().italic(), [206, 158, 134]).size(1.1),
                sea: Lettering::new(fell().italic(), silver).size(1.15),
                water: Lettering::new(fell().italic(), silver).size(1.08),
                mountains: Lettering::new(Font::new(FELL_SC), gold).size(1.05),
                town: Lettering::new(fell(), pale).size(1.08),
                seat: Lettering::new(Font::new(FELL_SC), pale).size(1.1),
                landmark: Lettering::new(fell().italic(), [204, 184, 150]),
                small: Lettering::new(fell(), pale),
            },
            halo: ([24, 33, 60], 1.7),
            frame: FrameStyle::Ornate,
            frame_ink: gold,
            ..Self::ink()
        }
    }
}
