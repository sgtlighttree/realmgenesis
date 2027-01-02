//! An author's own look: a copy of another one, changed part by part. A part is what people have a
//! word for ("Land", "Ink"); many colors of a [`Look`] can belong to one, and they move together.

use super::fonts::Font;
use super::look::{Lettering, Line, Look, Rgb, SymbolStyle, Towns};
use serde::{Deserialize, Serialize};

/// An own look, and what it was when it was made, to go back to.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OwnLook {
    pub look: Look,
    pub original: Look,
}

/// The longest name of a look.
pub const LONGEST_NAME: usize = 40;

impl OwnLook {
    /// A copy with a name of its own.
    pub fn copy_of(look: &Look, taken: &[&str]) -> Self {
        let look = Look { name: free_name(&format!("My {}", look.name.trim_start_matches("My ")), taken), ..look.clone() };
        Self { original: look.clone(), look }
    }

    pub fn to_text(&self) -> String {
        serde_json::to_string_pretty(self).expect("a look is plain data")
    }

    pub fn from_text(text: &str) -> Result<Self, String> {
        let mut own: Self = serde_json::from_str(text).map_err(|e| format!("this is not a look: {e}"))?;
        own.look.name = own.look.name.trim().chars().take(LONGEST_NAME).collect();
        if own.look.name.is_empty() {
            return Err("this look has no name".into());
        }
        if !own.look.is_sound() || !own.original.is_sound() {
            return Err("this look has numbers that can't be drawn".into());
        }
        Ok(own)
    }
}

/// `name`, or `name 2`, `name 3`… if somebody has it.
pub fn free_name(name: &str, taken: &[&str]) -> String {
    let name: String = name.trim().chars().take(LONGEST_NAME - 4).collect();
    let is_free = |n: &String| !taken.iter().any(|t| t.to_lowercase() == n.to_lowercase());
    std::iter::once(name.clone()).chain((2..).map(|k| format!("{name} {k}"))).find(is_free).expect("numbers don't run out")
}

/// What an author can give a color.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Part {
    Land,
    /// Only where heights have colors.
    HighLand,
    Sea,
    /// Only where depths have colors.
    DeepSea,
    Paper,
    /// Coast, symbols, frame and most letters: whatever has the color of the ink now.
    Ink,
    Rivers,
    Mountains,
    Woods,
    Roofs,
    Borders,
    Roads,
    StateNames,
    SeaNames,
}

impl Part {
    pub const ALL: [Part; 14] = [Part::Land, Part::HighLand, Part::Sea, Part::DeepSea, Part::Paper, Part::Ink, Part::Rivers, Part::Mountains, Part::Woods, Part::Roofs, Part::Borders, Part::Roads, Part::StateNames, Part::SeaNames];

    pub fn label(self) -> &'static str {
        match self {
            Part::Land => "Land",
            Part::HighLand => "High land",
            Part::Sea => "Sea",
            Part::DeepSea => "Deep sea",
            Part::Paper => "Paper",
            Part::Ink => "Ink",
            Part::Rivers => "Rivers",
            Part::Mountains => "Mountains",
            Part::Woods => "Woods",
            Part::Roofs => "Roofs",
            Part::Borders => "Borders",
            Part::Roads => "Roads",
            Part::StateNames => "Names of states",
            Part::SeaNames => "Names of seas",
        }
    }
}

/// Names that are written alike.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Letters {
    Title,
    States,
    Waters,
    Mountains,
    Towns,
    Legend,
}

impl Letters {
    pub const ALL: [Letters; 6] = [Letters::Title, Letters::States, Letters::Waters, Letters::Mountains, Letters::Towns, Letters::Legend];

    pub fn label(self) -> &'static str {
        match self {
            Letters::Title => "Title",
            Letters::States => "States",
            Letters::Waters => "Seas and rivers",
            Letters::Mountains => "Mountains",
            Letters::Towns => "Towns",
            Letters::Legend => "Legend",
        }
    }
}

/// How a line is drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stroke {
    Full,
    Dashes,
    Dots,
    DashDot,
}

impl Stroke {
    pub fn of(line: &Line) -> Self {
        match line.dash[..] {
            [] => Stroke::Full,
            [d, ..] if line.dash.len() == 2 => if d < 1.0 { Stroke::Dots } else { Stroke::Dashes },
            _ => Stroke::DashDot,
        }
    }

    pub fn put_on(self, line: &mut Line) {
        line.dash = match self {
            Stroke::Full => vec![],
            Stroke::Dashes => vec![4.5, 2.4],
            Stroke::Dots => vec![0.01, 2.2],
            Stroke::DashDot => vec![5.0, 2.2, 0.01, 2.2],
        };
    }
}

/// `c` moved as far as `from` is from `to`.
fn moved(c: Rgb, from: Rgb, to: Rgb) -> Rgb {
    std::array::from_fn(|k| (c[k] as i32 + to[k] as i32 - from[k] as i32).clamp(0, 255) as u8)
}

fn is_near(a: Rgb, b: Rgb) -> bool {
    (0..3).map(|k| (a[k] as i32 - b[k] as i32).pow(2)).sum::<i32>() < 40 * 40
}

/// Move the ends of a row of colors to `ends`, and those between by their share.
fn stretch(row: &mut [(f64, Rgb)], ends: [Rgb; 2]) {
    let Some(last) = row.len().checked_sub(1) else { return };
    let before = [row[0].1, row[last].1];
    for (k, (_, c)) in row.iter_mut().enumerate() {
        let t = k as f64 / last.max(1) as f64;
        *c = std::array::from_fn(|i| {
            let [low, high] = [0, 1].map(|e| ends[e][i] as f64 - before[e][i] as f64);
            (c[i] as f64 + low * (1.0 - t) + high * t).round().clamp(0.0, 255.0) as u8
        });
    }
}

impl Look {
    /// The color of a part. None: this look doesn't have it.
    pub fn color(&self, part: Part) -> Option<Rgb> {
        let high = self.high_land();
        Some(match part {
            Part::Land => self.heights.first().map_or(self.land, |h| h.1),
            Part::HighLand => self.heights.get(high).filter(|_| high > 0)?.1,
            Part::Sea => self.sea,
            Part::DeepSea => self.depths.last().filter(|_| self.depths.len() > 1)?.1,
            Part::Paper => self.paper,
            Part::Ink => self.frame_ink,
            Part::Rivers => self.river.color,
            Part::Mountains => self.symbols.as_ref().filter(|s| s.heights)?.mountain,
            Part::Woods => self.symbols.as_ref().filter(|s| s.woods > 0.0)?.tree,
            Part::Roofs => self.symbols.as_ref().filter(|_| self.towns == Towns::Drawn)?.roof,
            Part::Borders => self.state_border.color,
            Part::Roads => self.road.color,
            Part::StateNames => self.letters.state.color,
            Part::SeaNames => self.letters.sea.color,
        })
    }

    /// The tint that stands for high land: the last one is snow.
    fn high_land(&self) -> usize {
        self.heights.len().saturating_sub(2)
    }

    /// This look with another color for a part, and for what belongs to it.
    pub fn with_color(&self, part: Part, to: Rgb) -> Look {
        let mut l = self.clone();
        let Some(from) = self.color(part) else { return l };
        let shift = |c: &mut Rgb| *c = moved(*c, from, to);
        match part {
            Part::Land => {
                l.land = if self.heights.is_empty() { to } else { moved(self.land, from, to) };
                let high = self.high_land();
                if high > 0 {
                    stretch(&mut l.heights[..=high], [to, self.heights[high].1]);
                } else if let Some(h) = l.heights.first_mut() {
                    h.1 = to;
                }
                // The edge around names hides what is behind them: it has the color of the land.
                shift(&mut l.halo.0);
                if let Some(s) = &mut l.symbols {
                    [&mut s.mountain, &mut s.mountain_shade, &mut s.hill, &mut s.hill_shade].into_iter().for_each(shift);
                }
            }
            Part::HighLand => {
                let high = self.high_land();
                stretch(&mut l.heights[..=high], [self.heights[0].1, to]);
            }
            Part::Sea => {
                l.sea = to;
                shift(&mut l.lake);
                if let Some(s) = &mut l.shore {
                    shift(&mut s.0);
                }
                if let Some(deep) = self.color(Part::DeepSea) {
                    stretch(&mut l.depths, [to, deep]);
                }
            }
            Part::DeepSea => stretch(&mut l.depths, [self.sea, to]),
            Part::Paper => l.paper = to,
            Part::Ink => l.inks().into_iter().filter(|c| is_near(**c, from)).for_each(shift),
            Part::Rivers => {
                shift(&mut l.river.color);
                shift(&mut l.lake_shore.color);
            }
            Part::Mountains => {
                if let Some(s) = &mut l.symbols {
                    [&mut s.mountain, &mut s.mountain_shade, &mut s.hill, &mut s.hill_shade].into_iter().for_each(shift);
                }
            }
            Part::Woods => {
                if let Some(s) = &mut l.symbols {
                    [&mut s.tree, &mut s.tree_shade].into_iter().for_each(shift);
                }
            }
            Part::Roofs => {
                if let Some(s) = &mut l.symbols {
                    s.roof = to;
                }
            }
            Part::Borders => [&mut l.state_border.color, &mut l.province_border.color].into_iter().for_each(shift),
            Part::Roads => [&mut l.road.color, &mut l.small_road.color].into_iter().for_each(shift),
            Part::StateNames => [&mut l.letters.state.color, &mut l.letters.province.color].into_iter().for_each(shift),
            Part::SeaNames => [&mut l.letters.sea.color, &mut l.letters.water.color].into_iter().for_each(shift),
        }
        l
    }

    /// Every color that a pen draws with.
    fn inks(&mut self) -> Vec<&mut Rgb> {
        let lines = [&mut self.coast, &mut self.river, &mut self.lake_shore, &mut self.state_border, &mut self.province_border, &mut self.road, &mut self.small_road, &mut self.sea_route];
        let mut all: Vec<&mut Rgb> = lines.into_iter().chain(&mut self.degrees).map(|l| &mut l.color).collect();
        all.extend([&mut self.ripple, &mut self.town_ink, &mut self.frame_ink]);
        all.extend(self.symbols.iter_mut().flat_map(|s| [&mut s.ink, &mut s.tree_ink]));
        all.extend(self.letters.all().into_iter().map(|l| &mut l.color));
        all
    }

    /// How names of a kind are written.
    pub fn letters_of(&self, which: Letters) -> &Lettering {
        let l = &self.letters;
        match which {
            Letters::Title => &l.title,
            Letters::States => &l.state,
            Letters::Waters => &l.sea,
            Letters::Mountains => &l.mountains,
            Letters::Towns => &l.town,
            Letters::Legend => &l.small,
        }
    }

    fn letters_like(&mut self, which: Letters) -> Vec<&mut Lettering> {
        let l = &mut self.letters;
        match which {
            Letters::Title => vec![&mut l.title],
            Letters::States => vec![&mut l.state, &mut l.province],
            Letters::Waters => vec![&mut l.sea, &mut l.water],
            Letters::Mountains => vec![&mut l.mountains, &mut l.landmark],
            Letters::Towns => vec![&mut l.town, &mut l.seat],
            Letters::Legend => vec![&mut l.small],
        }
    }

    /// Another font for these names. How heavy and how slanted they are stays.
    pub fn set_font(&mut self, which: Letters, family: &str) {
        for l in self.letters_like(which) {
            l.font = Font { family: family.into(), ..l.font.clone() };
        }
    }

    /// These names `size` times as large as the thing asks for.
    pub fn set_size(&mut self, which: Letters, size: f64) {
        let before = self.letters_of(which).size;
        for l in self.letters_like(which) {
            l.size *= size / before;
        }
    }

    /// Drawn houses, mountains or trees need pens and colors: those this look has, or some that
    /// suit it.
    pub fn symbols_to_draw(&mut self) -> &mut SymbolStyle {
        let (land, ink) = (self.color(Part::Land).unwrap_or(self.land), self.frame_ink);
        self.symbols.get_or_insert_with(|| {
            let model = Look::parchment();
            let mut s = Look { frame_ink: model.frame_ink, ..model.with_color(Part::Land, land) }.symbols.expect("parchment has them");
            (s.ink, s.tree_ink) = (ink, ink);
            (s.heights, s.woods) = (false, 0.0);
            s
        })
    }

    /// Colors by height and depth, or one for all land and one for all sea.
    pub fn set_height_colors(&mut self, on: bool) {
        if on == !self.heights.is_empty() {
            return;
        }
        if on {
            let atlas = Look::atlas();
            (self.heights, self.depths) = (atlas.heights, atlas.depths);
            // The sea keeps its color at the coast.
            self.depths.iter_mut().for_each(|d| d.1 = moved(d.1, atlas.sea, self.sea));
        } else {
            self.land = self.heights[0].1;
            (self.heights, self.depths) = (Vec::new(), Vec::new());
        }
    }

    /// The look as it is drawn: the size of all names is part of each of them.
    pub(super) fn ready(&self) -> Look {
        let mut l = self.clone();
        let size = std::mem::replace(&mut l.names_size, 1.0);
        for which in [Letters::States, Letters::Waters, Letters::Mountains, Letters::Towns] {
            l.letters_like(which).into_iter().for_each(|s| s.size *= size);
        }
        l
    }

    /// Could this be drawn? A file from elsewhere may hold anything.
    pub fn is_sound(&self) -> bool {
        let mut l = self.clone();
        let lines = [&l.coast, &l.river, &l.lake_shore, &l.state_border, &l.province_border, &l.road, &l.small_road, &l.sea_route];
        let line = |l: &Line| (0.0..=20.0).contains(&l.width) && l.dash.len() <= 16 && l.dash.iter().all(|d| (0.0..=100.0).contains(d));
        let shares = [l.age, l.shading, l.state_fill, l.state_edge, l.shore.map_or(0.0, |s| s.1)];
        let lines_fit = lines.into_iter().chain(&l.degrees).all(line);
        let rows = [&l.heights, &l.depths].into_iter().all(|r| r.len() <= 40 && r.iter().all(|h| h.0.abs() <= 20_000.0));
        let symbols = l.symbols.as_ref().is_none_or(|s| (0.3..=4.0).contains(&s.size) && (0.0..=5.0).contains(&s.pen) && (0.0..=1.0).contains(&s.woods));
        lines_fit && rows && symbols
            && shares.iter().all(|s| (0.0..=1.0).contains(s))
            && l.ripples <= 20
            && (0.0..=20.0).contains(&l.ripple_step)
            && (0.0..=40.0).contains(&l.state_edge_width)
            && (0.0..=20.0).contains(&l.halo.1)
            && (0.25..=4.0).contains(&l.names_size)
            && l.letters.all().into_iter().all(|s| (0.2..=5.0).contains(&s.size) && (0.0..=3.0).contains(&s.spacing) && !s.font.family.contains(['\'', '"', '<', '>', '&']))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_part_moves_what_belongs_to_it_and_nothing_else() {
        for look in Look::built_in() {
            for part in Part::ALL {
                let Some(before) = look.color(part) else { continue };
                assert_eq!(look.with_color(part, before), look, "{part:?} of {} as it is", look.name);
                let to = [90, 140, 60];
                let new = look.with_color(part, to);
                assert_eq!(new.color(part), Some(to), "{part:?} of {}", look.name);
                // The same way back, unless a color hit black or white.
                assert_eq!(new.with_color(part, before).color(part), Some(before));
                assert!(new.is_sound());
            }
        }
        let blue = Look::ink().with_color(Part::Ink, [30, 40, 120]);
        assert_eq!((blue.coast.color, blue.letters.sea.color, blue.sea), ([30, 40, 120], [30, 40, 120], [255; 3]), "one pen for all");
        let atlas = Look::atlas().with_color(Part::Ink, [120, 0, 0]);
        assert_eq!((atlas.coast.color, atlas.letters.town.color), (Look::atlas().coast.color, [120, 0, 0]), "its coast is blue");
        let green = Look::atlas().with_color(Part::Land, [100, 200, 100]);
        assert_eq!((green.heights[0].1, green.heights[9].1), ([100, 200, 100], Look::atlas().heights[9].1), "snow stays snow");
    }

    #[test]
    fn own_looks_are_files() {
        let mut own = OwnLook::copy_of(&Look::parchment(), &["Parchment", "my parchment"]);
        assert_eq!(own.look.name, "My Parchment 2");
        own.look.set_font(Letters::Towns, "Almendra");
        own.look.set_size(Letters::Towns, 1.5);
        own.look.names_size = 1.2;
        assert_eq!((own.look.letters.seat.font.family.as_str(), own.look.letters.town.size), ("Almendra", 1.5));
        assert!((own.look.ready().letters.town.size - 1.8).abs() < 1e-9);
        assert_eq!(own.look.ready().letters.title, own.look.letters.title);
        assert_eq!(OwnLook::from_text(&own.to_text()).unwrap(), own);
        assert!(OwnLook::from_text("{}").is_err());
        own.look.coast.width = 1e9;
        assert!(OwnLook::from_text(&own.to_text()).is_err());
        assert!(Look::built_in().iter().all(Look::is_sound));
    }

    #[test]
    fn lines_know_their_kind() {
        for kind in [Stroke::Full, Stroke::Dashes, Stroke::Dots, Stroke::DashDot] {
            let mut line = Line::new([0; 3], 1.0);
            kind.put_on(&mut line);
            assert_eq!(Stroke::of(&line), kind);
        }
        assert_eq!(Look::built_in().iter().map(|l| Stroke::of(&l.state_border)).collect::<Vec<_>>(), [Stroke::Dashes, Stroke::DashDot, Stroke::DashDot, Stroke::Dots, Stroke::Dashes, Stroke::DashDot, Stroke::Dashes]);
    }

    #[test]
    fn heights_can_have_colors_or_not() {
        let mut l = Look::parchment();
        l.set_height_colors(true);
        assert!(l.color(Part::HighLand).is_some() && l.color(Part::DeepSea).is_some() && l.depths[0].1 == l.sea);
        l.set_height_colors(false);
        assert!(l.heights.is_empty() && l.color(Part::HighLand).is_none());
        let mut a = Look::atlas();
        assert!(a.color(Part::Woods).is_none());
        a.symbols_to_draw().woods = 0.5;
        assert!(a.color(Part::Woods).is_some() && a.color(Part::Mountains).is_none());
    }
}
