//! Puts a map together, layer by layer.

use super::MapPlan;
use super::by_hand::{NameId, Sheet};
use super::look::{Line, Look, Rgb, SymbolStyle, Towns};
use super::marks::{self, Box, Marks};
use super::names::{self, Label, Role};
use super::out::{Out, filled, pen};
use super::page::{MM, Page, Paper};
use super::pen::{Dice, Path, num};
use super::place::{self, Symbol};
use super::sheet;
use super::survey::{Survey, step};
use super::symbols::{Drawing, Kind, Shape, draw as symbol};
use super::trace::{Grid, area, simpler};
use crate::World;
use crate::alive::{self, Alive, What, labels, rg_names};
use crate::vector::extract::Region;
use crate::vector::{MapLayer, Shape as Form};
use glam::{DVec2, DVec3};
use rg_realms::BorderKind;
use rg_settle::SettlementClass;
use std::collections::BTreeSet;

/// Islands and lakes smaller than this (square points) are left out.
const SPECK: f64 = 2.2;

/// A town on the map.
struct Town {
    at: DVec2,
    id: u32,
    name: String,
    /// 0 (small town) to 3 (great city).
    class: u8,
    seat: bool,
    /// Room it takes, from its middle.
    half: DVec2,
}

/// What the legend can explain.
pub struct Used {
    pub symbols: BTreeSet<Kind>,
    pub borders: bool,
    pub roads: bool,
    pub ships: bool,
}

/// Outlines of where `grid` is over `level`, as one path to be filled even-odd.
fn shape(grid: &Grid, level: f32) -> Path {
    let mut out = Path::default();
    for ring in rings(grid, level) {
        out.blob(&ring);
    }
    out
}

fn rings(grid: &Grid, level: f32) -> Vec<Vec<DVec2>> {
    grid.outlines(level).into_iter().filter(|r| area(r).abs() > SPECK).map(|r| simpler(&r, 0.07)).filter(|r| r.len() > 3).collect()
}

fn square(x: f64) -> f64 {
    x * x
}

fn mix(a: Rgb, b: Rgb, t: f64) -> Rgb {
    std::array::from_fn(|k| (a[k] as f64 + (b[k] as f64 - a[k] as f64) * t).round() as u8)
}

/// What a map shows, before any look is put on it: this takes most of the time.
pub struct Ground {
    page: Page,
    survey: Survey,
    /// Water as positive heights: the depth, or how far below the land.
    sea: Grid,
    coast: Vec<Vec<DVec2>>,
    people: Option<Alive>,
    rivers: Vec<(String, Vec<Vec<DVec2>>, f64)>,
    ways: [Vec<Vec<DVec2>>; 3],
    borders: Vec<(&'static str, Vec<Vec<DVec2>>)>,
    /// All these lines: everything else keeps clear of them.
    marks: Marks,
}

impl Ground {
    pub fn new(world: &World, plan: &MapPlan) -> Result<Self, String> {
        let page = Page::new(world, plan.paper, plan.upright, plan.extent, plan.projection)?;
        let survey = Survey::new(world, &page);
        let people = alive::as_drawn(world);
        let mut marks = Marks::new(&page);
        let sea = survey.height.map(|k| if survey.height.data[k] > 0.0 { -survey.height.data[k] } else { (-survey.height.data[k]).max(0.01) });
        let coast = rings(&sea, 0.0);
        coast.iter().for_each(|r| marks.line(r, marks::COAST));
        let rivers = rivers(world, &page, &mut marks);
        let ways = people.as_ref().map(|a| ways(world, a, &page, &mut marks)).unwrap_or_default();
        let borders = people.as_ref().map(|a| borders(a, &page, &mut marks)).unwrap_or_default();
        Ok(Self { page, survey, sea, coast, people, rivers, ways, borders, marks })
    }
}

/// Where names, towns, mountains and woods are on a map. Changing colors, lines, paper or frame
/// leaves all of it where it is.
pub struct Layout {
    /// The plan it was made for, with nothing in its look that doesn't matter here.
    plan: MapPlan,
    marks: Marks,
    panel: sheet::Panel,
    towns: Vec<Town>,
    /// Before the author's changes, and as they are drawn. The color of each is the number of its
    /// lettering: see [`colored`].
    found: Vec<Label>,
    labels: Vec<Label>,
    heights: Vec<Symbol>,
    growth: Vec<Symbol>,
    symbols: BTreeSet<Kind>,
}

/// The plan with a look that has only what [`Layout`] depends on, so that two can be compared.
fn for_layout(plan: &MapPlan) -> MapPlan {
    let any = Look::ink();
    let mut look = plan.look.ready();
    for (k, l) in look.letters.all().into_iter().enumerate() {
        l.color = [k as u8, 0, 0];
    }
    let symbols = look.symbols.map(|s| SymbolStyle { size: s.size, pen: s.pen, woods: s.woods, heights: s.heights, ..any.symbols.clone().expect("the ink look has symbols") });
    MapPlan { look: Look { letters: look.letters, towns: look.towns, symbols, ..any }, ..plan.clone() }
}

/// Labels with the colors of these letterings.
fn colored(labels: &[Label], look: &Look) -> Vec<Label> {
    let colors = look.letters.clone().all().map(|l| l.color);
    let mut out = labels.to_vec();
    out.iter_mut().for_each(|l| l.style.color = colors[l.style.color[0] as usize]);
    out
}

impl Layout {
    /// `on` must come from the same world and the same part of it.
    pub fn new(world: &World, on: &Ground, plan: &MapPlan) -> Self {
        let plan = for_layout(plan);
        let look = &plan.look;
        let Ground { page, survey: ground, people, marks, .. } = on;
        let mut marks = marks.clone();
        // Title and legend go where they hide the least; towns keep clear of them.
        let panel = sheet::Panel::new(&plan, page, ground, &mut marks);
        let towns = people.as_ref().map(|a| towns(a, &plan, page, &mut marks)).unwrap_or_default();
        // On a map of the world only the ranges count.
        let volcanoes: Vec<Volcano> = people.iter().filter(|_| page.km_per_pt < 6.0).flat_map(|a| a.sights().filter(|l| l.kind == alive::LandmarkKind::Volcano).filter_map(|l| Some(Volcano { at: page.place(l.at).filter(|&p| page.on_map(p))?, name: a.landmark_title(l), id: NameId::Volcano(l.cell) }))).collect();
        let craters: Vec<DVec2> = volcanoes.iter().map(|v| v.at).collect();
        let mountains = |marks: &mut Marks| look.symbols.as_ref().filter(|s| s.heights).map(|s| place::heights(world, &craters, page, ground, s, marks)).unwrap_or_default();

        // The names look for places twice: the wide ones and the towns before the mountains, which make
        // way for them, and then those of nature between the mountains.
        let nameless = marks.clone();
        let mut found = Vec::new();
        if let Some(a) = people {
            wide_names(a, &plan, page, ground, &mut marks, &mut found);
            town_names(&towns, &plan, page, &mut marks, &mut found);
        }
        let mut heights = mountains(&mut marks);
        if let Some(a) = people {
            nature_names(a, &plan, page, &mut marks, &mut found);
            volcano_names(&volcanoes, &plan, page, &mut marks, &mut found);
        }
        // If the author changed any, mountains and woods are placed again around the changed names.
        let mut labels = if plan.names.is_empty() { found.clone() } else { plan.names.apply(&found, &look.letters, page) };
        if !plan.names.is_empty() {
            marks = nameless;
            let early = |l: &&Label| matches!(l.role, Role::State | Role::Sea | Role::Town | Role::Own);
            labels.iter().filter(early).for_each(|l| l.mark(&mut marks));
            heights = mountains(&mut marks);
            labels.iter().for_each(|l| l.mark(&mut marks));
        }
        // Hills make way for the names of ranges.
        heights.retain(|s| s.kind != Kind::Hill || !marks.meets(&s.body(), marks::NAME));
        let growth = look.symbols.as_ref().filter(|s| s.woods > 0.0).map(|s| place::growth(world, page, ground, s, &marks)).unwrap_or_default();
        let symbols = heights.iter().chain(&growth).map(|s| s.kind).collect();
        labels.sort_by_key(|l| l.role);
        Self { plan, marks, panel, towns, found, labels, heights, growth, symbols }
    }

    /// Would this plan get the same layout?
    pub fn fits(&self, plan: &MapPlan) -> bool {
        self.plan == for_layout(plan)
    }
}

/// Draw a map whose layout fits the plan.
pub fn draw(world: &World, on: &Ground, layout: &Layout, plan: &MapPlan) -> Result<Sheet, String> {
    let look = &plan.look;
    let Ground { page, survey: ground, sea, coast, people, rivers, ways, borders, .. } = on;
    let Layout { towns, heights, growth, .. } = layout;
    let mut marks = layout.marks.clone();
    let labels = colored(&layout.labels, look);
    let used = Used { symbols: layout.symbols.clone(), borders: borders.iter().any(|b| !b.1.is_empty()), roads: !ways[0].is_empty(), ships: !ways[2].is_empty() };

    let mut out = Out::default();
    let [w, h] = page.size.to_array().map(num);
    let real = match plan.paper {
        Paper::Pixels { width, height } => [width.to_string(), height.to_string()],
        _ => page.size.to_array().map(|v| format!("{}mm", num(v / MM))),
    };
    out.text = format!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" xmlns:inkscape=\"http://www.inkscape.org/namespaces/inkscape\" width=\"{}\" height=\"{}\" viewBox=\"0 0 {w} {h}\">\n<title>{}</title>\n",
        real[0],
        real[1],
        crate::vector::svg_out::escape(&plan.title)
    );

    // The land and what lies on it; the sea is drawn over it and cuts everything at the coast.
    out.layer("Land");
    let mut all = Path::default();
    all.polygon(&Box { middle: page.size * 0.5, half: page.size * 0.5, along: DVec2::X }.corners());
    out.path(&all, &filled(look.heights.first().map_or(look.land, |h| h.1)));
    for &(from, c) in look.heights.iter().skip(1) {
        out.named_path(&format!("Over {from} m"), &shape(&ground.height, from as f32), &format!("{} fill-rule=\"evenodd\"", filled(c)));
    }
    out.end();
    if look.shading > 0.0 {
        out.layer("Relief");
        relief(&ground.height, look.shading, page.km_per_pt, &mut out)?;
        out.end();
    }
    if let Some(a) = people.as_ref().filter(|_| look.state_fill > 0.0 || look.state_edge > 0.0) {
        states(a, plan, page, &mut out);
    }
    out.layer("Rivers");
    for (name, pieces, width) in rivers {
        out.group(name, &pen(&Line { width: 1.0, ..look.river.clone() }));
        for line in pieces {
            // Thin at the source, as wide as its basin asks for at the mouth.
            let parts = (line.len() / 6).clamp(1, 7);
            for k in 0..parts {
                let (from, to) = (k * (line.len() - 1) / parts, (k + 1) * (line.len() - 1) / parts);
                let mut p = Path::default();
                p.curve(&line[from..=to]);
                let swell = 0.45 + 0.55 * (k + 1) as f64 / parts as f64;
                out.path(&p, &format!("stroke-width=\"{}\"", num(width * swell * look.river.width / 0.5)));
            }
        }
        out.end();
    }
    out.end();
    let line = |out: &mut Out, name: &str, lines: &[Vec<DVec2>], line: &Line| {
        out.group(name, &pen(line));
        for l in lines {
            let mut p = Path::default();
            p.curve(l);
            out.path(&p, "");
        }
        out.end();
    };
    out.layer("Lakes");
    out.path(&shape(&ground.lake, 0.0), &format!("{} fill-rule=\"evenodd\" stroke=\"{}\" stroke-width=\"{}\"", filled(look.lake), crate::vector::svg_out::color(look.lake_shore.color), num(look.lake_shore.width)));
    out.end();
    out.layer("Roads and borders");
    line(&mut out, "Small roads", &ways[1], &look.small_road);
    line(&mut out, "Roads", &ways[0], &look.road);
    for (name, lines) in borders {
        line(&mut out, name, lines, if *name == "Province borders" { &look.province_border } else { &look.state_border });
    }
    out.end();

    out.layer("Sea");
    let mut water = Path::default();
    coast.iter().for_each(|r| water.blob(r));
    out.named_path("Water", &water, &format!("{} fill-rule=\"evenodd\"", filled(look.sea)));
    for &(depth, c) in look.depths.iter().skip(1) {
        out.named_path(&format!("Below {depth} m"), &shape(sea, -depth as f32), &format!("{} fill-rule=\"evenodd\"", filled(c)));
    }
    let off = ground.offshore.blurred(1.3);
    let at_sea = |k: usize, v: f32| if sea.data[k] > 0.0 { v } else { -1.0 };
    if let Some((c, strength)) = look.shore {
        out.group("Shore", &format!("{} fill-rule=\"evenodd\" fill-opacity=\"{}\"", filled(c), num(strength / 7.0)));
        for far in [1.5, 3.0, 4.6, 6.4, 8.6, 11.2, 14.5] {
            let band = sea.map(|k| at_sea(k, far - off.data[k]));
            out.path(&shape(&band, 0.0), "");
        }
        out.end();
    }
    if look.ripples > 0 {
        out.group("Ripples", &pen(&Line::new(look.ripple, 0.4)));
        let mut far = 0.0;
        for k in 0..look.ripples {
            // Farther and farther apart, and fainter.
            far += look.ripple_step * (1.0 + 0.24 * k as f64);
            let mut p = Path::default();
            grid_rings(&off, far as f32).iter().for_each(|r| p.blob(r));
            let left = 1.0 - k as f64 / look.ripples as f64;
            out.path(&p, &format!("stroke-width=\"{}\" stroke-opacity=\"{}\"", num(0.22 + 0.32 * left), num(0.25 + 0.6 * left)));
        }
        out.end();
    }
    line(&mut out, "Sea routes", &ways[2], &look.sea_route);
    if let Some(l) = &look.degrees {
        line(&mut out, "Degrees", &sheet::degree_lines(page), l);
    }
    out.named_path("Coast", &water, &pen(&look.coast));
    out.end();

    if let Some(style) = &look.symbols {
        let seed = world.params.tectonics.seed;
        for (name, symbols) in [("Woods and fields", growth), ("Mountains and hills", heights)] {
            out.layer(name);
            for s in symbols {
                write_symbol(&mut out, s, seed, style);
            }
            out.end();
        }
    }
    out.layer("Towns");
    for t in towns {
        write_town(&mut out, t, plan);
    }
    out.end();
    if let Some(grid) = plan.grid.filter(|_| !page.is_world()) {
        let wide = (page.map[1] - page.map[0]) * page.km_per_pt;
        let grid = crate::grid::Grid { colour: look.frame_ink, ..grid };
        let cells = grid.svg_group(wide.to_array(), page.km_per_pt)?.replace("Helvetica, Arial, sans-serif", &look.letters.small.font.family);
        let at = page.map[0].to_array().map(num);
        out.text.push_str(&format!("<g transform=\"translate({} {})\">\n{cells}</g>\n", at[0], at[1]));
    }
    let mut texts = Vec::new();
    for role in Role::ALL {
        if labels.iter().any(|l| l.role == role) {
            out.layer(role.group());
            for l in labels.iter().filter(|l| l.role == role) {
                let from = out.text.len();
                out.label(l, Some(look.halo));
                texts.push(from..out.text.len());
            }
            out.end();
        }
    }
    sheet::finish(plan, page, ground, layout.panel.colored(look), &used, &mut marks, &mut out)?;
    out.text.push_str("</svg>\n");
    Ok(Sheet::new(out.text, page.clone(), &look.ready(), colored(&layout.found, look), texts))
}

fn grid_rings(grid: &Grid, level: f32) -> Vec<Vec<DVec2>> {
    grid.outlines(level).into_iter().filter(|r| area(r).abs() > 14.0).map(|r| simpler(&r, 0.12)).filter(|r| r.len() > 3).collect()
}

/// Light from the north-west, as a picture of light and shadow to lie on the colours.
fn relief(height: &Grid, strength: f64, km_per_pt: f64, out: &mut Out) -> Result<(), String> {
    let (cols, rows) = (height.cols, height.rows);
    let metres = km_per_pt * 1000.0 * height.step;
    // Slopes are flatter the smaller the scale: make up for it.
    let steeper = 5.0 * (metres / 1000.0).max(0.2).sqrt();
    let mut rgba = vec![0u8; cols * rows * 4];
    for (k, px) in rgba.chunks_exact_mut(4).enumerate() {
        let (x, y) = (k % cols, k / cols);
        let v = |x: usize, y: usize| height.data[y * cols + x].max(0.0) as f64;
        let east = (v((x + 1).min(cols - 1), y) - v(x.saturating_sub(1), y)) / (2.0 * metres) * steeper;
        let south = (v(x, (y + 1).min(rows - 1)) - v(x, y.saturating_sub(1))) / (2.0 * metres) * steeper;
        let flat = 0.5f64.sqrt();
        let light = (0.5 * east + 0.5 * south + flat) / (1.0 + east * east + south * south).sqrt() - flat;
        let (c, a) = if light < 0.0 { ([52, 40, 52], -light * 1.15) } else { ([255, 252, 236], light * 1.5) };
        px[..3].copy_from_slice(&c);
        px[3] = ((a * strength).min(0.85) * 255.0) as u8;
    }
    let half = DVec2::splat(height.step * 0.5);
    out.picture("Light and shadow", &rgba, cols, height.from - half, DVec2::new(cols as f64, rows as f64) * height.step)
}

/// Name, lines and width of the rivers worth showing at this scale.
fn rivers(world: &World, page: &Page, marks: &mut Marks) -> Vec<(String, Vec<Vec<DVec2>>, f64)> {
    let mut layers: Vec<MapLayer> = vec![crate::vector::rivers::river_layer(world)];
    let near = page.map[0] - 20.0..page.map[1] + 20.0;
    let within = |d: DVec3| page.place(d).is_some_and(|p| p.cmpge(near.start).all() && p.cmple(near.end).all());
    crate::vector::close_ups::put_in(world, &mut layers, &within, page.km_per_pt * 1000.0);
    let least = square(34.0 * page.km_per_pt);
    let mut out: Vec<(String, Vec<Vec<DVec2>>, f64)> = Vec::new();
    for f in &layers[0].features {
        let Form::Line { points, closed } = &f.shape else { continue };
        let basin = f.props.iter().find(|p| p.0 == "basin_km2").and_then(|p| p.1.as_f64()).unwrap_or(0.0);
        if basin < least {
            continue;
        }
        let pieces: Vec<_> = page.line(points, *closed).into_iter().map(|l| simpler(&l, 0.08)).filter(|l| l.len() > 1).collect();
        for l in &pieces {
            marks.line(l, marks::RIVER);
            // A mountain may cover the first bit.
            let mut gone = 0.0;
            for p in super::trace::even(l, 0.7) {
                gone += 0.7;
                if gone < 14.0 {
                    marks.dot(p, marks::SOURCE);
                }
            }
        }
        if !pieces.is_empty() {
            // By the basin in square points: a stream on the world map is a big river up close.
            let size = (basin / least).max(1.0);
            let width = 0.42 + 0.23 * rg_geo::DetMath::log2_det(size).min(6.0);
            out.push((f.name.clone(), pieces, width));
        }
    }
    out
}

/// Main roads, small roads and trails, sea routes.
fn ways(world: &World, a: &Alive, page: &Page, marks: &mut Marks) -> [Vec<Vec<DVec2>>; 3] {
    let mut out = [Vec::new(), Vec::new(), Vec::new()];
    let far = page.km_per_pt;
    for l in alive::atlas::ways(world, a) {
        for f in &l.features {
            let to = match (l.name.as_str(), f.group.as_str()) {
                ("Sea routes", _) if far < 8.0 => 2,
                ("Roads", "Main roads") if far < 9.0 => 0,
                ("Roads", _) if far < 2.2 => 1,
                ("Trails", _) if far < 1.2 => 1,
                _ => continue,
            };
            let Form::Line { points, closed } = &f.shape else { continue };
            let lines: Vec<_> = page.line(points, *closed).into_iter().map(|l| simpler(&l, 0.1)).filter(|l| l.len() > 1).collect();
            if to < 2 {
                lines.iter().for_each(|l| marks.line(l, marks::ROAD));
            }
            out[to].extend(lines);
        }
    }
    out
}

fn borders(a: &Alive, page: &Page, marks: &mut Marks) -> Vec<(&'static str, Vec<Vec<DVec2>>)> {
    let mut out = Vec::new();
    let mut add = |name, lines: Vec<&rg_realms::Border>| {
        let lines: Vec<Vec<DVec2>> = lines.iter().flat_map(|b| page.line(&b.line, false)).map(|l| simpler(&l, 0.08)).filter(|l| l.len() > 1).collect();
        lines.iter().for_each(|l| marks.line(l, marks::BORDER));
        out.push((name, lines));
    };
    if page.km_per_pt < 2.6 {
        add("Province borders", a.realms.inner_province_borders().collect());
    }
    add("State borders", a.realms.state_borders.lines.iter().filter(|b| matches!(b.kind, BorderKind::Land | BorderKind::Frontier)).collect());
    out
}

fn states(a: &Alive, plan: &MapPlan, page: &Page, out: &mut Out) {
    let look = &plan.look;
    out.layer("States");
    for (k, s) in a.realms.states.iter().enumerate() {
        let rings = a.realms.state_borders.rings(k as u16);
        let mut p = Path::default();
        // Where the map ends the state goes on: no edge there.
        let (lo, hi) = (page.map[0], page.map[1]);
        let on = |q: DVec2| q - 20.0 * DVec2::from((q - lo).to_array().map(|v| (v < 0.4) as u8 as f64)) + 20.0 * DVec2::from((hi - q).to_array().map(|v| (v < 0.4) as u8 as f64));
        page.area(&Region { rings }).iter().for_each(|r| p.polygon(&simpler(r, 0.08).into_iter().map(on).collect::<Vec<_>>()));
        if p.is_empty() {
            continue;
        }
        let c = alive::colour_of(a, rg_names::Kind::State, s.id.0).unwrap_or([128; 3]);
        // On old paper even the paints are old.
        let c = mix(c, [138, 92, 48], 0.35 * look.age);
        let name = a.name(rg_names::Kind::State, s.id.0).map_or("State", |n| n.text.as_str());
        out.group(name, "");
        if look.state_fill > 0.0 {
            out.path(&p, &format!("{} fill-rule=\"evenodd\" fill-opacity=\"{}\"", filled(c), num(look.state_fill)));
        }
        if look.state_edge > 0.0 {
            let inside = out.clip(&p);
            for (wide, strong) in [(2.0, 0.55), (0.9, 0.6)] {
                out.path(&p, &format!("{inside} fill=\"none\" stroke=\"{}\" stroke-width=\"{}\" stroke-opacity=\"{}\" stroke-linejoin=\"round\"", crate::vector::svg_out::color(c), num(look.state_edge_width * wide), num(look.state_edge * strong)));
            }
        }
        out.end();
    }
    out.end();
}

/// The towns that there is room for, the important ones first.
fn towns(a: &Alive, plan: &MapPlan, page: &Page, marks: &mut Marks) -> Vec<Town> {
    let mut out: Vec<Town> = Vec::new();
    for (t, l) in labels::towns(a) {
        let Some(at) = page.place(t.dir) else { continue };
        let class = match t.class {
            SettlementClass::GreatCity => 3,
            SettlementClass::City => 2,
            SettlementClass::Town => 1,
            SettlementClass::SmallTown => 0,
        };
        let far = page.km_per_pt;
        if !l.square && (class == 0 && far > 0.7 || class == 1 && far > 4.5 || class == 2 && far > 14.0) {
            continue;
        }
        let half = match plan.look.towns {
            Towns::Marks => DVec2::splat([1.5, 1.9, 2.4, 3.0][class as usize]),
            Towns::Drawn => DVec2::new([4.0, 5.2, 7.0, 9.0][class as usize], [3.4, 4.0, 4.8, 5.8][class as usize]),
        };
        let b = Box::upright(at, half * 2.0);
        if !b.wider(4.0).corners().iter().all(|&c| page.on_map(c)) || marks.meets(&b.wider(1.0), marks::BOX) {
            continue;
        }
        // Room for a name beside each.
        let room = DVec2::new(38.0, 17.0);
        if out.iter().any(|o| ((o.at - at) / room).abs().max_element() < 1.0) && !l.square || marks.meets(&b, marks::TOWN) {
            continue;
        }
        marks.fill(&b.wider(0.5), marks::TOWN);
        let name = a.name(rg_names::Kind::Settlement, t.id.0).map_or(String::new(), |n| n.text.clone());
        out.push(Town { at, id: t.id.0, name, class, seat: l.square, half });
    }
    out.sort_by(|a, b| a.at.y.total_cmp(&b.at.y));
    out
}

struct Volcano {
    at: DVec2,
    name: String,
    id: NameId,
}

fn volcano_names(volcanoes: &[Volcano], plan: &MapPlan, page: &Page, marks: &mut Marks, labels: &mut Vec<Label>) {
    for v in volcanoes {
        let label = Label::new(Role::Mountains, &v.name, &plan.look.letters.small, 7.2).of(v.id);
        if let Some(l) = names::beside(label, v.at, DVec2::new(8.0, 9.0), marks, page, 0.6) {
            l.mark(marks);
            labels.push(l);
        }
    }
}

fn town_names(towns: &[Town], plan: &MapPlan, page: &Page, marks: &mut Marks, labels: &mut Vec<Label>) {
    let look = &plan.look.letters;
    for t in towns {
        let size = [6.4, 7.2, 8.0, 9.0][t.class as usize] + if t.seat { 0.8 } else { 0.0 };
        let label = Label::new(Role::Town, &t.name, if t.seat { &look.seat } else { &look.town }, size).of(NameId::Town(t.id));
        // The seat of a state always gets its name.
        let worst = if t.seat { 9.0 } else { 0.55 };
        if let Some(l) = names::beside(label, t.at, t.half, marks, page, worst) {
            l.mark(marks);
            labels.push(l);
        }
    }
}

/// States and seas.
fn wide_names(a: &Alive, plan: &MapPlan, page: &Page, ground: &Survey, marks: &mut Marks, labels: &mut Vec<Label>) {
    let look = &plan.look.letters;
    let grid = Grid::fill(page.map[0] - 3.0, page.map[1] + 3.0, 3.0, |_| 0.0);
    let places: Vec<Option<DVec3>> = (0..grid.data.len()).map(|k| Some(grid.at(k)).filter(|&p| page.on_map(p)).map(|p| page.unplace(p))).collect();
    let land: Vec<bool> = (0..grid.data.len()).map(|k| ground.height.get(grid.at(k)) > 0.0).collect();
    // (index, places) of each area on the map, the largest first.
    let by_size = |owner: &dyn Fn(usize) -> Option<u16>| {
        let all: Vec<Option<u16>> = (0..grid.data.len()).map(owner).collect();
        let mut count = std::collections::BTreeMap::new();
        all.iter().flatten().for_each(|&o| *count.entry(o).or_insert(0usize) += 1);
        let mut order: Vec<(u16, usize)> = count.into_iter().collect();
        order.sort_by_key(|o| std::cmp::Reverse(o.1));
        (all, order)
    };
    let mut put = |label: Label, least: f64, all: &[Option<u16>], own: u16, cost: &dyn Fn(DVec2) -> f64| {
        let inside = grid.distance(|k| all[k] != Some(own));
        if let Some(l) = names::in_area(label, least, &inside, marks, page, cost) {
            l.mark(marks);
            labels.push(l);
        }
    };
    let (all, order) = by_size(&|k| places[k].filter(|_| land[k]).map(|d| a.realms.state.nearest(d)));
    for (k, cells) in order {
        let Some(s) = a.realms.states.get(k as usize) else { continue };
        let Some(name) = a.name(rg_names::Kind::State, s.id.0) else { continue };
        let across = (cells as f64).sqrt() * grid.step;
        let letters = name.text.chars().count() as f64;
        let size = (across * 1.15 / (letters + 2.0)).clamp(8.5, 25.0);
        let hilly = |p: DVec2| step(120.0, 380.0, ground.rough.get(p)) as f64;
        put(Label::new(Role::State, &name.text, &look.state, size).of(NameId::State(s.id.0)), 7.0 * look.state.size.min(1.0), &all, k, &hilly);
    }
    let (all, order) = by_size(&|k| places[k].filter(|_| !land[k]).map(|d| a.water.nearest(d)));
    for (k, cells) in order {
        let Some(p) = a.nature.get(k as usize).filter(|p| p.what.kind() == rg_names::Kind::Sea) else { continue };
        let Some(name) = a.name(rg_names::Kind::Sea, p.id) else { continue };
        let title = p.what.title(&name.text);
        let across = (cells as f64).sqrt() * grid.step;
        let size = (across * 0.95 / (title.chars().count() as f64 + 2.0)).clamp(8.0, 27.0);
        put(Label::new(Role::Sea, &title, &look.sea, size).of(NameId::Sea(p.id)), 7.0 * look.sea.size.min(1.0), &all, k, &|_| 0.0);
    }
}

/// Ranges, lakes and rivers.
fn nature_names(a: &Alive, plan: &MapPlan, page: &Page, marks: &mut Marks, labels: &mut Vec<Label>) {
    let look = &plan.look.letters;
    for p in &a.nature {
        let Some(name) = a.name(p.what.kind(), p.id) else { continue };
        let title = p.what.title(&name.text);
        let long = p.room_km / page.km_per_pt;
        let found = match p.what {
            What::Mountains if long > 26.0 => {
                // The ends of the range, through its highest part.
                let ends = [p.line[0].lerp(p.at, 0.12), p.at, p.line[1].lerp(p.at, 0.12)].map(|d| d.normalize());
                let size = (long * 0.085).clamp(7.5, 12.5);
                let bow: Vec<DVec3> = (0..=16).map(|k| k as f64 / 16.0).map(|t| (ends[0] * (1.0 - t) * (1.0 - t) + ends[1] * 2.0 * t * (1.0 - t) + ends[2] * t * t).normalize()).collect();
                let label = Label::new(Role::Mountains, &title, &look.mountains, size).of(NameId::Mountains(p.id));
                page.line(&bow, false).iter().filter_map(|l| names::along(label.clone(), l, size * 4.5, true, marks, page)).next()
            }
            What::Lake if long > 2.5 => {
                let Some(at) = page.place(p.at).filter(|&at| page.on_map(at)) else { continue };
                let label = Label::new(Role::Lake, &title, &look.water, (long * 0.5).clamp(6.8, 10.0)).of(NameId::Lake(p.id));
                names::beside(label, at, DVec2::splat(long * 0.9), marks, page, 0.8)
            }
            What::River if p.area_km2 > square(75.0 * page.km_per_pt) => {
                let label = Label::new(Role::River, &title, &look.water, 7.4).of(NameId::River(p.id));
                page.line(&p.line, false).iter().filter_map(|l| names::along(label.clone(), l, 0.0, false, marks, page)).next()
            }
            _ => None,
        };
        if let Some(l) = found {
            l.mark(marks);
            labels.push(l);
        }
    }
}

/// A symbol, standing on `at`: one of the author's own drawings if there are any, otherwise ours.
pub fn write_kind(out: &mut Out, kind: Kind, at: DVec2, shape: Shape, dice: &mut Dice, style: &SymbolStyle) {
    match style.stamps(kind) {
        [] => write_drawing(out, &symbol(kind, at, shape, dice), kind, style),
        own => out.stamp(&own[(dice.unit() * own.len() as f64) as usize % own.len()], at, shape),
    }
}

/// The colours of a drawing in this style.
pub fn write_drawing(out: &mut Out, d: &Drawing, kind: Kind, style: &SymbolStyle) {
    let (body, shade, ink) = match kind {
        Kind::Mountain | Kind::Volcano => (style.mountain, style.mountain_shade, style.ink),
        Kind::Hill => (style.hill, style.hill_shade, style.ink),
        Kind::Town(_) | Kind::Castle => (style.wall, mix(style.wall, style.mountain_shade, 0.45), style.ink),
        Kind::Dune | Kind::Swamp | Kind::Grass => (style.hill, style.hill_shade, style.ink),
        _ => (style.tree, style.tree_shade, style.tree_ink),
    };
    let edge = if d.outline > 0.0 { format!(" stroke=\"{}\" stroke-width=\"{}\" stroke-linejoin=\"round\"", crate::vector::svg_out::color(ink), num(d.outline)) } else { String::new() };
    out.path(&d.body, &format!("{}{edge}", filled(body)));
    if shade != body {
        out.path(&d.shade, &filled(shade));
    }
    out.path(&d.roof, &filled(style.roof));
    out.path(&d.ink, &filled(ink));
}

fn write_symbol(out: &mut Out, s: &Symbol, seed: u64, style: &SymbolStyle) {
    out.text.push_str("<g>\n");
    write_kind(out, s.kind, s.at, s.shape, &mut s.dice(seed), style);
    out.end();
}

fn write_town(out: &mut Out, t: &Town, plan: &MapPlan) {
    let look = &plan.look;
    out.group(&t.name, "");
    match (look.towns, &look.symbols) {
        (Towns::Drawn, Some(style)) => {
            let kind = if t.seat { Kind::Castle } else { Kind::Town(t.class) };
            let mut dice = Dice::new(3, t.at.x as i64, t.at.y as i64);
            let shape = Shape { size: t.half.x * 2.0, height: t.half.y * 1.9, line: style.pen * 0.72 };
            write_kind(out, kind, t.at + DVec2::new(0.0, t.half.y * 0.9), shape, &mut dice, style);
        }
        _ => out.text.push_str(&town_mark(t.at, t.half.x, t.class, t.seat, look.town_ink)),
    }
    out.end();
}

/// A circle, with a ring or a square around it for the larger ones.
pub fn town_mark(at: DVec2, r: f64, class: u8, seat: bool, ink: Rgb) -> String {
    let ink = crate::vector::svg_out::color(ink);
    let (x, y) = (num(at.x), num(at.y));
    if seat {
        return format!("<rect x=\"{}\" y=\"{}\" width=\"{2}\" height=\"{2}\" fill=\"#ffffff\" stroke=\"{ink}\" stroke-width=\"0.8\"/>\n<rect x=\"{3}\" y=\"{4}\" width=\"{5}\" height=\"{5}\" fill=\"{ink}\"/>\n", num(at.x - r), num(at.y - r), num(r * 2.0), num(at.x - r * 0.45), num(at.y - r * 0.45), num(r * 0.9));
    }
    let ring = format!("<circle cx=\"{x}\" cy=\"{y}\" r=\"{}\" fill=\"#ffffff\" stroke=\"{ink}\" stroke-width=\"0.75\"/>\n", num(r));
    if class < 2 { ring } else { format!("{ring}<circle cx=\"{x}\" cy=\"{y}\" r=\"{}\" fill=\"{ink}\"/>\n", num(r * 0.45)) }
}
