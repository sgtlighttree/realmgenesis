//! States, cultures and religions as coloured areas on a flat map (the layers of these names).

use rg_geo::DetMath;
use super::{Alive, rg_realms::Realms};
use crate::layers::{Layer, dir, lat_of_row, lon_of_col};
use crate::palette::Rgb;
use rg_geo::{CubeField, Window};
use std::collections::BTreeSet;
use rg_realms::{Borders, NOBODY};
use std::f64::consts::PI;

/// Who holds each pixel of an equirectangular map, and the owners' colours.
pub struct Areas {
    width: usize,
    owner: Vec<u16>,
    colours: Vec<Rgb>,
}

impl Areas {
    /// `None` for layers that don't show people.
    pub fn new(a: &Alive, layer: Layer, width: u32, height: u32) -> Option<Areas> {
        let (borders, field, colours) = shown(a, layer)?;
        Some(Areas { width: width as usize, owner: owners(borders, field, width as usize, height as usize), colours })
    }

    /// The same for the samples of a window.
    pub fn in_window(a: &Alive, layer: Layer, w: &Window) -> Option<Areas> {
        let (borders, field, colours) = shown(a, layer)?;
        Some(Areas { width: w.n, owner: owners_in_window(borders, field, w), colours })
    }

    /// The owner's colour; `None` on nobody's land.
    pub fn colour(&self, x: usize, y: usize) -> Option<Rgb> {
        self.colours.get(self.owner(x, y) as usize).copied()
    }

    /// Position in the list of states, cultures or religions, or `NOBODY`.
    pub fn owner(&self, x: usize, y: usize) -> u16 {
        self.owner[y * self.width + x]
    }
}

fn shown(a: &Alive, layer: Layer) -> Option<(&Borders, &CubeField<u16>, Vec<Rgb>)> {
    let r = &a.realms;
    Some(match layer {
        Layer::States => (&r.state_borders, &r.state, state_colours(r)),
        Layer::Cultures => (&r.culture_borders, &r.culture, culture_colours(r)),
        Layer::Religions => (&a.religion_borders, &a.religion, religion_colours(a)),
        _ => return None,
    })
}

/// Fills the areas between the border lines, so the colours meet exactly where the lines are
/// drawn. Along a row the owner changes only where a line crosses it, and every line knows who
/// lives on either side. `field` answers for rows that no line crosses, such as at the poles.
fn owners(borders: &Borders, field: &CubeField<u16>, w: usize, h: usize) -> Vec<u16> {
    let row_of = |lat: f64| (0.5 - lat / PI) * h as f64 - 0.5;
    // Per row: where a line crosses it (in pixels), and who lives to the east.
    let mut crossings: Vec<Vec<(f64, u16)>> = vec![Vec::new(); h];
    for b in &borders.lines {
        for p in b.line.windows(2) {
            let (y0, y1) = (row_of(p[0].z.clamp(-1.0, 1.0).asin_det()), row_of(p[1].z.clamp(-1.0, 1.0).asin_det()));
            let (x0, mut x1) = (p[0].y.atan2_det(p[0].x), p[1].y.atan2_det(p[1].x));
            // The short way round, also across the map's edge.
            x1 -= ((x1 - x0) / (2.0 * PI)).round() * 2.0 * PI;
            // Rows count from north to south. Walking north, left is west.
            let east = if y1 < y0 { b.right } else { b.left };
            // A row through a point belongs to one of its two pieces, never to both.
            let (first, end) = (y0.min(y1).ceil().max(0.0) as usize, y0.max(y1).ceil().max(0.0) as usize);
            for (y, row) in crossings.iter_mut().enumerate().take(end).skip(first) {
                let x = x0 + (x1 - x0) * (y as f64 - y0) / (y1 - y0);
                row.push((((x / (2.0 * PI) + 0.5).rem_euclid(1.0)) * w as f64 - 0.5, east));
            }
        }
    }
    let mut out = vec![NOBODY; w * h];
    for (y, (row, line)) in out.chunks_exact_mut(w).zip(&mut crossings).enumerate() {
        line.sort_by(|p, q| p.0.total_cmp(&q.0));
        // West of the first line it is whoever lives east of the last one: the row is a circle.
        let mut owner = line.last().map_or_else(|| field.nearest(dir(lat_of_row(y as u32, h as u32), lon_of_col(0, w as u32))), |l| l.1);
        let mut next = line.iter().peekable();
        for (x, px) in row.iter_mut().enumerate() {
            while let Some(l) = next.next_if(|l| l.0 <= x as f64) {
                owner = l.1;
            }
            *px = owner;
        }
    }
    out
}

/// [`owners`] for a window. Its rows aren't circles: what lies west of the first line is on that
/// line's west side.
fn owners_in_window(borders: &Borders, field: &CubeField<u16>, w: &Window) -> Vec<u16> {
    let n = w.n;
    // Per row: where a line crosses it, and who lives to the west and to the east.
    let mut crossings: Vec<Vec<(f64, u16, u16)>> = vec![Vec::new(); n];
    for b in &borders.lines {
        for p in b.line.windows(2) {
            let (Some((x0, y0)), Some((x1, y1))) = (w.place(p[0]), w.place(p[1])) else { continue };
            let (west, east) = if y1 < y0 { (b.left, b.right) } else { (b.right, b.left) };
            let (first, end) = (y0.min(y1).ceil().max(0.0) as usize, y0.max(y1).ceil().max(0.0) as usize);
            for (y, row) in crossings.iter_mut().enumerate().take(end).skip(first) {
                row.push((x0 + (x1 - x0) * (y as f64 - y0) / (y1 - y0), west, east));
            }
        }
    }
    let mut out = vec![NOBODY; n * n];
    for (y, (row, line)) in out.chunks_exact_mut(n).zip(&mut crossings).enumerate() {
        line.sort_by(|p, q| p.0.total_cmp(&q.0));
        let mut owner = line.first().map_or_else(|| field.nearest(w.dir(0.0, y as f64)), |l| l.1);
        let mut next = line.iter().peekable();
        for (x, px) in row.iter_mut().enumerate() {
            while let Some(l) = next.next_if(|l| l.0 <= x as f64) {
                owner = l.2;
            }
            *px = owner;
        }
    }
    out
}

/// `h` in turns, `s` and `v` 0..1.
fn hsv(h: f64, s: f64, v: f64) -> Rgb {
    [5.0, 3.0, 1.0].map(|n| {
        let k = (n + h * 6.0).rem_euclid(6.0);
        (255.0 * (v - v * s * k.min(4.0 - k).clamp(0.0, 1.0))).round() as u8
    })
}

/// The colour of a state, culture or religion on its map.
pub fn colour_of(a: &super::Alive, kind: rg_names::Kind, id: u32) -> Option<Rgb> {
    let r = &a.realms;
    match kind {
        rg_names::Kind::People => r.cultures.iter().position(|c| c.id.0 == id).map(|k| culture_colours(r)[k]),
        rg_names::Kind::Religion => a.religions.iter().position(|r| r.id.0 == id).map(|k| religion_colours(a)[k]),
        _ => r.states.iter().position(|s| s.id.0 == id).map(|k| state_colours(r)[k]),
    }
}

const HUES: usize = 11;

/// A hue of `HUES` for each thing, unlike those it touches. Each prefers a hue of its own, made
/// from its id, and they choose in an order made from the ids too: when one of them comes, goes
/// or grows, the colours far away stay.
fn hues(ids: &[u32], touch: &[BTreeSet<usize>]) -> Vec<usize> {
    let mixed = |k: usize| ids[k].wrapping_add(1).wrapping_mul(0x9E37_79B9).rotate_left(15).wrapping_mul(0x85EB_CA6B);
    let mut order: Vec<usize> = (0..ids.len()).collect();
    order.sort_by_key(|&k| (mixed(k), ids[k]));
    let mut hue: Vec<Option<usize>> = vec![None; ids.len()];
    for k in order {
        let clash = |h: usize| -> i32 {
            let gap = |o: usize| (o as i32 - h as i32).unsigned_abs() as usize;
            touch[k].iter().filter_map(|&o| hue[o]).map(|o| [9, 3, 1, 0, 0, 0][gap(o).min(HUES - gap(o))]).sum()
        };
        let own = (mixed(k) >> 8) as usize;
        // Two hues apart is far enough: rather the own hue than an even clearer one, which would
        // change with every neighbour that comes or goes.
        hue[k] = (0..HUES).map(|h| (h * 4 + own) % HUES).min_by_key(|&h| if clash(h) < 3 { 0 } else { clash(h) });
    }
    hue.into_iter().map(|h| h.unwrap_or(0)).collect()
}

/// Neighbours differ. Vassals wear their overlord's hue, paler.
pub(crate) fn state_colours(r: &Realms) -> Vec<Rgb> {
    let n = r.states.len();
    let lord = |k: usize| r.states[k].overlord.map_or(k, |o| o as usize);
    let mut touch = vec![BTreeSet::new(); n];
    for b in r.state_borders.lines.iter().filter(|b| b.left != NOBODY && b.right != NOBODY) {
        let (p, q) = (lord(b.left as usize), lord(b.right as usize));
        if p != q {
            touch[p].insert(q);
            touch[q].insert(p);
        }
    }
    let ids: Vec<u32> = r.states.iter().map(|s| s.moved_from.unwrap_or(s.id).0).collect();
    let hue = hues(&ids, &touch);
    let colour = |k: usize| {
        let h = hue[lord(k)] as f64 / HUES as f64;
        if r.states[k].overlord.is_some() { hsv(h, 0.22, 0.76) } else { hsv(h, 0.40, 0.68) }
    };
    (0..n).map(colour).collect()
}

/// Neighbours differ. Those that were founded are strong in colour, old beliefs pale.
pub(crate) fn religion_colours(a: &super::Alive) -> Vec<Rgb> {
    let mut touch = vec![BTreeSet::new(); a.religions.len()];
    for b in a.religion_borders.lines.iter().filter(|b| b.left != NOBODY && b.right != NOBODY) {
        touch[b.left as usize].insert(b.right as usize);
        touch[b.right as usize].insert(b.left as usize);
    }
    let ids: Vec<u32> = a.religions.iter().map(|r| r.id.0).collect();
    let colour = |(r, hue): (&super::Religion, usize)| {
        let h = hue as f64 / HUES as f64;
        if r.id.city().is_some() { hsv(h, 0.46, 0.68) } else { hsv(h, 0.19, 0.62) }
    };
    a.religions.iter().zip(hues(&ids, &touch)).map(colour).collect()
}

/// A hue for each family; its cultures differ in strength and brightness.
pub(crate) fn culture_colours(r: &Realms) -> Vec<Rgb> {
    let families: Vec<u16> = (0..r.cultures.len() as u16).filter(|&k| r.cultures[k as usize].family == k).collect();
    let ids: Vec<u32> = families.iter().map(|&f| r.cultures[f as usize].id.0).collect();
    // One hue is one family, also far away.
    let others = |f: usize| (0..families.len()).filter(|&o| o != f).collect();
    let hue = hues(&ids, &(0..families.len()).map(others).collect::<Vec<_>>());
    let mut members = vec![0usize; r.cultures.len()];
    let mut colour = |family: u16| {
        let h = families.iter().position(|&f| f == family).map_or(0, |f| hue[f]) as f64 / HUES as f64;
        let m = members[family as usize];
        members[family as usize] += 1;
        hsv((h + 0.015 * m as f64).fract(), [0.50, 0.30, 0.60, 0.24, 0.42][m % 5], [0.70, 0.80, 0.56, 0.68, 0.46][m % 5])
    };
    r.cultures.iter().map(|c| colour(c.family)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::peopled_world;

    #[test]
    fn colours_stay_when_one_goes() {
        // Fifty in a row, each beside the next two.
        let ids: Vec<u32> = (0..50).map(|k| 1000 + 37 * k).collect();
        let touch = |ids: &[u32]| -> Vec<BTreeSet<usize>> {
            let near = |k: usize| (0..ids.len()).filter(|&o| o != k && ids[o].abs_diff(ids[k]) <= 74).collect();
            (0..ids.len()).map(near).collect()
        };
        let before = hues(&ids, &touch(&ids));
        assert!((0..49).all(|k| before[k] != before[k + 1]) && (0..48).all(|k| before[k] != before[k + 2]));
        let fewer: Vec<u32> = ids.iter().copied().filter(|&i| i != ids[20]).collect();
        let after = hues(&fewer, &touch(&fewer));
        let changed = (0..50).filter(|&k| k != 20).filter(|&k| before[k] != after[k - usize::from(k > 20)]).count();
        assert!(changed <= 4, "{changed} others changed");
    }

    #[test]
    fn colours_fill_what_the_borders_enclose() {
        let w = peopled_world();
        let a = w.alive.as_ref().unwrap();
        let (width, height) = (1024, 512);
        for (borders, field) in [(&a.realms.state_borders, &a.realms.state), (&a.realms.culture_borders, &a.realms.culture)] {
            let owner = owners(borders, field, width, height);
            // The lines are smoothed, so only pixels beside one may differ from the grid.
            let (mut same, mut held) = (0, 0);
            for (i, &o) in owner.iter().enumerate() {
                let d = dir(lat_of_row((i / width) as u32, height as u32), lon_of_col((i % width) as u32, width as u32));
                same += usize::from(o == field.nearest(d));
                held += usize::from(o != NOBODY);
            }
            assert!(held > 0 && same * 1000 >= owner.len() * 985, "{same} of {} pixels right", owner.len());
        }
    }
}
