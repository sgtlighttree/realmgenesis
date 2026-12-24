//! Tidying a division of the land: shorter borders that lean on rivers and crests, and no
//! stray scraps.

use crate::ground::Ground;
use crate::NOBODY;

/// Let each land cell go over to the owner that most of its surroundings have. A neighbour
/// across a river or crest counts for less, so borders slide until they rest on one. (This
/// lowers the total border length weighted by how open the ground is: a Potts model,
/// iterated conditional modes.) Cells with `fixed` keep their owner. `within`: only cells with
/// the same value here influence each other, so land stays inside its state.
pub fn relax(ground: &Ground, owner: &mut [u16], fixed: &[bool], passes: usize, within: Option<&[u16]>) {
    // Weight of a neighbour across a full barrier.
    const ACROSS: f64 = 0.15;
    let spacing_km = ground.grid.spacing_rad() * ground.radius_km;
    let mut votes: Vec<(u16, f64)> = Vec::new();
    for _ in 0..passes {
        let mut changed = false;
        for a in 0..owner.len() {
            if fixed[a] || !ground.cells[a].is_land {
                continue;
            }
            votes.clear();
            for (b, step) in ground.around(a) {
                if !ground.cells[b].is_land || within.is_some_and(|w| w[a] != w[b]) {
                    continue;
                }
                let open = (1.0 - step.cross_h as f64 / 25.0).max(ACROSS);
                let weight = open * spacing_km / step.km as f64;
                match votes.iter_mut().find(|v| v.0 == owner[b]) {
                    Some(v) => v.1 += weight,
                    None => votes.push((owner[b], weight)),
                }
            }
            let own = votes.iter().find(|v| v.0 == owner[a]).map_or(0.0, |v| v.1);
            // The small margin keeps even splits from flipping back and forth.
            if let Some(best) = votes.iter().filter(|v| v.1 > own + 0.05).max_by(|p, q| p.1.total_cmp(&q.1).then(q.0.cmp(&p.0))) {
                owner[a] = best.0;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
}

/// A connected part of the land with one owner.
pub struct Piece {
    pub owner: u16,
    pub cells: Vec<u32>,
}

/// All connected parts with the same `label` (`None` = not part of anything), by lowest cell,
/// and the part each cell is in (`u32::MAX` = none).
pub fn pieces(ground: &Ground, label: impl Fn(usize) -> Option<u16>) -> (Vec<Piece>, Vec<u32>) {
    let n = ground.grid.n;
    let mut piece_of = vec![u32::MAX; n];
    let mut out: Vec<Piece> = Vec::new();
    for start in 0..n {
        let Some(owner) = label(start) else { continue };
        if piece_of[start] != u32::MAX {
            continue;
        }
        let mut cells = vec![start as u32];
        piece_of[start] = out.len() as u32;
        let mut next = 0;
        while next < cells.len() {
            for &b in ground.grid.neighbors(cells[next] as usize) {
                if piece_of[b as usize] == u32::MAX && label(b as usize) == Some(owner) {
                    piece_of[b as usize] = out.len() as u32;
                    cells.push(b);
                }
            }
            next += 1;
        }
        out.push(Piece { owner, cells });
    }
    (out, piece_of)
}

/// Give every piece that `keep` refuses to the neighbour with the longest shared edge, or to
/// nobody if it has none. `within` as for [`relax`].
pub fn absorb(ground: &Ground, owner: &mut [u16], within: Option<&[u16]>, keep: impl Fn(&Piece) -> bool) {
    // Absorbing can join or strand other pieces, so look again; a few rounds settle it.
    for _ in 0..8 {
        let (all, _) = pieces(ground, |a| ground.cells[a].is_land.then_some(owner[a]));
        let mut changed = false;
        for piece in all.iter().filter(|p| !keep(p)) {
            let mut touch: Vec<(u16, u32)> = Vec::new();
            for &a in &piece.cells {
                for &b in ground.grid.neighbors(a as usize) {
                    let o = owner[b as usize];
                    if o == piece.owner || !ground.cells[b as usize].is_land || within.is_some_and(|w| w[a as usize] != w[b as usize]) {
                        continue;
                    }
                    match touch.iter_mut().find(|t| t.0 == o) {
                        Some(t) => t.1 += 1,
                        None => touch.push((o, 1)),
                    }
                }
            }
            let to = touch.iter().max_by_key(|t| (t.1, std::cmp::Reverse(t.0))).map_or(NOBODY, |t| t.0);
            if to != piece.owner {
                piece.cells.iter().for_each(|&a| owner[a as usize] = to);
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
}

/// The continents and islands.
pub struct Landmasses {
    /// Which one each cell is on (`u32::MAX` = sea).
    pub of: Vec<u32>,
    size: Vec<usize>,
}

impl Landmasses {
    pub fn new(ground: &Ground) -> Landmasses {
        let (all, of) = pieces(ground, |a| ground.cells[a].is_land.then_some(0));
        Landmasses { of, size: all.iter().map(|p| p.cells.len()).collect() }
    }

    /// Is the piece an entire island (or continent)?
    pub fn is_whole(&self, piece: &Piece) -> bool {
        self.size[self.of[piece.cells[0] as usize] as usize] == piece.cells.len()
    }
}
