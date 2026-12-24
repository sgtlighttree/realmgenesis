//! One solver for everything the climate carries around: heat, moisture and ocean currents.
//!
//! Each of them is a balance per cell, `diag * v = w*v_west + e*v_east + n*v_north + s*v_south
//! + rhs`, with all four couplings positive and `diag` at least their sum. Sweeping whole rows,
//! then whole columns, solves that quickly even where the wind crosses many cells.

/// The couplings of every cell to its neighbours. Row 0 is the northernmost.
#[derive(Clone)]
pub struct Balance {
    pub w: usize,
    pub h: usize,
    pub diag: Vec<f32>,
    pub west: Vec<f32>,
    pub east: Vec<f32>,
    pub north: Vec<f32>,
    pub south: Vec<f32>,
    pub rhs: Vec<f32>,
}

impl Balance {
    pub fn new(w: usize, h: usize) -> Self {
        let zero = vec![0.0; w * h];
        Self { w, h, diag: zero.clone(), west: zero.clone(), east: zero.clone(), north: zero.clone(), south: zero.clone(), rhs: zero }
    }

    /// One pass over the rows and one over the columns, improving `v` in place.
    pub fn sweep(&self, v: &mut [f32], room: &mut Room) {
        self.rows(v, room);
        self.columns(v, room);
    }

    /// Better than plain sweeps where far places depend on each other: what the sweeps leave
    /// over is solved on a grid of half the size, and so on (multigrid).
    pub fn solve(&self, v: &mut [f32], stack: &mut Stack, cycles: usize) {
        let mut levels = std::mem::take(&mut stack.0);
        for (k, level) in levels.iter_mut().enumerate() {
            // The couplings are the same for every cycle.
            level.fits(self, k);
        }
        for k in 0..levels.len() {
            let (finer, this) = levels.split_at_mut(k);
            let from = finer.last().map_or(self, |l| &l.balance);
            this[0].gather(from);
        }
        for _ in 0..cycles {
            self.cycle(v, &mut levels, &mut stack.1);
        }
        stack.0 = levels;
    }

    fn cycle(&self, v: &mut [f32], below: &mut [Level], room: &mut Room) {
        self.sweep(v, room);
        let Some((next, rest)) = below.split_first_mut() else {
            for _ in 0..3 {
                self.sweep(v, room);
            }
            return;
        };
        let (w, cw) = (self.w, next.balance.w);
        next.balance.rhs.fill(0.0);
        for y in 0..self.h {
            let row = y * w;
            for x in 0..w {
                let i = row + x;
                let mut left = self.rhs[i] - self.diag[i] * v[i]
                    + self.west[i] * v[if x > 0 { i - 1 } else { row + w - 1 }]
                    + self.east[i] * v[if x + 1 < w { i + 1 } else { row }];
                if y > 0 {
                    left += self.north[i] * v[i - w];
                }
                if y + 1 < self.h {
                    left += self.south[i] * v[i + w];
                }
                next.balance.rhs[y / 2 * cw + x / 2] += left;
            }
        }
        let mut fix = std::mem::take(&mut next.fix);
        fix.fill(0.0);
        next.balance.cycle(&mut fix, rest, room);
        for y in 0..self.h {
            for x in 0..w {
                v[y * w + x] += fix[y / 2 * cw + x / 2];
            }
        }
        next.fix = fix;
        self.sweep(v, room);
    }

    /// Every row at once: a chain that closes on itself around the globe (Thomas algorithm, with
    /// Sherman-Morrison for the link between the last and the first cell).
    fn rows(&self, v: &mut [f32], room: &mut Room) {
        let (w, h) = (self.w, self.h);
        for y in 0..h {
            let row = y * w;
            let (above, below) = (if y > 0 { row - w } else { row }, if y + 1 < h { row + w } else { row });
            let (c, d, q) = (&mut room.a[..w], &mut room.b[..w], &mut room.c[..w]);
            let west0 = self.west[row];
            let east1 = self.east[row + w - 1];
            let gamma = -self.diag[row];
            for x in 0..w {
                let i = row + x;
                let rhs = self.rhs[i] + self.north[i] * v[above + x] + self.south[i] * v[below + x];
                let mut diag = self.diag[i];
                let mut u = 0.0;
                if x == 0 {
                    diag -= gamma;
                    u = gamma;
                }
                if x == w - 1 {
                    diag -= west0 * east1 / gamma;
                    u = -east1;
                }
                let (cp, dp, qp) = if x > 0 { (c[x - 1], d[x - 1], q[x - 1]) } else { (0.0, 0.0, 0.0) };
                let a = if x > 0 { self.west[i] } else { 0.0 };
                let m = 1.0 / (diag - a * cp);
                c[x] = self.east[i] * m;
                d[x] = (rhs + a * dp) * m;
                q[x] = (u + a * qp) * m;
            }
            for x in (0..w - 1).rev() {
                d[x] += c[x] * d[x + 1];
                q[x] += c[x] * q[x + 1];
            }
            let k = -west0 / gamma;
            let f = (d[0] + k * d[w - 1]) / (1.0 + q[0] + k * q[w - 1]);
            for x in 0..w {
                v[row + x] = d[x] - f * q[x];
            }
        }
    }

    /// Every column, all of them side by side (so memory is read in order).
    fn columns(&self, v: &mut [f32], room: &mut Room) {
        let (w, h) = (self.w, self.h);
        let (c, d) = (&mut room.a, &mut room.b);
        for y in 0..h {
            let row = y * w;
            for x in 0..w {
                let i = row + x;
                let (xw, xe) = (if x > 0 { i - 1 } else { row + w - 1 }, if x + 1 < w { i + 1 } else { row });
                let rhs = self.rhs[i] + self.west[i] * v[xw] + self.east[i] * v[xe];
                let (cp, dp, a) = if y > 0 { (c[i - w], d[i - w], self.north[i]) } else { (0.0, 0.0, 0.0) };
                let m = 1.0 / (self.diag[i] - a * cp);
                c[i] = self.south[i] * m;
                d[i] = (rhs + a * dp) * m;
            }
        }
        v[(h - 1) * w..].copy_from_slice(&d[(h - 1) * w..h * w]);
        for y in (0..h - 1).rev() {
            for i in y * w..(y + 1) * w {
                v[i] = d[i] + c[i] * v[i + w];
            }
        }
    }
}

/// The coarser copies [`Balance::solve`] works with.
pub struct Stack(Vec<Level>, Room);

struct Level {
    balance: Balance,
    fix: Vec<f32>,
}

impl Stack {
    pub fn new(w: usize, h: usize) -> Self {
        let mut levels = Vec::new();
        let (mut lw, mut lh) = (w, h);
        while lw % 2 == 0 && lw > 24 && lh > 8 {
            (lw, lh) = (lw / 2, lh.div_ceil(2));
            levels.push(Level { balance: Balance::new(lw, lh), fix: vec![0.0; lw * lh] });
        }
        Self(levels, Room::new(w, h))
    }
}

impl Level {
    fn fits(&self, finest: &Balance, k: usize) {
        assert_eq!(self.balance.w, finest.w >> (k + 1), "stack made for another grid");
    }

    /// Four cells become one: their balances are added up, and what they exchange among
    /// themselves drops out.
    fn gather(&mut self, from: &Balance) {
        let c = &mut self.balance;
        for f in [&mut c.diag, &mut c.west, &mut c.east, &mut c.north, &mut c.south] {
            f.fill(0.0);
        }
        for y in 0..from.h {
            for x in 0..from.w {
                let (i, j) = (y * from.w + x, y / 2 * c.w + x / 2);
                c.diag[j] += from.diag[i];
                if x % 2 == 0 {
                    c.west[j] += from.west[i];
                    c.diag[j] -= from.east[i];
                } else {
                    c.east[j] += from.east[i];
                    c.diag[j] -= from.west[i];
                }
                if y % 2 == 0 {
                    c.north[j] += from.north[i];
                    if y + 1 < from.h {
                        c.diag[j] -= from.south[i];
                    }
                } else {
                    c.south[j] += from.south[i];
                    c.diag[j] -= from.north[i];
                }
            }
        }
    }
}

/// Work space of a sweep, kept between sweeps.
pub struct Room {
    a: Vec<f32>,
    b: Vec<f32>,
    c: Vec<f32>,
}

impl Room {
    pub fn new(w: usize, h: usize) -> Self {
        Self { a: vec![0.0; w * h], b: vec![0.0; w * h], c: vec![0.0; w] }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Any mix of couplings: after enough sweeps every cell's balance closes.
    #[test]
    fn sweeps_close_every_balance() {
        let (w, h) = (24, 12);
        let mut b = Balance::new(w, h);
        let mut r = 7u32;
        let mut rnd = || {
            r = r.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (r >> 8) as f32 / (1u32 << 24) as f32
        };
        for i in 0..w * h {
            (b.west[i], b.east[i]) = (rnd() * 3.0, rnd());
            b.north[i] = if i < w { 0.0 } else { rnd() };
            b.south[i] = if i >= w * (h - 1) { 0.0 } else { rnd() * 2.0 };
            b.diag[i] = b.west[i] + b.east[i] + b.north[i] + b.south[i] + 0.2;
            b.rhs[i] = rnd();
        }
        let mut v = vec![0.0; w * h];
        let mut room = Room::new(w, h);
        for _ in 0..60 {
            b.sweep(&mut v, &mut room);
        }
        for i in 0..w * h {
            let (x, row) = (i % w, i / w * w);
            let mut sum = b.rhs[i] + b.west[i] * v[row + (x + w - 1) % w] + b.east[i] * v[row + (x + 1) % w];
            if i >= w {
                sum += b.north[i] * v[i - w];
            }
            if i < w * (h - 1) {
                sum += b.south[i] * v[i + w];
            }
            assert!((sum - b.diag[i] * v[i]).abs() < 1e-3, "cell {i}: {sum} against {}", b.diag[i] * v[i]);
        }
    }
}
