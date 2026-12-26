//! Lines and distances on a flat grid of the page: outlines of land and lakes, contours, and how
//! far everything is from the coast.

use crate::layers::par_rows;
use glam::DVec2;

/// Values at the corners of squares, `step` points apart, covering the map and a little around it.
#[derive(Clone, Debug)]
pub struct Grid {
    pub cols: usize,
    pub rows: usize,
    pub step: f64,
    /// Where the first value is on the page.
    pub from: DVec2,
    pub data: Vec<f32>,
}

impl Grid {
    pub fn fill(from: DVec2, to: DVec2, step: f64, f: impl Fn(DVec2) -> f32 + Sync) -> Self {
        let [cols, rows] = ((to - from) / step).ceil().to_array().map(|v| v as usize + 1);
        let mut data = vec![0.0; cols * rows];
        par_rows(&mut data, cols, |y, row| {
            for (x, v) in row.iter_mut().enumerate() {
                *v = f(from + DVec2::new(x as f64, y as f64) * step);
            }
        });
        Self { cols, rows, step, from, data }
    }

    /// The same grid with other values.
    pub fn map(&self, f: impl Fn(usize) -> f32) -> Self {
        Self { data: (0..self.data.len()).map(f).collect(), ..*self }
    }

    pub fn at(&self, k: usize) -> DVec2 {
        self.from + DVec2::new((k % self.cols) as f64, (k / self.cols) as f64) * self.step
    }

    pub fn nearest(&self, p: DVec2) -> usize {
        let q = ((p - self.from) / self.step).round();
        let x = q.x.clamp(0.0, self.cols as f64 - 1.0) as usize;
        let y = q.y.clamp(0.0, self.rows as f64 - 1.0) as usize;
        y * self.cols + x
    }

    pub fn get(&self, p: DVec2) -> f32 {
        self.data[self.nearest(p)]
    }

    /// Blurred, about as far as `reach` points. Three passes of a moving mean are close to a bell curve.
    pub fn blurred(&self, reach: f64) -> Self {
        let r = (reach / self.step).round() as usize;
        if r == 0 {
            return self.clone();
        }
        let mut out = self.clone();
        for _ in 0..3 {
            out.data = turned_mean(&out.data, self.cols, self.rows, r);
            out.data = turned_mean(&out.data, self.rows, self.cols, r);
        }
        out
    }

    /// The closed outlines of where the value is over `level`, **with the inside on the left as
    /// seen on the page**. The grid's edge counts as outside, so areas end there.
    pub fn outlines(&self, level: f32) -> Vec<Vec<DVec2>> {
        // One more row and column of "outside" on every side.
        let (cols, rows) = (self.cols + 2, self.rows + 2);
        let value = |x: usize, y: usize| if x == 0 || y == 0 || x + 1 == cols || y + 1 == rows { f32::NEG_INFINITY } else { self.data[(y - 1) * self.cols + x - 1] - level };
        // Edges have numbers: 2k to the right of corner k, 2k + 1 below it.
        let across = |x: usize, y: usize| 2 * (y * cols + x);
        let down = |x: usize, y: usize| 2 * (y * cols + x) + 1;
        let mut next = vec![u32::MAX; 2 * cols * rows];
        let mut starts = Vec::new();
        for y in 0..rows - 1 {
            for x in 0..cols - 1 {
                let v = [value(x, y), value(x + 1, y), value(x + 1, y + 1), value(x, y + 1)];
                let inside = v.map(|v| v > 0.0);
                if inside == [false; 4] || inside == [true; 4] {
                    continue;
                }
                let edge = [across(x, y), down(x + 1, y), across(x, y + 1), down(x, y)];
                let saddle = inside[0] == inside[2] && inside[1] == inside[3];
                let middle = v.iter().map(|v| v.max(-1.0e6)).sum::<f32>() > 0.0;
                for k in 0..4 {
                    // Clockwise on the page. Where the walk leaves the inside, the outline comes
                    // in; it goes on to where the walk enters again.
                    if inside[k] && !inside[(k + 1) % 4] {
                        let end = if saddle {
                            if middle { k + 1 } else { k + 3 }
                        } else {
                            (1..4).map(|s| k + s).find(|s| !inside[s % 4] && inside[(s + 1) % 4]).unwrap_or(k)
                        };
                        next[edge[end % 4]] = edge[k] as u32;
                        starts.push(edge[end % 4]);
                    }
                }
            }
        }
        let point = |edge: usize| {
            let k = edge / 2;
            let (x, y) = (k % cols, k / cols);
            let (x2, y2) = if edge.is_multiple_of(2) { (x + 1, y) } else { (x, y + 1) };
            let (a, b) = (value(x, y), value(x2, y2));
            // The part of the way at which the value passes the level.
            let t = if a.is_infinite() { 1.0 } else if b.is_infinite() { 0.0 } else { (a / (a - b)) as f64 };
            let a = DVec2::new(x as f64 - 1.0, y as f64 - 1.0);
            let b = DVec2::new(x2 as f64 - 1.0, y2 as f64 - 1.0);
            self.from + a.lerp(b, t) * self.step
        };
        let mut out = Vec::new();
        for start in starts {
            let mut ring = Vec::new();
            let mut at = start;
            while next[at] != u32::MAX {
                ring.push(point(at));
                at = std::mem::replace(&mut next[at], u32::MAX) as usize;
            }
            if ring.len() > 2 {
                out.push(ring);
            }
        }
        out
    }

    /// How far each place is from the nearest one with `on`, in points.
    pub fn distance(&self, on: impl Fn(usize) -> bool) -> Self {
        const FAR: f64 = 1.0e12;
        // Felzenszwalb and Huttenlocher: first along the columns, then along the rows, the lower
        // envelope of parabolas.
        let mut d: Vec<f64> = (0..self.data.len()).map(|k| if on(k) { 0.0 } else { FAR }).collect();
        let mut line = Vec::new();
        for x in 0..self.cols {
            line.clear();
            line.extend((0..self.rows).map(|y| d[y * self.cols + x]));
            for (y, v) in envelope(&line).into_iter().enumerate() {
                d[y * self.cols + x] = v;
            }
        }
        for row in d.chunks_mut(self.cols) {
            let out = envelope(row);
            row.copy_from_slice(&out);
        }
        self.map(|k| (d[k].sqrt() * self.step).min(1.0e6) as f32)
    }
}

/// The mean over `2 r + 1` values along each row, with rows and columns swapped in the result.
fn turned_mean(data: &[f32], cols: usize, rows: usize, r: usize) -> Vec<f32> {
    let mut out = vec![0.0; data.len()];
    for (y, row) in data.chunks(cols).enumerate() {
        let get = |x: i64| row[x.clamp(0, cols as i64 - 1) as usize] as f64;
        let r = r as i64;
        let mut sum: f64 = (-r..=r).map(get).sum();
        for x in 0..cols {
            out[x * rows + y] = (sum / (2 * r + 1) as f64) as f32;
            sum += get(x as i64 + r + 1) - get(x as i64 - r);
        }
    }
    out
}

/// For every place `q` the least of `f[p] + (q - p)²`.
fn envelope(f: &[f64]) -> Vec<f64> {
    let mut hull: Vec<(usize, f64)> = Vec::new(); // a parabola and where it begins to be the lowest
    for q in 0..f.len() {
        let mut from = f64::NEG_INFINITY;
        while let Some(&(p, begins)) = hull.last() {
            from = ((f[q] + (q * q) as f64) - (f[p] + (p * p) as f64)) / (2.0 * (q - p) as f64);
            if from > begins {
                break;
            }
            hull.pop();
            from = f64::NEG_INFINITY;
        }
        hull.push((q, from));
    }
    let mut k = 0;
    (0..f.len())
        .map(|q| {
            while k + 1 < hull.len() && hull[k + 1].1 < q as f64 {
                k += 1;
            }
            let p = hull[k].0;
            f[p] + (q as f64 - p as f64) * (q as f64 - p as f64)
        })
        .collect()
}

/// Area inside a closed line; negative when it runs the other way.
pub fn area(ring: &[DVec2]) -> f64 {
    (0..ring.len()).map(|k| ring[k].perp_dot(ring[(k + 1) % ring.len()])).sum::<f64>() * 0.5
}

/// Without the points that lie within `by` of the line through the others (Douglas-Peucker).
pub fn simpler(line: &[DVec2], by: f64) -> Vec<DVec2> {
    if line.len() < 3 {
        return line.to_vec();
    }
    let mut keep = vec![false; line.len()];
    keep[0] = true;
    keep[line.len() - 1] = true;
    let mut todo = vec![(0, line.len() - 1)];
    // A closed line begins and ends at one place: cut it at the point farthest from there.
    if line[0].distance(line[line.len() - 1]) < by * 4.0 {
        let far = (0..line.len()).max_by(|&a, &b| line[0].distance_squared(line[a]).total_cmp(&line[0].distance_squared(line[b]))).unwrap_or(0);
        keep[far] = true;
        todo = vec![(0, far), (far, line.len() - 1)];
    }
    while let Some((a, b)) = todo.pop() {
        if b <= a + 1 {
            continue;
        }
        let along = (line[b] - line[a]).normalize_or_zero();
        let off = |k: usize| {
            let v = line[k] - line[a];
            if along == DVec2::ZERO { v.length() } else { v.perp_dot(along).abs() }
        };
        let far = (a + 1..b).max_by(|&p, &q| off(p).total_cmp(&off(q))).unwrap_or(a + 1);
        if off(far) > by {
            keep[far] = true;
            todo.push((a, far));
            todo.push((far, b));
        }
    }
    line.iter().zip(keep).filter(|p| p.1).map(|p| *p.0).collect()
}

/// Points along a line, `step` apart, the first and the last included.
pub fn even(line: &[DVec2], step: f64) -> Vec<DVec2> {
    let length: f64 = line.windows(2).map(|p| p[0].distance(p[1])).sum();
    if line.len() < 2 || length <= 0.0 {
        return line.to_vec();
    }
    let count = (length / step).ceil().max(1.0) as usize;
    let mut out = Vec::with_capacity(count + 1);
    let (mut k, mut before) = (0, 0.0);
    for i in 0..=count {
        let want = length * i as f64 / count as f64;
        while k + 2 < line.len() && before + line[k].distance(line[k + 1]) < want {
            before += line[k].distance(line[k + 1]);
            k += 1;
        }
        let piece = line[k].distance(line[k + 1]);
        out.push(line[k].lerp(line[k + 1], if piece > 0.0 { ((want - before) / piece).clamp(0.0, 1.0) } else { 0.0 }));
    }
    out
}

/// Each point moved to the mean of those around it. The ends stay.
pub fn calmer(line: &[DVec2], times: usize) -> Vec<DVec2> {
    let mut out = line.to_vec();
    for _ in 0..times {
        let was = out.clone();
        for k in 1..was.len().saturating_sub(1) {
            out[k] = (was[k - 1] + was[k] * 2.0 + was[k + 1]) * 0.25;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn disc() -> Grid {
        Grid::fill(DVec2::ZERO, DVec2::new(40.0, 30.0), 0.5, |p| 10.0 - p.distance(DVec2::new(20.0, 15.0)) as f32)
    }

    #[test]
    fn outlines_close_and_have_the_right_size() {
        let rings = disc().outlines(0.0);
        assert_eq!(rings.len(), 1);
        assert!((area(&rings[0]).abs() - 314.2).abs() < 1.5, "{}", area(&rings[0]));
        // The edge of the page closes an area too, and a hole runs the other way.
        let hole = disc().map(|k| -disc().data[k]).outlines(0.0);
        assert_eq!(hole.len(), 2);
        assert!((hole.iter().map(|r| area(r)).sum::<f64>().abs() - (40.0 * 30.0 - 314.2)).abs() < 3.0);
        assert!(area(&hole[0]) * area(&hole[1]) < 0.0);
        assert!(area(&rings[0]) < 0.0, "with y down, the inside on the left is counter-clockwise");
        assert!((simpler(&rings[0], 0.2).len() as f64) < rings[0].len() as f64 * 0.5);
    }

    #[test]
    fn distances_are_true() {
        let g = disc();
        let d = g.distance(|k| g.data[k] > 0.0);
        for (p, want) in [(DVec2::new(20.0, 15.0), 0.0), (DVec2::new(35.0, 15.0), 5.0), (DVec2::new(20.0, 1.0), 4.0)] {
            assert!((d.get(p) as f64 - want).abs() < 0.6, "{p}: {}", d.get(p));
        }
        let none = g.distance(|_| false);
        assert!(none.data.iter().all(|&v| v > 1.0e5));
    }

    #[test]
    fn even_points_keep_the_ends() {
        let line = [DVec2::ZERO, DVec2::new(10.0, 0.0), DVec2::new(10.0, 5.0)];
        let e = even(&line, 1.0);
        assert_eq!((e.len(), e[0], e[15]), (16, line[0], line[2]));
        assert!(e.windows(2).all(|p| (p[0].distance(p[1]) - 1.0).abs() < 1e-9));
        assert_eq!(calmer(&e, 3)[0], line[0]);
    }
}
