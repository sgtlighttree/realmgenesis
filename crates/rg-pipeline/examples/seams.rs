//! How well rivers pass from one close-up to the next: `seams <world.rgworld> <lat> <lon>`. Makes one of
//! 150 km with four of 50 km beside each other in it, and counts the streams that stop or start at a seam. Then whether the rivers in the finer ones have as much
//! water as in the one around them.
use rg_geo::{layered, Window};
use rg_pipeline::close_up::{self, CloseUp};
use std::sync::Arc;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let bytes = std::fs::read(&a[0]).unwrap();
    let mut world = rg_pipeline::file::from_file(&rg_world::WorldFile::read_from(&bytes[..]).unwrap()).unwrap();
    let (lat, lon): (f64, f64) = (a[1].parse().unwrap(), a[2].parse().unwrap());
    let radius = world.params.tectonics.radius_m;
    world.close_ups.clear();
    let ready = close_up::prepare(&world, &|_| true).unwrap();
    let first = Window::new(lat, lon, 150_000.0, close_up::SAMPLES, radius);
    let middle = 0.5 * (first.n - 1) as f64;
    let by = 0.375 * 50_000.0 / first.cell_m();
    let beside = [(-by, -by), (by, -by), (-by, by), (by, by)].map(|(x, y)| Window { centre: first.dir(middle + x, middle + y), size_m: 50_000.0, ..first });
    for w in std::iter::once(first).chain(beside) {
        let c: CloseUp = close_up::make(&world, &ready, w, &|_| true).unwrap();
        world.close_ups.push(Arc::new(c));
    }
    let all = &world.close_ups;
    let lines = close_up::rivers(&world);
    let shows = |d| layered(all.iter().map(|c| &c.window), d).map(|l| l.main());
    // How far to the nearest other line, m, and how much land feeds it there.
    let nearest = |k: usize, d: glam::DVec3| {
        let others = lines.iter().enumerate().filter(|(j, _)| *j != k).flat_map(|(_, l)| &l.1[1..l.1.len() - 1]);
        others.map(|p| (p.dir.distance(d) * radius, p.area_km2)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap()
    };
    let (mut stop, mut start, mut crossing) = (0, 0, 0);
    for (k, (of, l)) in lines.iter().enumerate() {
        let n = l.len();
        crossing += (shows(l[n - 2].dir) != Some(*of)) as usize;
        for (what, end, beyond) in [("stops", l[n - 2], l[n - 1]), ("starts", l[1], l[0])] {
            let cut = shows(beyond.dir) != Some(*of) && shows(end.dir) == Some(*of);
            let (far, area) = nearest(k, end.dir);
            if cut && far > 60.0 && (what == "stops" || end.area_km2 > 6.0) {
                *(if what == "stops" { &mut stop } else { &mut start }) += 1;
                println!("{what} in {of}, {:.1} km²; nearest line {far:.0} m away with {area:.1} km²", end.area_km2);
            }
        }
    }
    println!("{} lines, {crossing} go on in the next; {stop} stop at a seam, {start} start there", lines.len());
    for (k, c) in all.iter().enumerate().skip(1) {
        let n = c.window.n as i64;
        let around = |(x, y): (f64, f64)| (0..441).map(move |j| (x as i64 + j % 21 - 10, y as i64 + j / 21 - 10));
        let (mut same, mut points, mut worst) = (0, 0, (1.0f32, 0.0));
        for p in all[0].rivers().iter().flat_map(|l| &l[1..l.len() - 1]).filter(|p| p.area_km2 > 60.0) {
            let inner = |&(x, y): &(f64, f64)| x.min(y).min((n - 1) as f64 - x.max(y)) > 0.1 * n as f64;
            let Some(at) = c.window.place(p.dir).filter(inner) else { continue };
            let most = around(at).map(|(x, y)| c.drainage_km2[(y * n + x) as usize]).fold(0.0, f32::max);
            points += 1;
            same += (most > 0.8 * p.area_km2) as usize;
            if most / p.area_km2 < worst.0 {
                worst = (most / p.area_km2, p.area_km2);
            }
        }
        println!("square {k}: {same} of {points} points on larger rivers have their water; worst {:.2} of {:.0} km²", worst.0, worst.1);
    }
}
