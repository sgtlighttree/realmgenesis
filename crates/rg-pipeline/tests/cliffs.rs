//! Steep edges of high ground must not run along the cells of the grid.

/// How many cell edges have a step of `least` metres or more, and how many of them are part of
/// four or more in a row along the grid, all falling to the same side.
fn cliffs(height_m: &rg_geo::CubeField<f32>, least: f32) -> (usize, usize) {
    let res = height_m.res as usize + 1; // samples along a side, both edges included
    let (mut all, mut straight) = (0, 0);
    for face in height_m.data.chunks(res * res) {
        for (across, along) in [(1, res), (res, 1)] {
            for x in 0..res - 1 {
                let (mut run, mut way_before) = (0, 0);
                for y in 0..res {
                    let at = x * across + y * along;
                    let (a, b) = (face[at], face[at + across]);
                    let way = if a <= 0.0 || b <= 0.0 || (a - b).abs() < least { 0 } else if a > b { 1 } else { -1 };
                    run = if way == 0 { 0 } else if way == way_before { run + 1 } else { 1 };
                    way_before = way;
                    all += (way != 0) as usize;
                    straight += match run {
                        0..4 => 0,
                        4 => 4, // the three before it count too
                        _ => 1,
                    };
                }
            }
        }
    }
    (all, straight)
}

/// Rivers of the fine grid once ate back into high ground so many metres per cell. That left
/// tablelands with the outline of an octagon, their walls 1.5 km high.
#[test]
fn high_ground_has_no_edges_along_the_grid() {
    let (mut all, mut straight) = (0, 0);
    for seed in [1, 50] {
        let mut p = rg_pipeline::WorldParams::default();
        p.tectonics.seed = seed;
        p.tectonics.res = 640;
        p.erosion.canonical_res = 160;
        let world = rg_pipeline::generate(&p);
        let (a, s) = cliffs(&world.tectonics.height_m, 1100.0);
        println!("seed {seed}: {a} cell edges are cliffs, {s} in straight walls");
        (all, straight) = (all + a, straight + s);
    }
    // 340 of 3,647; with the old rule 754 of 5,739.
    assert!(straight < 500, "{straight} of {all}");
}
