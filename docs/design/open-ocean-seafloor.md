# Open-ocean sea floor (R3b)

Status: built 2026-12-24 (s10), waiting for Matt's verdict. Picture: `img/seafloor-seed-1.jpg`. Code: `crates/rg-tectonics/src/seafloor.rs`, hooks in `relief.rs`. Drawing and numbers: `cargo run -p rg-tectonics --release --example probe_seafloor -- <seed> <out.png> [res]`.

## What was wrong

Measured against Earth (ETOPO-class 0.1° raster; plate steps from Bird 2003, PB2002):

| | Earth | before (seeds 1, 3, 50) | now |
|---|---|---|---|
| Spreading ridge | 62,000 km | 112,000-173,000 | 50,000-57,000 |
| Transform faults per km of ridge | 0.71 | 0 | 0.37-0.45 |
| Relief inside a 100 km box, 10/50/90% | 46 / 114 / 306 m | 15 / 49-61 / 160-205 | 71-78 / 118-133 / 254-277 |
| Depth 300 km from a ridge | 3,730 m | 3,960-4,330 | 3,310-3,580 |

The ridges were thin smooth lines in a spider's web (the plate fit puts a ring round every landmass), the floor between them was four times too smooth, plateaus looked like stickers and hotspot tracks like beads.

## The model

1. **Which borders spread.** Small plates ride along with the neighbour they share the longest ridge with, smallest first, until the world has as much ridge per ocean area as Earth. Those borders become transforms. The plates themselves, and so the land, don't change.
2. **One pole per stretch.** Each remaining border is halved until its parts are straight enough. A part gets a pole a quarter turn away along itself. Around that pole a place has an `along` (which circle) and an `across` (how far round).
3. **A staircase axis.** Segments of ~270 km sit at one `across` each: the mean of the border there plus a random stray. A step over 260 km is split into several. This gives offsets where the border runs obliquely, as in the equatorial Atlantic.
4. **Age** = way travelled round the pole / spreading rate, then the existing Earth-like share of each age and the GDH1 depth law. A step in the axis is a step in age all the way to the coast: a fracture zone.
5. **Grain**, fading under sediment: hills along the ridge, grooves along the flow lines, a shallow trough and a lip along fracture zones, a valley on slow axes and a crest on fast ones. Many soft grooves, few deep cuts: that is what the South Atlantic looks like at 0.1°. Every line wavers by some km and fades in and out. Roughness goes with the inverse square root of the rate (Malinverno 1991). Whatever is too narrow for the grid is left out, or widened at the same volume.
6. **Volcanoes:** hotspot tracks with uneven volcanoes, a swell at the young end and one bend; ~3,000-7,000 other seamounts over 1 km in clusters (Kim & Wessel 2011 found 8,458).
7. **Plateaus:** same area as before (5.1%, Harris et al. 2014), ragged edges, uneven tops. **Shelves** vary in width far more.

**Where two stretches meet** they spread in different directions. The first version switched from one to the other along a line, which Matt saw at once as "artificial folds and creases". Now each place takes shares of up to three stretches; the shares change over a zone about a fifth as wide as the ridge is far, along a wandering line, and where the directions disagree the grain gives way to plain roughness of the same height. Old floor far from any ridge is less striped too.

A finer preset takes the ridges over from Normal (`Normal` in `lib.rs`), like the inland seas.

## Tuned or checked

Tuned by eye and against the relief row: amplitudes in `grain`, `WANDER_M`. Taken from sources: ridge length, segment length (Macdonald et al. 1988; Tucholke & Lin 1994), seamount count, plateau area. The age distribution and the residual-depth spread are still tuned on the depth bands they are checked against, as before.

## Not done

- Transform faults are still shorter than Earth's.
- On old floor and between two stretches the relief is plain noise.
- The Plates view draws the plates' smooth borders, up to ~200 km from the staircase axis.
- Submarine canyons, deep-sea fans, guyots.
