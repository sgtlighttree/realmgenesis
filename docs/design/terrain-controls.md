# Terrain controls (2026-12-31)

Matt: "I do think the Gaea style terrain controllers can really help shape the chaos of real life terrain and help dial down desired features, but it is not a default thing for the user to play with, just an advanced feature." So: plain sliders, folded away, no node graph. This file is kept current; "State" at the end says how far it is.

## What the author gets

Under **Close-ups** in the Land tab, folded: **Advanced: shape of the land**. Presets, some sliders, a small picture of the land in view that follows them, "Back to natural". Each slider is a trait of the land that appears when you zoom in. In its natural place the land is exactly today's, bit for bit.

![Presets at two places](img/regional/terrain-controls-presets.jpg)

| Slider | -100 | 100 | What it changes in the solve |
|---|---|---|---|
| Slopes | gentle, rounded | steep, sharp | the steepest wall, soil creep, how water cuts near the crests |
| Side valleys | few | countless | the land that feeds the smallest stream |
| Valley floors | (from 0) | wide and flat | `floors::widen`: rivers have cut away the feet of the hills |
| Rock layers | even rock | long ridges | how much hard and soft layers differ (`fabric.rs`) |
| Cliffs and ledges | (from 0) | table mountains | flat hard layers by height (`strata.rs`) |
| Uplifted blocks | one upland | separate mountains | uneven uplift, and breaks along the blocks |
| Ice ages | never any ice | deep valleys, lakes | thickness and width of the glaciers, a snow line up to 500 m lower |
| Lowlands | flat | hilly | the relief of plains; mountains stay |

**Tried and dropped:** a slider of its own for faults (hardly visible, now part of the blocks), and narrower valley floors than natural (no visible change: most are narrow already).

**Learned by looking:** wider floors made by filling valleys up drowned the side valleys; cutting the hills' feet away works. Deeper lowland valleys turned into reservoirs where there had been ice, so ice digs less there. More ice drew the sea inland; now ice above "usual" stops 5 m above the sea.

## One set for the whole world

- `rg_regional::LandShape`, whole numbers from -100 to 100 (0 = natural, so files hold it exactly), in `WorldParams::shape`. A new world of the same author keeps it, as it keeps mountains by hand; "New world" starts natural.
- In the file: header `shape`, only written if it isn't natural. Older files read as natural, older apps ignore it. The schema stays.
- **Each close-up knows the shape it was made with** (`CloseUp::shape`, optional in its header entry). The finest ones (50 km) take their land from the close-up around them, so they take its shape too, not the world's.
- Undo: part of the land's history (`Snapshot`), one step per drag.

**Close-ups that exist** when a slider moves: those that came by themselves are made again with the new shape, where the view shows them. The old one stays until the new one arrives, better than the bare planet (`rg-app/src/land_shape.rs::is_stale`). Kept ones stay as they are (they are the author's), and the list offers to make them again.

**Seams.** Two squares meet without a seam because the solver makes nearly the same land in both, and that needs the same settings. One set for the whole world gives that. Only next to a kept one with older settings do two different lands meet; they pass into each other over 3% of the square's size (`rg_geo::layered`), as a close-up passes into the planet.

**Settings per place** (not built) would need: a field on the sphere instead of numbers (strokes with soft edges, as the climate by hand has), read at each sample's direction. Everything a slider changes is already an array over the window (`Rules`, `Rock`, floors, ice), so the solver could take it; squares would still meet, because both read the same field. What is missing is the brush, its place in the file, and the rule that close-ups touched by a stroke are made again.

**What stays true at every setting:** the planet's coast, its lakes and large rivers, and heights averaged over a planet cell. The solve holds these itself (`given`, `agree`, `crossings`). Glaciers may only let the sea in where they do at the natural setting.

## Preview

A square of 100 km around the middle of the view at 224 samples, made on a thread (`land_shape::preview`), again whenever a slider or the view has moved. It has no detail finer than about 450 m, so it shows the kind of land, not the real valleys. It takes about 2.7 s on two cloud cores that nobody else uses (0.6 s of that to read the planet), 7 s on busy ones. Automatic detail waits while it runs.

`cargo run -p rg-pipeline --release --example terrain_controls -- <seed> <lat> <lon> <km> <samples> <out.png> [names | presets | slopes=60,ice=100]` writes contact sheets like the one above.

## State

- Built: the solve with eight traits, seven presets, file, undo, the panel, preview, "make again" for kept close-ups (landed 2027-01-01). Not tried by mouse: making a kept one again, saving and opening with another shape (the file has a test).
- Checked by tests: coasts, lakes, edges, block means (within 8% of the relief, 12% with everything at its most) and falling rivers at both ends of every slider (`rg-regional/src/tests.rs`).
- Not built: settings per place (above).
