# Terrain controls (2026-12-31)

Matt: "I do think the Gaea style terrain controllers can really help shape the chaos of real life terrain and help dial down desired features, but it is not a default thing for the user to play with, just an advanced feature." So: plain sliders, folded away, no node graph. This file is kept current; "State" at the end says how far it is.

## What the author gets

Under **Close-ups** in the Land tab, folded: **Advanced: shape of the land**. Presets, some sliders, a small picture of the land in view that follows them, "Back to natural". Each slider is a trait of the land that appears when you zoom in. In its natural place the land is exactly today's, bit for bit.

## One set for the whole world

- `rg_regional::LandShape`, plain numbers from -1 to 1 (0 = natural), in `WorldParams::shape`. A new world of the same author keeps it, as it keeps mountains by hand; "New world" starts natural.
- In the file: header `shape`, only written if it isn't natural. Older files read as natural, older apps ignore it. The schema stays.
- **Each close-up knows the shape it was made with** (`CloseUp::shape`, optional in its header entry). The finest ones (50 km) take their land from the close-up around them, so they take its shape too, not the world's.
- Undo: part of the land's history (`Snapshot`), one step per drag.

**Close-ups that exist** when a slider moves: those that came by themselves go and are made again with the new shape. Kept ones stay as they are (they are the author's), and the list offers to make them again.

**Seams.** Two squares meet without a seam because the solver makes nearly the same land in both, and that needs the same settings. One set for the whole world gives that. Only next to a kept one with older settings do two different lands meet; they pass into each other over 3% of the square's size (`rg_geo::layered`), as a close-up passes into the planet.

**Settings per place** (not built) would need: a field on the sphere instead of numbers (strokes with soft edges, as the climate by hand has), read at each sample's direction. Everything a slider changes is already an array over the window (`Rules`, `Rock`, floors, ice), so the solver could take it; squares would still meet, because both read the same field. What is missing is the brush, its place in the file, and the rule that close-ups touched by a stroke are made again.

**What stays true at every setting:** the planet's coast, its lakes and large rivers, and heights averaged over a planet cell. The solve holds these itself (`given`, `agree`, `crossings`). Glaciers may only let the sea in where they do at the natural setting.
