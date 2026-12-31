# Move, turn and resize a landmass

Status: **being built** (2026-12-31, branch `swarm/move-land`). Follows section 6 of `terrain-by-hand.md`, and answers the review that put it off ("it resamples crust, history and plates, and it rewrites strokes for good, so its `enabled` switch can't undo it").

**Goal:** in the Land tab, click a landmass, drag it elsewhere, turn it, make it 50-200% as large; "Apply changes" builds the world. Nothing that looks like a scar where it was or where it lands.

## 1. The idea

The planet's crust is worked out as always, with the land in its old place. Then the land is **lifted off and set down**, before the coast's shelves are made and before anything erodes:

1. *Lifted:* where it was, the program works out the sea floor that would be there without it (the same formulas, ages, ridges and volcanoes as every other sea floor). So no hole has to be filled.
2. *Set down:* crust, rough heights and the uplift history (mountains with their ages, rock, folds) are read from the old place. No history is made up.
3. *Then nature goes on as usual:* shelves and slopes from the new coast, the climate in the new place, rivers, ice, lakes, people.

So a seam can't show: erosion hasn't run yet when the land arrives. The sea level and the plates stay as they are.

## 2. What is stored

`Shape::Move(Move)` in `ByHand::edits`, among mountains and rivers, in the order they were made.

```
Move { land: Region, from: DVec3, to: DVec3, turn_deg: f64, size: f64 }
```

- `land`: the landmass **and the sea around it**, up to halfway to other land and at most 400 km out. A yes/no per cell of a 78 km grid, stored as run lengths (a few kB). The cut runs through water, so a coast that differs a little at a finer preset is never cut.
- **Which land moves is decided for whole landmasses:** one that lies mostly inside `land` moves, others stay. Islands near the coast come along because the sea around it does. An island that is nearer to other land stays.
- `from` / `to`: its middle before and after. `turn_deg` clockwise about its middle. `size` 0.5-2.
- The way there is a rotation of the globe (north stays north unless `turn_deg` says otherwise) and then a stereographic scaling. That keeps shapes true at any size and never wraps around the planet, even for a supercontinent. Seen from its middle a large continent gains a little less than `size` at its edges.

**Nothing else is rewritten.** Strokes made before the move stay stored where they were drawn; `ByHand::placed` says where they are now. Switch the move off and everything is back. That answers the review.

## 3. Strokes on it

- **Mountains, rivers, lakes** made before the move and lying mostly on that land go with it, and grow with it. Made after it: they lie where they were drawn.
- **Coast strokes** made before it: they shape the land before it is lifted, so they go along by themselves. Made after it (`Stroke::after` = number of the last move): taken back to where that piece of land came from, then carried over with it. Painting new land where the moved land used to be isn't possible yet; the app says so.
- **Climate strokes** and **towns, borders and names by hand** stay in their places on the globe: climate and people come anew.

## 4. Where it lands

- **On sea:** its own coast, shelf and trench come along; from 200 to 500 km out they fade into the sea floor that is there.
- **On other land:** the two become one landmass. Where they overlap, each place is a mix of both histories by how deep it lies inside each one, so that ranges run out instead of ending at a line; then rivers carve it as one. No new range rises at the seam (that would be a story the author didn't ask for; a range can be drawn).
- **Imported maps:** land from a map can't be moved this way (the map itself can, under Coasts), and nothing can land on it. The app says so and the edit is left out.

## 5. Nothing changes far away

Erosion takes the climate of the unmoved world on every landmass that the move doesn't touch, and the new one on those it does. The solver is local, so other continents stay as they were. The final climate is worked out honestly for the whole planet.

## 6. In the code

| Part | Where |
|---|---|
| `Move`, `Region`, the mapping, `placed`, finding a landmass | `rg-tectonics/src/by_hand/landmass.rs` |
| lifting and setting down of crust and heights | `rg-tectonics/src/moved.rs`, called in `lib.rs::build` |
| the same for the uplift history | `rg-erosion/src/moved.rs`, called in `solver.rs` |
| climate old and new | `rg-pipeline/src/lib.rs::erode_canonical` |
| window | `rg-app/src/ui/landmass.rs` |

## 7. Progress

- [ ] core, [ ] tests, [ ] example `move_land`, [ ] window
