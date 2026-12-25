# Review of terrain-by-hand.md (2026-12-26, fresh reader)

**Verdict: go with changes.** Steering the physics is right and fits the code. But the design has nine gaps where edits get lost, doubled or damaged, and the first version is too big. I only read code and ran nothing. Points marked (reasoned) follow from the code but need a test.
Paths: T = rg-erosion/src/transient.rs, RA = refine_aged.rs, S = solver.rs, L = lakes.rs (same folder); § = the design.

**Fix before building that part**
1. **Close-ups lose drawn rivers; §7.6 "nothing special needed" is wrong.** The bake builds its water from its own cells plus rivers entering the window (rg-regional/src/bake.rs:90). It routes freely; the planet's rivers are only a first guess (`guide`, :580). A source inside the window loses its extra 20,000 km², and the course can drift. → Pass forced courses and source water into `PlanetInput`; test with the source inside a window.
2. **Forced receivers can form a circle, which drops cells silently (reasoned).** `build_stack` only visits cells that run out somewhere. If a line stops in a bowl whose lowest rim is on the source side, "finds its own way" (§4.1) leads back over the chain. `follow_map` already needed a repair loop for this (condition.rs:141). → Work out the whole way to the sea or a lake once, keep it off its own chain, and assert `stack.len() == n`.
3. **The lake step ignores the river network.** `lakes::compute` routes by steepest descent itself (L:141) and is called in the solver, S:910 and RA:405. A chain cell beside a lower hollow drains into it, or lies under a closed lake and becomes a sink, so the river ends there. It also never sees the source water, so an end lake can dry up. → Give it forced receivers, extra inflow and fixed lake levels. Drawn lakes need this too.
4. **Ranges over water are counted twice.** §7.3 puts rough heights into the snapshot. On oceanic crust `history` takes that height as the uplift total (T:318-320), then §7.4 adds the edit's uplift. → Use the edit-free height there, and add edit uplift outside that early return.
5. **Rivers drawn uphill become dams.** The solver lifts each bed to at least a plain's slope above the next (T:839): about 0.36 m/km at 20,000 km², so ~360 m after 1,000 km. A source on a low coast would stand as a wall above its neighbours (reasoned); §4.2 only talks of lowering. → Check when drawn: if the source is below that profile, say so and offer to reverse the line or start it higher.
6. **Height steering can run away or chase a moving target.**
   - Closed plateaus are picked once, before round 1, from the first amplitude (T:630). A too-strong guess turns a range into a closed plateau.
   - Inland seas are decided at rounds 10, 12 and 15 of 20 (T:861, 882). The last round corrects nothing (T:938).
   - Glaciers wear up to 4x faster, and heights above 5 km are squeezed. A basin asked for below its river's profile can never be met: it keeps sinking and may become an inland sea.
   → Start from a fitted guess, recompute provinces, cap the amplitude, limit basins to the river profile, freeze by about round 9, and report the height reached.
7. **Imported land: §10 is too narrow.** Every heightmap layer is held fixed, guided ones too (S:772, 848; `Given::holds`), so a river can't lower it. Rough heights added there would change the import that the steady solver holds. → Mask edits by the import weight, and refuse or clip rivers at its edge.
8. **Drawn coasts contradict "a range makes land" (§3).** With strict coasts the mask decides land and sea, and tests guard it (`strict_coasts_survive_erosion`). → Add no land there; tell the author to use the coast brush.
9. **The app can lose unsaved edits.** `Work::of` takes land settings from the made world and only coasts from the current settings (rg-app/src/documents.rs, `Work::of`). `same_edits` and `not_in_world` don't know `by_hand` either. An edit made since the last Generate would not count as unsaved. → Put this on the UI list.

**Same at every preset**
10. **§10's "only itself at finer presets" is wrong.** Finer grids read uplift from Normal's 31 km cells (RA:133-144), then pull averages over ~3 cells back to Normal (RA:371-374). A 40 km range stays blurred. → Evaluate edit uplift from the line on the fine grid, or set a 60 km minimum.
11. **The river course can differ per preset.** "Cheapest way over land" is undefined, and fine coasts have other inlets. → Cost = distance from the line only. Choose the mouth at Normal and hand it on. Leave chain cells out of the pull-back, or Normal's valley appears beside the fine one (reasoned).
12. **Range × river:** `drain_along` lowers whole cells (T:554), so a gorge is a 31 km notch at Normal, and the steering then raises the crest beside it. → Leave cells near a chain out of the height measurement.
13. **Across a sea:** "the line's own mouth" is never defined. → End at the first real sea; warn about the rest and don't draw it.
14. **"Highest cell" is a 31 km average.** Peaks at Ultra and in close-ups will stand higher than the number typed. → Say so in the UI.

**Claims to correct**
15. **§8 "nothing far away" doesn't hold.** A diverted river changes discharge, and so heights, along its whole old and new basin. Joining an island to land switches off its own ranges (T:249). → Promise "outside the touched river basins", measure it, and compute island size without edits. The clean climate also needs edit-free tectonic heights, inside `erode_canonical`, because close-ups rerun it (regional.rs).
16. **Source water leaks into stored `drainage_km2`,** which towns, landmarks and trade read. Exactly 20,000 km² is also the display threshold, and that is a slider up to 200,000. → Always list drawn courses as rivers, and keep the extra water out of the stored area.
17. **Lakes under ~3,900 km² are hidden** (layers.rs:304). → Exempt drawn ones, as map lakes are.

**Fine as designed:** JSON keeps f64 exactly (`float_roundtrip` in rg-pipeline and rg-world), the schema bump is right, and poles and cube edges are safe if chains use `grid.neighbors` and distances are taken on the sphere. Use `DetMath`, skip every new step when no edit applies, and check with `world_hash --same`.

**Cut from the first version**
- **Move:** it resamples crust, history and plates, and it rewrites strokes for good, so its `enabled` switch can't undo it. Leave the variant out of the file format until it has its own design.
- **Hills, "large" rivers and rivers joining drawn lakes.**
- **Order:** ranges, plateaus and basins with points 4, 6-10, 14 and 15; then one river to the sea with 1-3, 5, 11-13 and 16; then lakes with 17.
