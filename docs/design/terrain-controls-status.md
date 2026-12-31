# Terrain controls: where it stopped (2026-12-31, 09:50 UTC)

The design is in [terrain-controls.md](terrain-controls.md). Work stopped here because Matt asked to slow down. Everything is on the branch `swarm/knobs`, rebased onto `1ef7fba`. **Nothing of it is on `claude/determined-bell-57z80n`, and the branch was not pushed.**

**The last commit has not been compiled.** It holds two small changes in `rg-app` made after trying the panel (below, "Known problems" 1 and 2). The commit before it (`4048790`) compiles and is clean under clippy.

## Done and checked (at `4048790`)

- The solve with eight traits, seven presets, the rough version too (`rg-regional/src/shape.rs`, `bake.rs`, `floors.rs`, `ice.rs`, `fabric.rs`, `strata.rs`, `evolve.rs`, `closer.rs`).
- World file, close-ups that know their shape, preview, contact sheets (`rg-pipeline/src/close_up.rs`, `file.rs`, `terrain_controls.rs`, `examples/terrain_controls.rs`).
- The panel and what follows from it (`rg-app/src/ui/terrain_controls.rs`, `land_shape.rs`, hooks in `close_ups.rs`, `detail.rs`, `documents.rs`, `history.rs`, `ui/close_ups.rs`).
- `cargo test`: `rg-regional` 20 passed, `rg-app` 47 passed. Clippy with `-D warnings` clean for `rg-regional`, `rg-pipeline`, `rg-app`.
- Natural land is the old land bit for bit: `regional_bake` before and after, pictures, 16-bit heights and statistics, 150 km at 512², at (-43.5, -7.5) and (38, -108) of seed 1.
- `world_hash --same`: all 209 lines as before. That run was before the rebase.
- By mouse under Xvfb: the fold opens, the preview shows the land in view and looks like the real close-up, the preset "Canyon country" sets the sliders and the preview follows in about 8 s on a busy machine.

## Not checked

- `rg-pipeline` tests: stopped after 11 had passed, none failed. The three that matter here had not run: `a_rough_version_comes_first` (now with a shape too), `made_from_a_world`, `a_world_keeps_the_shape_of_its_land`.
- By mouse: dragging a slider, ⌘Z, "Back to natural", save and open, automatic close-ups made again, a kept one marked and made again.

## Known problems

1. **Automatic close-ups were not made again after a change.** `land_shape::follow` waited until `Arc::get_mut` gave the world, which never happens because the clouds hold a `Weak` to it. Changed to `Arc::strong_count(w) == 1`; that this cures it has not been seen yet.
2. The preview scrolled out of sight at the lower sliders. It now floats beside the panel then (`picture` and `paint` in `ui/terrain_controls.rs`); not compiled, never seen.
3. Looks, matters of taste: "Ice ages" at 100 leaves a somewhat ragged dark trough beside its lake; "Uplifted blocks" at 100 raised the highest peak at (38, -108) from 5400 to 7400 m while the mean height stayed.

## Left, in order

1. Compile `rg-app`, look at problems 1 and 2 with the mouse, then the rest of "Not checked".
2. Tests of `rg-pipeline` (over 20 minutes on two busy cores) and `rg-app`, clippy for all three.
3. Rebase, run `world_hash --same` before and after, land.
4. For HANDOFF and ROADMAP: the feature, and settings per place as a possible next step (the design says what they need).

## Commands

```
cargo clippy --release -p rg-regional -p rg-pipeline -p rg-app --all-targets -- -D warnings
cargo test --release -p rg-pipeline
RG_CACHE=<dir> cargo run --release -p rg-pipeline --example terrain_controls -- 1 38 -108 150 512 out.png presets
RG_CACHE=<dir> cargo run --release -p rg-pipeline --example regional_bake -- 1 38 -108 150 512 out
```

The app by mouse: `Xvfb :92 -screen 0 1600x1000x24`, then `DISPLAY=:92 XDG_RUNTIME_DIR=/tmp HOME=<empty dir> RG_LAT=38 RG_LON=-108 RG_DIST=1.03 realmgenesis <file.rgworld>` (give the file as an argument; `RG_WELCOME` must not be set, not even to 0). Clicks and the wheel through `xdotool` work. Land tab, then the fold below "Detail by itself when I zoom in". The first detail takes minutes: about 2.5 to get ready and 2 for the close-up on a busy machine.
