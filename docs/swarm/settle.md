# settle: Alive world: habitability and towns

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `settle`.

Goal: items 1 and 3 of the ROADMAP's "alive world" layer: population/habitability, then burgs, capitals and ports.

You own: a new crate `crates/rg-settle`, an example `crates/rg-pipeline/examples/settle_map.rs` (a PNG of habitability with settlements on it, plus statistics), and `docs/design/settlements.md`.

Start with `docs/research/2026-11-02-alive-world-features.md` (sources and licences), `crates/rg-climate/src/types.rs`, the `World` and `Hydrology` types in `crates/rg-pipeline/src/lib.rs`, and V1's lessons in `docs/lineage/v1-engineering-notes.md`. V1's fixes are worth keeping: the quota follows planet area and not mesh resolution, and there is a settlement density setting where 0 means capitals only.

Requirements:
- Habitability from climate (temperature, precipitation, Köppen), slope, elevation, fresh water (rivers and lakes) and coast access; then a carrying capacity and population density for a chosen total population and a technology level, compared with checked historical density figures.
- Settlement placement with a size hierarchy (rank–size), spacing by travel cost, attraction to river mouths, confluences, lake outlets and natural harbours, and a real harbour score from coast shape. Ports connect to water.
- Take plain inputs (cube fields and slices) rather than the whole `World`, so the crate stays small; the adapter lives in the example. The settlement type needs a stable, position-derived id that names can be keyed on.
- Another agent builds cultures and states in `rg-realms` in parallel and will consume a population field and a list of settlements: publish your public types early (land a compiling skeleton with documented types first) and keep them stable.
- The same seed at resolution 320 and 640 should give largely the same major towns; measure and report the overlap.

Look at the PNGs for seeds 1 to 3 and fix what looks wrong. Tests: determinism, no settlement in the sea or in lakes, spacing, density 0 behaviour, population sums to the target.
