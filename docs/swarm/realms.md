# realms: Alive world: cultures and states

Status: **done** (2026-12-23): `crates/rg-realms`, `docs/design/cultures-and-states.md`.

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `realms`.

Goal: items 4 and 5 of the ROADMAP's "alive world" layer: cultures by cost-weighted spreading, then states and borders. Borders are procedural by default and editable (settled decision).

You own: a new crate `crates/rg-realms`, an example `crates/rg-pipeline/examples/realms_map.rs` (PNG of cultures and of states with borders), and `docs/design/cultures-and-states.md`.

Start with `docs/research/2026-11-02-alive-world-features.md` (Azgaar's and mewo2's generators are MIT and may be ported with attribution), `docs/lineage/tcotg-v2-findings.md` and `docs/lineage/roadmap-v2-tcotg-era.md` ("claims → borders": a border is land inside editable claim polygons, overlaps go to the nearest settlement, the rest is fuzzy frontier), and V1's lessons in `docs/lineage/v1-engineering-notes.md`.

Requirements:
- Culture hearths from habitability, spreading with a travel cost that depends on biome, slope, rivers, and sea crossing for seafaring cultures; expansionism per culture; relatedness between neighbouring cultures so that a name generator (another agent's `rg-names`) can derive daughter languages.
- States growing from capitals over cost and culture, with natural borders (rivers, ridges, coasts) preferred, varied sizes, unclaimed frontier where nobody can hold land, and optional vassal or exclave cases only if they fall out naturally.
- Editing model: painted overrides and claim polygons that survive regeneration, kept as committed data separate from the procedural result.
- Borders as clean polylines between territories, exact along shared edges, so that they can be drawn and exported.
- Another agent builds `rg-settle` (population field and settlements) in parallel. Do not depend on that crate yet: take plain inputs (population field, a slice of simple settlement structs) and use a simple stand-in in your example until it lands, then switch the example over if it has.

Look at the PNGs for seeds 1 to 3 and fix what looks wrong (straight lattice borders, states crossing wide sea for no reason, spaghetti shapes). Tests: determinism, every state is connected to its capital apart from allowed overseas parts, overrides win, resolution 320 and 640 agree broadly (measure it).
