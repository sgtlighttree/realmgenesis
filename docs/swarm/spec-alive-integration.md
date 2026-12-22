# spec-alive-integration: Spec: alive-world data model and UI

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `spec-alive-integration`.

Goal: the design that ties the ROADMAP's "alive world" layer together: data model, world-file storage, editing, generation order, commands and UI, plus specs for the parts nobody is building today (roads and sea routes, trade, provinces, religions, markers such as waterfalls and volcanoes, labels, and an outline for military, diplomacy and heraldry).

You own: `docs/design/alive-world.md` and `docs/design/alive-world-roads-and-provinces.md`. Specs only, no code.

Three other agents are building crates in parallel: `rg-names` (languages and names), `rg-settle` (habitability, population, settlements, ports) and `rg-realms` (cultures, states, borders, painted overrides). Run `git fetch` now and then and read what they land on the shared branch, so that your integration matches their real types; list any mismatch between them with a proposed fix.

Read `docs/research/2026-11-02-alive-world-features.md`, `docs/ARCHITECTURE.md` (especially the determinism contract and the rule that committed things are stored and never re-derived), `crates/rg-pipeline/src/{lib,file}.rs`, `crates/rg-world/src/lib.rs`, `crates/rg-app/src/{commands,history,worldgen,app}.rs`, `crates/rg-app/src/ui/`, `docs/lineage/tcotg-v2-findings.md` (it asks for a gazetteer that a story engine can read: terrain, climate, neighbours, distances and travel times by mode, routes, bearings) and V1's engineering notes.

Cover: stable ids; which data is committed, which is edited and which is derived; what happens to towns and borders when terrain is regenerated underneath them; the schema change with backward compatibility; undo; generation order with progress and cancel; the gazetteer export as JSON with an example; road and sea-route algorithms (cost, reuse of existing roads, bridges, passes, ferries) with checked historical travel speeds; provinces; trade; markers derived from the physics; label placement on the globe and the map; panel layouts as text wireframes; performance budgets; a staged build order in which each stage shows Matt something new in the app; tests; risks. End with the decisions only Matt can make, each with your recommendation. Then attack your own design as a hostile reviewer would and record what you changed.
