# proto-tectonic-history: Prototype: time-stepped tectonic history

Status: **replaced by `proto-ages`** (s10; see the session log). Was: not started (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it. Exception: Matt has just asked "Are we sure we're using the best foundational terrain gen algorithms right now? Not opposed to an overhaul or a major revision", so for your task the settled choice of a tectonic *snapshot* instead of a history is reopened. Task name: `proto-tectonic-history`.

Goal: build a rival to our tectonic snapshot so that Matt can compare pictures. Today plates are a single frozen moment, and mountains are uplift belts painted by distance from plate boundaries. The rival simulates plates moving over a few hundred million years on the sphere: oceanic crust is created at ridges and ages, subduction with arcs and trenches, continental collision and suturing with crustal thickening, rifting with conjugate passive margins, terrane accretion, hotspot tracks, and old worn-down orogens as well as young ones (Cortial et al. 2019 "Procedural Tectonic Planets" is the best-known starting point; check it and later work at the source).

You own: a new crate `crates/rg-tectonic-history`, an example inside it that writes PNG maps (elevation, crust type, crustal age, crustal thickness, orogen age, plates), and `docs/design/tectonic-history.md`. Nothing else may depend on it yet. Reuse the grid and noise code from `rg-tectonics`, `rg-geo` and `rg-noise` as dependencies.

Requirements: deterministic by seed; the final state exports the fields our erosion needs (elevation before erosion, uplift rate, crust thickness and type, sea-floor age, boundary classes), so that it could later replace the snapshot; about 10 s or less on a few cores at a moderate resolution; report the measured time and memory. Think about how the user could still get a chosen land share, an imported or drawn coastline, and painted active and passive coasts, which a forward simulation makes hard: write down honest options, including running history backwards from a drawn present day.

Look at your PNGs for seeds 1 to 4 next to the current generator's (`examples/field_maps.rs` or `rg-tectonics/examples/preview.rs`), make side-by-side images, and judge honestly which looks more like a planet and why. Report the absolute paths. If it loses, say so.
