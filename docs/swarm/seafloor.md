# seafloor: R3b ocean floor fabric

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `seafloor`.

Goal: design and build ROADMAP item R3b, the open-ocean seafloor: ridge–transform segmentation, fracture zones that trail from the transforms, abyssal hills parallel to the local ridge, and seamount chains. It replaces the "unnatural blobs and trenches" Matt complained about. It builds on R3's fitted plates and on ridges mirrored from rifted coasts.

You own: a new `crates/rg-tectonics/src/seafloor.rs`, `docs/design/open-ocean-seafloor.md`, and a new probe `crates/rg-pipeline/examples/probe_seafloor.rs` (writes a bathymetry hillshade PNG and prints statistics). Allowed small hooks: `rg-tectonics/src/{lib.rs,relief.rs}` (one call, one or two parameters) and the parameter's save/load in `rg-pipeline/src/file.rs`. The parameter must default to 0/off so worlds stay byte-identical.

Start by reading `rg-tectonics/src/{plates,relief,crust,coast,fit}.rs`, `docs/design/coastline-conditioning.md`, `docs/design/terrain-model.md` and `examples/probe_bathymetry.rs`. Write the design doc first (what is modelled, the amplitudes and spacings with checked sources, how it stays consistent between resolution 320 and 640, how the circular validation noted in the ROADMAP is avoided by checking against quantities that were not tuned), land it, then build. Fabric smaller than the grid cell must be filtered out, not aliased. Judge it with your own eyes by reading the PNGs at two seeds, not by numbers alone, and keep before/after PNGs in your scratch folder. Report their absolute paths.
