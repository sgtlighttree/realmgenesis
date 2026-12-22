# proto-erosion: Prototype: finer unlatticed erosion solve

Status: **replaced by `proto-ages`** (s10; see the session log). Was: not started (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it. Exception: Matt has just asked "Are we sure we're using the best foundational terrain gen algorithms right now? Not opposed to an overhaul or a major revision", so for your task the erosion algorithm is open. Task name: `proto-erosion`.

Goal: build a rival to our erosion solve so that Matt can compare pictures. Today: implicit stream power (Braun–Willett, n = 1) with single-direction D8/Rho8 routing on a cube-sphere lattice of about 31 km cells ("canonical" 320), 20 steps over 30 Myr, then a light refinement on finer grids. The known faults are lattice-aligned rivers, relief that is too gentle, low channel concavity, and detail below 31 km that is mostly interpolation.

You own: a new crate `crates/rg-erosion-lab`, an example in it that writes hillshade and river PNGs of a region and of the whole globe, and `docs/design/erosion-lab.md`. Do not edit `rg-erosion`; depend on it if that helps. The lead is changing it now.

Try at least three improvements behind one common interface, on the same input (the current tectonic heights and uplift for a seed):
1. An irregular mesh (blue-noise points on the sphere with a Delaunay or k-nearest graph) in place of the lattice.
2. A coarse-to-fine multigrid cascade that really erodes at each level, up to the finest resolution that is affordable (aim for ~5–8 km cells globally), with position-keyed detail so that coarse levels stay consistent.
3. Either multiple-flow-direction or D-infinity routing with the implicit solve adapted to it, or an analytical or semi-analytical steady-state stream-power solution (check Tzathas et al. 2024 and newer work at the source).
Hillslope processes (a threshold slope or nonlinear diffusion) should be included, because stream power alone leaves knife ridges at fine cells.

Measure time and memory at each resolution, and compare with the current solver using the same statistics (`crates/rg-pipeline/examples/common/metrics.rs` and `rg-erosion/src/stats.rs`: slopes, Hack exponent, concavity, orientation bias of the river directions) plus drainage agreement between resolutions. Make side-by-side PNGs with identical colours and lighting, look at them, and judge honestly which is better and why, and whether it is worth replacing the current solver or adopting single parts of it. Report the absolute paths. If nothing beats it, say so.
