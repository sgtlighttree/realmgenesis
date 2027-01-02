# validation: Drainage and shelf validation probes

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `validation`.

Goal: pay down ROADMAP "Validation debt" (terrain item 7) and give items 4 and 5 (endorheic share, slope–area concavity) trustworthy measurements. Measurement only: do not change how terrain is generated.

You own: new examples `crates/rg-pipeline/examples/probe_drainage_laws.rs` and `probe_margins.rs`, a new helper file `crates/rg-pipeline/examples/common/drainage.rs`, and `docs/research/validation-drainage-and-margins.md`.

Measure on the final committed surface:
- Horton–Strahler bifurcation, length and area ratios; Tokunaga self-similarity; Hack exponent; per-basin hypsometric integral; channel concavity (θ) and steepness by log-binned slope–area and by χ analysis; sinuosity; junction angles; endorheic share of land by climate class.
- Shelf width and depth at the shelf break, continental slope gradient and rise, for passive and active margins separately.

For every metric find Earth reference ranges from sources you actually read (cite them; mark anything you could not verify), state the scale at which they were measured, and explain whether our ~31 km cells can fairly be compared with them. `examples/earth_reference.rs` shows how the project already samples real Earth tiles; if the network allows it, extend that approach in your own files so that Earth and our worlds go through the same code.

Also validate the probes themselves with synthetic networks of known answer (for example a perfect Tokunaga tree or an analytic steady-state profile) as unit tests. Run seeds 1 to 5 at Normal, put the resulting table in the doc, rank the gaps by how much a viewer would notice them, and say which ROADMAP item would fix each.
