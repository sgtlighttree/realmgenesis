# s10 (2026-12-22, cloud): s09 follow-up, the "Exact" drift bug, agent swarm

Branch: `claude/determined-bell-57z80n`, started from `fda2114` (the V2 tip on `claude/peaceful-brahmagupta-rkl4y0`, which is untouched). The Klerga maps are only on Matt's Mac, so tests here use a synthetic stand-in (2048×1024, 8-bit, smooth ramps, soft ranges, shallow noise pits, four drawn basins).

## Findings
- **CI on `fda2114`:** tests and clippy passed. Runs show "cancelled" only because of the macOS job: "The configuration 'macos-14-arm64-us-default' is not supported". The runner label needs a newer macOS (not changed yet).
- **Why the app's rivers ignored s09's conditioning (confirmed by reading the code):** above Normal, `refine()` builds its own `Network` (no `wander`), fills with the plain flood, and its rivers replace the canonical ones. At Normal the conditioned path is used.
- **Second problem with the prototype:** its random receiver is keyed on the node index (`unit_hash(seed, i)`), so Normal and Ultra would draw different rivers. It needs a position-keyed choice.
- **BUG: "Exact" imports drift when the map has many small pits and lakes are on.** Stand-in map, res 320, pinned dry land against the import:

  | erosion steps | r | off by > 1% of max height |
  |---|---|---|
  | 1 | 1.0000 | 0% |
  | 2 | 0.9979 | 1.5% |
  | 3 | 0.9586 | 13% |
  | 5 | 0.8011 | 54% |
  | 10 | 0.4512 | 88% |
  | 20 (default) | 0.2901 | 90% |
  | 20, lakes off | 0.9992 | 1.7% |

  Not caused by s09's conditioning (same height hash with `RG_COND_OFF`). Likely mechanism (not proven): the inverted uplift is a steady state only for one exact river network; rounding flips a receiver, a river moves, and uplift sized for a big river then acts on a small one. The existing test (`inverted_uplift_holds_the_surface`) passes because its world is smooth. Klerga V1 measured r 1.0000 in s07; V2 is unchecked.
  **Planned fix:** hold exact land (freedom 0) at its imported height after every step, so its network can't change; add a pitted-map test.
- Baseline hashes (procedural seed 1, Normal): height `7e2a9be6efc7aa86`, drainage `28fb28e57b8fa3b4`, lakes `d06a03862908ebe7`, 11,955 rivers.

## Swarm
Matt asked for a swarm on the roadmap, then whether the terrain foundations are right at all. 20 agents started, hit the 5-hour limit while still reading, and produced no files. Briefs and order: `docs/swarm/README.md`. Matt's cap from now on: 4–5 at a time.
