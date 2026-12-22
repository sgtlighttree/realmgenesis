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

  Not caused by s09's conditioning (same height hash with `RG_COND_OFF`).
  **Trigger: gentle land, not pits** (first guess corrected). Test dome, res 128, 100 km/px: relief of 0.1 of the grey range → 97–98% of samples off, with or without pits; relief 0.2 and up → 0 off. The steep s07 test dome could never show it. Klerga V1 measured r 1.0000 in s07; V2 is unchecked.
  Mechanism (consistent with this, not traced step by step): the inverted uplift is a steady state only for one exact river network. When a river moves between steps, uplift sized for a big river acts on a small one.
  **Fixed:** exact land (pin 1, freedom 0) is put back to its imported height after every step (`hold` in `solve_full_with_progress`, booked as uplift in the mass budget). Stand-in at 320: r 1.0000, 0% off. New test `exact_holds_on_a_gentle_pitted_map`: fails without the fix (8,522 of 8,764 samples off), passes with it. **Not covered:** the feathered edge (pin < 1) and Guided (freedom > 0), which its ±tolerance clamp still bounds.
- **s09's env knobs are gone.** `condition.rs` now fills shallow pits (≤ 40 m, as measured in s09) and gives a *steering* angle keyed to the position on the globe; `Network::route` follows the bent downhill direction with a carried offset (D8-LTD idea), only ever to a lower neighbour. `refine.rs` uses the same steering, so High to Ultra get it too. At Normal the routing copy is carved for 3 Myr first, otherwise parallel rivers on a smooth slope never merge.
- **River shape on the stand-in** ("straight" = runs of 8+ steps in one lattice direction; zigzag = a turn of 85°+):

  | | straight 320 | zigzag 320 | straight 640 | zigzag 640 |
  |---|---|---|---|---|
  | s09 prototype | 3.6% | 16.1% | 24.7% | 1.0% |
  | now | 5.5% | 10.7% | 10.4% | 8.1% |

  Mixed at Normal, clearly better above it. Lakes on the import rose from 7.0% to 8.0% of land at 320, because the heights are now the drawn ones. Overlap of big rivers between 320 and 640 on this import: 52% (procedural worlds: 59–64%, s04). Matt has not judged the look.
- At 640 the heights still differ from the import by > 1% on 27% of land (r 0.996): that is `refine`'s own carving, not the drift.
- **Build slots could test the wrong code** (found by the river-lines agent): worktrees share artifact names in a shared target folder. `slot.sh` now forces a rebuild when the worktree changes. Slot results from before 14:15 UTC are suspect unless repeated.
- Baseline hashes (procedural seed 1, Normal): height `7e2a9be6efc7aa86`, drainage `28fb28e57b8fa3b4`, lakes `d06a03862908ebe7`, 11,955 rivers.

## Swarm
Matt asked for a swarm on the roadmap, then whether the terrain foundations are right at all. 20 agents started, hit the 5-hour limit while still reading, and produced no files. Briefs and order: `docs/swarm/README.md`. Matt's cap from now on: 4–5 at a time.

## Foundations review (Matt's question)
Three independent reviews: `docs/research/2026-12-22-foundations-survey.md` (literature), `docs/research/2026-12-22-foundations-audit.md` (hostile audit of ours; ablations still running), `docs/design/clean-sheet-terrain.md` (designed without seeing ours, then compared).

They agree:
- **Keep** the skeleton: plates fitted to coasts, implicit stream power, canonical solve then refine, lakes, import, ocean floor.
- **Overhaul one thing first: what drives the land.** Uplift is one smooth bump along active boundaries on a constant 0.15 mm/yr, held for ~10× longer than the land needs to adjust. So the result forgets its start: the plateaus, rifts and old belts in `relief.rs` are erased, and every quiet continent is the same dome.
- Then, in order: crust thickness and isostasy, sediment (Hergarten 2020 fits our solver at ~12% extra cost; lakes are the risk), routing without the lattice's 45° bias, better refinement (Schott 2024, MIT).

**Next test:** `proto-ages` (running) gives each belt an age and compares pictures. It replaces the briefs `proto-tectonic-history` and `proto-erosion`. Go or no-go is Matt's call from the pictures.
