# Agent swarm: briefs and state

One file per task: its status line, then the full brief to hand to a fresh agent. `COMMON.md` holds the shared rules; `slot.sh` (CPU slots) and `land.sh` (rebase + push to the shared branch) are copies of the scripts it names. Their paths point at the s10 container's scratch folder: edit `S=` and `BR=` (and the paths in `COMMON.md`) in a new session.

**Matt's rules (2026-12-22):** at most **4–5 agents at a time**; land finished work early. s10 started 20 at once: they used up the 5-hour limit in minutes, all while reading, and none had written a file.

## Order

1. **Foundations first** (Matt: "Are we sure we're using the best foundational terrain gen algorithms? Not opposed to an overhaul"): `foundations-survey`, `foundations-audit`, `foundations-cleansheet`. Then a verdict for Matt.
2. **Independent of that verdict:** `river-lines`, `names`, `settle`, `realms`, `export-raster`, `export-vector`, `validation`, `spec-alive-integration`, `spec-vector-sculpt`, `spec-climate-b`.
3. **Wait for the verdict** (it could make them pointless or change them): `proto-tectonic-history`, `proto-erosion`, `spec-isostasy`, `spec-sediment`, `spec-peaks-glacial`, `seafloor`, `regional`.

## State (s10, 2026-12-22)

- **Done:** `foundations-survey`, `foundations-audit`, `foundations-cleansheet`, `river-lines`, `names`, `proto-ages` (Matt said go), `settle`, `export-raster` (engine tiles left out).
- **Done (2026-12-23):** `realms`, `export-vector`, `regional`. None is in the app yet. Results: end of the s10 log.
- **Done (2026-12-24):** `seafloor` (by the lead), climate (by the lead, replaces `spec-climate-b`), `spec-peaks-glacial`, `spec-alive-integration`, reviews of climate and sea floor.
- **Running:** nothing. (`climate-coasts`: scored in s11, a third of it kept.)
- **Not started:** everything else.
