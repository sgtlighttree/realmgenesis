# names: Alive world: name generator

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `names`.

Goal: item 2 of the ROADMAP's "alive world" layer: a name generator with our own phoneme grammars (do not copy Azgaar's or anyone else's name lists). Read `docs/research/2026-11-02-alive-world-features.md` first, including its licence notes. mewo2's language generator is MIT and may be a source of ideas with attribution.

You own: a new crate `crates/rg-names` (no dependency on other rg crates unless truly needed) and `docs/design/names.md`.

Requirements:
- A `Language` built from a seed: phoneme inventory, syllable structure, allowed clusters, sound changes, stress, spelling rules, and a small lexicon of morphemes with meanings (river, mountain, coast, new, old, fort, king…) so place names in one language share recognisable parts.
- Related languages: derive a daughter language from a parent by sound changes, so neighbouring cultures sound related.
- Names for settlements, rivers, mountains, seas, regions, states, peoples and persons, each with a short gloss of its meaning where it has one.
- Uniqueness inside a world, length limits, a filter for awkward or offensive results (design it carefully: small, documented, and without listing slurs in plain view in the docs), and plain ASCII transliteration next to the display spelling.
- Deterministic by (world seed, culture id, feature key), independent of the order names are asked for, so adding one town never renames the others.
- A handful of hand-tuned presets with clearly different flavours, described by sound and not modelled on real ethnic groups in the docs.

Add an example that prints a sample sheet, read 200+ generated names per preset yourself, and iterate until they are pronounceable and distinct. Include a sample sheet in the design doc. Tests: determinism, order independence, uniqueness, and a pronounceability check.
