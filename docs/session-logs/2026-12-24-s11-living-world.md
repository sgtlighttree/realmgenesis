# s11: the living world, stage 1 (2026-12-24, cloud)

Matt: checkpoint PR (done, #3), "then we can start with the alive bits".

- Applied the prototype patch (now removed from `docs/swarm/patches/`, it is in the history), fixed its open points, and looked at seeds 1, 3 and 50 on globe and map, Normal, Ultra and Draft.
- **Found by comparing presets:** seed 1 had other states and town names at Ultra than at Normal. The spec had accepted that ("half the towns change place"). Decided against it: Matt chooses worlds at Normal and bakes them finer, so people now always settle on Normal's ground, which finer worlds carry along and save. Test: `a_finer_world_has_the_same_people`.
- F12's first version still showed the legend: egui takes the picture a frame or two after the request, so the overlays stay hidden until the picture is in.
- Saving is safe against crashes now (temporary file, then rename).
- The app's time estimate was far too low since the new climate (6.6 s for Normal). Scaled by what the cloud measures now (Normal 35 s, Ultra 116 s): 18 s and 138 s for the M1. **Not measured on the Mac.**
- Noticed, not touched: the sea floor takes ~46 s of an Ultra world's 116 s.

## Review of stage 1, fixed (`87c80ff`)

Suite before the fixes (`9e71ebc`): 275 passed. The reviewer found harbours on dry land on finer worlds, name lookups in unsorted lists, unchecked references in damaged files, no sample file for the format, and holes in the name filter. All fixed. `crates/rg-pipeline/tests/data/alive-1.json` now pins every stored word; `BLESS=1` rewrites it.

## Stage 2: read, rename, sounds, settings, undo (`c04ddf7`)

What was built and where it differs from the spec: alive-world.md §6.3a.

Tried in the real app under Xvfb with xdotool (seed 1, Normal, loaded from a saved world): click a state, click a town, type a name, undo, redo, follow a link, change a culture's sound and undo it, drag "towns ×" (2344 → 4884 towns, 5.2 s, panel greyed out meanwhile). Found that way: after ⌘Z the card was right but the map kept the old names until the mouse moved (no frame was asked for); fixed.

A coast stroke and a rename undone and redone in turn: right order, seen on screen.

### Review of stage 2 (fresh context), all ten findings fixed (`d7e8e48`, `9381b8b`)

The worst: ⌘Z got stuck for good on a world without people (Draft); names were worked out in two places, so finer worlds would have renamed unrelated towns; typing "25" for cultures settled the world with 2; a damaged id in the file crashed the app; redo could bring back a dead edit. The cure for most of them was one function that gives all names (§6.3a). Keys and clicks are now handled before the map is drawn, so card and map change together.
