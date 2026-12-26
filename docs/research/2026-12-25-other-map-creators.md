# What other map creators can do, and what we lack

2026-12-25, for the roadmap (Matt: "near feature parity with other map creators"). Read from the makers' own pages; none of the programs was tried by hand. Ours was checked in the code.

**Read:** Azgaar's Fantasy Map Generator ([changelog](https://github.com/Azgaar/Fantasy-Map-Generator/wiki/Changelog), [interface](https://github.com/Azgaar/Fantasy-Map-Generator/wiki/User-Interface), [tutorial](https://github.com/Azgaar/Fantasy-Map-Generator/wiki/Quick-Start-Tutorial)), [World Orogen 3.0](https://orogen.studio/generate) and [its evolution tool](https://orogen.studio/evolution), [Fantasy Planet Painter 2.0](https://fantasyplanetpainter.com/features/), [Wonderdraft](https://www.wonderdraft.net/), [Inkarnate](https://inkarnate.com/), [Worldographer](https://worldographer.com/), [Gaea](https://quadspinner.com/Gaea/Features) and [the plans for Gaea 3](https://www.cgchannel.com/2025/12/quadspinner-unveils-gaea-3-0/).

## Who is near us

- **World Orogen** (free, browser, GPL-3.0: ideas only): plates, erosion, climate with winds and currents, rocks, ores, food; globe and ten projections; exports to 16,384 px. No towns, states or names mentioned.
- **Fantasy Planet Painter 2.0** (Steam): paints heights on a planet in layers; eleven projections; countries, towns, roads, fifteen map styles. What it generates can't be edited by hand yet, and one region can't be refined yet, by its own list.
- **Azgaar's** (free, browser and desktop): the richest peoples of all, every detail editable, now with economy, journeys, battles, seasons and an assistant that reads the map and proposes changes with your own AI key. It works on a flat map of cells; a globe is only a view.
- **Wonderdraft, Inkarnate, Worldographer**: drawing by hand with symbols and labels. Inkarnate names 25,000 assets.
- **Gaea**: single landscapes, not planets. Gaea 3 plans drawn rivers and roads.

## Side by side

(As of 2026-12-25, before the seven steps. Where we are now: `ROADMAP.md`.)

| | Others | RealmGenesis |
|---|---|---|
| Whole planet, no seams, physics behind it | Orogen, Planet Painter | yes |
| Peoples on that planet, editable by hand | Azgaar's (on a flat map) | yes |
| Real terrain from the planet down to 150 m with its own rivers | none of them says so | yes, close-ups |
| Heights, SVG and GeoJSON out | several | yes |
| **Raise mountains, draw rivers** | all but Orogen (which edits plates) | **no** |
| **Map looks** (atlas, parchment, ink …) | Azgaar's, Planet Painter 15, Orogen 16 palettes, Wonderdraft | **no**, one look |
| **Symbols for mountains and forests** | Azgaar's, Wonderdraft, Inkarnate, Worldographer | **no**, only towns and landmarks |
| **Labels by hand**: place, size, curve, font | Azgaar's, Wonderdraft, Inkarnate | **no**: renaming only |
| **Finished picture** with title, scale bar, legend, frame | Planet Painter and others | **no**: SVG and screenshots |
| **Map projections** | Orogen 10, Planet Painter 11 | **2** (plate carrée; a regional one in exports) |
| **Search, measuring, scale bar, autosave** | Azgaar's | **no** |
| **Several layers at once**, own order and strength | Azgaar's | **no**: one at a time |
| **Winds, currents, the months** shown | Azgaar's, Orogen | **computed, not shown** |
| **Warmer here, wetter there** by hand | Azgaar's | **no**, only for the whole planet |
| Hex or square grid | Azgaar's, Worldographer | no |
| Rocks, ores, food | Orogen; goods in Azgaar's | trade only |
| Tiles for game engines; vegetation and water masks | Gaea | land, lake, river masks |
| An agent that changes the map | Azgaar's assistant | reads only |

What people ask for: at Inkarnate, [a river tool](https://feedback.inkarnate.com/p/river-tool), [resizing](https://feedback.inkarnate.com/p/shrinking-land-mass) and [turning](https://feedback.inkarnate.com/p/rotate-land-mass) a landmass, [editing the world as a globe](https://feedback.inkarnate.com/feature-requests/p/edit-world-map-as-interactive-globe) with maps linked from world to city. The last one is what we already are.
