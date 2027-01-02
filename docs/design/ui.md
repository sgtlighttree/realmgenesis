# The app's shell

Matt, 2026-12-26: "right now it's just more like a dev tool than a more user friendly app." This is the plan for the window: where things are, what words it uses, and where new panels go.

## Who it is for

Someone who wants a world for a story, a game or a map, and has never heard of a plate count. They should get a world with one click, find a place, change it, and take a map away, without reading a manual. Everything that is there now stays reachable.

## Rules

1. **Plain words, no units in labels.** "Mountains: worn … jagged", not "mountain age Myr". The number is on the right of the slider, the explanation in the tooltip.
2. **Few choices first.** Each group shows three or four controls; the rest is under "More". Nothing is removed.
3. **One place for each thing.** What the world *is* is in the left panel; how you *look* at it is on the view; the thing you *clicked* has its card on the right.
4. **One main button per tab**, always visible at the foot of the panel.
5. **Developer things are in one window** (View → Developer): frames per second, timings, tiles, the log, stopping background rendering.

## The window

```
┌──────────────────────────────────────────────────────────────────────────┐
│ File Edit View Help   World·Land·Peoples·Map        [ Search a name  / ] │
├───────────────┬──────────────────────────────────────────────────────────┤
│ the tab's     │ (Globe|Map) (Satellite ▾) (Show ▾) (Measure)   ┌ card ┐  │
│ groups        │                                                │      │  │
│               │                     the planet                 └──────┘  │
│ [ main button]│ legend                             scale bar  + − N ⌂    │
├───────────────┴──────────────────────────────────────────────────────────┤
│ what is going on (with a bar)                     what is under the mouse │
└──────────────────────────────────────────────────────────────────────────┘
```

| Tab | What for | Groups | Main button |
|---|---|---|---|
| World | the planet as a whole | Shape, Climate, Detail, Earlier worlds | Make this world |
| Land | changing the ground by hand | Coasts and maps, (mountains and rivers), Close-ups | Apply my changes |
| Peoples | who lives there | Peoples, tools | – |
| Map | taking it away | (looks), Export, (for games) | – |

In brackets: what the agents of the second swarm add. **A new panel is one file in `crates/rg-app/src/ui/` with `pub fn section(app, ui)`, and one line in `ui/tabs.rs`.** It builds its controls from `ui/widgets.rs`, and what it changes goes through a `Command`.

The left panel keeps the letter H, and tabs can be opened with ⌘1 to ⌘4. The layers keep 1 to 8.

## House style (Matt, 2026-12-26)

Matt's programs share one style, each in its own colours. It was first written down for MediaSheet. RealmGenesis takes the shapes, the type and the habits; the deep-sea blues and the gold are its own. All of it is in `crates/rg-app/src/ui/theme.rs`: use its names, not numbers.

- **Type:** Atkinson Hyperlegible Next for words, JetBrains Mono for numbers that change while you look (`theme::number`, sliders, the line at the bottom). Names on the planet stay in Inter: it has every letter the languages use, and stands behind the other two for the same reason.
- **Shapes:** corners of 3 (4 for what floats). A line of one point round everything that can be pressed or typed into. Nothing grows under the pointer.
- **Gold** only for what comes next: the main button, the edge of the open tab, the edge of a popup, what is chosen on the map. **What is switched on is only lighter** (`ON`): it says how things are, not where to look.
- **Tabs sit on the panel they open** and have its colour.
- **Fields, the row of tabs and the line at the bottom are recessed** (`BG`). Only what opens over the rest throws a shadow.
- **A dot shows the state** in the line at the bottom: green, or red when something went wrong.
- Headings of groups are small capitals set wide (`theme::section`).

## Start

The app opens on a welcome screen instead of making world 1. It offers kinds of worlds (Earth-like, Islands, One great continent, Ice age, Desert world, High mountains, A blank ocean, From my own map), worlds opened lately, and work that was never saved. A kind sets the same parameters that the sliders set, with a new seed. File → New world brings the screen back; Esc closes it when there is a world.

With a file on the command line or any `RG_…` variable the app starts as before, so scripts and `.github/try-on-mac.sh` work unchanged.

While a world is made, the view shows a bar, the step in plain words and Stop.

## Everyday things

- **Search** (`/` or ⌘F): towns, states, provinces, cultures, religions, landmarks, seas, rivers, mountains, by any part of the name, accents ignored. Also a position ("12.5, -30"). Enter flies there and opens its card.
- **Measure**: click points; the line shows its length, how much of it is over water, and days on foot, on horseback and by ship with the speeds of the road system. Closing it onto the first point gives the area instead.
- **Scale bar** at the middle of the view, in round kilometres.
- **Autosave**: every three minutes, if something has changed that no file has, a copy goes to `~/RealmGenesis/autosaves/`, on another thread. The last five are kept. Opening one never makes it the world's file: Save asks for a new one.

## Not now

A native macOS menu bar, light mode, rearranging panels, translations.
