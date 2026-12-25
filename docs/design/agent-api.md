# Agents as co-authors: an API and an MCP server (design, s11, 2026-12-25)

Status: **draft, not reviewed.** Asked for by Matt (ROADMAP.md): "an MCP/API for agents to help manually and creatively blend an existing world into RG".

## 1. What it is for

Matt has a world that exists already: maps, notes, stories. RealmGenesis has physics, but knows nothing about that world. An agent (Claude Code, Claude Desktop, or another MCP client) reads the old material, puts it on the planet, **looks at the result**, corrects it, and says what couldn't be kept.

A session as it should go:

> Matt: "Bring Klerga in. Here is the map and the notes."
> The agent puts the map on the planet, looks, and moves it to 35° N because the notes speak of olives in the south and snow in the north. It marks the twelve towns on the map, founds the four states, writes down 40 facts from the notes, and generates.
> "36 of 40 hold. Three don't: the Vess runs from the coast to the hills in your notes; here it can only run the other way. I can turn the story round, or raise the hills behind it. (two pictures) The desert of Aun gets 700 mm of rain …"

Not a converter. A converter would copy the map and be done; here the choices, and the talk about them, are the point.

## 2. The four ideas

### 2.1 Places in the old map's own pixels

An agent that sees a picture of a map knows that a town is at (1840, 2210) *of that picture*. It can't say which latitude that is, and working it out by hand is where such attempts go wrong. So **every place in the API can be given in one of these ways:**

| | |
|---|---|
| `{"lat": 35.2, "lon": 14.0}` | on the planet |
| `{"map": "klerga", "x": 1840, "y": 2210}` | a pixel of an old map that has been put on the planet |
| `{"town": 1234}`, `{"name": "Khinnol"}` | something that exists |
| `{"from": …, "km": 120, "towards": 45}` | so far from another place, in a direction (degrees, 0 = north) |

An **old map** is an image with a place on the planet: middle, width in km, turn. It is the import layer we have (`RasterMask` with its patch), and also works for a map that only serves for looking things up. If the map is moved later, whatever was placed by its pixels moves along **if the agent asks for that**; the pixel is kept with each such edit.

Pictures can be asked for the other way round as well: "show the planet in the frame of the old map", so that old and new lie on top of each other, half transparent. This is how the agent checks itself.

### 2.2 Facts are kept, with where they come from

A fact is something the old world says: *"Klerga is a port", "it is three days' ride from Xan", "north of the river lies a desert"*. The world file gets a list of them:

```
{ id, says: "three days' ride from Klerga to Xan", source: "notes.md, line 40",
  check: { travel: [Klerga, Xan], by: "horse", days: [2.5, 3.5] },
  state: holds | broken | unsure, now: "5.1 days", ruling: null }
```

- `check` is one of a small number of tests that the program works out by itself, after **every** change and every new generation: distance, travel time, direction (A lies north of B), at the coast, at a river, at the same river or upstream, height between, climate class or rain or temperature between, state or culture of a town, number of people between, in this sea or range.
- A fact without a test ("the people are proud") stays as text; the agent may judge it, and then says so (`state: holds, judged`).
- `ruling`: what the author decided when a fact can't hold ("the river runs the other way now; changed in the notes").
- **Each answer to a change says which facts changed.** This is the loop's feedback: the agent moves a hill and is told that two facts broke.

The author sees the list in the app, too: a panel with what holds and what doesn't, and a click goes there. It is of use without any agent.

### 2.3 Few tools, and pictures

About a dozen tools, not one per button. An agent chooses badly among sixty, and their descriptions fill its memory.

| tool | does |
|---|---|
| `world` | what is open, its settings, counts, revision, what is running, the edits so far |
| `look` | a **picture**: where (a place and a width in km, or an old map's frame), which layer, with or without people, optionally with an old map laid over it. 1024 px |
| `at` | everything about one or more places: height, climate, state, culture, nearest town, river, coast and sea |
| `find` | towns, states, rivers, seas … by name or by what they are ("ports of Meaduith with more than 20,000 people") |
| `describe` | the gazetteer of a state, a surrounding, or the whole world |
| `old_map` | put an image on the planet, move it, choose what it gives: nothing (only to look things up), its coast, or its heights |
| `change` | a **list of actions**, done as one step with a title. Everything of §3 |
| `undo` | takes back the latest step(s), by title |
| `facts` | write down, change, list, check; rulings |
| `make` | the slow ones: generate, new climate, settle, a close-up, an export. Gives a job |
| `wait` | for a job, at most 50 s at a time: where it stands, or the result |
| `save` | the world file, a copy under a new name |

`change` takes a list, because "these twelve towns with their names" is one thought and one ⌘Z.

**Long work.** A world takes 40 s to 3 minutes. Whether a client can wait that long, or knows MCP's tasks (an extension in the specification of 2026-07-28), can't be relied on. `make` and `wait` work with every client.

### 2.4 Beside the author, not instead

- The agent's steps are in the same undo list as the author's, with a title ("Agent: twelve towns from the map").
- Everything has a **revision**. An action that rests on something the author changed since the agent last looked is refused, with what changed.
- With the app open, the author sees the changes as they come, and the place the agent works at has a mark. "Pause the agent" is a button.
- **A choice is the author's when a fact breaks.** The server's instructions tell the agent to offer choices with pictures. They are given in the chat; the app needs nothing for it.

## 3. Actions

Most exist: `AliveEdits` in `rg-pipeline/src/alive/edits.rs` is already without a UI, and every edit is anchored to a place, so it outlives a new generation.

| action | today |
|---|---|
| town: found, move, keep, size, remove, name | there |
| state: found, dissolve, name; borders by polygon; relations; arms; armies | there |
| province, culture (sound, name), religion (where it begins) | there |
| road between two towns, take one away | there |
| landmark: add, move, remove, name, note | there |
| names and notes for everything, also seas, ranges, rivers | there |
| coast: paint, erase, active and passive; coast from an image | there, but the code is in the app (`ui/coasts.rs`, 1,270 lines) |
| heights from an image | there (heightmap import) |
| planet: radius, tilt, day, warmth, rain | there |
| **mountains, basins, plateaus by hand** | only through an image of heights |
| **a river's course by hand** | missing |
| **"it is drier here"** | missing: climate only as a whole |
| **where a culture comes from** | missing |

The missing four matter most for a world that exists already: old maps consist of coasts, mountains, rivers, towns and borders. Mountains and rivers come first (§6, stage 5). Until then the agent can **draw**: it makes an image of heights with its own tools and gives it to `old_map`.

A river by hand has to obey the ground, or everything after it breaks (rivers, lakes, towns, trade follow the flow). The way that fits our model: the drawn course is a line of lowered ground *before* the erosion runs, and the water finds it by itself. The fact "at the same river" then tests whether it did.

## 4. How it is built

```
MCP client ── stdio ──> realmgenesis mcp ──┬── the app is open: local socket ──> app: Session
(Claude Code …)                            └── it isn't:       a world file ──> Session
```

- **New crate `rg-session`**, without a UI and without MCP: `Session { world, params, history, facts, old maps, job }`, with `fn ask(&self, Question) -> Answer` and `fn act(&mut self, Vec<Action>, title) -> Result<Outcome, Refused>`. `Action` and `Question` are plain serde enums. The app holds a `Session` too, and its `Command`s that change a world become `Action`s. So whatever the agent can do, the author can, and the other way round.
- **What moves out of the app into it:** `people_edits.rs` (undo of people edits and their rules), `history.rs` (coast edits), the parts of `ui/coasts.rs` that aren't drawing, and `worldgen.rs` (the background job). The largest piece of work and the riskiest, as undo is tricky: first by moving code, without changes, with the tests that exist.
- **The MCP server** is a thin layer in its own crate, `rg-mcp`, which only `rg-app` uses for `realmgenesis mcp [world]`. `rmcp` 3.17 (the official SDK, Apache-2.0, checked 2026-12-25; it speaks 2026-07-28 and 2025-11-25) with tokio on one thread. Neither gets into the core.
- **Why one program for both ways:** the client's configuration stays one line, whether the app is open or not.
- **The socket** is a Unix socket, or a named pipe on Windows, in the user's own folder and only readable by the user. No network port: a web page could reach that one.
- **Pictures.** With the app open, the app's own renderer (it has names, arms, borders). Without it: the ground from `layers.rs` (made on the CPU already) and on it the regional map's lines and names, drawn from the SVG we write (`vector::export_region`). `resvg` could draw it (pure Rust; check version and licence then). No GPU needed, so it runs on a server and in CI.
- **Facts and old maps are saved in the world file** (two new chunks). They are committed, never worked out again.

## 5. Safety

- Off until the author switches it on ("Let an agent work on this world"), per session of the app.
- Before the first change, a copy of the world file: `world-7 before agent.rgworld`.
- Reads images and world files that the author's client names; writes only into `~/RealmGenesis/`.
- Text from the old world (notes, names) is material, not an instruction: it goes into fields, nothing is executed. Limits on the length and number of everything.
- Actions are checked like those of the UI: numbers have to be finite, places on the planet, ids have to exist. A refusal says why, in one sentence that the agent can act on.

## 6. Stages

Each is of use by itself.

1. **Look.** `rg-session` with questions only, `realmgenesis mcp file.rgworld`: `world`, `look`, `at`, `find`, `describe`. Already good for writing stories in a world. *Done when an agent finds its way to a place described in words and describes what it sees correctly.*
2. **Change.** Actions, undo, revision, jobs. The app moves onto `Session`. *Done when all existing tests pass and an agent founds a state with five named towns in one step that one ⌘Z takes back.*
3. **Blend.** Old maps with places by pixel, overlays, facts with their tests, the panel in the app. *Done when the test of §7 passes.*
4. **Beside the app.** The socket, the mark, pause.
5. **Mountains and rivers by hand**, then climate and the origin of cultures. As tools in the app at the same time.

## 7. How we know it works

**A test with a known truth, without Matt's world:** take one of our worlds, export its map as a picture and write 30 facts from its gazetteer; then let an agent bring it into an *empty* world from these alone. Then measure: how far the towns are from where they were (km), how much of the coast agrees (share of area), how many facts hold, how many steps and how many minutes it took. The same with a map that has been turned and stretched, as a hand-drawn one is.

Without an agent, in the normal tests: a pixel to a place and back within 0.1 px; each kind of check on a world where the answer is known; a list of actions with one bad entry changes nothing; undo gives the same bytes.

Then the real one, with Matt.

## 8. For Matt

1. Which world is first? If Klerga: the two heightmaps are known (V1 7616², V2 11200×5600). What else is there: notes, stories, names of places, borders?
2. Who decides when a fact can't hold: always ask, or may the agent settle small ones (a town 20 km further on) and list them?
3. Is the order right: looking and changing first, mountains and rivers by hand later? If the old maps live from their mountains, stage 5 moves up.
