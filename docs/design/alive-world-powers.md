# Diplomacy, armies, coats of arms (stage 8)

2026-12-24. **Built** (s11): diplomacy, coats of arms for states, armies. Not built: arms for provinces, notes on armies. Where the code turned out different, the text here says what it does now. Follows `alive-world.md` (ids, editing, files) and replaces the outlines in §9 of `alive-world-roads-and-provinces.md`.

**Marks:** [S] = from a source I read or saw quoted, listed in §7. [own] = chosen by us, to be tuned by eye.

## 1. In short

- **Diplomacy:** each pair of neighbouring states gets one relation, from friendly to war, and a list of reasons that anyone can read. You can set any pair by hand.
- **Armies:** each state has a number of soldiers, a share of its people that depends on the time (Bean 1973) and on whether it is at war. They stand in garrisons where a reason in the terrain or the border puts them, and in field armies you can move by hand. Nothing marches or fights by itself.
- **Coats of arms:** every state and province gets one, built from its place (port, mountain, forest, …) by the rules of heraldry, with the frequencies of medieval arms (Sampson). As data, as a sentence in blazon, and as a picture we draw ourselves.
- Order: diplomacy, then arms, then armies (they need diplomacy, and have the most open questions).
- Reviewed by a fresh reader on 2026-12-24; what came of it is worked in (kept arms, luck by the state's first id, no trade points, no second pass, one shared last step).

What a storyteller gets: "why are these two at war?" has an answer on the map, "how many men can they send?" has a number, and every land has a banner.

## 2. Diplomacy

### 2.1 Who has relations

A pair of states is listed if

1. they share a border on land (seed 1: 68 pairs among 70 states), or
2. a **sea route** joins a town of one with a town of the other, and it is among the 3 shortest such routes of either state [own]. River boats don't count, though they are in `Routes::sea` too. Without this, island states would know nobody.

Pairs set by hand are listed always.

### 2.2 The relation

```rust
pub enum Stance { War, Hostile, Cold, Neutral, Friendly, Allied }
pub struct Relation {
    pub states: [StateId; 2],          // smaller first
    pub stance: Stance,
    pub reasons: Vec<(Reason, i8)>,    // what it adds up from; empty if set by hand
    pub by_hand: bool,
}
```

Overlord and vassal are no stance: they stay in `State::overlord`. Such a pair isn't in the list and can't be set by hand; an edit that says so waits (the overlord may have changed since).

| Reason | Points [own] |
|---|---|
| Same culture | +2; same family of cultures +1 |
| Same religion at the seats | +1; both of founded religions and different ones −2; one the offshoot of the other −1 |
| Border mostly along rivers and mountains (`natural` over 0.6) | +1 |
| Long open border (over 500 km not natural) | −1 |
| **Claim:** provinces of B whose seat has A's culture, while B's own seat has another | −1 each, at most −3 in all |
| One has over 4 times the people of the other | −1 |
| Luck, from the seed and both ids | −2 … +2 |

Several border lines of one pair count as one: lengths are added, `natural` is their mean by length. "Id" for luck is the first one a state had (`moved_from`), as for its colour: moving a capital by a cell must not start a war.

Trade gives no points: its flows cross the whole network, so a town built far away could turn a friend into a stranger. The card may still *say* that two states trade.

Points to stance: ≤ −5 war, −4 and −3 hostile, −2 and −1 cold, 0 to 2 neutral, 3 friendly, ≥ 4 allied. The limits are tuned until, over seeds 1-8, **4-10% of the pairs are at war** and 5-15% allied [own]. No source gives a share for the Middle Ages. What sources do say: two thirds of all full-scale wars since 1816 began between neighbours, and disputes over land are what raises the risk, more than the border itself [S1]. So the claim weighs the most.

**Vassals:** a vassal joins its overlord's wars against states on its own list; it is never at war on its own (at most hostile), and two vassals of one lord are at most cold. A war between a vassal's neighbour and the vassal alone doesn't exist.

**Edits change only what is around them** (the rule of stage 4): the score looks at the two states, the religion at their seats and their border. Only the choice of the 3 shortest sea routes can add or drop a pair further off.

### 2.3 By hand

- `HandRelation { seed, states: [StateId; 2], stance }`; also between states that aren't neighbours. Follows renamed ids as names do. "As worked out" removes it.
- Setting a war by hand draws the vassals in as above; a vassal's own stance set by hand wins over that.

### 2.4 In the app

- **State card:** a list "Neighbours", worst first: `At war with Yirsüyer`, `Allied with …`. The stance is a small button that opens a menu to change it; hovering it shows the reasons: `Claims 3 provinces (−3), other religion (−2), same family of cultures (+1)`.
- **On the map** (instead of the planned layer "Relations"): with a state chosen, its borders take the colour of the stance, and the word (`allied`, `at war`) stands under the names of the others. Seen at once in every political layer, and nothing has to be baked.
- In all political layers, a **border at war is drawn red**.
- No matrix panel: with 70 states 97% of it would be empty.
- Gazetteer: `states[].relations`; GeoJSON: stance on the border lines.

## 3. Armies

### 3.1 How many

Soldiers per 1000 people, all year round:

| Time (`TechLevel`) | In peace | At war | From |
|---|---|---|---|
| Early farming | 0 | 5 | [own]: no standing army, a levy for a while |
| Classical | 6 | 10 | Rome, 1-350 CE: 6 to 10 [S2] |
| Medieval | 1 | 3 | England and France, 1200-1450: 1 to 2.8 as full-time soldiers (levies serve 40 days and are counted as a sixth) [S2] |
| Early modern | 6 | 18 | France in the 1690s: 130,000 in peace, 360,000 at war, "over 2 per cent" [S3] (about 20 million people) |
| Early industrial | 8 | 25 | [own], from 1789: Russia 1.1%, Austria 1.5%, Prussia 2.2% [S4] |

"Around 1 per cent of the population has represented the ceiling for sustainable recruitment" before Louis XIV [S3]. Hostile neighbours put a state at 1/3 of the way from peace to war, cold ones at 1/10 [own].

The medieval figure is a mix: levies counted as a sixth, garrisons and men-at-arms in full [S2]. So the card says no number for a summer's levy, only `about 12,000 soldiers`.

Nomads field more: × 2 [own], nearly all riders. Vassals have their own soldiers; the overlord's card adds `with vassals 31,000`.

### 3.2 Where they stand

Garrisons and small posts take 60% in peace, 40% at war [own]; the rest are field armies (a small state at peace has none, so all of it lies in garrisons). Each garrison has a reason, kept as a sentence, as landmarks do:

| Place | Weight [own] |
|---|---|
| The state's seat | 4 |
| Seat of a march | 2 |
| Town within 60 km of a border with a hostile state or one at war | 3; cold 1 |
| The same, and a road over a pass or a river leads from it to that state | 3 + 3.1; cold 1 + 1.1 |
| Largest port, with an enemy overseas | 2 |
| One of the three largest towns | 1 |

At most 12 garrisons per state plus one for each 5 million people, the heaviest first; below 50 men a garrison isn't listed. No town holds more soldiers than a third of its people. A sixth or so of the men sits in small posts.

**Field armies:** in peace one, at the seat (great states only). At war one for each enemy the state touches, at the town by their border that is nearest to the enemy's seat (as the crow flies: the road network of the whole world would otherwise move armies when a far town is built); sizes by the enemy's strength. 

A state at war only overseas keeps its army at its largest port. **Fleets** are left out: I have no figures for ships, and the port and its army tell the story.

```rust
pub struct StateArmy { pub state: StateId, pub garrisons: Vec<Garrison>, pub posts: u32, pub field: Vec<Army> }
pub struct Garrison { pub town: SettlementId, pub men: u32, pub reason: GarrisonReason }
pub struct Army { pub of: ArmyOf, pub place: Place, pub men: u32, pub by_hand: bool }
pub enum ArmyOf { AtHome, Against(StateId), New(u32) }   // tells the armies of a state apart
pub enum Place { Town(SettlementId), At(DVec3) }
```

Reasons and enemies are ids; the sentence is made when it is shown, so a renamed state is right everywhere. Garrisons stand **in towns** only: a pass or bridge is held from the nearest town on the road to it, which gets the reason. That gives every garrison an id of its own (the town) and moves it along on a finer world. A field army is known by its state and enemy.

What doesn't add up to a listed garrison is said as such: `and 1,200 in small posts`.

### 3.3 By hand

- `HandArmy { seed, state, of, at, men }`: an army by hand, or what was changed about one of the generator's: only its place, only its size, or both. Size 0: it is gone. "Reset armies" takes all of a state's back. They have no names of their own; `Army of Desötenim facing Yirsüyer` says enough.
- Tool "Army" beside "New landmark": click a place. A field army is moved with "Move", and while moving a text at the pointer says `120 km, about 8 days' march`: 20 km of road a day, as armies do on longer expeditions [`alive-world-roads-and-provinces.md` S2], taken as 16 km in a straight line.
- An army whose state is gone, or whose war is over, waits, as other edits do.

### 3.4 In the app

- Checkbox "Armies" (off at first). Garrisons: crossed swords beside the town (squares are the seats of states); field armies: a flag in the state's colour with the number (`12k`). Those of the chosen state are shown always.
- State card: soldiers (with the vassals'), garrisons with their reasons under the pointer, and a row for each field army: men, "Move", take away. Town card: `Garrison of 900 men: watches the border with Yirsüyer`.
- Gazetteer: `states[].soldiers` and `armies`, `places[].garrison`. GeoJSON: a layer "Armies", `garrison` on towns, `soldiers` on states.

## 4. Coats of arms

### 4.1 Data first

New crate **`rg-arms`**: no world in it, only facts in and arms out, so it can be tested alone and used elsewhere.

```rust
pub struct Arms { pub shield: Shield, pub field: Field, pub band: Option<Band>, pub charges: Option<Charges>,
                  pub chief: Option<Chief>, pub bordure: Option<Tincture> }
pub enum Field { Plain(Tincture), Parted(Partition, Tincture, Tincture) }
pub fn design(facts: &Facts, luck: u64) -> Arms;   // "no two alike" is the caller's business
pub fn blazon(a: &Arms) -> String;       // "Azure, a tower argent; on a chief or three mullets gules"
pub fn shapes(a: &Arms) -> Vec<Shape>;   // filled outlines in a unit square, back to front
```

### 4.2 How one is made

- **Tinctures** by how often medieval English coats have them as the field [S5]: argent 27%, gules 25%, or 23%, azure 16%, sable 5%, vert 1% (we use 4%, for forests), furs 3%.
- **Rule of tincture:** no metal on metal, no colour on colour. Only 1-2% of real arms break it [S6]; ours never do. A parted field counts as neither, so it may carry either.
- **Few tinctures:** medieval coats have 2.5 on average [S5]. At most three, a chief of an overlord aside.
- **What is on it**, from 302 elements of 190 medieval coats [S5]: ordinaries 41%, animals 20%, geometric figures 18%, parted fields 11%, things 6%, plants 5%. A third of our states takes an ordinary with or without small charges; the rest get a symbol from their place. That is more symbols than real arms have, on purpose: they tell something.
- **The symbol comes from the seat** and says why, as landmarks do: `anchor: a port`. Port → ship, anchor, fish. River → wavy bend or fess, bridge if it has one. Mountains over 1500 m → peaks; volcano nearby → flaming peak. Forest → tree, leaf. Steppe and nomads → horseshoe, bow, sun. Farmland → sheaf, plough, sickle. Best-selling good (`Trade`) → its thing: hammer, grapes, wool. March → tower, sword, axe. Seat of a religion → sun, star, crescent, flame. Several fit: luck decides. (`Setting::forest` is never set by the code, and a bridge at a town isn't recorded: forest has to come from the biome at the seat, and there is no bridge symbol from facts.)
- **Vassals:** own arms with a chief in the overlord's field tincture and its charge. Their own coat is kept underneath: a state that becomes free has it back.
- **A symbol without a reason** (a star, a lozenge) says nothing on the card, rather than something made up.
- **Provinces** come in a second round, if the states' arms please: crownland = the state's arms with a bordure; the others own symbols, with one tincture of their state.
- **Arms are kept**, like names: a state that is still there keeps its coat, whatever happens to its trade or its neighbours. Only a new state, a new overlord (the chief) or "New arms" makes another. Without that, a road built far away could repaint a banner.
- **No two alike:** a new coat that equals one in use draws again, up to 20 times. Nothing else depends on the other states, so one that is dissolved and brought back has its old arms. Since the others are kept, nothing passes on from state to state.
- **Shields by culture:** heater, round, oval, kite, or a square banner, one per family of cultures. Heraldry with lions on heater shields is a European habit; the shield at least should differ.

### 4.3 The pictures

- **Drawn by us**, as outlines (straight lines and Béziers) in the source, like the landmark symbols. Armoria's charges have no licence we could rely on, and WappenWiki is non-commercial (research doc §7.4).
- About 40 charges in the first round, things and plants and geometry: tower, castle, bridge, ship, anchor, fish, wave, peak, flame, sun, star, mullet, crescent, roundel, lozenge, billet, tree, oak leaf, fleur-de-lis, rose, trefoil, sheaf, grapes, sickle, plough, horseshoe, wheel, hammer, pick, sword, axe, bow, arrow, key, crown, bell, chalice, horn, book, shell.
- **Animals: not in the first round.** They are what one expects (lion 11% of all elements, eagle 3% [S5]) and the hardest to draw. A real lion rampant is a job for an illustrator: if Matt draws one in Illustrator, its path data goes into the source like all others.
- One small filler in `rg-arms` turns outlines into pixels (even-odd rule, 4×4 samples per pixel). The app shows them as textures (egui fills only convex shapes), PNG export uses the same, SVG export takes the outlines themselves.

### 4.4 In the app

- Large on the card of a state or province, with the blazon below and "New arms". An editor in place: field, parting, ordinary, charge, count and tinctures as menus. Every choice is a valid `Arms`; breaking the rule of tincture by hand is allowed, with a small note.
- `HandArms { seed, kind, id, arms }`.
- On the map: checkbox "Arms": beside the names of states, from a size at which they can be read; on the flags of field armies.
- "Save arms…" on the card: SVG and PNG 1024.
- Not read back from typed blazon text: the menus do it.

## 5. Files, names, speed

- `alive.*` versions 7 (`relations`), 8 (`arms`), 9 (`armies`); edits `relations`, `armies`, `arms`. Older files load without them ("Update" makes them). All stored, never made again on load.
- **One last step** (`last_step` in `alive.rs`), over the finished `Alive`, the edits and what was there before: relations, arms, armies. It runs after `people`, after `believe_again`, and alone when only relations, arms or armies were changed by hand. That last way works at every preset, unlike the one for religions, because it reads towns by id and never spreads anything over the ground. Changing arms must feel instant.
- Each new list of edits needs all of: `settle_ids`, `renumber`, `forget`, `owners_now`, `waiting`, `same_places`, undo in the app. And version 7 needs `check` and `is_incomplete`.
- About 10 ms for all three together on seed 1.

## 6. How we know it works

1. Seeds 1-8: share of pairs at war and allied in the ranges of §2.2; no state with more than 3 wars.
2. An edit test per part: move a town, count what changed far away (as `far_roads_stay_when_a_town_goes`).
3. Soldiers of a state = garrisons + field armies + small posts, to the man.
4. Every garrison stands on land of its state; every field army at war on its own side.
5. 10,000 coats: none breaks the rule of tincture, blazon and picture agree on the number of charges, no two alike in a world.
6. A sheet of 70 arms, looked at. This is the real test.

**Not planned:** battles, moving fronts, wars that end, marriages, treaties with text. History is stage 9 at the earliest, and would need a time axis first.

## 7. Sources

- **[S1]** Reed, W. and Chiba, D. (2010), "Decomposing the Relationship Between Contiguity and Militarized Conflict"; Vasquez, J. (2001), *Conflict Management and Peace Science* 18(2). Seen in search extracts only.
- **[S2]** Bean, R. (1973), "War and the Birth of the Nation State", *Journal of Economic History* 33(1), Table 2, "Full-time soldiers / 1000 population". Table read in an extract; medieval figures are "particularly weak", in the author's words.
- **[S3]** Tallett, F., "Soldiers in Western Europe, c. 1500-1790", doi 10.4324/9781003695455_ch04. Extract.
- **[S4]** StrategyPage, "Populations and Armies on the Eve of the French Revolution". Popular source; its French percentage doesn't match its own numbers, so I don't use it.
- **[S5]** Sampson, G., statistics of English arms, grsampson.net/AHtt.html (154 medieval coats) and AHtc.html (190). English only. Percentages computed from his counts.
- **[S6]** heraldica.org/topics/tinctrul.htm: Rietstap about 1.2% by Heim's count; Pastoureau: over 2% only in Castile and Granada.
