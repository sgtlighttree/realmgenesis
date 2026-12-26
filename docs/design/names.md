# Names: invented languages for everything on the map

- **Status:** built as `crates/rg-names` (item 2 of the roadmap's "alive world" layer). Not yet connected to the world, the app or the world file.
- **Depends on:** nothing. Integer arithmetic only, so every platform draws the same names.
- **Try it:** `cargo run -p rg-names --release --example sample_sheet` prints the sheet below; `… sample_sheet list 200 5` prints 200 names per preset for world seed 5.

## Idea

Each culture speaks a language made from a seed. A language has a sound grammar and a small dictionary (73 meanings: river, hill, fort, king, old, white…). Place names are built from the dictionary, so towns in one country share parts that a reader learns to recognise: in the Flint sample below, a name with "rurk" is a river and "zik-" starts every sea.

The approach (syllable templates, uneven sound inventories, a spelling table, shared morphemes) follows the ideas of mewo2's MIT-licensed `naming-language`, as described in our research report. No code was ported, and no list of real names is used, ours or anyone else's.

## Using it

```rust
let mut book = NameBook::new(world_seed);
book.add_culture(1, Preset::Flint);
book.add_related_culture(2, 1, Distance::Sister);      // sounds related to culture 1
let names = book.name_all(&requests);                  // each: culture, kind, id, setting
let one = book.name(key, setting);                     // a town added later
```

A `Name` has the display text, the same in plain ASCII, a pronunciation hint and, where there is one, a meaning. Kinds: settlement, river, mountain, sea, region, state, people, person. People id 0 is the culture itself, and "land of the X" glosses quote it.

`Setting` says whether the place is on a coast or a river, in hills or forest, cold or dry. It steers the meanings: only coast towns are called "haven", only river towns "ford" or "bridge". It is part of the input, so pass facts that do not change.

## How a name is made

1. **Pattern.** Two dictionary words ("white hill"), an old root plus a dictionary word ("Tarel's ford"), an old root with a place ending (no meaning, like most old names), or a word with an ending. Each kind has its own weights.
2. **Joining.** In the language's own word order, as one word or two.
3. **Repair.** Where the parts meet, neighbours adapt (n+b becomes mb; k+d becomes gd), or a vowel is slipped in, or a consonant is dropped. `word.rs` holds the rules: which clusters may start a word, stand inside it, or end it.
4. **Checks.** At most four syllables per word, a length range per kind (settlements 3 to 12 letters, persons 6 to 20), no stutter ("lalal"), at most three l/r and three hissing sounds per word, and the filter below. A name that fails is dropped and the feature moves to its next choice.
5. **Spelling.** Letters, the ASCII form, and the hint with the stressed syllable in capitals.

## Languages

A preset fixes the flavour. The seed then gives each language its own accent: weights shift, some rarer sounds disappear, and now and then the stress, word order or vowel marks differ. Two cultures with the same preset share a flavour and no words.

| preset | sound |
|---|---|
| Brook | flowing: l, r, v and long vowels, few stops, words end softly |
| Flint | hard: k, g, kh and z, dark a-o-u vowels, words end shut |
| Shoal | light: very few consonants, every syllable open, vowels side by side |
| Reed | whispered: s, sh and th, bright i and e, thin endings |
| Frost | clipped: one-syllable roots, crowded starts, rounded ö and ü |
| Loom | even: all vowels in a word match, stress falls at the end |
| Drum | rolling: mb, nd and ng, open syllables, a and u |

**Relatives.** `daughter` runs every word of the parent through a few regular sound changes out of 27 ("p, t, k became f, th, kh at the start of words") and replaces part of the dictionary. The changes are kept in `Language::changes` with a sentence each, ready for a tooltip. New roots in the daughter go through the same changes, so its old names sound related too. Three distances: dialect (2 changes, 6% of words replaced), sister (4, 14%), cousin (7, 28%). Changes that would touch fewer than 6% of the words are skipped.

## Who gets which name

We want three things: a name depends only on its own feature; adding a feature renames nobody; no two features share a name. **All three together are impossible.** The first two make the name a function of the feature's key alone, and there are far more possible keys than pleasant names, so two keys must share one. The book therefore gives way in one fixed manner, only when two features want the same name:

- `name_all` treats its requests as a set. Their order has no effect.
- Within one call the lower id keeps the name, and the other takes its next choice.
- A name already in the book is never taken away.

So: name the whole world in one call, **save the names in the world file** (this is the project's rule for anything committed), restore them with `NameBook::restore`, and add later features one by one. The one remaining order effect: if two features added in *separate* calls want the same name, the first one gets it.

Ids should come from something that stays put, such as the feature's position. A list index would rename everything behind an inserted entry.

Uniqueness counts the ASCII form, so "Tarén" and "Taren" are the same name. If a feature finds nothing free in 400 tries, it gets a numeral ("Taren II"). Names written by the user go in through `restore`, unchecked and without the uniqueness rule.

## The filter

`filter.rs` keeps two short lists.

- **Plain text, whole words only:** real countries, cities and peoples; well-known fictional places that belong to others; and English words that would look like a mistake.
- **Hashes, 167 entries:** slurs (ethnic, religious, sexual, disability), names tied to hate movements, and crude words, mainly English with some Spanish, French, German, Dutch, Italian, Portuguese and Slavic ones. They are stored as hashes so that nobody has to read them in the source or here. The hash hides them from casual reading, not from someone determined.

Before the hashed check a name is reduced to how it reads at a glance: lower case, letters only, doubled letters single, look-alike spellings merged (ph/f, c/k/q, z/s, y/i, oo/u, ee/i). One entry thus covers its spelling variants. Each entry has a reach: whole word, start or end of a word, or anywhere, even across a space. Short fragments get the narrow reach, because they also occur inside innocent names.

To add one: `cargo run -p rg-names --example block_hash -- whole|edge|anywhere <word>` and paste the row. Changing either list can rename features in worlds whose names are not saved.

The filter also covers the dictionary and the roots quoted in glosses. It cannot know every language: a user who finds a bad name should be able to rename the feature.

## Checked

From `tests/names.rs` (seven presets plus three related languages per world):

| check | result |
|---|---|
| shuffled requests | same names, 3,400 features |
| unique, within length, ASCII, filter passed | 4 worlds of 5,100 names |
| adding 1,700 features one by one to a book of 1,700 | none of the old names changed |
| making the world again with one more town, 40 times | 4 renames in total, of 3,400 names per world |
| features with their first choice (about 316 per culture, 5 worlds) | 94.3% (14,898 of 15,800) |
| letters-only pronounceability check on 6,800 names | at most 3 vowels or 3 consonants in a row, at most 2 consonants at the end |
| 2,100 languages, each with three daughters and their daughters | all could be built |
| a letter-pair model guessing the preset of single names from unseen languages | 88.7% right (3,726 of 4,200), chance is 14% |

Letters that differ between a language and its relatives, over the whole dictionary, mean of 10 seeds: dialect 10–14%, sister 22–27%, cousin 38–49%, unrelated language of the same preset 78–86%.

Speed: about 70,000 names in 1.1 s on one cloud core.

The agent that built this also read 210 names per preset of the final version and about 300 per preset of two earlier ones. That led to fewer l/r pile-ups in Brook, the hissing limit in Reed and several filter entries. Matt has not judged them yet.

## Not done

- Connecting it: the world file, the app, labels. The culture layer has to choose the presets and the parent of each language.
- Borrowed names near borders, renamed cities, separate names for mountain ranges and single peaks, and joining a state's name to its capital.
- Generic words around a name ("River X", "X Sea") are left to the label code.
- Whether the app's font has the marked vowels (ā é û ö ü) is not checked. The ASCII form is the fallback.

## Sample sheet

World seed 1. The meaning is in brackets where the name has one.

### Brook: flowing: l, r, v and long vowels, few stops, words end softly

- Settlements: **Curielith** (black field), **Linsirmin**, **Vodelath**, **Enilinsier** (Ilinsier's haven), **Vavulun**, **Muldal** (great town)
- Rivers: **Van Maval** (river Maval), **Senmazdian** (cold water), **Kinevimath**, **Senmasehir** (red water), **Vanlirleth** (river Lirleth), **Van Mas** (wolf's river)
- Mountains: **Írmehilal** (mountain Hilal), **Ludal** (great peak), **Ianmel**, **Momis** (new stone), **Írme Me** (pine mountain), **Írme Siallan** (king's mountain)
- Seas: **Is Son** (west sea), **Islith** (black sea), **Is Lán** (wind sea), **Isiemen** (sea Iemen), **Is Mevelven** (sea Mevelven), **Isimas** (deep sea)
- Regions: **Hathárith**, **Ienaith**, **Inmérith** (land of the Inmérol), **Curieradu** (salt field), **Den Ialos** (white land), **Relmiaser**
- States: **Comaer**, **Cáslelaith**, **Den Meadi** (Meadi's land), **Omarier**, **Denmis** (new land), **Ernílith**
- Peoples: **Inmérol**, **Moath** (people of the stone), **Vanath** (people of the river), **Hunnárath**, **Lialath**, **Vanol** (people of the river)
- Persons: **Sithas Rariathal**, **Lineviris Nésaseth** (moon), **Nirvethal Muleth** (golden, of the town), **Nasetha Senan** (of the tower), **Nellar Lirvaireth**, **Rathecai Énlileth** (brave fire)

### Flint: hard: k, g, kh and z, dark a-o-u vowels, words end shut

- Settlements: **Zokadruz** (iron town), **Dozgok** (Gok's spring), **Drokoz** (reed market), **Kegdod** (Dod's fort), **Zogdurgakh**, **Bolarokaz**
- Rivers: **Kagazokh**, **Rurk Bud** (green river), **Zuz**, **Gakh**, **Rurk Drark** (river Drark), **Gokhrog** (red water)
- Mountains: **Korod**, **Rarkeg** (mountain Keg), **Rarud** (king's mountain), **Raroz** (wolf's mountain), **Ruk Gâr** (long peak), **Rar Krarok** (mountain Krarok)
- Seas: **Zikabraz** (salt sea), **Zikrur** (sun sea), **Ziktukhtaz** (sea Tukhtaz), **Zikakhuz** (bright sea), **Zikadrûg** (cold sea), **Zikok** (storm sea)
- Regions: **Zokhar**, **Durked** (white marsh), **Varkârd** (raven's land), **Mog Bâr** (Bâr's coast), **Gudaked** (white valley), **Kordarûg** (cold field)
- States: **Tozdarûg** (cold realm), **Varzuz** (old land), **Tozrokâk** (Rokâk's realm), **Rurûghdam**, **Ravuzdam**, **Tozrud** (king's realm)
- Peoples: **Krukhragaz**, **Kruraz** (people of the sun), **Brogaz** (people of the east), **Rekakh**, **Terdakh**, **Druzaz**
- Persons: **Gazak Dozbork** (of the spring), **Bomrar Tirkagdak**, **Dardug Zokabork** (of the town), **Badar Rudalg**, **Zurdagâk Muralg** (wise star), **Brugar Krâgalg** (swift, of the hill)

### Shoal: light: very few consonants, every syllable open, vowels side by side

- Settlements: **A'ānaiho** (Naiho's haven), **Pikaumi** (Kaumi's bridge), **Sāsinara** (water field), **A'āresa** (Resa's haven), **Tāka**, **Aumau** (bear's spring)
- Rivers: **Tetoma**, **Kita Ana** (river Ana), **Kāruta**, **Poma**, **Kita Ahi** (river Ahi), **Teki**
- Mountains: **Itaumi** (white mountain), **Itauto** (pine mountain), **Itautipai** (salt mountain), **Firi Ne** (king's peak), **Firiroti** (wind peak), **Itau Naki** (mountain Naki)
- Seas: **Mahananu** (sea Nanu), **Maha Satoi** (sea Satoi), **Mahafoisa** (sea Foisa), **Mahatita** (great sea), **Maha Kaha** (sea Kaha), **Maha Kito** (east sea)
- Regions: **Komakire**, **Mukauta**, **Pemumi** (white valley), **Nehere**, **Sakutipai** (salt land), **Kemare**
- States: **Marata**, **Ni Sume** (horse's realm), **Kefure**, **Sakukaha** (Kaha's land), **Niroti** (wind realm), **Fuputa**
- Peoples: **Ramiru**, **Soiraki** (people of the forest), **Kaumaiki**, **Kotuki**, **Timoki**, **Sa'oiki**
- Persons: **Harota Muroa** (swift, of the coast), **Nao Narana** (of the water), **Nateta Nukema** (wise), **Sātekanau Sāsia** (fire iron, of the field), **Memo Ehairo** (of the town), **Tāme Ranifa**

### Reed: whispered: s, sh and th, bright i and e, thin endings

- Settlements: **Feisaith** (old gate), **Sheisil**, **Sethisei** (horse's town), **Chenne** (Chen's tower), **Furisnashre** (Furis's field), **Shelmasish** (red place)
- Rivers: **Chairis**, **Hinsan**, **Ninmish**, **Ses**, **Hin Ha** (king's river), **Nis**
- Mountains: **Seshish** (god's mountain), **Shisherei** (bull's peak), **Feisishish** (raven's mountain), **Unshish** (cold mountain), **Theismes**, **Nessesherei** (eagle's peak)
- Seas: **Isesheth** (great sea), **Hiva Sheth** (deep sea), **Sisheth** (west sea), **Seimal Sheth** (sea Seimal), **Lanthisheth** (sea Lanthish), **Salilsheth** (sea Salil)
- Regions: **Shenshaith** (new land), **Finnesh** (wolf's hill), **Eilishaith** (stone land), **Shishaith** (bull's land), **Shelmasnashre** (red field), **Nashaith** (salt land)
- States: **Sineinselesh**, **Seilsîhesh**, **Chanoluth**, **Sheilohesh**, **Isechesh** (great realm), **Sosinesh**
- Peoples: **Shenashneth**, **Haneth** (people of the river), **Thashes** (people of the forest), **Sineth**, **Shashes** (people of the reed), **Nishes** (people of the marsh)
- Persons: **Fineth Seil** (wolf, of the town), **Sashlin Shales** (of the water), **Fineth Seiles** (wolf, of the town), **Zilsosh Thashaheth** (wise), **Shaishlil Shifuthles**, **Fenin Chetheth** (of the valley)

### Frost: clipped: one-syllable roots, crowded starts, rounded ö and ü

- Settlements: **Rädefel** (raven's town), **Nerdetelk**, **Frärfel** (iron town), **Fondir**, **Snöreld**, **Stekebeil** (sun stone)
- Rivers: **Brörk**, **Börkebol** (river Börk), **Lurkebol** (wolf's river), **Nimbol** (river Nin), **Brukebol** (bear's river), **Grästebol** (king's river)
- Mountains: **Skinrelk**, **Svülvorn**, **Freinsenek** (peak Frein), **Brüdebeil** (green stone), **Sturnefulk** (white mountain), **Hernebeil** (stone Hern)
- Seas: **Beilskür** (sea Beild), **Nedeskür** (storm sea), **Granskür** (sea Gran), **Eilskür** (sea Eil), **Nalskür** (deep sea), **Brüdeskür** (green sea)
- Regions: **Brudesvet** (salt coast), **Füleidol** (land of the Füleidal), **Brukkind** (bear's land), **Rädesvet** (raven's coast), **Lutebig** (fish marsh), **Noldekind** (Nold's land)
- States: **Füleided** (land of the Füleidal), **Lurstad** (wolf's realm), **Lünol**, **Reklürnekind** (Reklürn's land), **Skuldekind** (red land), **Starkol**
- Peoples: **Füleidal**, **Frurin**, **Heindin** (people of the west), **Skadal**, **Kilal** (people of the lake), **Nütin** (people of the north)
- Persons: **Snoneval Heildid** (spear star), **Stelül Vetid**, **Hötög Stürkid**, **Tigal Ürnit** (of the hall), **Gülkak Fedalk** (of the market), **Grürnal Gardokit**

### Loom: even: all vowels in a word match, stress falls at the end

- Settlements: **Bishelyül** (stone haven), **Mutara** (Tere's bridge), **Telmernön**, **Tekmöljelin** (Jalin's town), **Jiyek** (god's fort), **Kentözhbe** (Tözhbe's market)
- Rivers: **Beri**, **Yünö**, **Enö**, **Jöcherchün** (river Charchun), **Berke**, **Sermül**
- Mountains: **Büke**, **Bolun Yeshlek** (golden peak), **Boluntonum** (peak Tönüm), **Malush**, **Beshker** (green mountain), **Beshiyek** (god's mountain)
- Seas: **Benkelyesh** (west sea), **Bense** (salt sea), **Benkigel** (south sea), **Ben Ser** (great sea), **Benjöshlel** (sea Jöshlel), **Benmörmer** (sea Mormar)
- Regions: **Yamsilmush** (raven's coast), **Kolokil**, **Kümlel**, **Yamsabolu** (Sebölü's coast), **Bekmirmör** (black land), **Bekibel** (red land)
- States: **Yöbeil** (land of the Yöbelüm), **Keyünkele** (Kele's realm), **Birgörginil**, **Yöbelel** (land of the Yöbelüm), **Bekibenen** (Banan's land), **Kermelel**
- Peoples: **Yöbelüm**, **Chesh**, **Alyulum** (people of the stone), **Jölüm** (people of the river), **Kaliromash**, **Alyulash** (people of the stone)
- Persons: **Armil Melütil**, **Teme Tülil**, **Kombojo Teserchitil** (wise bear), **Tushran Tekmölök** (of the town), **Selseme Kamsamil** (sun), **Kalbakol Mekil** (swift fire)

### Drum: rolling: mb, nd and ng, open syllables, a and u

- Settlements: **Nyimibumba** (Nyimi's town), **Bimbanda** (king place), **Kwuwandi** (west place), **Bendolu** (Bendo's spring), **Limba**, **Ndalambinda**
- Rivers: **Manyakwatu** (pine river), **Tambikwatu** (river Tambi), **Loka**, **Kwute**, **Mbumba**, **Dundekwatu** (river Dunde)
- Mountains: **Bindo**, **Lunangu** (peak Luna), **Wiki Ngu** (peak Wiki), **Bawa Ngu** (raven's peak), **Ambe**, **Sundaunda** (red mountain)
- Seas: **Anyunga** (bright sea), **Kambanga** (sun sea), **Ngiwinga** (sea Ngiwi), **Ngikenga** (sea Ngike), **Balanga** (sea Bala), **Sunga** (storm sea)
- Regions: **Mita Ndu** (reed valley), **Milu Bimbe** (great hill), **Tindeti** (land of the Tindeni), **Lumbikinga** (Lumbi's marsh), **Mbanalamba** (white land), **Umbaketi**
- States: **Nandalamba** (wolf's land), **Nyenyutembu**, **Mubambu**, **Kokambu**, **Wambeko** (horse's realm), **Ngamba Mbeko** (Ngamba's realm)
- Peoples: **Tindeni**, **Kwatunda** (people of the river), **Kwatuni** (people of the river), **Wulinda** (people of the north), **Ngewenda**, **Utanda**
- Persons: **Nombakame Badanda** (swift shield), **Mbedodu Ungunda** (brave star), **Nyonda Ambongambe**, **Watu Kunda** (of the haven), **Sadu Tiwinema** (wise star), **Nyenyo Nyondimbe**

### Everything a name carries

| preset | text | ascii | say | gloss |
|---|---|---|---|---|
| Brook | Curielith | Curielith | koo-ryeh-LEETH | black field |
| Flint | Zokadruz | Zokadruz | zoh-kah-DROOZ | iron town |
| Shoal | A'ānaiho | A'anaiho | ah-'ah-NEYE-hoh | Naiho's haven |
| Reed | Feisaith | Feisaith | fay-SEYETH | old gate |
| Frost | Rädefel | Radefel | REH-deh-fehl | raven's town |
| Loom | Bishelyül | Bishelyul | bee-shehl-YEWL | stone haven |
| Drum | Nyimibumba | Nyimibumba | nyee-mee-BOOM-bah | Nyimi's town |

### Relatives of the Flint language

- dialect: a became o in the first syllable; k, g became kh, and p, b became f, at the end of words
- sister: a became o in the first syllable; b, d, g, v, z became p, t, k, f, s at the end of words; u became ü; r was lost before consonants, and the vowel before it grew long
- cousin: r was lost before consonants, and the vowel before it grew long; p, t, k became f, th, kh at the start of words; b, d, g, v, z became p, t, k, f, s at the end of words; long vowels broke into ei, au and ou; u became ü; a became o in the first syllable; k, g became kh, and p, b became f, at the end of words

| meaning | parent | dialect | sister | cousin |
|---|---|---|---|---|
| river | rurk | rurk | rük | roukh |
| mountain | rar | ror | mot | ror |
| hill | krâg | krôkh | krôk | vokh |
| forest | khoz | khoz | khos | khokh |
| fort | keg | kekh | kek | khekh |
| town | zok | zokh | drik | rokh |
| gate | bard | bord | dekh | bout |
| king | rud | rud | rüt | rüt |
| wolf | roz | roz | ros | ros |
| horse | merd | merd | mêt | meit |
| old | zuz | zuz | züs | züs |
| new | bak | bokh | bok | bokh |
| white | ked | ked | ket | bokh |
| black | khag | khokh | ros | khokh |
| great | grim | grim | grim | grim |
| north | zuk | zukh | zük | zükh |
