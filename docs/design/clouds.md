# Clouds

Clouds over the globe (`rg-pipeline/src/clouds.rs`, `cloud_ways.rs`). **Half worked out, half real:** the planet's own wind, warmth and rain decide where there is cloud and what shape its great masses take; pieces of real satellite pictures give the small shapes. Pictures: `img/clouds-blend.jpg` (now), `img/clouds-real.jpg` (photos alone). **Only a picture:** nothing is stored, nothing else in the world depends on it.

## Why real pieces

The first version (up to `f0fbe8b`, `img/clouds-first.jpg`, `img/clouds-app.jpg`) made clouds from noise carried along by wind and vortices. Matt, 2026-12-28: "a bit perlin-y", and the storms "a bit too uniform. As someone from the Philippines I can assure you storms don't look like that". Beside satellite pictures it was plain: no two real storms are alike, typhoons are smooth lopsided discs with a pinhole eye and feathered streaks, cold air behind a front breaks up into fields of small cells, tropical clouds stand in bright clusters with wide gaps. No formula of ours came near.

The second version (`img/clouds-real.jpg`) was photos alone, chosen by the climate. Matt: "Can we somehow blend the images with the initial 'perlin-y' formula you made, I mean the clouds were kinda all right, just needed a bit more chaos and naturalistic twists". So the formula is back, with real sky in place of its noise.

## The pieces

58 grey JPEGs, 5.4 MB, in `crates/rg-pipeline/assets/sky`, unpacked into the program. Each says how much its clouds hide.

- **46 stretches of the Pacific,** 4400 km wide, 6.9 km per pixel, from 20 days of September to December 2026 (GOES-West).
- **12 typhoons,** 2300 km wide, 4.5 km per pixel: Goni/Rolly (twice), Mangkhut/Ompong, Surigae/Bising, Noru/Karding, Haima/Lawin, Meranti/Ferdie, Hagibis, Nanmadol, Yutu/Rosita, Halong, Wutip (VIIRS).

`tools/sky_pieces.py` downloads and cuts them: it takes out the clear sea, the sun's angle and the sun's mirror on the water, and mirrors pieces from the south, so that all turn as in the north. It also writes the table `sky_pieces.rs`. GIBS keeps GOES pictures only for about 90 days, so the pieces themselves are the source now.

**Credit:** NOAA (GOES-18) and NASA/NOAA (VIIRS), through NASA's Global Imagery Browse Services (GIBS), part of the Earth Observing System Data and Information System (EOSDIS). Free to use and to change.

## How a sky is made

One sky is one day of a month (or of the year's mean).

1. **Climate** (1° cells): warmth as if at sea level, and how much of the sky is covered. Cover is rain divided by what air of that temperature can hold, so cold wet lands are as cloudy as warm ones; at sea at least 30%, 72% over cold water west of dry coasts. A covered sky hides 70% of the ground, for thin veils count as cover too.
2. **Typhoons** first: over seas above 26 to 28 °C, 7° to 30° from the equator, 3000 km apart. About two at a time. They keep to the right half of the planet for the season by themselves, for that is where the water is warm.
3. **The rest,** about 115 pieces along a spiral from pole to pole. For each place 414 tries: every piece, moved, turned by up to 20° and stretched by up to 12%. The one that fits best is laid. What counts: the sea was as warm there as here (which brings fronts to where fronts belong), it has as much cloud as the climate wants, it looks like what already lies there, and it isn't used already, above all not nearby.
4. **The cut** between two pieces runs where both look the same. From both sides the places that differ most are given away first, so what is left for the cut are those that differ least (a maximum spanning forest cut). Along the cut both show for 60 km. The inner half of a typhoon is never cut.
5. **The wind** (`cloud_ways.rs`): the climate's wind, turbulence, and lows. A low stands where warmth changes by more than 3 to 8 °C in 1000 km; each has its own size (210 to 800 km), strength (7 to 26 m/s), stretch (up to 2.3 times as long as wide) and tilt. The air of every place is followed back through all that. Typhoons are left as they are: their photos are wound up already.
6. **Two clocks.** Small clouds live a few hours: the quilt is shown as it lay 3 hours ago. Great masses live for days: the quilt, blurred to 90 km, is read where the air was 24 hours ago. That winds them up around the lows and draws them out into fronts.
7. **How much cloud,** every 52 km, looking 130 km around: what the climate gives there, more or less by the masses, more where the air came from a warmer place, for it rises, less where it came from a colder one. Thin clouds are taken away until that is right, or thickened up to a limit (too thick they go flat and white).

South of the equator pieces lie mirrored, so storms turn the other way.

Two bytes per sample: how much is hidden, how high it stands (thick over a wide area is high, less so in the cold). 1536 samples along a face (6.5 km) in the app. 1024 take 7 s on four cloud cores, in the background.

## How they are drawn

`fs_clouds` (`planet.wgsl`): a shell 16 km above the ground (0.25% of the radius; real clouds are lower, but their shadows couldn't be seen), drawn last. Higher clouds shade lower ones, the ground gets their shadow, noise adds only what is finer than the pieces (9 km and less). They fade between 2400 and 760 km above the ground (0.38 and 0.12 of the radius).

Only on the globe, and only over the layer Satellite. Mountains are drawn at most 12 times as high while clouds are shown, or they would stand out through them.

In the app: Show > Clouds, "Another day", and the month above the globe. `RG_CLOUDS=<1-12>` for scripts.

**Export:** `NAME_clouds.png` (`exports-raster.md`), the sky shown in the app.

**On flat maps** (since 2026-12-31, `map_clouds` in `planet.wgsl`, picture: `img/clouds-map.jpg`): the same clouds in the light of maps, from the upper left, with their shadow in the same colour. They fade like on the globe, by how much a map shows from top to bottom. In all projections.

**Drift** (switch under Show > Clouds): each cloud goes with the air that wound it up (`Ways::drift`, 26 km apart on the cube's faces, in the texture `drift_tex`). For five hours of wind and no longer, or the shapes would be drawn out into threads; a second copy, half a round apart, fades in while the first fades out. A round takes 14 seconds. Typhoons turn as a whole. The app draws 30 pictures a second while they drift, so it is off at first. `RG_DRIFT=0.3` holds them for a picture.

## What was tried

- Noise carried by the wind: see above.
- The whole quilt carried by the wind for 18 hours: marbled paper again, only prettier. Hence the two clocks.
- Thickening clouds without a limit: flat white blobs with hard edges.
- Cuts without both pieces showing: scalloped edges where a bright cluster was cut through.
- A new piece's square border joining the cutting last: straight edges hundreds of km long. Borders go first now.
- Noise from 26 km down in the shader: mushy holes in the real texture.
- Clear sea taken as the darkest few percent everywhere: the sun's mirror on the water stayed as grey patches.

## Not done

- **City lights at night:** dropped (Matt, 2026-12-28): towns before electricity can't be seen from space.
- Clouds drift, but the weather doesn't change: no fronts that pass, no typhoons that travel. None close to the ground.
- Clouds don't know mountains and coasts, only the climate there. All pieces are from over the sea: no afternoon showers dotted over rainforest.
- Typhoons don't look for the end of summer; they need warm water only.
- Polar day and night, dust, fog in valleys.
