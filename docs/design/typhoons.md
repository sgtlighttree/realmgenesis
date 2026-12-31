# Typhoons

Picture: `img/typhoons.jpg` (above: world 1 in the app, three years; below: the model on the real Earth, three years).

The ways of storms (typhoons, hurricanes, cyclones: the same thing), worked out from the climate that a world has. Nothing is stored. 100 years take about 0.5 s.

- **Core:** `rg-climate/src/storms.rs` (`Sky`, `Storm`), `rg-pipeline/src/typhoons.rs` (strengths and colors, how often one comes to a place, layers for vector files).
- **App:** `rg-app/src/typhoons.rs` works them out in the background. Show → Typhoons draws the ways: all of three years, or those of one month in fifteen. A town's card says how often one comes, in which months, and the strongest wind in a century.
- **Clouds:** the storms in the satellite view stand where storms of that month were typhoons, three times as many as there would be at once (`LIVELY`), so that most skies have one.
- **Export:** "The whole world" writes `<name>_climate.svg` with winds, currents and typhoons, and a GeoJSON for each of these layers.

## How

After Emanuel, Ravela, Vivant & Risi (2006): seeds are thrown at random, the wind carries them, the sea feeds them.

1. **Birth:** over warm sea with much rain, off the equator (nothing turns there), where the winds low and high don't differ much. "Warm" is against the mean of this planet's own warm seas (Vecchi & Soden 2007), so a hothouse isn't all storms.
2. **The wind that carries it:** the climate has only the wind near the ground. The wind at 5 km is that plus the "thermal wind", from how the temperature changes to the north and east. That turns storms back to the east in the middle latitudes. To this comes the storm's own drift to the pole and the west, and some days' weather by chance. The same thermal wind gives the difference between low and high winds.
3. **Strength:** grows in about three days to what the sea can feed (the curve of DeMaria & Kaplan 1994), less over cool water and where the winds differ. Over land it dies away within a day or so (after Kaplan & DeMaria 1995).

The constants of the two last papers are from memory: a search confirmed the models, not the numbers. The rates in `grow` were set by hand on Earth.

## Compared with Earth

`cargo run -p rg-climate --release --example storms <heights.f32> <out.png>`; real numbers are rounded means from [NOAA's hurricane FAQ](https://www.aoml.noaa.gov/hrd/tcfaq/E10.html) and [Wikipedia](https://en.wikipedia.org/wiki/Tropical_cyclone_basins).

| Named storms a year | Model | Earth |
| --- | --- | --- |
| Western North Pacific | 16 | 26 |
| Eastern North Pacific | 8.5 | 17 |
| Atlantic | 8 | 12 |
| North Indian | 3.5 | 5 |
| South Indian | 14 | 16 |
| South Pacific | 25 | 10 |
| South Atlantic | 6 | almost none |
| All | 81 | 86 |

Right without having been put in: the seasons (August and September in the north, January to March in the south), two seasons in the North Indian Ocean around the monsoon, storms that hit Luzon and Taiwan or turn off to Japan, few in Mindanao.

**Wrong:** too many in the South Pacific and off Brazil, too few off Mexico and in the western Pacific. The climate model has the southern seas too warm and wet there; that is where to mend it, not here.

**Not done:** typhoons that harm towns or keep people off a coast; tracks on finished maps; painted climate changes them, but only the parts that the storms read (temperature, rain, wind).
