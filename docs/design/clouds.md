# Clouds

Clouds over the globe, from the planet's own climate (`rg-pipeline/src/clouds.rs`). First pictures: `img/clouds-first.jpg` (before the app drew them), `img/clouds-app.jpg`. **Only a picture:** nothing is stored, nothing else in the world depends on it.

## How they are made

One sky is one day of a month (or of the year's mean). 7 numbers per place from the climate (1° cells): wind, warmth as if at sea level, cover, and which kind of cloud.

1. **Cover:** rain divided by what air of that temperature can hold, so cold wet lands are as cloudy as warm ones. At sea at least 30%.
2. **Storms:** 900 random places are tried. A storm stands where warmth changes by more than 3 to 8 °C in 1000 km, at least 1500 km from the next, counterclockwise in the north, clockwise in the south. Over seas above 26 °C now and then a hurricane with an eye.
3. **The air is followed back** 7, 20 and 46 hours through wind, storms and turbulence. Large shapes are read where the air was 46 hours ago, small ones where it was 7 hours ago: small clouds don't live long, and would be drawn out into threads. This is what makes spirals and streaks.
4. **Air that came from a warmer place rises** and makes clouds; from a colder place it sinks and clears. That gives the comma shape of real storms without drawing it.
5. **Kinds:** clusters of round towers in moist heat; closed cells over cold water west of dry coasts; specks in fair weather; bands and streaks elsewhere.

Two bytes per sample: how much is hidden, how high it stands. 1024 samples along a face (10 km): about 10 s on four cloud cores, in the background. Where neighbours differ much, the mean of four places counts. The ways of the air are worked out every 27 km and joined by curves: straight lines gave steps along the edges of storms.

## How they are drawn

`fs_clouds` (`planet.wgsl`): a shell 16 km above the ground (0.25% of the radius; real clouds are lower, but their shadows couldn't be seen), drawn last. Higher clouds shade lower ones, the ground gets their shadow, noise adds what is finer than the samples. They fade between 2400 and 760 km above the ground (0.38 and 0.12 of the radius).

Only on the globe, and only over the layer Satellite. Mountains are drawn at most 12 times as high while clouds are shown, or they would stand out through them.

In the app: Show > Clouds, "Another day", and the month above the globe. `RG_CLOUDS=<1-12>` for scripts.

**Export:** `NAME_clouds.png` (`exports-raster.md`), the sky shown in the app.

## What was tried

- Turbulence of 9 m/s everywhere: marbled paper, above all in the tropics. Now slower, and much slower near the equator.
- A hard limit between cloud and none: torn paper. Now thickness grows from the edge inwards.
- Specks on a single noise: worms. Now three sizes.

## Not done

- **City lights at night:** dropped (Matt, 2026-12-28): towns before electricity can't be seen from space.
- Clouds don't move. No clouds on flat maps, nor close to the ground.
- Hurricanes don't look for the end of summer; they need warm water only.
- Polar day and night, dust, fog in valleys.
