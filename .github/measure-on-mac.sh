#!/bin/bash
# How fast the planet is drawn by a real Apple graphics card (through Metal): the app's own
# measurement (crates/rg-app/src/measure_drawing.rs), as many pixels as a MacBook Air's view has.
# measure-on-mac.sh <app> <file for the numbers>
app=$1
export RG_DETAIL=0 RG_PX=2200x1500 RG_SEED=3 RG_RES=512
RG_SAVE=1 RG_QUIT=1 "$app"
# Out of the app's own folder: try-on-mac.sh expects that empty.
world=$RUNNER_TEMP/speed.rgworld
mv "$HOME"/RealmGenesis/*.rgworld "$world"
for at in "RG_CLOUDS=7 RG_DIST=14000000" "RG_CLOUDS=7 RG_DIST=3000000" "RG_DIST=700000" "RG_VIEW=map" "RG_LOOK=parchment RG_DIST=14000000" "RG_LOOK=atlas RG_VIEW=map RG_MAP_WIDTH=60" "RG_BUSY=1 RG_DIST=700000 RG_LAT=36 RG_LON=-116" "RG_CLOSE_UP=36,-116,200 RG_DIST=150000 RG_LAT=36 RG_LON=-116"; do
  echo "== $at"
  env $at RG_MEASURE=1 "$app" "$world" 2>&1 | grep -E " ms |pixels|panic|error" || true
done | tee "$2"
