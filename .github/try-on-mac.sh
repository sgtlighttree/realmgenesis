#!/bin/bash
# Use the app on a Mac without anybody there: quit it, save and open worlds with the dialogs.
# try-on-mac.sh <app> <folder for pictures>
set -euo pipefail
app=$1
looks=$2
mkdir -p "$looks"

# Keep what the app was doing, and give up.
stuck() {
  echo "✗ $1"
  screencapture -x "$looks/stuck.png" || true
  sample "$pid" 2 -file "$looks/stuck.txt" || true
  kill -9 "$pid" || true
  exit 1
}
# The app must end by itself within so many seconds.
ends_within() {
  for _ in $(seq 1 "$1"); do
    if ! kill -0 "$pid" 2>/dev/null; then wait "$pid"; return; fi
    sleep 1
  done
  stuck "it didn't end"
}
# Its log must say this within so many seconds.
says_within() {
  for _ in $(seq 1 "$1"); do
    if grep -q "$2" log.txt; then return; fi
    sleep 1
  done
  cat log.txt
  stuck "it never said \"$2\""
}
# What the Dock's Quit sends.
quit_from_outside() {
  osascript -l JavaScript -e "ObjC.import('AppKit'); \$.NSRunningApplication.runningApplicationWithProcessIdentifier($pid).terminate"
}

echo "— Nothing to lose: ⌘Q ends it at once."
RG_RES=96 RG_QUIT=1 "$app" & pid=$!
ends_within 120

echo "— Nothing to lose: the Dock's Quit ends it too."
RG_RES=96 "$app" > log.txt 2>&1 & pid=$!
says_within 120 "World ready"
sleep 3
quit_from_outside
ends_within 20

echo "— An unsaved close-up: the Dock's Quit asks first."
RG_QUIT=wait RG_CLOSE_UP=36,12,150 RG_SHOT="$looks/quit.png" RG_SHOT_UI=1 RG_SHOT_EXIT=1 "$app" > log.txt 2>&1 & pid=$!
says_within 300 "Close-up ready"
sleep 3
quit_from_outside
ends_within 60
test -s "$looks/quit.png"

echo "— Save with the dialog."
RG_RES=96 RG_SAVE=ask "$app" > log.txt 2>&1 & pid=$!
says_within 120 "World ready"
sleep 10
screencapture -x "$looks/save.png"
osascript -e 'tell application "System Events" to key code 36' # Return
says_within 60 "Saved"
grep "Saved" log.txt
quit_from_outside
ends_within 20
file=$(ls "$HOME"/RealmGenesis/*.rgworld)
ls -la "$file"

echo "— Open that file."
"$app" "$file" > log.txt 2>&1 & pid=$!
says_within 120 "Opened"
sleep 3
quit_from_outside
ends_within 20

echo "— The dialog for opening."
RG_RES=96 RG_LOAD=ask "$app" & pid=$!
sleep 20
screencapture -x "$looks/open.png"
kill -0 "$pid"
kill -9 "$pid"
echo "✓ all of it works"
