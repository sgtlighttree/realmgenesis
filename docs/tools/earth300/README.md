# Close-ups against real elevation data

Working scripts of session s12, kept as they were: paths are those of the cloud session, change them first. Get the real data with `../earth300_get.py`.

- `go.sh out.png name lat lon ...`: build, bake at 300 km, picture beside the Alps, numbers.
- `z.py out.png name,row,col[,cells] ...`: enlarged pieces. `sh2.py`: shaded pictures side by side.
- `reach.py`: slope by land upstream. `fr.py`, `an.py`: size of faces, relief, slopes. `bad.py`: one-cell walls and slots.
- `raw.py`: a bake as raw heights.

The shaded pictures draw lake beds without their water.
