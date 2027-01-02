# Raster exports for Blender, compositing and game engines (R5a)

Code: `rg-pipeline/src/export_raster.rs`. Try it with
`cargo run -p rg-pipeline --release --example export_raster -- <seed | world.rgworld> <folder> [width]`.

## What gets written

For a world called `NAME`, one image grid (`width × width/2`, 8192 × 4096 by default):

| File | Format | Contents |
|---|---|---|
| `NAME_height.png` | 16-bit grey | `metres = (grey − 32768) · 0.5` |
| `NAME_height.exr` | 32-bit float, one channel `Y`, ZIP | metres above sea level, exact |
| `NAME_albedo.png` | 8-bit sRGB | the satellite layer: surface colour without hillshade, rivers not drawn |
| `NAME_land.png` | 8-bit grey | 255 = land (lakes included), 0 = ocean |
| `NAME_lakes.png` | 8-bit grey | 255 = lake |
| `NAME_rivers.png` | 8-bit grey | river lines about one pixel wide, soft-edged; not true widths |
| `NAME_clouds.png` | 8-bit grey | how much of the ground the clouds of one day hide; the alpha of white (`clouds.md`). In the app: the month and day that are shown |
| `NAME_fjords.png` | 8-bit grey | how much of each pixel is fjord, in true width (s11) |
| `NAME_states.png`, `NAME_cultures.png` | 8-bit sRGB | who holds the land, in the app's colours |
| `NAME_states_id.png`, `NAME_cultures_id.png` | 16-bit grey | one grey level per state or culture, 0 = sea or nobody. For masks: compare with the `grey` in the JSON (÷ 65535 where levels run 0..1) |
| `NAME_peoples.json` | | names, colours, grey levels, people, land, seat and overlord |
| `NAME.json` | | bounds, size, radius, scale and offset, sea level, height range, file names |

- **Projection:** equirectangular. The top row is north, column 0 starts at 180° W, and pixel centres sit at half steps, so the left and right edges join on a sphere without a doubled column.
- **Surface:** the one the app displays (`terrain_sampler`). At lakes it is the lake bed, as in the app.
- **Real detail:** `world_cell_m` in the JSON is the world's own sample spacing (31 km at Normal). Pixels finer than that only interpolate.

- **The masks never overlap:** a river pixel is dry land, a lake pixel is land. To paint rivers, mix the albedo towards `river_srgb` (in the JSON) by the river mask. Fjords likewise, towards the colour of the sea at their mouth; the land mask and the heights don't have them.

## Decisions

- **Sea level is always grey 32768 and a step is 0.5 m** (1 m if a world's relief passes about ±15 km). The older heightmap export stretches grey from the lowest to the highest point. That is slightly finer, but every world then needs its own numbers typed into the importer. The step is far below what a 5 km pixel can show, and the EXR has the exact values.
- **Land never rounds down to sea level.** `grey > 32768` is land and nothing else is, so the coast in the PNG is the coast in the masks and the EXR.
- **An in-house EXR writer** (about 100 lines, `export_raster/exr.rs`) instead of the `exr` crate (1.74.3, BSD-3-Clause, pure Rust). The crate adds about five crates to the tree for one file layout. If we ever read EXR files, use the crate.
- **ZIP compression saves only about 12%** on exact 32-bit heights (119 MB against 134 MB at 8192 × 4096). Rounding to 1/32 m would bring it to about 85 MB. We keep the exact values.
- **Bands of 64 rows**, so memory doesn't grow with the image: 238 MB peak for the whole process at 8192 × 4096, generation included.

## Checks

- Unit tests: every pixel of both files against the world's sampler, at the position the JSON's formula gives; orientation; bit-exact EXR round trip.
- The reference library (OpenEXR 3.5.5, Python) opens the 8192 × 4096 EXR. It differs from the PNG by at most 0.5 m, and the coast agrees at every pixel.

## Blender

Paste this into Blender's Scripting tab, set the path, and run it. It builds the globe, or a flat map with `FLAT = True`, at the planet's real proportions: 1 Blender unit is 1000 km, so an Earth-sized planet has a radius of 6.371.

```python
import bpy, json, math, os

SIDECAR = "/path/to/NAME.json"
EXAGGERATION = 20    # 1 = true scale (mountains are then almost invisible)
FLAT_SEA = True      # False shows the sea floor
FLAT = False         # True builds a flat map instead of a globe

info = json.load(open(SIDECAR))
folder = os.path.dirname(SIDECAR)
unit_m = 1_000_000   # metres per Blender unit
radius = info["radius_m"] / unit_m

def sphere(cols, rows):
    """A UV sphere. (Blender's own takes minutes at this size.)"""
    point = lambda lon, lat: (radius * math.cos(lat) * math.cos(lon), radius * math.cos(lat) * math.sin(lon), radius * math.sin(lat))
    verts = [(0, 0, radius), (0, 0, -radius)]
    for r in range(1, rows):
        verts += [point(math.tau * c / cols - math.pi, math.pi / 2 - math.pi * r / rows) for c in range(cols)]
    at = lambda c, r: 2 + (r - 1) * cols + c % cols
    faces, uvs = [], []
    for c in range(cols):
        u0, u1, um, dv = c / cols, (c + 1) / cols, (c + 0.5) / cols, 1 / rows
        faces.append((0, at(c, 1), at(c + 1, 1)))
        uvs += [um, 1, u0, 1 - dv, u1, 1 - dv]
        faces.append((1, at(c + 1, rows - 1), at(c, rows - 1)))
        uvs += [um, 0, u1, dv, u0, dv]
        for r in range(1, rows - 1):
            faces.append((at(c, r), at(c, r + 1), at(c + 1, r + 1), at(c + 1, r)))
            v0, v1 = 1 - r * dv, 1 - (r + 1) * dv
            uvs += [u0, v0, u0, v1, u1, v1, u1, v0]
    mesh = bpy.data.meshes.new("Planet")
    mesh.from_pydata(verts, [], faces)
    mesh.uv_layers.new(name="UVMap").uv.foreach_set("vector", uvs)
    obj = bpy.data.objects.new("Planet", mesh)
    bpy.context.collection.objects.link(obj)
    bpy.context.view_layer.objects.active = obj
    obj.select_set(True)

if FLAT:
    bpy.ops.mesh.primitive_grid_add(x_subdivisions=1024, y_subdivisions=512, size=1, calc_uvs=True)
    bpy.context.object.scale = (2 * math.pi * radius, math.pi * radius, 1)
    bpy.ops.object.transform_apply(scale=True)
else:
    sphere(1024, 512)
bpy.ops.object.shade_smooth()

mat = bpy.data.materials.new("Planet")
mat.use_nodes = True
mat.displacement_method = "BOTH"   # real displacement, plus bump for detail finer than the mesh
bpy.context.object.data.materials.append(mat)
nodes, links = mat.node_tree.nodes, mat.node_tree.links
bsdf = next(n for n in nodes if n.type == "BSDF_PRINCIPLED")
output = next(n for n in nodes if n.type == "OUTPUT_MATERIAL")

def image(file, color_space):
    n = nodes.new("ShaderNodeTexImage")
    n.image = bpy.data.images.load(os.path.join(folder, file))
    n.image.colorspace_settings.name = color_space
    n.extension = "EXTEND"         # "Repeat" makes a spike at each pole
    return n

links.new(image(info["albedo"]["file"], "sRGB").outputs["Color"], bsdf.inputs["Base Color"])
bsdf.inputs["Roughness"].default_value = 0.9
height = image(info["height_exr"]["file"], "Non-Color").outputs["Color"]
if FLAT_SEA:
    sea = nodes.new("ShaderNodeMath")
    sea.operation = "MAXIMUM"
    sea.inputs[1].default_value = 0.0
    links.new(height, sea.inputs[0])
    height = sea.outputs[0]
disp = nodes.new("ShaderNodeDisplacement")
disp.inputs["Midlevel"].default_value = 0.0
disp.inputs["Scale"].default_value = EXAGGERATION / unit_m
links.new(height, disp.inputs["Height"])
links.new(disp.outputs["Displacement"], output.inputs["Displacement"])
```

The script handles these. If you build the material by hand, mind them:

- **Poles:** set the Image Texture's extension to **Extend**. With the default Repeat, the top row blends with the bottom row and each pole gets a spike or a pit. The Environment Texture node has the same problem and no such setting. (Measured with a map that is +4000 m at one pole and −4000 m at the other.)
- **Colour space:** set the height and mask images to **Non-Color**. Blender opens the height PNG as sRGB, which bends the heights. The EXR opens as linear, which is harmless. The albedo stays sRGB.
- **Height PNG instead of the EXR:** Midlevel 0.5, Scale = `65535 · scale_m · exaggeration / 1000000` (0.032768 per unit of exaggeration at 0.5 m).
- **Longitude:** 0° faces +X and 90° E faces +Y, north is +Z.
- **Flat map:** the vertical scale is the same as the globe's. East–west distances stretch towards the poles, as in any equirectangular map.
- **Lakes** show their beds, because the heights do.

**Checked** in Blender 5.3.1 (as the `bpy` module, Cycles on the CPU) by running the script above on seed 1 at 8192 × 4096 and comparing the rendered surface positions with the EXR. The median height error was 2–4 m at the front, both poles, the 180° seam and on the flat map, with no spikes. The largest errors (about 1–2 km) are on steep slopes, which a 1024 × 512 mesh can't follow. The UV sphere primitive matches the map's longitude to 0.00002°. EEVEE and older Blender versions were not checked.

## One close-up in Blender

In the app: Close-ups → Export. Then paste this into the Scripting tab, set the path, and run it. 1 Blender unit is 1 km. It needs Cycles; the mesh has a million points, so set `DETAIL = 256` while you place the camera (and switch the renderer or shading later).

```python
import bpy, json, os

SIDECAR = "/path/to/NAME.json"
EXAGGERATION = 2     # 1 = true scale
FLAT_SEA = True      # False shows the sea floor
DETAIL = 1024        # points along each side of the mesh; the picture has 1024

info = json.load(open(SIDECAR))
folder = os.path.dirname(SIDECAR)
unit_m = 1_000       # metres per Blender unit

bpy.ops.mesh.primitive_grid_add(x_subdivisions=DETAIL, y_subdivisions=DETAIL, size=info["blender"]["plane_size_m"] / unit_m, calc_uvs=True)
land = bpy.context.object
land.name = "Close-up"
bpy.ops.object.shade_smooth()

mat = bpy.data.materials.new("Close-up")
mat.use_nodes = True
mat.displacement_method = "BOTH"
land.data.materials.append(mat)
nodes, links = mat.node_tree.nodes, mat.node_tree.links
bsdf = next(n for n in nodes if n.type == "BSDF_PRINCIPLED")
output = next(n for n in nodes if n.type == "OUTPUT_MATERIAL")

def image(file, color_space):
    n = nodes.new("ShaderNodeTexImage")
    n.image = bpy.data.images.load(os.path.join(folder, file))
    n.image.colorspace_settings.name = color_space
    n.extension = "EXTEND"
    return n.outputs["Color"]

def calc(kind, a, b):
    n = nodes.new("ShaderNodeMath")
    n.operation = kind
    links.new(a, n.inputs[0])
    if isinstance(b, float):
        n.inputs[1].default_value = b
    else:
        links.new(b, n.inputs[1])
    return n.outputs[0]

# Rivers over the ground's colour.
linear = lambda c: ((c / 255 + 0.055) / 1.055) ** 2.4
rivers = nodes.new("ShaderNodeMix")
rivers.data_type = "RGBA"
links.new(image(info["masks"]["rivers"]["file"], "Non-Color"), rivers.inputs["Factor"])
links.new(image(info["albedo"]["file"], "sRGB"), rivers.inputs[6])
rivers.inputs[7].default_value = [linear(c) for c in info["albedo"]["river_srgb"]] + [1]
links.new(rivers.outputs[2], bsdf.inputs["Base Color"])

# Water is smooth, land isn't.
dry = calc("SUBTRACT", image(info["masks"]["land"]["file"], "Non-Color"), image(info["masks"]["lakes"]["file"], "Non-Color"))
rough = nodes.new("ShaderNodeMapRange")
links.new(dry, rough.inputs["Value"])
rough.inputs["To Min"].default_value, rough.inputs["To Max"].default_value = 0.25, 0.95
links.new(rough.outputs[0], bsdf.inputs["Roughness"])

height = image(info["height_exr"]["file"], "Non-Color")
if FLAT_SEA:
    height = calc("MAXIMUM", height, 0.0)
disp = nodes.new("ShaderNodeDisplacement")
disp.inputs["Midlevel"].default_value = 0.0
disp.inputs["Scale"].default_value = EXAGGERATION / unit_m
links.new(height, disp.inputs["Height"])
links.new(disp.outputs["Displacement"], output.inputs["Displacement"])
```

- `NAME_height` has its lakes filled, `NAME_ground` shows their beds. For flat colours without rivers, plug the albedo in directly.
- With exaggeration above 1, steep fjord walls show the 0.3 km pixels as small teeth. A 150 km close-up has pixels half as large.
- The camera's default Clip End is 1000 units (km), enough for one close-up.

**Checked** in Blender 5.3.1 (the `bpy` module, Cycles on the CPU) with seed 50's fjord coast, by looking at the render: 39 s at 1400 × 800, 24 samples. EEVEE was not checked.

## After Effects (not checked in the app)

- **Albedo and masks** are ordinary PNGs: the albedo as sRGB, the masks as luma mattes. All images share one pixel grid, so they stack without alignment. An equirectangular map is what CC Sphere expects.
- **Height EXR:** use a 32-bit project, and turn colour management off for the footage (Interpret Footage → Preserve RGB). The values are metres, so most of the image looks pure white or black until you scale it. After Effects' EXR plug-in reads a lone `Y` channel as greyscale (seen in its source, `fnordware/openexrAE`).
- **Height PNG:** sea level is mid-grey, so it can drive displacement directly with sea level as "no shift". Use 16 or 32 bits per channel; 8 leaves 128 m steps.

## Not built

- The tile pyramid for game engines, and the Unreal, Unity and Godot recipes. Notes for whoever picks it up:
  - Cut the six cube faces, not the equirectangular map: no pole pinch, and the tiles match `rg-geo`'s grid.
  - Give each tile `cells + 1` corner-aligned samples, so neighbours share their edge row and parents are every second child sample.
  - Build the edge directions from integer indices. `uv_to_dir(±1, v)` differs in the last bit between two faces, because `tan(π/4)` isn't exactly 1 in f64.
- Done 2026-12-23: the app's "Export maps" button runs this at 8192 px on a worker thread.
