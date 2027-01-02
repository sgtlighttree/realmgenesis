//! The README of each export: what to do in that engine, with this landscape's numbers filled in.
//! The steps follow the engines' own documentation; the pages are named in the text.

use super::{unreal_z_scale, Engine, Scene, Source, What};
use crate::masks::{Cover, Measure};

pub(super) fn of(engine: Engine, s: &Scene, what: &What, name: &str) -> String {
    let title = format!("{name}: a RealmGenesis landscape for {}", engine.title());
    let real_km = s.width_m * what.smaller() / 1000.0;
    let kind = match what.from {
        Source::CloseUp(_) => "a close-up",
        Source::Region(_) => "a piece of the planet",
    };
    let taller = if s.taller == 1.0 { "Heights are in true proportion.".to_string() } else { format!("Heights are {} times as high as in true proportion.", short(s.taller)) };
    let facts = format!(
        "This is {kind}, {} km wide in the world and {} m wide here (1 : {:.0}).\n{taller} The ground goes from {:.2} m to {:.2} m; sea level is 0.\n{} x {} points, {:.4} m apart. North is up in all pictures.",
        short(real_km), short(s.width_m), what.smaller(), s.lowest_m, s.highest_m, s.n, s.n, s.spacing()
    );
    let steps = match engine {
        Engine::Godot => godot(s),
        Engine::Unity => unity(s),
        Engine::Unreal => unreal(s),
        Engine::Mesh => mesh(name),
    };
    let more = if engine == Engine::Mesh { String::new() } else { format!("\n\nTHE PICTURES\n\n{}", pictures(engine)) };
    format!("{title}\n{}\n\n{facts}\n\n{steps}{more}\n", "=".repeat(title.chars().count()))
}

/// Without needless zeros.
fn short(v: f64) -> String {
    let text = format!("{v:.2}");
    text.trim_end_matches('0').trim_end_matches('.').to_string()
}

fn pictures(engine: Engine) -> String {
    let covers: String = Cover::ALL.iter().map(|c| format!("  {:<8} {}\n", c.word(), c.meaning())).collect();
    let masks: String = Measure::ALL.iter().map(|m| format!("  mask_{:<14} {}\n", format!("{}.png", m.word()), m.meaning())).collect();
    let files = if engine == Engine::Unreal {
        "layer_*.png: how much of the ground is covered with what, one picture each."
    } else {
        "covers_1.png and covers_2.png: how much of the ground is covered with what.\nThe first has forest, grass, desert and tundra in red, green, blue and alpha, the second rock, snow, beach and bed."
    };
    let green = if engine == Engine::Unreal { "south, so red, green and blue are X, Y and Z in Unreal: use it with Tangent Space Normal switched off" } else { "north" };
    format!(
        "{files} In every point all eight add up to 255:\n{covers}\nFor your own materials and for placing things (gray pictures, data and not color: switch sRGB off):\n{masks}  The slope is that of the world. If heights are exaggerated here, the ground is steeper than that.\n\ncolor.png: the ground's color without shadows (sRGB).\nnormal.png: slopes against level ground, red to the east, green to the {green}.\n  The landscape has its own normals. This one is for flat stand-ins far away."
    )
}

fn godot(s: &Scene) -> String {
    let region = super::region_points(s.n);
    format!(
        "\
WHAT TO DO

Godot has no terrain of its own. This uses Terrain3D, a free add-on (MIT license).

1. In Godot 4.5 or later open the AssetLib tab, look for Terrain3D, download and install it.
2. Project > Project Settings > Plugins: switch Terrain3D on. Restart Godot.
3. Copy this whole folder into your project.
4. Double-click build_terrain.gd. In the script editor choose File > Run.
   It makes landscape.scn and a folder \"data\" with the terrain, and opens the scene.

The color comes from color.png over eight plain white textures (forest, grass, desert, tundra, rock,
snow, beach, bed), which already lie where they belong. Select Terrain and give them real textures in
the asset dock at the bottom.
water.glb has the sea and the lakes; it is in the scene already. Lakes have their beds in the ground.

BY HAND INSTEAD

Open addons/terrain_3d/tools/importer.tscn and select Importer:
  Region Size {region}, Vertex Spacing {:.6}
  Height File Name heights.r16, Color File Name color.png
  R16 Range {:.4} to {:.4}, R16 Size {} x {}
  Import Position {half}, {half}
Then Run Import. (heights.r16: 16-bit numbers, low byte first, the northern row first.)

Documentation: https://terrain3d.readthedocs.io/en/stable/docs/import_export.html",
        s.spacing(),
        s.lowest_m,
        s.highest_m,
        s.n,
        s.n,
        half = -(s.n as i64) / 2,
    )
}

fn unity(s: &Scene) -> String {
    format!(
        "\
WHAT TO DO

1. Copy this whole folder into the Assets folder of your project and let Unity import it.
2. Tools > RealmGenesis > Build terrain, painted with the picture. Choose terrain.json in this folder.
   It makes the terrain, the sea and the lakes, and keeps what they need in a new folder \"Terrain\".

The other menu item paints eight layers in plain colors: forest, grass, desert, tundra, rock, snow,
beach and bed. Give them your own textures (select a layer file in the folder \"Terrain\").
Running it again makes the folder \"Terrain\" anew: change the terrain's copy, or rename it first.

If you see little of the landscape: raise the camera's far clipping plane (it is {} m wide).

BY HAND INSTEAD

GameObject > 3D Object > Terrain. In its settings (the gear) under Texture Resolutions choose Import Raw
and heights.raw:
  Depth 16 bit, Resolution {}, Byte Order Windows, Flip Vertically off
  Terrain Size {} x {:.4} x {}
Then set the terrain's position to {}, {:.4}, {}: sea level is then y = 0.
(The height is {:.4} m times 65536 / 65535, because Unity divides 16-bit numbers by 65536.
The southern row comes first.)

Documentation: https://docs.unity.com/en-us/engine/6000.0/manual/creating-environments/script-terrain/terrain-heightmaps",
        short(s.width_m),
        s.n,
        short(s.width_m),
        (s.highest_m - s.lowest_m) * 65_536.0 / 65_535.0,
        short(s.width_m),
        short(-0.5 * s.width_m),
        s.lowest_m,
        short(-0.5 * s.width_m),
        s.highest_m - s.lowest_m,
    )
}

fn unreal(s: &Scene) -> String {
    // From Unreal's table of recommended sizes.
    let (sections, components) = match s.n {
        505 => ("2x2", 4),
        1009 => ("2x2", 8),
        2017 => ("2x2", 16),
        _ => ("2x2", 32),
    };
    let xy = s.spacing() * 100.0;
    let lakes = if s.piece.lake.iter().any(|&l| l) {
        "\nLakes are filled up to their level in heights.png and painted in color.png. If you want real water in\nthem, import heights_lake_beds.png instead, with the same numbers.\n"
    } else {
        ""
    };
    format!(
        "\
WHAT TO DO

First a material that shows the picture:
1. Drag color.png and the layer_*.png files you want into the Content Browser.
2. Make a material. In it: a Texture Sample with color.png into Base Color, and a LandscapeLayerCoords
   node with Mapping Scale {n} into the UVs of the Texture Sample. Set Roughness to 1. Save.

Then the landscape:
3. Shift+2 for Landscape mode > Manage > New > Import from File.
4. Heightmap File: heights.png from this folder.
5. Material: the one from step 2.
6. Location 0, 0, 0. Scale X {xy:.4}, Y {xy:.4}, Z {z}.
7. Check that it says: Section Size 63x63 quads, {sections} sections per component, {components} x {components} components,
   Overall Resolution {n} x {n}.
8. Import.

Sea level is Z = 0. Put a plane there, or a Water Body Ocean from the Water plugin.
{lakes}
WITH YOUR OWN TEXTURES

In the material use a Landscape Layer Blend node with layers named forest, grass, desert, tundra, rock,
snow, beach and bed, all of type LB Weight Blend. The Import panel then lists these layers: choose
the file layer_<name>.png for each, with the Layer Alphamap Type for weight-blended layers.

Why Z {z}: at Z scale 100 one gray step is 1/128 m, so {z} makes it {step:.6} m. Gray 32768 is sea level.

Documentation:
https://dev.epicgames.com/documentation/unreal-engine/importing-and-exporting-landscape-heightmaps-in-unreal-engine
https://dev.epicgames.com/documentation/unreal-engine/landscape-technical-guide-in-unreal-engine",
        n = s.n,
        z = unreal_z_scale(s),
        step = unreal_z_scale(s) / 12_800.0,
    )
}

fn mesh(name: &str) -> String {
    format!(
        "\
WHAT TO DO

{name}.glb holds the ground with its color and normals, the sea and the lakes, in meters.

Blender: File > Import > glTF 2.0. If the view cuts it off, press N > View and raise End.
Godot: copy it into the project and drag it into a scene.
Unreal: drag it into the Content Browser.
Unity: install the package com.unity.cloud.gltfast in the Package Manager, then copy it into Assets.

The ground is one mesh of at most {0} x {0} points. Its normals point straight up on purpose: the picture
of the normals has the finer slopes, so the light shows more than the mesh does. If you make a new
material, keep that picture, or recalculate the normals.",
        super::MESH_POINTS
    )
}
