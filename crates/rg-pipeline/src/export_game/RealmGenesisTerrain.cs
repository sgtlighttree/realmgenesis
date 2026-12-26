// Builds a terrain from a folder that RealmGenesis has exported for Unity 6.
// Menu: Tools > RealmGenesis. It must lie in a folder named "Editor".
using System;
using System.IO;
using UnityEditor;
using UnityEngine;
using UnityEngine.Rendering;

public static class RealmGenesisTerrain
{
    // The fields of terrain.json that are used here.
    [Serializable]
    class Info
    {
        public string name = "";
        public int points = 0;
        public float width_m = 0, spacing_m = 0, lowest_m = 0, highest_m = 0;
        public Layer[] layers = null;
    }

    [Serializable]
    class Layer
    {
        public string name = "";
        public float[] color = null;
    }

    [MenuItem("Tools/RealmGenesis/Build terrain, painted with the picture")]
    static void BuildWithPicture() { Build(true); }

    [MenuItem("Tools/RealmGenesis/Build terrain, eight layers for your textures")]
    static void BuildWithLayers() { Build(false); }

    static void Build(bool picture)
    {
        string file = EditorUtility.OpenFilePanel("Choose terrain.json", "Assets", "json");
        if (file == "") return;
        file = Path.GetFullPath(file).Replace('\\', '/');
        string assets = Path.GetFullPath(Application.dataPath).Replace('\\', '/');
        if (!file.StartsWith(assets + "/"))
        {
            EditorUtility.DisplayDialog("RealmGenesis", "Move the exported folder into this project's Assets folder first.", "OK");
            return;
        }
        // The folder on the disk, and as Unity names it ("Assets/...").
        string disk = Path.GetDirectoryName(file).Replace('\\', '/');
        string folder = "Assets" + disk.Substring(assets.Length);
        Info info = JsonUtility.FromJson<Info>(File.ReadAllText(file));

        // Files that an earlier run has made are made anew.
        string made = folder + "/Terrain";
        AssetDatabase.DeleteAsset(made);
        AssetDatabase.CreateFolder(folder, "Terrain");

        int n = info.points;
        var data = new TerrainData();
        data.heightmapResolution = n;
        // After the resolution: setting that changes the size.
        data.size = new Vector3(info.width_m, info.highest_m - info.lowest_m, info.width_m);
        AssetDatabase.CreateAsset(data, made + "/Terrain.asset");
        data.SetHeights(0, 0, Heights(disk + "/heights.raw", n));
        data.terrainLayers = picture ? PictureLayer(info, folder, made) : PlainLayers(info, made);
        if (!picture) data.SetAlphamaps(0, 0, Shares(info, disk, data));

        var root = new GameObject(info.name);
        GameObject ground = Terrain.CreateTerrainGameObject(data);
        ground.name = "Terrain";
        ground.transform.parent = root.transform;
        // Sea level is y = 0, and the middle of the landscape x = z = 0.
        ground.transform.position = new Vector3(-0.5f * info.width_m, info.lowest_m, -0.5f * info.width_m);
        Terrain terrain = ground.GetComponent<Terrain>();
        // Beyond this distance the terrain's own small picture of itself is drawn.
        terrain.basemapDistance = 20000;
        RenderPipelineAsset pipeline = GraphicsSettings.currentRenderPipeline;
        if (pipeline != null && pipeline.defaultTerrainMaterial != null) terrain.materialTemplate = pipeline.defaultTerrainMaterial;

        Material water = WaterMaterial(pipeline);
        AssetDatabase.CreateAsset(water, made + "/Water.mat");
        if (info.lowest_m < 0)
        {
            GameObject sea = GameObject.CreatePrimitive(PrimitiveType.Plane); // 10 m wide
            sea.name = "Sea";
            sea.transform.parent = root.transform;
            sea.transform.localScale = new Vector3(info.width_m / 10, 1, info.width_m / 10);
            sea.GetComponent<MeshRenderer>().sharedMaterial = water;
        }
        Mesh lakes = Lakes(info, disk + "/lakes.raw");
        if (lakes != null)
        {
            AssetDatabase.CreateAsset(lakes, made + "/Lakes.asset");
            var sheet = new GameObject("Lakes", typeof(MeshFilter), typeof(MeshRenderer));
            sheet.transform.parent = root.transform;
            sheet.GetComponent<MeshFilter>().sharedMesh = lakes;
            sheet.GetComponent<MeshRenderer>().sharedMaterial = water;
        }
        AssetDatabase.SaveAssets();
        Undo.RegisterCreatedObjectUndo(root, "Build terrain");
        Selection.activeGameObject = root;
    }

    /// 16-bit numbers, the southern row first, as [z, x] from 0 to 1.
    static float[,] Heights(string file, int n)
    {
        byte[] b = File.ReadAllBytes(file);
        var heights = new float[n, n];
        for (int z = 0, k = 0; z < n; z++)
            for (int x = 0; x < n; x++, k += 2)
                heights[z, x] = (b[k] | b[k + 1] << 8) / 65535f;
        return heights;
    }

    /// One layer: the picture over the whole terrain.
    static TerrainLayer[] PictureLayer(Info info, string folder, string made)
    {
        string path = folder + "/color.png";
        var importer = (TextureImporter)AssetImporter.GetAtPath(path);
        importer.maxTextureSize = 8192;
        importer.npotScale = TextureImporterNPOTScale.None;
        importer.wrapMode = TextureWrapMode.Clamp;
        importer.SaveAndReimport();
        // The middles of the first and the last pixel lie on the edges.
        float wide = info.width_m * info.points / (info.points - 1);
        var layer = new TerrainLayer
        {
            diffuseTexture = AssetDatabase.LoadAssetAtPath<Texture2D>(path),
            tileSize = new Vector2(wide, wide),
            tileOffset = new Vector2(0.5f * info.spacing_m, 0.5f * info.spacing_m),
        };
        AssetDatabase.CreateAsset(layer, made + "/picture.terrainlayer");
        return new[] { layer };
    }

    /// One layer for each kind of ground in a plain color, to be given a texture later.
    static TerrainLayer[] PlainLayers(Info info, string made)
    {
        var layers = new TerrainLayer[info.layers.Length];
        for (int k = 0; k < layers.Length; k++)
        {
            float[] c = info.layers[k].color;
            var plain = new Texture2D(4, 4, TextureFormat.RGBA32, true);
            var pixels = new Color32[16];
            // No alpha: some pipelines read it as smoothness.
            for (int i = 0; i < 16; i++) pixels[i] = new Color32((byte)c[0], (byte)c[1], (byte)c[2], 0);
            plain.SetPixels32(pixels);
            plain.Apply();
            string name = made + "/" + info.layers[k].name;
            AssetDatabase.CreateAsset(plain, name + ".asset");
            layers[k] = new TerrainLayer { diffuseTexture = plain, tileSize = new Vector2(10, 10) };
            AssetDatabase.CreateAsset(layers[k], name + ".terrainlayer");
        }
        return layers;
    }

    /// How much of each layer lies where, as [z, x, layer].
    static float[,,] Shares(Info info, string disk, TerrainData data)
    {
        int n = info.points, size = Mathf.Min(n - 1, 2048);
        data.alphamapResolution = size;
        var shares = new float[size, size, info.layers.Length];
        for (int part = 0; part < 2; part++)
        {
            var picture = new Texture2D(2, 2);
            picture.LoadImage(File.ReadAllBytes(disk + "/covers_" + (part + 1) + ".png"));
            // Unity's pixels begin at the bottom, which is the south.
            Color32[] p = picture.GetPixels32();
            UnityEngine.Object.DestroyImmediate(picture);
            for (int z = 0; z < size; z++)
                for (int x = 0; x < size; x++)
                {
                    Color32 c = p[At(z, size, n) * n + At(x, size, n)];
                    shares[z, x, 4 * part] = c.r / 255f;
                    shares[z, x, 4 * part + 1] = c.g / 255f;
                    shares[z, x, 4 * part + 2] = c.b / 255f;
                    shares[z, x, 4 * part + 3] = c.a / 255f;
                }
        }
        return shares;
    }

    /// The nearest of `n` points for the k-th of `size`, both from edge to edge.
    static int At(int k, int size, int n)
    {
        return (int)((k * (long)(n - 1) + (size - 1) / 2) / (size - 1));
    }

    static Material WaterMaterial(RenderPipelineAsset pipeline)
    {
        Material usual = pipeline != null ? pipeline.defaultMaterial : AssetDatabase.GetBuiltinExtraResource<Material>("Default-Material.mat");
        var water = new Material(usual) { name = "Water", color = new Color(0.08f, 0.24f, 0.32f) };
        // The name depends on the render pipeline.
        foreach (string smooth in new[] { "_Smoothness", "_Glossiness" })
            if (water.HasProperty(smooth)) water.SetFloat(smooth, 0.9f);
        return water;
    }

    /// Lakes as one mesh. The file has the level of the water at each point, 0 where there is none; it
    /// reaches one point beyond the shore, so the ground cuts it off.
    static Mesh Lakes(Info info, string file)
    {
        byte[] b = File.ReadAllBytes(file);
        int n = info.points;
        float step = (info.highest_m - info.lowest_m) / 65535f;
        var number = new int[n * n];
        var points = new System.Collections.Generic.List<Vector3>();
        var triangles = new System.Collections.Generic.List<int>();
        Func<int, int> level = i => b[2 * i] | b[2 * i + 1] << 8;
        Func<int, int> point = i =>
        {
            if (number[i] == 0)
            {
                points.Add(new Vector3(i % n * info.spacing_m - 0.5f * info.width_m, info.lowest_m + level(i) * step, i / n * info.spacing_m - 0.5f * info.width_m));
                number[i] = points.Count;
            }
            return number[i] - 1;
        };
        for (int z = 0; z + 1 < n; z++)
            for (int x = 0; x + 1 < n; x++)
            {
                int i = z * n + x;
                if (level(i) == 0 || level(i + 1) == 0 || level(i + n) == 0 || level(i + n + 1) == 0) continue;
                // Clockwise from above, as Unity wants the front.
                triangles.AddRange(new[] { point(i), point(i + n), point(i + 1), point(i + 1), point(i + n), point(i + n + 1) });
            }
        if (points.Count == 0) return null;
        var mesh = new Mesh { name = "Lakes", indexFormat = IndexFormat.UInt32 };
        mesh.SetVertices(points);
        mesh.SetTriangles(triangles, 0);
        mesh.RecalculateNormals();
        mesh.RecalculateBounds();
        return mesh;
    }
}
