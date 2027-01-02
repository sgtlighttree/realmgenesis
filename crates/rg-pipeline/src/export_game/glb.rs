//! A small writer for `.glb`: glTF 2.0 in one file, as Blender and all engines read it
//! (<https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html>). Only what our terrain needs:
//! triangle meshes with normals, one plain or painted material each, PNGs inside the file.
//!
//! Axes as glTF wants them: y is up, x is east, so z is **south**. Meters.

use serde_json::{json, Value};
use std::io::{self, Write};

pub struct Mesh {
    pub name: String,
    pub positions: Vec<[f32; 3]>,
    /// Empty: every face is flat, and programs work it out.
    pub normals: Vec<[f32; 3]>,
    /// Places on the pictures, 0, 0 in the top left corner. Empty without pictures.
    pub uvs: Vec<[f32; 2]>,
    /// Three for each triangle, counterclockwise as seen from its front.
    pub triangles: Vec<u32>,
    pub material: Material,
}

/// How a mesh looks.
pub struct Material {
    /// Linear red, green, blue and how solid it is, 0 to 1. Multiplied with the picture.
    pub color: [f32; 4],
    /// 0 is a mirror, 1 is dull.
    pub rough: f32,
    /// PNG files: the color, and the normals (red east, green north, blue up).
    pub picture: Option<Vec<u8>>,
    pub normals: Option<Vec<u8>>,
    /// The picture is a table of single colors: nothing is mixed with its neighbors.
    pub is_table: bool,
}

const FLOAT: u32 = 5126;
const UINT: u32 = 5125;

/// The parts of the file, collected one by one.
#[derive(Default)]
struct Parts {
    /// All numbers and pictures, one after the other.
    bin: Vec<u8>,
    views: Vec<Value>,
    accessors: Vec<Value>,
    images: Vec<Value>,
    /// For each picture, its way of being read: 0 smooth, 1 point by point.
    samplers: Vec<u32>,
}

impl Parts {
    /// Adds bytes, returns the number of the view. Each begins at a multiple of 4, as the format asks.
    fn view(&mut self, bytes: impl Iterator<Item = u8>, target: Option<u32>) -> usize {
        let from = self.bin.len();
        self.bin.extend(bytes);
        let mut view = json!({ "buffer": 0, "byteOffset": from, "byteLength": self.bin.len() - from });
        if let Some(t) = target {
            view["target"] = json!(t);
        }
        while !self.bin.len().is_multiple_of(4) {
            self.bin.push(0);
        }
        self.views.push(view);
        self.views.len() - 1
    }

    fn vectors<const N: usize>(&mut self, of: &[[f32; N]], bounds: bool) -> usize {
        let view = self.view(of.iter().flatten().flat_map(|v| v.to_le_bytes()), Some(34962));
        let mut a = json!({ "bufferView": view, "componentType": FLOAT, "count": of.len(), "type": format!("VEC{N}") });
        if bounds {
            let along = |k: usize, pick: fn(f32, f32) -> f32| of.iter().map(|v| v[k]).reduce(pick).unwrap_or(0.0);
            a["min"] = (0..N).map(|k| along(k, f32::min)).collect();
            a["max"] = (0..N).map(|k| along(k, f32::max)).collect();
        }
        self.accessors.push(a);
        self.accessors.len() - 1
    }

    fn picture(&mut self, png: &[u8], is_table: bool) -> usize {
        self.samplers.push(is_table as u32);
        let view = self.view(png.iter().copied(), None);
        self.images.push(json!({ "bufferView": view, "mimeType": "image/png" }));
        self.images.len() - 1
    }
}

/// Write meshes as one `.glb`. Meshes without triangles are left out.
pub fn write(out: &mut impl Write, meshes: &[Mesh]) -> io::Result<()> {
    let mut parts = Parts::default();
    let (mut nodes, mut all, mut materials) = (Vec::new(), Vec::new(), Vec::new());
    for m in meshes.iter().filter(|m| !m.triangles.is_empty()) {
        let mut attributes = json!({ "POSITION": parts.vectors(&m.positions, true) });
        if !m.normals.is_empty() {
            attributes["NORMAL"] = json!(parts.vectors(&m.normals, false));
        }
        if !m.uvs.is_empty() {
            attributes["TEXCOORD_0"] = json!(parts.vectors(&m.uvs, false));
        }
        if m.material.normals.is_some() {
            // The pictures lie flat with north at the top, so everywhere red points east. Programs
            // would work this out themselves, but not all in the same way.
            attributes["TANGENT"] = json!(parts.vectors(&vec![[1.0, 0.0, 0.0, 1.0]; m.positions.len()], false));
        }
        let view = parts.view(m.triangles.iter().flat_map(|v| v.to_le_bytes()), Some(34963));
        parts.accessors.push(json!({ "bufferView": view, "componentType": UINT, "count": m.triangles.len(), "type": "SCALAR" }));
        let look = &m.material;
        let mut material = json!({
            "name": m.name,
            "pbrMetallicRoughness": { "baseColorFactor": look.color, "metallicFactor": 0.0, "roughnessFactor": look.rough },
        });
        if look.color[3] < 1.0 {
            material["alphaMode"] = json!("BLEND");
        }
        // Texture k is picture k.
        if let Some(p) = &look.picture {
            material["pbrMetallicRoughness"]["baseColorTexture"] = json!({ "index": parts.picture(p, look.is_table) });
        }
        if let Some(p) = &look.normals {
            material["normalTexture"] = json!({ "index": parts.picture(p, false) });
        }
        let index = all.len();
        all.push(json!({ "name": m.name, "primitives": [{ "attributes": attributes, "indices": parts.accessors.len() - 1, "material": index }] }));
        materials.push(material);
        nodes.push(json!({ "name": m.name, "mesh": index }));
    }
    let mut gltf = json!({
        "asset": { "version": "2.0", "generator": "RealmGenesis" },
        "scene": 0,
        "scenes": [{ "nodes": (0..nodes.len()).collect::<Vec<_>>() }],
        "nodes": nodes,
        "meshes": all,
        "materials": materials,
        "accessors": parts.accessors,
        "bufferViews": parts.views,
        "buffers": [{ "byteLength": parts.bin.len() }],
    });
    if !parts.images.is_empty() {
        gltf["textures"] = parts.samplers.iter().enumerate().map(|(k, s)| json!({ "source": k, "sampler": s })).collect();
        // Smooth, with smaller copies for the distance, and no repeats at the edges.
        gltf["samplers"] = json!([{ "magFilter": 9729, "minFilter": 9987, "wrapS": 33071, "wrapT": 33071 }, { "magFilter": 9728, "minFilter": 9728, "wrapS": 33071, "wrapT": 33071 }]);
        gltf["images"] = json!(parts.images);
    }
    let mut text = serde_json::to_vec(&gltf)?;
    while !text.len().is_multiple_of(4) {
        text.push(b' ');
    }
    let long = |n: usize| u32::try_from(n).map_err(|_| io::Error::other("a .glb can't be larger than 4 GB"));
    out.write_all(b"glTF")?;
    for v in [2, long(12 + 8 + text.len() + 8 + parts.bin.len())?, long(text.len())?] {
        out.write_all(&v.to_le_bytes())?;
    }
    out.write_all(b"JSON")?;
    out.write_all(&text)?;
    out.write_all(&long(parts.bin.len())?.to_le_bytes())?;
    out.write_all(b"BIN\0")?;
    out.write_all(&parts.bin)
}
