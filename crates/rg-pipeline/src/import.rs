//! R3.2: importing coastlines. PNG first (Matt, s04), then SVG; GeoJSON later.
//!
//! A mask becomes a [`RasterMask`]: coverage 0 (sea) .. 1 (land) per pixel, placed on the
//! sphere as a whole-world equirect image or a regional patch. The original file bytes travel
//! with it, so the world file can store them (`conditioning.source`) and regenerate the world
//! anywhere.

use rg_tectonics::mask::{Channel, Conditioning, DecodeOpts, Elevation, MaskAdjust, Placement, Projection, RasterMask, Stroke, StrokeOp};
use rg_world::WorldFile;
use serde_json::{Value, json};
use std::sync::Arc;

/// Decode a PNG into raw values 0..1: alpha or brightness, per `channel` (`Auto` = alpha if
/// the image has a varying one, a transparent sea around opaque land, else brightness).
/// Returns the values, the size and the channel actually used.
pub fn coverage_from_png(bytes: &[u8], channel: Channel) -> Result<(Vec<f32>, u32, u32, Channel), String> {
    raw_from_png(bytes, channel, None, 1)
}

/// A PNG's size in pixels, from its header (no decode).
pub fn png_size(bytes: &[u8]) -> Result<(u32, u32), String> {
    let rd = png::Decoder::new(std::io::Cursor::new(bytes)).read_info().map_err(|e| format!("PNG: {e}"))?;
    Ok((rd.info().width, rd.info().height))
}

/// What a PNG's rows hold.
#[derive(Clone, Copy)]
struct PngRows {
    w: u32,
    h: u32,
    /// Samples per pixel.
    ch: usize,
    has_alpha: bool,
    /// The value of white: 255, or 65,535 for 16 bits (which were cut to 8 until s10: steps of
    /// 13 m on a 3000 m map, so plains became terraces).
    white: f32,
}

/// Calls `f(y, row)` for each decoded row (samples from 0 to `white`) until it
/// returns false. Rows stream one at a time, so a huge map never needs a whole-frame buffer
/// (s07: Klerga V2 is 11200×5600 RGBA, 250 MB). Interlaced PNGs (rare) fall back to one
/// frame.
fn for_each_png_row(bytes: &[u8], mut f: impl FnMut(u32, &[f32]) -> bool) -> Result<PngRows, String> {
    let mut dec = png::Decoder::new(std::io::Cursor::new(bytes));
    dec.set_transformations(png::Transformations::EXPAND);
    let mut rd = dec.read_info().map_err(|e| format!("PNG: {e}"))?;
    let (w, h) = (rd.info().width, rd.info().height);
    if w == 0 || h == 0 {
        return Err("PNG: empty image".into());
    }
    let (color, depth) = rd.output_color_type();
    let wide = depth == png::BitDepth::Sixteen;
    let ch = color.samples();
    let has_alpha = matches!(color, png::ColorType::GrayscaleAlpha | png::ColorType::Rgba);
    let line = w as usize * ch * if wide { 2 } else { 1 };
    let mut samples: Vec<f32> = Vec::with_capacity(w as usize * ch);
    let mut give = |y: u32, row: &[u8]| {
        samples.clear();
        if wide {
            samples.extend(row.chunks_exact(2).map(|b| u16::from_be_bytes([b[0], b[1]]) as f32));
        } else {
            samples.extend(row.iter().map(|&b| b as f32));
        }
        f(y, &samples)
    };
    if rd.info().interlaced {
        let mut buf = vec![0u8; rd.output_buffer_size().ok_or("PNG: image too large")?];
        let info = rd.next_frame(&mut buf).map_err(|e| format!("PNG: {e}"))?;
        for y in 0..h {
            let at = y as usize * info.line_size;
            if !give(y, &buf[at..at + line]) {
                break;
            }
        }
    } else {
        let mut y = 0;
        while let Some(row) = rd.next_row().map_err(|e| format!("PNG: {e}"))? {
            if !give(y, &row.data()[..line]) {
                break;
            }
            y += 1;
        }
    }
    Ok(PngRows { w, h, ch, has_alpha, white: if wide { 65535.0 } else { 255.0 } })
}

/// Decode a PNG into raw values 0..1 (see [`coverage_from_png`] for `channel`), keeping the
/// source-pixel rectangle `crop` (clamped like [`crop_raster`]) and box-averaging blocks of
/// `step`×`step` pixels (1 = full resolution; partial blocks at the right and bottom edges
/// average what they hold). At step 1 the values are exactly those of the whole-frame decode
/// plus `crop_raster`. Sequential, so the same bytes always give the same values.
pub fn raw_from_png(bytes: &[u8], channel: Channel, crop: Option<[u32; 4]>, step: u32) -> Result<(Vec<f32>, u32, u32, Channel), String> {
    let step = step.max(1) as usize;
    // The header pass: size and layout (the closure stops at once).
    let PngRows { w, h, ch, has_alpha, white } = for_each_png_row(bytes, |_, _| false)?;
    let use_alpha = match channel {
        Channel::Alpha => has_alpha,
        Channel::Brightness => false,
        // Alpha only if it varies somewhere: a pass that stores nothing and stops early.
        Channel::Auto => {
            let mut first: Option<f32> = None;
            let mut varies = false;
            if has_alpha {
                for_each_png_row(bytes, |_, row| {
                    for p in row.chunks(ch) {
                        let a = p[ch - 1];
                        if *first.get_or_insert(a) != a {
                            varies = true;
                            return false;
                        }
                    }
                    true
                })?;
            }
            varies
        }
    };
    let (x0, y0, cw, crows) = match crop {
        Some(r) => {
            let x0 = r[0].min(w - 1);
            let y0 = r[1].min(h - 1);
            (x0 as usize, y0 as usize, r[2].clamp(1, w - x0) as usize, r[3].clamp(1, h - y0) as usize)
        }
        None => (0, 0, w as usize, h as usize),
    };
    let (ow, oh) = (cw.div_ceil(step), crows.div_ceil(step));
    let mut out: Vec<f32> = Vec::with_capacity(ow * oh);
    let mut acc = vec![0.0f64; ow];
    for_each_png_row(bytes, |y, row| {
        let Some(ry) = (y as usize).checked_sub(y0) else { return true };
        if ry >= crows {
            return false;
        }
        for rx in 0..cw {
            let p = &row[(x0 + rx) * ch..(x0 + rx + 1) * ch];
            let v = if use_alpha {
                p[ch - 1] / white
            } else if ch >= 3 {
                (0.2126 * p[0] + 0.7152 * p[1] + 0.0722 * p[2]) / white
            } else {
                p[0] / white
            };
            acc[rx / step] += v as f64;
        }
        // The last row of a block (or of the crop): write the block row out.
        if (ry + 1) % step == 0 || ry + 1 == crows {
            let rows = ry % step + 1;
            for (ox, a) in acc.iter_mut().enumerate() {
                let cols = step.min(cw - ox * step);
                out.push((*a / (rows * cols) as f64) as f32);
                *a = 0.0;
            }
        }
        true
    })?;
    Ok((out, ow as u32, oh as u32, if use_alpha { Channel::Alpha } else { Channel::Brightness }))
}

/// Keep the source-pixel rectangle `[x, y, w, h]` (clamped to the image).
pub fn crop_raster(data: &[f32], w: u32, h: u32, rect: [u32; 4]) -> (Vec<f32>, u32, u32) {
    let x0 = rect[0].min(w - 1);
    let y0 = rect[1].min(h - 1);
    let cw = rect[2].clamp(1, w - x0);
    let ch = rect[3].clamp(1, h - y0);
    let out = (y0..y0 + ch).flat_map(|y| (x0..x0 + cw).map(move |x| data[(y * w + x) as usize])).collect();
    (out, cw, ch)
}

/// Build a mask from a file's bytes (`kind`: "png" or "svg") with the default land test.
pub fn mask_from_bytes(bytes: Vec<u8>, kind: &str, place: Placement) -> Result<RasterMask, String> {
    mask_from_bytes_with(bytes, kind, place, DecodeOpts::default(), MaskAdjust::default())
}

/// Build a mask from a file's bytes. `decode` (channel, crop) and `adjust` (threshold,
/// invert) apply to PNGs; an SVG's fill is already a clean land/sea split.
pub fn mask_from_bytes_with(
    bytes: Vec<u8>,
    kind: &str,
    place: Placement,
    decode: DecodeOpts,
    adjust: MaskAdjust,
) -> Result<RasterMask, String> {
    layer_from_bytes(bytes, kind, place, decode, adjust, None, None)
}

/// Longest raster side kept for a heightmap layer (s07): the source is box-downsampled by an
/// integer step to at most this. 6,144 keeps Klerga V2 (11,200 px around the world) at
/// 7.1 km/px, finer than Ultra's ~10 km cell.
pub const HEIGHTMAP_MAX_SIDE: u32 = 6144;

/// The integer downsample step for a heightmap of this source (after `crop`).
pub fn heightmap_step(bytes: &[u8], crop: Option<[u32; 4]>) -> Result<u32, String> {
    let (w, h) = png_size(bytes)?;
    let (cw, ch) = match crop {
        Some(r) => {
            let (x0, y0) = (r[0].min(w - 1), r[1].min(h - 1));
            (r[2].clamp(1, w - x0), r[3].clamp(1, h - y0))
        }
        None => (w, h),
    };
    Ok(cw.max(ch).div_ceil(HEIGHTMAP_MAX_SIDE).max(1))
}

/// Build a layer from a file's bytes: a coastline (`elevation` None) or a heightmap (PNG
/// only; downsampled by `step`, or by [`heightmap_step`] when `None`, with its height
/// pyramid built). `place` is in the user's units (km per **source** pixel), as stored in
/// the world file; the mask holds it per raster pixel.
pub fn layer_from_bytes(
    bytes: Vec<u8>,
    kind: &str,
    place: Placement,
    decode: DecodeOpts,
    adjust: MaskAdjust,
    elevation: Option<Elevation>,
    step: Option<u32>,
) -> Result<RasterMask, String> {
    let (data, w, h, place, used, decode, adjust, step) = match kind {
        "png" => {
            let step = match (elevation, step) {
                (None, _) => 1,
                (Some(_), Some(s)) => s.max(1),
                (Some(_), None) => heightmap_step(&bytes, decode.crop)?,
            };
            let channel = effective_channel(elevation.is_some(), decode.channel);
            let (d, w, h, used) = raw_from_png(&bytes, channel, decode.crop, step)?;
            (d, w, h, place, used, decode, adjust, step)
        }
        "svg" if elevation.is_some() => return Err("a heightmap must be a PNG".into()),
        "svg" => {
            let (d, w, h, place) = crate::svg::coverage_from_svg(&bytes, &place)?;
            (d, w, h, place, Channel::Brightness, DecodeOpts::default(), MaskAdjust::default(), 1)
        }
        other => return Err(format!("unsupported mask format {other:?}")),
    };
    let mut m = RasterMask {
        data: Arc::new(data),
        w,
        h,
        place,
        adjust,
        decode,
        channel_used: used,
        enabled: true,
        name: String::new(),
        source: Arc::new(bytes),
        source_kind: kind.to_string(),
        step,
        elevation,
        heights: None,
        lakes: None,
    };
    if step > 1 {
        m.place = raster_placement(&m, m.place.clone());
    }
    m.build_heights();
    Ok(m)
}

/// The channel a layer actually decodes. A heightmap's greys are its brightness: Auto would
/// pick a varying alpha (Klerga V1 has one, s07) and flatten every height. Alpha only if
/// asked for. The preview uses this too, so it shows what Generate reads.
pub fn effective_channel(heightmap: bool, channel: Channel) -> Channel {
    if heightmap && channel == Channel::Auto { Channel::Brightness } else { channel }
}

/// Does a heightmap's sea hold bathymetry? True when the greys below the coast spread over
/// more than ~5 levels (p5..p95); a flat sea (Azgaar's 0) would otherwise turn into a cliff
/// to the full depth at the coast (s07 advisor). A 256-bin histogram, so the panel can
/// re-evaluate it whenever the sea-level grey moves.
pub fn has_bathymetry(m: &RasterMask) -> bool {
    let mut hist = [0u64; 256];
    for &v in m.data.iter() {
        let g = if m.adjust.invert { 1.0 - v } else { v };
        hist[(g.clamp(0.0, 1.0) * 255.0).round() as usize] += 1;
    }
    let top = (m.adjust.threshold.clamp(0.0, 1.0) * 255.0).floor() as usize;
    let sea: u64 = hist[..=top].iter().sum();
    if sea < 16 {
        return false;
    }
    let quantile = |f: f64| {
        let want = (sea as f64 * f) as u64;
        let mut acc = 0;
        hist[..=top].iter().position(|&c| {
            acc += c;
            acc > want
        }).unwrap_or(top)
    };
    quantile(0.95) - quantile(0.05) > 5
}

/// The placement as the user gave it (an SVG patch's raster scale converted back to km per
/// viewBox unit), for the world file: loading re-runs [`mask_from_bytes`] with it.
pub fn user_placement(m: &RasterMask) -> Placement {
    match (&m.place, m.source_kind.as_str()) {
        (Placement::Patch { center_deg, km_per_px, rotation_deg, projection }, "svg") => {
            let text = std::str::from_utf8(&m.source).unwrap_or("");
            let side = crate::svg::view_side(text).unwrap_or(1.0);
            let scale = m.w.max(m.h) as f64 / side; // raster px per unit
            Placement::Patch { center_deg: *center_deg, km_per_px: km_per_px * scale, rotation_deg: *rotation_deg, projection: *projection }
        }
        // A downsampled heightmap: km per raster pixel → per source pixel (s07).
        (Placement::Patch { center_deg, km_per_px, rotation_deg, projection }, _) if m.step > 1 => {
            Placement::Patch { center_deg: *center_deg, km_per_px: km_per_px / m.step as f64, rotation_deg: *rotation_deg, projection: *projection }
        }
        (p, _) => p.clone(),
    }
}

/// The inverse of [`user_placement`]: the placement to store on the mask for a placement in
/// the user's units (an SVG patch's km per viewBox unit becomes km per raster pixel).
pub fn raster_placement(m: &RasterMask, user: Placement) -> Placement {
    match (user, m.source_kind.as_str()) {
        (Placement::Patch { center_deg, km_per_px, rotation_deg, projection }, "svg") => {
            let text = std::str::from_utf8(&m.source).unwrap_or("");
            let side = crate::svg::view_side(text).unwrap_or(1.0);
            let scale = m.w.max(m.h) as f64 / side; // raster px per unit
            Placement::Patch { center_deg, km_per_px: km_per_px / scale, rotation_deg, projection }
        }
        (Placement::Patch { center_deg, km_per_px, rotation_deg, projection }, _) if m.step > 1 => {
            Placement::Patch { center_deg, km_per_px: km_per_px * m.step as f64, rotation_deg, projection }
        }
        (p, _) => p,
    }
}

/// Is this dark land drawn on light paper? The paper reaches the edge of the image nearly all the
/// way round, and there is something on it. Taken as light = land it would be a slab of land with
/// the drawing cut out of it.
fn drawn_on_light_paper(m: &RasterMask) -> bool {
    let (w, h) = (m.w as usize, m.h as usize);
    if m.source_kind != "png" || m.channel_used != Channel::Brightness || w < 3 || h < 3 {
        return false;
    }
    let light = |i: usize| m.data[i] > 0.5;
    let edge = (0..w).flat_map(|x| [x, (h - 1) * w + x]).chain((1..h - 1).flat_map(|y| [y * w, y * w + w - 1]));
    let light_edge = edge.filter(|&i| light(i)).count();
    let dark = (0..w * h).filter(|&i| !light(i)).count();
    light_edge * 10 >= 2 * (w + h - 2) * 9 && dark * 50 >= w * h
}

/// A JPEG as a grey PNG, which is then the layer's source: only its brightness is read anyway.
fn png_from_jpeg(bytes: Vec<u8>) -> Result<Vec<u8>, String> {
    use zune_jpeg::zune_core::{bytestream::ZCursor, colorspace::ColorSpace, options::DecoderOptions};
    let grey = DecoderOptions::default().jpeg_set_out_colorspace(ColorSpace::Luma);
    let mut jpeg = zune_jpeg::JpegDecoder::new_with_options(ZCursor::new(bytes), grey);
    let pixels = jpeg.decode().map_err(|e| format!("JPEG: {e}"))?;
    let (w, h) = jpeg.dimensions().ok_or("JPEG: no size")?;
    let mut out = Vec::new();
    let mut enc = png::Encoder::new(&mut out, w as u32, h as u32);
    enc.set_color(png::ColorType::Grayscale);
    enc.set_depth(png::BitDepth::Eight);
    let written = enc.write_header().and_then(|mut wr| wr.write_image_data(&pixels));
    written.map_err(|e| format!("JPEG: {e}"))?;
    Ok(out)
}

/// Load a mask file from disk; the format comes from the extension. Dark land on light paper is
/// recognised ("invert" is set).
pub fn load_mask(path: &std::path::Path, place: Placement) -> Result<RasterMask, String> {
    let kind = match path.extension().and_then(|e| e.to_str()).map(|e| e.to_ascii_lowercase()).as_deref() {
        Some("png") => "png",
        Some("jpg" | "jpeg") => "jpeg",
        Some("svg") => "svg",
        _ => return Err("pick a .png, .jpg or .svg file".into()),
    };
    let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let (bytes, kind) = if kind == "jpeg" { (png_from_jpeg(bytes)?, "png") } else { (bytes, kind) };
    let mut m = mask_from_bytes(bytes, kind, place)?;
    m.adjust.invert = drawn_on_light_paper(&m);
    Ok(m)
}

fn op_name(op: StrokeOp) -> &'static str {
    match op {
        StrokeOp::Land => "land",
        StrokeOp::Sea => "sea",
        StrokeOp::Active => "active",
        StrokeOp::Passive => "passive",
    }
}

fn placement_json(p: &Placement) -> Value {
    match p {
        Placement::WorldEquirect => json!({"kind": "world_equirect"}),
        Placement::Patch { center_deg, km_per_px, rotation_deg, projection } => {
            let mut v = json!({"kind": "patch", "center_deg": center_deg, "km_per_px": km_per_px, "rotation_deg": rotation_deg});
            // Written only when it isn't the default, so older worlds' headers don't change.
            if *projection == Projection::Equirect {
                v["projection"] = json!("equirect");
            }
            v
        }
    }
}

fn placement_from(v: &Value) -> Placement {
    if v["kind"].as_str() == Some("patch") {
        let c = |i: usize| v["center_deg"][i].as_f64().unwrap_or(0.0);
        Placement::Patch {
            center_deg: [c(0), c(1)],
            km_per_px: v["km_per_px"].as_f64().unwrap_or(10.0),
            rotation_deg: v["rotation_deg"].as_f64().unwrap_or(0.0),
            projection: if v["projection"].as_str() == Some("equirect") { Projection::Equirect } else { Projection::Azimuthal },
        }
    } else {
        Placement::WorldEquirect
    }
}

/// The world-file header block for the conditioning (schema 5). The mask's source bytes go
/// in the `conditioning.source` chunk (see [`source_chunk`]).
pub fn conditioning_header(c: &Conditioning) -> Value {
    let mode = match (c.masks.is_empty(), c.strict) {
        (false, _) => "import",
        (true, true) => "procedural_strict",
        (true, false) => "procedural",
    };
    let strokes: Vec<Value> = c
        .strokes
        .iter()
        .map(|s| {
            let mut j = json!({
                "op": op_name(s.op),
                "radius_km": s.radius_km,
                "path": s.path.iter().map(|d| [d.x, d.y, d.z]).collect::<Vec<_>>(),
            });
            // s06: optional, absent = every seed / enabled (older files).
            if let Some(seed) = s.seed {
                j["seed"] = json!(seed);
            }
            if !s.enabled {
                j["enabled"] = json!(false);
            }
            if let Some(id) = s.after {
                j["after_move"] = json!(id);
            }
            j
        })
        .collect();
    let mut v = json!({
        "mode": mode,
        "strict": c.strict,
        "outside_procedural": c.outside_procedural,
        "guard_km": c.guard_km,
        "islands": c.islands,
        "islands_guard_km": c.islands_guard_km,
        "strokes": strokes,
    });
    // s06: several imports, each with its own source chunk `conditioning.source.{i}`.
    if !c.masks.is_empty() {
        v["masks"] = Value::Array(c.masks.iter().map(|m| mask_json(m)).collect());
    }
    v
}

/// One import's header entry: placement, format, land test, decode options, name, on/off.
fn mask_json(m: &RasterMask) -> Value {
    let mut v = json!({"placement": placement_json(&user_placement(m)), "source_kind": m.source_kind});
    // Optional fields; absent = defaults.
    if m.adjust != MaskAdjust::default() {
        v["adjust"] = json!({"threshold": m.adjust.threshold, "invert": m.adjust.invert});
    }
    if m.decode != DecodeOpts::default() {
        let channel = match m.decode.channel {
            Channel::Auto => "auto",
            Channel::Brightness => "brightness",
            Channel::Alpha => "alpha",
        };
        v["decode"] = json!({"channel": channel, "crop": m.decode.crop});
    }
    if !m.enabled {
        v["enabled"] = json!(false);
    }
    if !m.name.is_empty() {
        v["name"] = json!(m.name);
    }
    if let Some(e) = m.elevation {
        // "exact"/"guided" as before s08 at the two ends, so those worlds' headers don't
        // change; a freedom in between is written as a number beside it.
        let fidelity = if e.freedom <= 0.0 { "exact" } else { "guided" };
        v["elevation"] = json!({
            "max_m": e.max_m, "gamma": e.gamma, "sea_floor": e.sea_floor, "sea_depth_m": e.sea_depth_m,
            "smooth_px": e.smooth_px, "fidelity": fidelity, "peak_boost": e.peak_boost,
            // The raster the heights came from: the step is stored, so a later cap change
            // can't alter an old world (s07).
            "step": m.step, "downsample_ver": 1,
        });
        if e.freedom > 0.0 && e.freedom < 1.0 {
            v["elevation"]["freedom"] = json!(e.freedom);
        }
        if e.tolerance != Elevation::default().tolerance {
            v["elevation"]["tolerance"] = json!(e.tolerance);
        }
        if e.flat_lakes {
            v["elevation"]["flat_lakes"] = json!(true);
        }
        if e.own_rivers {
            v["elevation"]["own_rivers"] = json!(true);
        }
    }
    v
}

/// Rebuild one import from its header entry and its source bytes. Also reads the s05/early
/// s06 single-import layout, whose fields sat at the top of the conditioning block.
fn mask_from_json(v: &Value, bytes: Vec<u8>) -> Result<RasterMask, String> {
    let kind = v["source_kind"].as_str().unwrap_or("png");
    let d = MaskAdjust::default();
    let adjust = MaskAdjust {
        threshold: v["adjust"]["threshold"].as_f64().map_or(d.threshold, |t| t as f32),
        invert: v["adjust"]["invert"].as_bool().unwrap_or(d.invert),
    };
    let decode = DecodeOpts {
        channel: match v["decode"]["channel"].as_str() {
            Some("brightness") => Channel::Brightness,
            Some("alpha") => Channel::Alpha,
            _ => Channel::Auto,
        },
        crop: v["decode"]["crop"].as_array().and_then(|a| {
            let n: Vec<u32> = a.iter().filter_map(|x| x.as_u64().map(|x| x as u32)).collect();
            (n.len() == 4).then(|| [n[0], n[1], n[2], n[3]])
        }),
    };
    let ev = &v["elevation"];
    let elevation = ev.is_object().then(|| {
        let d = Elevation::default();
        let f = |k: &str, def: f32| ev[k].as_f64().map_or(def, |x| x as f32);
        Elevation {
            max_m: f("max_m", d.max_m),
            gamma: f("gamma", d.gamma),
            sea_floor: ev["sea_floor"].as_bool().unwrap_or(d.sea_floor),
            sea_depth_m: f("sea_depth_m", d.sea_depth_m),
            smooth_px: f("smooth_px", d.smooth_px),
            freedom: f("freedom", if ev["fidelity"].as_str() == Some("exact") { 0.0 } else { 1.0 }),
            tolerance: f("tolerance", d.tolerance),
            peak_boost: f("peak_boost", d.peak_boost),
            flat_lakes: ev["flat_lakes"].as_bool().unwrap_or(d.flat_lakes),
            own_rivers: ev["own_rivers"].as_bool().unwrap_or(d.own_rivers),
        }
    });
    let step = ev["step"].as_u64().map(|s| s as u32);
    let mut m = layer_from_bytes(bytes, kind, placement_from(&v["placement"]), decode, adjust, elevation, step)?;
    m.enabled = v["enabled"].as_bool().unwrap_or(true);
    m.name = v["name"].as_str().unwrap_or("").to_string();
    Ok(m)
}

/// The source chunks (the original mask files), one per import.
pub fn source_chunks(c: &Conditioning) -> Vec<rg_world::Chunk> {
    c.masks.iter().enumerate().map(|(i, m)| rg_world::Chunk::u8s(&format!("conditioning.source.{i}"), &m.source)).collect()
}

/// Read the conditioning back. Absent (schema < 5) = procedural, as before R3.
pub fn conditioning_from_file(v: &Value, f: &WorldFile) -> Result<Conditioning, String> {
    let d = Conditioning::default();
    if !v.is_object() {
        return Ok(d);
    }
    let strokes = v["strokes"]
        .as_array()
        .map(|a| {
            a.iter()
                .filter_map(|s| {
                    let op = match s["op"].as_str()? {
                        "land" => StrokeOp::Land,
                        "sea" => StrokeOp::Sea,
                        "active" => StrokeOp::Active,
                        "passive" => StrokeOp::Passive,
                        _ => return None,
                    };
                    let path = s["path"]
                        .as_array()?
                        .iter()
                        .filter_map(|p| Some(glam::DVec3::new(p[0].as_f64()?, p[1].as_f64()?, p[2].as_f64()?)))
                        .collect();
                    Some(Stroke {
                        path,
                        radius_km: s["radius_km"].as_f64().unwrap_or(100.0),
                        op,
                        seed: s["seed"].as_u64(),
                        enabled: s["enabled"].as_bool().unwrap_or(true),
                        after: s["after_move"].as_u64().and_then(|id| u32::try_from(id).ok()),
                    })
                })
                .collect()
        })
        .unwrap_or_default();
    let masks: Vec<Arc<RasterMask>> = if let Some(list) = v["masks"].as_array() {
        list.iter()
            .enumerate()
            .map(|(i, mv)| {
                let name = format!("conditioning.source.{i}");
                let src = f.chunk(&name).ok_or(format!("import world without its {name} chunk"))?;
                mask_from_json(mv, src.bytes.clone()).map(Arc::new)
            })
            .collect::<Result<_, String>>()?
    } else if v["mode"].as_str() == Some("import") {
        // s05 / early s06: one import, fields at the top level, chunk `conditioning.source`.
        let src = f.chunk("conditioning.source").ok_or("import world without its conditioning.source chunk")?;
        vec![Arc::new(mask_from_json(v, src.bytes.clone())?)]
    } else {
        Vec::new()
    };
    Ok(Conditioning {
        strict: v["strict"].as_bool().unwrap_or(!masks.is_empty()),
        masks,
        outside_procedural: v["outside_procedural"].as_bool().unwrap_or(d.outside_procedural),
        guard_km: v["guard_km"].as_f64().unwrap_or(d.guard_km),
        islands: v["islands"].as_bool().unwrap_or(d.islands),
        islands_guard_km: v["islands_guard_km"].as_f64().unwrap_or(d.islands_guard_km),
        strokes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use rg_geo::DetMath;

    /// A tiny PNG in memory: white land square on black sea.
    pub fn test_png(w: u32, h: u32, land: impl Fn(u32, u32) -> bool) -> Vec<u8> {
        let mut out = Vec::new();
        {
            let mut enc = png::Encoder::new(&mut out, w, h);
            enc.set_color(png::ColorType::Grayscale);
            enc.set_depth(png::BitDepth::Eight);
            let mut wr = enc.write_header().unwrap();
            let data: Vec<u8> = (0..h).flat_map(|y| (0..w).map(move |x| (x, y))).map(|(x, y)| if land(x, y) { 255 } else { 0 }).collect();
            wr.write_image_data(&data).unwrap();
        }
        out
    }

    #[test]
    fn a_jpeg_becomes_a_grey_png() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/island.jpg");
        let m = load_mask(std::path::Path::new(path), Placement::WorldEquirect).unwrap();
        assert_eq!((m.w, m.h, m.source_kind.as_str()), (64, 48, "png"));
        assert!(m.adjust.invert, "a dark island on light paper");
        let land = |x: usize, y: usize| m.adjust.apply(m.data[y * 64 + x]) > 0.5;
        assert!(land(31, 23) && !land(4, 4) && !land(60, 23));
    }

    #[test]
    fn dark_land_on_light_paper_is_recognised() {
        let dir = std::env::temp_dir().join(format!("rg-paper-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let load = |name: &str, land: &dyn Fn(u32, u32) -> bool| {
            let path = dir.join(name);
            std::fs::write(&path, test_png(64, 48, land)).unwrap();
            load_mask(&path, Placement::WorldEquirect).unwrap().adjust.invert
        };
        let island = |x: u32, y: u32| (20..40).contains(&x) && (15..30).contains(&y);
        assert!(!load("light-island.png", &island));
        assert!(load("dark-island.png", &|x, y| !island(x, y)));
        // Land that runs out of the image on one side, and a plain white image, stay as they are.
        assert!(!load("continent.png", &|x, _| x > 30));
        assert!(!load("white.png", &|_, _| true));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn png_decodes_to_coverage() {
        let bytes = test_png(8, 4, |x, _| x < 4);
        let (cov, w, h, used) = coverage_from_png(&bytes, Channel::Auto).unwrap();
        assert_eq!(used, Channel::Brightness);
        assert_eq!((w, h), (8, 4));
        assert_eq!(cov[0], 1.0);
        assert_eq!(cov[7], 0.0);
    }

    /// s10: 16-bit maps keep all their levels (they were cut to 256).
    #[test]
    fn sixteen_bit_heights_keep_their_levels() {
        let mut bytes = Vec::new();
        {
            let mut enc = png::Encoder::new(&mut bytes, 300, 1);
            enc.set_color(png::ColorType::Grayscale);
            enc.set_depth(png::BitDepth::Sixteen);
            let data: Vec<u8> = (0..300u16).flat_map(|v| (20_000 + v).to_be_bytes()).collect();
            enc.write_header().unwrap().write_image_data(&data).unwrap();
        }
        let (v, w, h, _) = raw_from_png(&bytes, Channel::Auto, None, 1).unwrap();
        assert_eq!((w, h), (300, 1));
        assert!(v.windows(2).all(|p| p[1] > p[0]), "neighbouring levels merged");
        assert!((v[0] - 20_000.0 / 65_535.0).abs() < 1e-7);
    }

    /// An RGBA PNG with pseudo-random colours; alpha 255 except where `alpha` says.
    fn rgba_png(w: u32, h: u32, alpha: impl Fn(u32, u32) -> u8) -> Vec<u8> {
        let mut out = Vec::new();
        {
            let mut enc = png::Encoder::new(&mut out, w, h);
            enc.set_color(png::ColorType::Rgba);
            enc.set_depth(png::BitDepth::Eight);
            let mut wr = enc.write_header().unwrap();
            let mut data = Vec::new();
            for y in 0..h {
                for x in 0..w {
                    let k = (x * 7919 + y * 104_729) as u64;
                    let hsh = k.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40;
                    data.extend_from_slice(&[hsh as u8, (hsh >> 8) as u8, (hsh >> 16) as u8, alpha(x, y)]);
                }
            }
            wr.write_image_data(&data).unwrap();
        }
        out
    }

    /// The pre-s07 whole-frame decoder, kept here as the reference for byte identity.
    fn reference_decode(bytes: &[u8], channel: Channel) -> (Vec<f32>, u32, u32, Channel) {
        let mut dec = png::Decoder::new(std::io::Cursor::new(bytes));
        dec.set_transformations(png::Transformations::normalize_to_color8());
        let mut rd = dec.read_info().unwrap();
        let mut buf = vec![0u8; rd.output_buffer_size().unwrap()];
        let info = rd.next_frame(&mut buf).unwrap();
        let ch = info.color_type.samples();
        let px = &buf[..info.buffer_size()];
        let has_alpha = matches!(info.color_type, png::ColorType::GrayscaleAlpha | png::ColorType::Rgba);
        let use_alpha = match channel {
            Channel::Alpha => has_alpha,
            Channel::Brightness => false,
            Channel::Auto => has_alpha && px.chunks(ch).any(|p| p[ch - 1] != px[ch - 1]),
        };
        let cov = px
            .chunks(ch)
            .map(|p| {
                if use_alpha {
                    p[ch - 1] as f32 / 255.0
                } else if ch >= 3 {
                    (0.2126 * p[0] as f32 + 0.7152 * p[1] as f32 + 0.0722 * p[2] as f32) / 255.0
                } else {
                    p[0] as f32 / 255.0
                }
            })
            .collect();
        (cov, info.width, info.height, if use_alpha { Channel::Alpha } else { Channel::Brightness })
    }

    /// s07: the streaming decoder gives exactly the old values (crop included), so imported
    /// worlds stay byte-identical; Auto still scans the whole image for varying alpha.
    #[test]
    fn streaming_decode_matches_whole_frame() {
        let opaque = rgba_png(37, 23, |_, _| 255);
        let late_alpha = rgba_png(37, 23, |x, y| if y == 22 && x == 36 { 10 } else { 255 });
        for bytes in [&opaque, &late_alpha] {
            for ch in [Channel::Auto, Channel::Brightness, Channel::Alpha] {
                let (r, rw, rh, ru) = reference_decode(bytes, ch);
                let (d, w, h, u) = raw_from_png(bytes, ch, None, 1).unwrap();
                assert_eq!((w, h, u), (rw, rh, ru));
                assert!(d.iter().zip(&r).all(|(a, b)| a.to_bits() == b.to_bits()), "{ch:?}");
                let rect = [5, 3, 20, 100];
                let (cr, cw, chh) = crop_raster(&r, rw, rh, rect);
                let (cd, w, h, _) = raw_from_png(bytes, ch, Some(rect), 1).unwrap();
                assert_eq!((w, h), (cw, chh));
                assert!(cd.iter().zip(&cr).all(|(a, b)| a.to_bits() == b.to_bits()));
            }
        }
        assert_eq!(raw_from_png(&late_alpha, Channel::Auto, None, 1).unwrap().3, Channel::Alpha);
        assert_eq!(raw_from_png(&opaque, Channel::Auto, None, 1).unwrap().3, Channel::Brightness);
    }

    /// The box downsample: each output pixel is the mean of its block (partial at the edges).
    #[test]
    fn streaming_decode_box_downsamples() {
        let bytes = rgba_png(37, 23, |_, _| 255);
        let rect = [2, 1, 33, 21];
        let (full, fw, fh, _) = raw_from_png(&bytes, Channel::Brightness, Some(rect), 1).unwrap();
        let step = 4usize;
        let (d, w, h, _) = raw_from_png(&bytes, Channel::Brightness, Some(rect), step as u32).unwrap();
        assert_eq!((w, h), (fw.div_ceil(4), fh.div_ceil(4)));
        for oy in 0..h as usize {
            for ox in 0..w as usize {
                let (mut sum, mut n) = (0.0f64, 0);
                for y in oy * step..((oy + 1) * step).min(fh as usize) {
                    for x in ox * step..((ox + 1) * step).min(fw as usize) {
                        sum += full[y * fw as usize + x] as f64;
                        n += 1;
                    }
                }
                let want = (sum / n as f64) as f32;
                assert!((d[oy * w as usize + ox] - want).abs() < 1e-6);
            }
        }
        assert_eq!(png_size(&bytes).unwrap(), (37, 23));
    }

    /// An imported world saves its mask source and placement, loads back to the same
    /// conditioning, and re-saves byte-identically; the drawn coast is where the mask says.
    #[test]
    fn imported_world_round_trips() {
        let svg = br#"<svg viewBox="0 0 100 100"><rect x="20" y="20" width="60" height="60"/></svg>"#.to_vec();
        let place = Placement::Patch { center_deg: [20.0, 30.0], km_per_px: 40.0, rotation_deg: 15.0, projection: Projection::Azimuthal };
        let mask = mask_from_bytes(svg, "svg", place).unwrap();
        let mut params = crate::WorldParams::default();
        params.tectonics.res = 32;
        params.erosion.enabled = false;
        params.tectonics.conditioning.masks = vec![Arc::new(mask)];
        params.tectonics.conditioning.strict = true;
        params.tectonics.conditioning.outside_procedural = false;
        params.tectonics.conditioning.strokes.push(Stroke::new(vec![rg_tectonics::mask::dir_of(-40.0, 100.0)], 500.0, StrokeOp::Land));
        // s06: a stroke from another seed and a disabled one round-trip too (and don't apply).
        let mut other = Stroke::new(vec![rg_tectonics::mask::dir_of(-20.0, -150.0)], 800.0, StrokeOp::Land);
        other.seed = Some(params.tectonics.seed + 1);
        params.tectonics.conditioning.strokes.push(other);
        let mut off = Stroke::new(vec![rg_tectonics::mask::dir_of(-20.0, -150.0)], 800.0, StrokeOp::Land);
        off.enabled = false;
        params.tectonics.conditioning.strokes.push(off);
        let w = crate::generate(&params);
        // Patch centre is land (inside the drawn square); the antipode is sea.
        let at = |lat: f64, lon: f64| w.tectonics.height_m.sample(rg_tectonics::mask::dir_of(lat, lon));
        assert!(at(20.0, 30.0) > 0.0);
        assert!(at(-20.0, -150.0) < 0.0);
        assert!(at(-40.0, 100.0) > 0.0, "painted land");
        let mut a = Vec::new();
        crate::file::to_file(&w).write_to(&mut a).unwrap();
        let loaded = crate::file::from_file(&WorldFile::read_from(&a[..]).unwrap()).unwrap();
        assert_eq!(loaded.params.tectonics.conditioning, w.params.tectonics.conditioning);
        let mut b = Vec::new();
        crate::file::to_file(&loaded).write_to(&mut b).unwrap();
        assert!(a == b, "re-saved file differs");
    }

    /// A greyscale PNG with a threshold, invert and crop: the options survive a save/load
    /// and re-save byte-identically, and the land test follows them.
    #[test]
    fn adjusted_png_round_trips() {
        // Dark-grey land (0.25) on light sea (0.75), left half land.
        let bytes = {
            let mut out = Vec::new();
            let mut enc = png::Encoder::new(&mut out, 40, 20);
            enc.set_color(png::ColorType::Grayscale);
            enc.set_depth(png::BitDepth::Eight);
            let mut wr = enc.write_header().unwrap();
            let data: Vec<u8> = (0..20).flat_map(|_| (0..40u32).map(|x| if x < 20 { 64u8 } else { 191 })).collect();
            wr.write_image_data(&data).unwrap();
            drop(wr);
            out
        };
        let decode = DecodeOpts { channel: Channel::Brightness, crop: Some([4, 2, 32, 16]) };
        let adjust = MaskAdjust { threshold: 0.4, invert: true };
        let place = Placement::Patch { center_deg: [0.0, 0.0], km_per_px: 100.0, rotation_deg: 0.0, projection: Projection::Azimuthal };
        let mask = mask_from_bytes_with(bytes, "png", place, decode, adjust).unwrap();
        assert_eq!((mask.w, mask.h), (32, 16));
        // Inverted, dark grey is land; the left of the crop (x < 16) is land.
        let r = 6.371e6;
        assert!(mask.coverage(mask.dir_of_pixel(4.0, 8.0, r), r).unwrap() > 0.5);
        assert!(mask.coverage(mask.dir_of_pixel(28.0, 8.0, r), r).unwrap() < 0.5);
        let mut params = crate::WorldParams::default();
        params.tectonics.res = 32;
        params.erosion.enabled = false;
        params.tectonics.conditioning.masks = vec![Arc::new(mask)];
        params.tectonics.conditioning.strict = true;
        let w = crate::generate(&params);
        let mut a = Vec::new();
        crate::file::to_file(&w).write_to(&mut a).unwrap();
        let loaded = crate::file::from_file(&WorldFile::read_from(&a[..]).unwrap()).unwrap();
        assert_eq!(loaded.params.tectonics.conditioning, w.params.tectonics.conditioning);
        let mut b = Vec::new();
        crate::file::to_file(&loaded).write_to(&mut b).unwrap();
        assert!(a == b, "re-saved file differs");
    }

    /// s07: a downsampled heightmap layer saves its elevation and step, loads back equal, and
    /// keeps its placement in source pixels (Move patch can't jump).
    #[test]
    fn heightmap_layer_round_trips() {
        // Greys: a sea ramp 0..~0.2 on the left, land ramp to white on the right.
        let bytes = {
            let mut out = Vec::new();
            let mut enc = png::Encoder::new(&mut out, 64, 32);
            enc.set_color(png::ColorType::Grayscale);
            enc.set_depth(png::BitDepth::Eight);
            let mut wr = enc.write_header().unwrap();
            let data: Vec<u8> = (0..32).flat_map(|_| (0..64u32).map(|x| (x * 4) as u8)).collect();
            wr.write_image_data(&data).unwrap();
            drop(wr);
            out
        };
        let place = Placement::Patch { center_deg: [10.0, 5.0], km_per_px: 20.0, rotation_deg: 10.0, projection: Projection::Azimuthal };
        let adjust = MaskAdjust { threshold: 0.235, invert: false };
        let e = Elevation { max_m: 3000.0, gamma: 1.3, smooth_px: 3.0, freedom: 0.0, ..Default::default() };
        let m = layer_from_bytes(bytes.clone(), "png", place.clone(), DecodeOpts::default(), adjust, Some(e), Some(4)).unwrap();
        assert_eq!((m.w, m.h, m.step), (16, 8, 4));
        assert_eq!(user_placement(&m), place);
        assert!(m.heights.is_some());
        assert!(has_bathymetry(&m), "a graded sea counts as bathymetry");
        let flat = layer_from_bytes(test_png(32, 16, |x, _| x > 20), "png", place.clone(), DecodeOpts::default(), adjust, Some(e), None).unwrap();
        assert!(!has_bathymetry(&flat), "a flat sea doesn't");
        let mut moved = flat.clone();
        moved.adjust.threshold = 0.6;
        assert!(!has_bathymetry(&moved), "nor after the sea-level grey moves (land is grey 255)");
        let mut params = crate::WorldParams::default();
        params.tectonics.res = 32;
        params.erosion.enabled = false;
        params.tectonics.conditioning.masks = vec![Arc::new(m)];
        params.tectonics.conditioning.strict = true;
        let w = crate::generate(&params);
        let mut a = Vec::new();
        crate::file::to_file(&w).write_to(&mut a).unwrap();
        let loaded = crate::file::from_file(&WorldFile::read_from(&a[..]).unwrap()).unwrap();
        assert_eq!(loaded.params.tectonics.conditioning, w.params.tectonics.conditioning);
        let mut b = Vec::new();
        crate::file::to_file(&loaded).write_to(&mut b).unwrap();
        assert!(a == b, "re-saved file differs");
    }

    /// A greyscale dome island with radial ridges, sea grey 0.1 (no bathymetry).
    fn dome_png(side: u32) -> Vec<u8> {
        dome_png_with(side, 0.65, 0)
    }

    /// The dome rising by `rise` (of the grey range), with one 3×3-pixel block in five dug `pit` greys deeper, as a drawn
    /// map's noise is. (Smaller pits vanish in the sampling to ~100 km cells.)
    fn dome_png_with(side: u32, rise: f32, pit: u8) -> Vec<u8> {
        let mut out = Vec::new();
        {
            let mut enc = png::Encoder::new(&mut out, side, side);
            enc.set_color(png::ColorType::Grayscale);
            enc.set_depth(png::BitDepth::Eight);
            let mut wr = enc.write_header().unwrap();
            let c = side as f32 / 2.0;
            let data: Vec<u8> = (0..side * side)
                .map(|k| {
                    let (x, y) = ((k % side) as f32 - c, (k / side) as f32 - c);
                    let r = x.hypot_det(y) / (0.42 * side as f32);
                    if r >= 1.0 {
                        return 25;
                    }
                    let ridges = 0.08 * (rise / 0.65) * (6.0 * y.atan2_det(x)).cos_det() * r;
                    let block = (k % side) / 3 + (k / side) / 3 * 1000;
                    let dug = if (block.wrapping_mul(2654435761) >> 16).is_multiple_of(5) { pit } else { 0 };
                    ((0.3 + rise * (1.0 - r) + ridges).clamp(0.0, 1.0) * 255.0) as u8 - dug
                })
                .collect();
            wr.write_image_data(&data).unwrap();
        }
        out
    }

    /// s10: Exact land must also hold on a gentle map with small pits (most drawn lowlands).
    /// Without `hold` in the solve, 97% of this map moves by more than 1%: a river changes
    /// course between steps, and uplift sized for it then lifts the land it left. The steeper
    /// dome above never showed it.
    #[test]
    fn exact_holds_on_a_gentle_pitted_map() {
        let place = Placement::Patch { center_deg: [5.0, 20.0], km_per_px: 100.0, rotation_deg: 0.0, projection: Projection::Azimuthal };
        let adjust = MaskAdjust { threshold: 0.2, invert: false };
        let e = Elevation { max_m: 5000.0, freedom: 0.0, smooth_px: 0.0, ..Default::default() };
        let m = layer_from_bytes(dome_png_with(96, 0.1, 4), "png", place, DecodeOpts::default(), adjust, Some(e), None).unwrap();
        let mut params = crate::WorldParams::default();
        params.tectonics.res = 128;
        params.erosion.canonical_res = 0;
        let c = &mut params.tectonics.conditioning;
        c.strict = true;
        c.outside_procedural = false;
        c.islands = false;
        c.masks = vec![Arc::new(m)];
        let snap = rg_tectonics::generate(&params.tectonics);
        let world = crate::generate(&params);
        let hy = world.hydrology.as_ref().expect("eroded");
        let pin = snap.pin.as_ref().unwrap();
        assert!(hy.lake_depth_m.data.iter().any(|&d| d > 0.0), "the pits must make lakes");
        let dry: Vec<usize> = (0..pin.data.len())
            .filter(|&k| snap.height_m.data[k] > 0.0 && pin.data[k] >= 1.0 && hy.lake_depth_m.data[k] <= 0.0)
            .collect();
        let bad = dry.iter().filter(|&&k| (world.tectonics.height_m.data[k] - snap.height_m.data[k]).abs() > 1.0).count();
        assert!(dry.len() > 100, "only {} pinned dry samples", dry.len());
        assert!(bad == 0, "{bad}/{} samples off by > 1 m", dry.len());
        // Rivers run downhill on the stored heights too, not only on the routing copy. The map's
        // own pits are filled first: a river that crosses a dry one does climb out of it.
        let grid = rg_tectonics::grid::Grid::new(world.tectonics.height_m.res);
        let stored = |i: usize| world.tectonics.height_m.data[grid.node_sample[i] as usize] as f64;
        let mut filled: Vec<f64> = (0..grid.n).map(stored).collect();
        let ocean: Vec<bool> = filled.iter().map(|&h| h <= 0.0).collect();
        rg_erosion::priority_flood_fill(&grid, &mut filled, &ocean);
        let surface = |d: glam::DVec3| filled[grid.nearest_node(d)].max(0.0);
        // Steps into or out of a lake are left out: `lakes::compute` puts some lakes above
        // their own spill point (s10, a separate fault).
        let dry = |d: glam::DVec3| hy.lake_depth_m.sample(d) <= 0.0;
        let steps: Vec<_> = hy.rivers.iter().filter(|r| dry(r.from) && dry(r.to)).collect();
        assert!(steps.len() > 100, "only {} dry river steps", steps.len());
        let uphill = steps.iter().filter(|r| surface(r.to) - surface(r.from) > 1.0).count();
        assert!(uphill == 0, "{uphill}/{} river steps run uphill", steps.len());
    }

    /// s07 gate (Exact, blank ocean, so no free land at all): after erosion, lakes and
    /// calibration, pinned land keeps the imported heights (within 1% of max height outside
    /// lakes), and rivers still drain it.
    #[test]
    fn exact_heightmap_survives_erosion() {
        let place = Placement::Patch { center_deg: [5.0, 20.0], km_per_px: 50.0, rotation_deg: 0.0, projection: Projection::Azimuthal };
        let adjust = MaskAdjust { threshold: 0.2, invert: false };
        let e = Elevation { max_m: 5000.0, freedom: 0.0, ..Default::default() };
        let m = layer_from_bytes(dome_png(96), "png", place, DecodeOpts::default(), adjust, Some(e), None).unwrap();
        let mut params = crate::WorldParams::default();
        params.tectonics.res = 64;
        params.erosion.canonical_res = 0; // erode at this resolution
        let c = &mut params.tectonics.conditioning;
        c.strict = true;
        c.outside_procedural = false;
        c.islands = false;
        c.masks = vec![Arc::new(m)];
        let snap = rg_tectonics::generate(&params.tectonics);
        let world = crate::generate(&params);
        let hy = world.hydrology.as_ref().expect("eroded");
        let pin = snap.pin.as_ref().unwrap();
        let (mut n, mut bad, mut worst, mut top) = (0, 0, 0.0f32, 0.0f32);
        for k in 0..snap.height_m.data.len() {
            let t = snap.height_m.data[k];
            if t <= 0.0 || pin.data[k] < 1.0 || hy.lake_depth_m.data[k] > 0.0 {
                continue;
            }
            let d = (world.tectonics.height_m.data[k] - t).abs();
            n += 1;
            worst = worst.max(d);
            top = top.max(world.tectonics.height_m.data[k]);
            if d > 0.01 * 5000.0 {
                bad += 1;
            }
        }
        assert!(n > 50, "only {n} pinned land samples");
        assert!(bad * 50 <= n, "{bad}/{n} samples off by > 1% (worst {worst} m)");
        assert!(top > 4000.0, "heights not rescaled: top {top}");
        assert!(!hy.rivers.is_empty(), "rivers drain the import");
        // Guided on the same map must move some pinned land (> 1%): the solve really runs
        // when all land is pinned (s07: it was skipped, and the Exact checks passed vacuously).
        let mut gm = (*params.tectonics.conditioning.masks[0]).clone();
        gm.elevation.as_mut().unwrap().freedom = 1.0;
        params.tectonics.conditioning.masks = vec![Arc::new(gm)];
        let guided = crate::generate(&params);
        let moved = (0..snap.height_m.data.len())
            .filter(|&k| snap.height_m.data[k] > 0.0 && pin.data[k] >= 1.0)
            .filter(|&k| (guided.tectonics.height_m.data[k] - snap.height_m.data[k]).abs() > 0.01 * 5000.0)
            .count();
        assert!(moved * 10 > n, "Guided moved only {moved}/{n} pinned samples");
    }

    /// A heightmap on part of a generated planet: the imported land is what the steady solver
    /// makes of it, the land around it is land with ages, and rivers cross the border downhill.
    #[test]
    fn land_with_ages_grows_around_an_import() {
        use rg_erosion::LandModel;
        for (canonical, res) in [(0, 96), (96, 192)] {
            let place = Placement::Patch { center_deg: [5.0, 20.0], km_per_px: 50.0, rotation_deg: 0.0, projection: Projection::Azimuthal };
            let e = Elevation { max_m: 5000.0, freedom: 0.0, ..Default::default() };
            let m = layer_from_bytes(dome_png(96), "png", place, DecodeOpts::default(), MaskAdjust { threshold: 0.2, invert: false }, Some(e), None).unwrap();
            let mut params = crate::WorldParams::default();
            params.tectonics.res = res;
            params.erosion.canonical_res = canonical;
            params.tectonics.conditioning.strict = true;
            params.tectonics.conditioning.masks = vec![Arc::new(m)];
            let pin = rg_tectonics::generate(&params.tectonics).pin.unwrap();
            let ages = crate::generate(&params);
            params.erosion.land = LandModel::Steady;
            let steady = crate::generate(&params);
            let (a, s) = (&ages.tectonics.height_m.data, &steady.tectonics.height_m.data);
            let changes = |on_import: bool| -> Vec<f32> {
                let mut v: Vec<f32> = (0..a.len()).filter(|&k| a[k] > 0.0 && if on_import { pin.data[k] >= 1.0 } else { pin.data[k] <= 0.0 }).map(|k| (a[k] - s[k]).abs()).collect();
                v.sort_by(f32::total_cmp);
                v
            };
            let (inside, outside) = (changes(true), changes(false));
            assert!(inside.len() > 200 && outside.len() > 200, "{} / {} samples", inside.len(), outside.len());
            let near_all = inside[inside.len() * 95 / 100];
            println!("{res}: import moved {near_all} m (95%), {} m (most); the rest {} m (median)", inside[inside.len() - 1], outside[outside.len() / 2]);
            assert!(near_all < 1.0, "{res}: imported land moved by {near_all} m");
            assert!(outside[outside.len() / 2] > 50.0, "{res}: the rest is still steady land");
            let hy = ages.hydrology.as_ref().unwrap();
            let up = |r: &&rg_erosion::RiverSegment| {
                let h = |d| ages.tectonics.height_m.sample(d) + hy.lake_depth_m.sample(d);
                h(r.to) > h(r.from) + 30.0
            };
            let uphill = hy.rivers.iter().filter(up).count();
            println!("  {uphill} of {} river steps climb more than 30 m", hy.rivers.len());
            assert!(uphill * 100 <= hy.rivers.len(), "{res}: {uphill} of {} river steps climb", hy.rivers.len());
        }
    }

    /// s08: a freedom between exact and guided still holds its tolerance (the clamp's
    /// strength is the pin, not the freedom), and less freedom moves the land less.
    #[test]
    fn freedom_and_tolerance_are_honoured() {
        let place = Placement::Patch { center_deg: [5.0, 20.0], km_per_px: 50.0, rotation_deg: 0.0, projection: Projection::Azimuthal };
        let adjust = MaskAdjust { threshold: 0.2, invert: false };
        let run = |freedom: f32, tolerance: f32| {
            let e = Elevation { max_m: 5000.0, freedom, tolerance, ..Default::default() };
            let m = layer_from_bytes(dome_png(96), "png", place.clone(), DecodeOpts::default(), adjust, Some(e), None).unwrap();
            let mut params = crate::WorldParams::default();
            params.tectonics.res = 64;
            params.erosion.canonical_res = 0; // erode at this resolution
            let c = &mut params.tectonics.conditioning;
            c.strict = true;
            c.outside_procedural = false;
            c.islands = false;
            c.masks = vec![Arc::new(m)];
            let snap = rg_tectonics::generate(&params.tectonics);
            let world = crate::generate(&params);
            let hy = world.hydrology.as_ref().expect("eroded");
            let pin = snap.pin.as_ref().unwrap();
            // (imported height, |change|) on fully pinned dry land.
            (0..snap.height_m.data.len())
                .filter(|&k| snap.height_m.data[k] > 0.0 && pin.data[k] >= 1.0 && hy.lake_depth_m.data[k] <= 0.0)
                .map(|k| (snap.height_m.data[k], (world.tectonics.height_m.data[k] - snap.height_m.data[k]).abs()))
                .collect::<Vec<(f32, f32)>>()
        };
        let mean = |v: &[(f32, f32)]| v.iter().map(|x| x.1 as f64).sum::<f64>() / v.len() as f64;
        let over = |v: &[(f32, f32)], tol: f32| v.iter().filter(|(t, d)| *d > (tol * t).max(30.0) + 5.0).count();
        let full = run(1.0, 0.10);
        let part = run(0.3, 0.10);
        let tight = run(0.3, 0.02);
        assert!(full.len() > 50, "only {} pinned land samples", full.len());
        assert!(mean(&part) < mean(&full), "freedom 0.3 moved {} m, freedom 1 moved {} m", mean(&part), mean(&full));
        assert!(mean(&part) > 0.0, "freedom 0.3 moved nothing");
        for (name, v, tol) in [("1.0/10%", &full, 0.10), ("0.3/10%", &part, 0.10), ("0.3/2%", &tight, 0.02)] {
            let n = over(v, tol);
            assert!(n * 50 <= v.len(), "{name}: {n}/{} samples past the tolerance", v.len());
        }
    }

    /// s08: the plate carrée projection, a freedom in between and a tolerance survive the
    /// world file; a layer at the defaults writes none of the new keys.
    #[test]
    fn projection_freedom_tolerance_round_trip() {
        let place = Placement::Patch { center_deg: [10.0, 5.0], km_per_px: 20.0, rotation_deg: 10.0, projection: Projection::Equirect };
        let adjust = MaskAdjust { threshold: 0.2, invert: false };
        let e = Elevation { max_m: 3000.0, freedom: 0.4, tolerance: 0.25, flat_lakes: true, own_rivers: true, ..Default::default() };
        let m = layer_from_bytes(dome_png(32), "png", place.clone(), DecodeOpts::default(), adjust, Some(e), Some(2)).unwrap();
        assert_eq!(user_placement(&m), place, "the projection survives the step rescale");
        let j = mask_json(&m);
        assert_eq!(j["placement"]["projection"], "equirect");
        let back = mask_from_json(&j, (*m.source).clone()).unwrap();
        assert_eq!(back.place, m.place);
        assert_eq!(back.elevation, m.elevation);
        // Defaults: nothing new in the header, and the old strings read as before.
        let old = Placement::Patch { center_deg: [10.0, 5.0], km_per_px: 20.0, rotation_deg: 10.0, projection: Projection::Azimuthal };
        for (freedom, word) in [(0.0, "exact"), (1.0, "guided")] {
            let e = Elevation { freedom, ..Default::default() };
            let m = layer_from_bytes(dome_png(32), "png", old.clone(), DecodeOpts::default(), adjust, Some(e), None).unwrap();
            let j = mask_json(&m);
            assert!(j["placement"].get("projection").is_none() && j["elevation"].get("freedom").is_none() && j["elevation"].get("tolerance").is_none());
            assert!(j["elevation"].get("flat_lakes").is_none() && j["elevation"].get("own_rivers").is_none());
            assert_eq!(j["elevation"]["fidelity"], word);
            assert_eq!(mask_from_json(&j, (*m.source).clone()).unwrap().elevation, m.elevation);
        }
    }

    /// s10: with "flat areas are lakes", a level hollow in the map is a lake in the world, also
    /// after refinement; without it the hollow stays dry land.
    #[test]
    fn a_map_can_bring_its_own_lakes() {
        // A dome with a flat-floored hollow, 128 pixels of 50 km: lake 800 km wide.
        let mut png = Vec::new();
        {
            let mut enc = png::Encoder::new(&mut png, 128, 128);
            enc.set_color(png::ColorType::Grayscale);
            enc.set_depth(png::BitDepth::Sixteen);
            let grey = |i: usize| {
                let (x, y) = ((i % 128) as f64 - 63.5, (i / 128) as f64 - 63.5);
                let r = x.hypot_det(y);
                if r > 50.0 { 0 } else if r < 8.0 { 25_000 } else { (30_000.0 + 400.0 * (50.0 - r) + 90.0 * (x * 0.9).sin_det() * (y * 1.1).cos_det()) as u16 }
            };
            let data: Vec<u8> = (0..128 * 128).flat_map(|i| grey(i).to_be_bytes()).collect();
            enc.write_header().unwrap().write_image_data(&data).unwrap();
        }
        let centre = rg_tectonics::mask::dir_of(5.0, 20.0);
        for (res, canon) in [(96, 0), (96, 48)] {
            for flat_lakes in [true, false] {
                let place = Placement::Patch { center_deg: [5.0, 20.0], km_per_px: 50.0, rotation_deg: 0.0, projection: Projection::Azimuthal };
                let e = Elevation { max_m: 3000.0, freedom: 0.0, flat_lakes, ..Default::default() };
                let m = layer_from_bytes(png.clone(), "png", place, DecodeOpts::default(), MaskAdjust { threshold: 0.2, invert: false }, Some(e), None).unwrap();
                let found = m.lakes.as_ref().map_or(0, |l| l.levels[0].0.iter().filter(|&&v| v > 0.5).count());
                assert_eq!(found > 150, flat_lakes, "{found} lake pixels");
                let mut params = crate::WorldParams::default();
                (params.tectonics.res, params.erosion.canonical_res) = (res, canon);
                let c = &mut params.tectonics.conditioning;
                (c.strict, c.outside_procedural, c.islands) = (true, false, false);
                c.masks = vec![Arc::new(m)];
                let world = crate::generate(&params);
                if flat_lakes {
                    let depth = world.hydrology.as_ref().unwrap().lake_depth_m.sample(centre);
                    assert!(depth > 2.0, "res {res}/{canon}: {depth} m of water");
                    assert!(crate::layers::shown_lakes(&world).unwrap().sample(centre) > 0.0, "res {res}/{canon}: the lake is hidden");
                } else {
                    assert!(world.tectonics.map_lake.is_none());
                }
            }
        }
    }

    /// A world saved with the s05 single-import layout (fields at the top of the block,
    /// chunk `conditioning.source`) still loads, as one import layer.
    #[test]
    fn legacy_single_import_file_loads() {
        let svg = br#"<svg viewBox="0 0 100 100"><rect x="20" y="20" width="60" height="60"/></svg>"#.to_vec();
        let place = Placement::Patch { center_deg: [20.0, 30.0], km_per_px: 40.0, rotation_deg: 15.0, projection: Projection::Azimuthal };
        let mask = mask_from_bytes(svg, "svg", place).unwrap();
        let mut params = crate::WorldParams::default();
        params.tectonics.res = 32;
        params.erosion.enabled = false;
        params.tectonics.conditioning.masks = vec![Arc::new(mask)];
        params.tectonics.conditioning.strict = true;
        let w = crate::generate(&params);
        let mut f = crate::file::to_file(&w);
        // Rewrite to the old layout.
        let cond = &mut f.header["conditioning"];
        let entry = cond["masks"][0].clone();
        cond.as_object_mut().unwrap().remove("masks");
        for k in ["placement", "source_kind"] {
            cond[k] = entry[k].clone();
        }
        for c in f.chunks.iter_mut().filter(|c| c.name == "conditioning.source.0") {
            c.name = "conditioning.source".into();
        }
        let loaded = crate::file::from_file(&f).unwrap();
        assert_eq!(loaded.params.tectonics.conditioning, w.params.tectonics.conditioning);
    }
}
