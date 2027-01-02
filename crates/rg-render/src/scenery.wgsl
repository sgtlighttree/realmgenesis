// Towns, woods and fields in 3D (docs/design/scenery.md). This file is appended to planet.wgsl and uses
// its globals and its light.

// A tile's place, `Place` in scenery.rs.
struct Place {
    middle: vec4<f32>, // xyz: its middle at sea level, from the eye; w: nearer than this it doesn't show, m
    east: vec4<f32>,   // xyz: axis; w: nor further than this
    north: vec4<f32>,
    up: vec4<f32>,
    shadow: vec4<f32>, // xy: where a shadow falls for each metre of height; z: how dark
};
@group(1) @binding(0) var<uniform> place: Place;

struct PieceIn {
    @location(0) corner: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) color: vec4<f32>,
    @location(3) reach: f32, // below zero: with lamps
    @location(4) at: vec2<f32>,
    @location(5) ground_m: f32,
    @location(6) turned: f32,
    @location(7) size: vec3<f32>,
    @location(8) tint: vec4<f32>,
};

struct PieceOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) rel: vec3<f32>,
    @location(1) @interpolate(flat) normal: vec3<f32>,
    @location(2) @interpolate(flat) color: vec3<f32>,
    @location(3) @interpolate(flat) seen: f32,
    @location(4) open: f32, // less light near the ground, between the houses
    @location(5) @interpolate(flat) lamp: vec3<f32>, // light from a window
    @location(6) glow: f32, // and by lamps around the house
};

const LAMPLIGHT = vec3<f32>(1.0, 0.56, 0.2);

struct CoverIn {
    @location(0) at: vec2<f32>,
    @location(1) ground_m: f32,
    @location(2) above_m: f32,
    @location(3) color: vec4<f32>,
};

struct CoverOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) rel: vec3<f32>,
    @location(1) color: vec4<f32>,
    @location(2) lamps: f32,
};

// From the eye to a place on the tile's plane, `z` metres above the ground there. The same as
// `normalize(up * R + east * x + north * y) * (R + ground * exaggeration + z)` minus the eye, but
// worked out from small numbers only, so that f32 is exact to a millimetre.
fn stands_at(at: vec2<f32>, ground_m: f32, z: f32) -> vec3<f32> {
    let radius = g.params.z;
    let h = max(ground_m, 0.0) * g.params.w + z;
    let s = dot(at, at) / (radius * radius);
    let k = 1.0 - 0.5 * s;
    let falls = 0.5 * dot(at, at) / radius;
    return place.middle.xyz + place.up.xyz * (h * k - falls) + (place.east.xyz * at.x + place.north.xyz * at.y) * (k * (1.0 + h / radius));
}

fn turned_by(v: vec2<f32>, a: f32) -> vec2<f32> {
    let c = cos(a);
    let s = sin(a);
    return vec2<f32>(c * v.x - s * v.y, s * v.x + c * v.y);
}

// Fades in from `place.middle.w` on and out before `place.east.w`, m.
fn in_reach(far: f32) -> f32 {
    let near_end = place.middle.w;
    let far_end = place.east.w;
    return smoothstep(near_end, 1.18 * near_end + 1.0, far) * (1.0 - smoothstep(0.85 * far_end, far_end, far));
}

// How much of a piece `reach` metres in size is there, seen from `far`: nothing below a pixel.
fn big_enough(reach: f32, far: f32, from_px: f32) -> f32 {
    return smoothstep(from_px, 2.0 * from_px, 2.0 * reach / far * g.lod.x);
}

fn whole_size(v: PieceIn) -> f32 {
    return abs(v.reach) * max(max(v.size.x, v.size.y), v.size.z);
}

@vertex
fn vs_piece(v: PieceIn) -> PieceOut {
    var o: PieceOut;
    let foot = stands_at(v.at, v.ground_m, 0.0);
    let far = max(length(foot), 1.0);
    o.seen = in_reach(far) * big_enough(whole_size(v), far, 0.8);
    if (o.seen <= 0.02) {
        o.clip = vec4<f32>(0.0, 0.0, 0.0, 1.0);
        return o;
    }
    let flat_at = turned_by(v.corner.xy * v.size.xy, v.turned);
    o.rel = stands_at(v.at + flat_at, v.ground_m, v.corner.z * v.size.z);
    o.clip = g.view_proj * vec4<f32>(o.rel, 1.0);
    o.open = mix(0.74, 1.0, smoothstep(-1.0, 5.0, v.corner.z * v.size.z));
    let n = v.normal / max(v.size, vec3<f32>(0.01));
    let n_flat = turned_by(n.xy, v.turned);
    o.normal = normalize(place.east.xyz * n_flat.x + place.north.xyz * n_flat.y + place.up.xyz * n.z);
    // Snow lies on what looks up, like `Piece::with_snow`.
    let snow = (1.0 - v.tint.a) * smoothstep(0.1, 0.5, normalize(n).z);
    let bare = mix(v.color.rgb, v.tint.rgb, v.color.a);
    o.color = as_linear(mix(bare, vec3<f32>(234.0, 238.0, 244.0) / 255.0, snow));
    o.glow = select(0.0, 0.3 * exp(-max(v.corner.z * v.size.z, 0.0) / 6.0), v.reach < 0.0);
    // `kit::LIT`. In houses behind one window in three nobody is awake.
    o.lamp = vec3<f32>(0.0);
    if (v.color.a > 0.002 && v.color.a < 0.006) {
        let some = fract(sin(dot(v.at + round(v.corner.xy * 0.3) * 7.0 + round(v.corner.z * 0.3) * 3.7, vec2<f32>(12.9898, 78.233))) * 43758.547);
        // Behind blue glass the light is whiter.
        let light = mix(LAMPLIGHT, vec3<f32>(0.95, 0.85, 0.68), smoothstep(0.02, 0.15, v.color.b - v.color.r));
        let cool = step(0.05, v.color.b - v.color.r);
        // Offices are darker than homes.
        o.lamp = light * mix(1.0, 0.55, cool) * select(0.0, 0.55 + 0.6 * some, some > mix(0.33, 0.62, cool));
    } else if (v.color.a > 0.006 && v.color.a < 0.01) { // `kit::NEON`
        o.lamp = 1.3 * o.color;
    }
    return o;
}

fn as_linear(c: vec3<f32>) -> vec3<f32> {
    return select(pow((c + 0.055) / 1.055, vec3<f32>(2.4)), c / 12.92, c <= vec3<f32>(0.04045));
}

fn flat_ground(up: vec3<f32>) -> GroundAt {
    var ground: GroundAt;
    ground.normal = up;
    ground.open = 1.0;
    return ground;
}

@fragment
fn fs_piece(i: PieceOut) -> @location(0) vec4<f32> {
    let up = normalize(g.eye.xyz + i.rel);
    let sun = normalize(g.sun_dir.xyz);
    // Like a model on a table: the sun from one side, the sky from above, and some light that the ground
    // throws back. By what flat ground has, which `shade_ground` gives it, with the air before it.
    let level = 0.62 + max(dot(up, sun), 0.0);
    let own = 0.45 + 0.17 * dot(i.normal, up) + max(dot(i.normal, sun), 0.0);
    let lit = shade_ground(i.color * (i.open * own / level), up, flat_ground(up), i.rel, 0.0);
    let lamps = i.lamp + LAMPLIGHT * i.glow * i.color;
    return vec4<f32>(lit + lamps * g.look.x, i.seen);
}

// ---------------------------------------------------------------- flat on the ground

// The terrain's triangles are up to 49 m long and a few pixels off at most: what lies on them is pulled
// towards the eye by more than that, which doesn't move it on the screen.
fn pulled(rel: vec3<f32>) -> vec4<f32> {
    let far = max(length(rel), 1.0);
    return g.view_proj * vec4<f32>(rel * max(1.0 - 4.0 / far - 6.0 / g.lod.x, 0.5), 1.0);
}

@vertex
fn vs_cover(v: CoverIn) -> CoverOut {
    var o: CoverOut;
    o.rel = stands_at(v.at, v.ground_m, v.above_m);
    o.clip = pulled(o.rel);
    o.color = vec4<f32>(as_linear(v.color.rgb), v.color.a * in_reach(length(o.rel)));
    o.lamps = 1.0 - smoothstep(0.001, 0.003, abs(v.color.a - 254.0 / 255.0)); // `LAMPLIT`
    return o;
}

@fragment
fn fs_cover(i: CoverOut) -> @location(0) vec4<f32> {
    // Lit as the slope it lies on.
    let up = normalize(g.eye.xyz + i.rel);
    let on = on_cube(up);
    var ground = ground_at(up, on.xy, u32(on.z + 0.5), 1.0, place_on_globe(up, pixel_m(up)));
    ground.water = false;
    ground.steep = 0.0;
    var lit = shade_ground(i.color.rgb, up, ground, i.rel, 0.0);
    if (g.look.x > 0.0 && i.lamps > 0.0) {
        // Pools of light along the street.
        let pools = 0.06 + 0.5 * smoothstep(0.0, 0.7, bumps(up * (g.params.z / 14.0)));
        lit += LAMPLIGHT * i.color.rgb * (pools * i.lamps * g.look.x);
    }
    return vec4<f32>(lit, i.color.a);
}

struct ShadowOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) @interpolate(flat) dark: f32,
};

// The model pressed flat onto the ground, away from the sun.
@vertex
fn vs_shadow(v: PieceIn) -> ShadowOut {
    var o: ShadowOut;
    let far = max(length(stands_at(v.at, v.ground_m, 0.0)), 1.0);
    o.dark = place.shadow.z * in_reach(far) * big_enough(whole_size(v), far, 2.0);
    if (o.dark <= 0.01) {
        o.clip = vec4<f32>(0.0, 0.0, 0.0, 1.0);
        return o;
    }
    let z = max(v.corner.z * v.size.z, 0.0);
    let flat_at = turned_by(v.corner.xy * v.size.xy, v.turned) + place.shadow.xy * z;
    o.clip = pulled(stands_at(v.at + flat_at, v.ground_m, 0.0));
    return o;
}

// Into the picture's alpha, where the darkest stays.
@fragment
fn fs_shadow(i: ShadowOut) -> @location(0) vec4<f32> {
    return vec4<f32>(0.0, 0.0, 0.0, 1.0 - i.dark);
}

// The colours are multiplied with the alpha (by the blending), which is 1 afterwards.
@fragment
fn fs_darken() -> @location(0) vec4<f32> {
    return vec4<f32>(0.0, 0.0, 0.0, 1.0);
}
