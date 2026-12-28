// The last step of a map drawn by hand (`LayerLook::Drawn`): the pen's work on the picture that
// planet.wgsl made in flat colours. Its alpha says what is there: 0 nothing (space, or beside the
// map), `WATER` water, 1 land. Everything here is measured on the screen, so that lines are as thin
// from afar as they are close up.

// `DrawnStyle` in paper.rs; planet.wgsl has the same.
struct DrawnStyle {
    paper: vec4<f32>,   // w: age, 0 clean
    land: vec4<f32>,
    sea: vec4<f32>,
    lake: vec4<f32>,
    coast: vec4<f32>,   // w: width, px
    ripple: vec4<f32>,  // w: how many lines
    shore: vec4<f32>,   // w: how strong
    grid: vec4<f32>,
    size: vec4<f32>,    // px: x between two ripples, y the band along the shore, z a point of the screen; w: px for each texel of `far_tex`
    relief: vec4<f32>,
    heights: array<vec4<f32>, 12>, // w: from this height upward, m
    depths: array<vec4<f32>, 12>,  // w: from this height downward, m
};

@group(0) @binding(0) var<uniform> look: DrawnStyle;
@group(0) @binding(1) var picture: texture_2d<f32>;
@group(0) @binding(2) var smooth_smp: sampler;
// What the pass before made.
@group(0) @binding(3) var far_tex: texture_2d<f32>;

const WATER: f32 = 0.3;
// `far_tex` holds up to so many of its own texels.
const REACH: f32 = 16.0;

@vertex
fn vs_all(@builtin(vertex_index) vi: u32) -> @builtin(position) vec4<f32> {
    return vec4<f32>(vec2<f32>(f32((vi << 1u) & 2u), f32(vi & 2u)) * 2.0 - 1.0, 0.0, 1.0);
}

fn land_of(a: f32) -> f32 {
    return clamp((a - WATER) / (1.0 - WATER), 0.0, 1.0);
}

fn reach() -> i32 {
    return i32(min(ceil(max((look.ripple.w + 0.7) * look.size.x, look.size.y) / look.size.w) + 1.0, REACH));
}

// The picture with larger pixels: how much of each is land (x), and whether there is a line to draw
// in it (y).
@fragment
fn fs_shrink(@builtin(position) at: vec4<f32>) -> @location(0) vec4<f32> {
    let size = vec2<f32>(textureDimensions(picture));
    var land = 0.0;
    var least = 1.0;
    var most = 0.0;
    for (var k = 0; k < 4; k++) {
        let corner = vec2<f32>(f32(k & 1) - 0.5, f32(k >> 1u) - 0.5) * 0.5;
        let a = textureSampleLevel(picture, smooth_smp, (at.xy + corner) * look.size.w / size, 0.0).a;
        land += 0.25 * land_of(a);
        // A coast may run exactly between two texels: a pixel further out too.
        let out = sign(corner) * (0.5 + 1.0 / look.size.w);
        let b = textureSampleLevel(picture, smooth_smp, (at.xy + out) * look.size.w / size, 0.0).a;
        least = min(least, min(a, b));
        most = max(most, max(a, b));
    }
    return vec4<f32>(land, select(0.0, 1.0, most - least > 0.02), 0.0, 1.0);
}

// How many texels around it a line's own reach.
fn beside() -> i32 {
    return i32(ceil(0.5 * look.coast.w / look.size.w)) + 1;
}

// How far the nearest land is along the row.
@fragment
fn fs_along(@builtin(position) at: vec4<f32>) -> @location(0) vec4<f32> {
    let here = vec2<i32>(at.xy);
    let width = i32(textureDimensions(far_tex).x);
    let own = textureLoad(far_tex, here, 0);
    var lines = own.y;
    for (var k = 1; k <= beside(); k++) {
        lines = max(lines, max(textureLoad(far_tex, vec2<i32>(max(here.x - k, 0), here.y), 0).y, textureLoad(far_tex, vec2<i32>(min(here.x + k, width - 1), here.y), 0).y));
    }
    // The line between land and water runs through the texel.
    var near = select(REACH, 0.5 - min(own.x, 0.5), own.x > 0.02);
    let most = reach();
    for (var k = 1; k <= most; k++) {
        if (f32(k) - 0.5 >= near) {
            break;
        }
        let land = max(textureLoad(far_tex, vec2<i32>(max(here.x - k, 0), here.y), 0).x, textureLoad(far_tex, vec2<i32>(min(here.x + k, width - 1), here.y), 0).x);
        near = min(near, select(REACH, f32(k) + 0.5 - land, land > 0.02));
    }
    return vec4<f32>(near / REACH, lines, 0.0, 1.0);
}

// And from that, how far it is in any direction (x). With it goes what else changes slowly: spots of
// the paper (y), an unsteady hand (z), and whether there is a line to draw (w).
@fragment
fn fs_down(@builtin(position) at: vec4<f32>) -> @location(0) vec4<f32> {
    let here = vec2<i32>(at.xy);
    let height = i32(textureDimensions(far_tex).y);
    let own = textureLoad(far_tex, here, 0);
    var lines = own.y;
    for (var k = 1; k <= beside(); k++) {
        lines = max(lines, max(textureLoad(far_tex, vec2<i32>(here.x, max(here.y - k, 0)), 0).y, textureLoad(far_tex, vec2<i32>(here.x, min(here.y + k, height - 1)), 0).y));
    }
    var near = own.x * own.x * REACH * REACH;
    let most = reach();
    for (var k = 1; k <= most; k++) {
        if (f32(k * k) >= near) {
            break;
        }
        let along = REACH * min(textureLoad(far_tex, vec2<i32>(here.x, max(here.y - k, 0)), 0).x, textureLoad(far_tex, vec2<i32>(here.x, min(here.y + k, height - 1)), 0).x);
        near = min(near, along * along + f32(k * k));
    }
    let q = at.xy * look.size.w / look.size.z;
    let spots = 0.55 * cloudy(q / 210.0) + 0.3 * cloudy(q / 74.0 + 9.0) + 0.15 * cloudy(q / 23.0 + 31.0);
    return vec4<f32>(sqrt(near) / REACH, 0.5 + 0.5 * spots, 0.5 + 0.5 * cloudy(q / 7.0), lines);
}

fn dice(at: vec2<i32>) -> f32 {
    var h = bitcast<u32>(at.x) * 0x9E3779B1u ^ bitcast<u32>(at.y) * 0x85EBCA77u;
    h = (h ^ (h >> 15u)) * 0x2C1B3C6Du;
    h = (h ^ (h >> 12u)) * 0x297A2D39u;
    return f32((h ^ (h >> 15u)) >> 8u) / 16777215.0;
}

// Smooth noise, -1 to 1.
fn cloudy(at: vec2<f32>) -> f32 {
    let i = vec2<i32>(floor(at));
    let f = at - floor(at);
    let w = f * f * (3.0 - 2.0 * f);
    let above = mix(dice(i), dice(i + vec2<i32>(1, 0)), w.x);
    let below = mix(dice(i + vec2<i32>(0, 1)), dice(i + vec2<i32>(1, 1)), w.x);
    return 2.0 * mix(above, below, w.y) - 1.0;
}

@fragment
fn fs_paper(@builtin(position) at: vec4<f32>) -> @location(0) vec4<f32> {
    let size = vec2<f32>(textureDimensions(picture));
    let point = look.size.z;
    let here = textureLoad(picture, vec2<i32>(at.xy), 0);
    let is_there = here.a > 0.5 * WATER;
    let land = land_of(here.a);

    let around = textureSampleLevel(far_tex, smooth_smp, at.xy / (look.size.w * vec2<f32>(textureDimensions(far_tex))), 0.0);

    // What lies around, half a pen's width away: where land meets water, or the map its end.
    var most_land = land;
    var least_land = land;
    var there = select(0.0, 1.0, is_there);
    let half_pen = max(0.5 * look.coast.w, 0.6);
    if (around.w > 0.0) {
        there = 0.0;
    }
    for (var k = 0; k < 8 && around.w > 0.0; k++) {
        let turn = f32(k) * 0.785398;
        let a = textureSampleLevel(picture, smooth_smp, (at.xy + half_pen * vec2<f32>(cos(turn), sin(turn))) / size, 0.0).a;
        there += 0.125 * clamp(a / WATER, 0.0, 1.0);
        if (a > 0.9 * WATER) {
            most_land = max(most_land, land_of(a));
            least_land = min(least_land, land_of(a));
        }
    }

    var c = here.rgb;
    if (is_there && land < 0.98) {
        let far = around.x * REACH * look.size.w;
        // Not exactly even, as a hand draws it.
        let wavy = far + 0.35 * point * (2.0 * around.z - 1.0);
        var water = 0.0;
        if (look.shore.w > 0.0) {
            let near = clamp(1.0 - far / look.size.y, 0.0, 1.0);
            water = look.shore.w * near * near;
        }
        c = mix(c, look.shore.rgb, water * (1.0 - land));
        if (look.ripple.w > 0.0) {
            let n = round(wavy / look.size.x);
            if (n >= 1.0 && n <= look.ripple.w) {
                let pen = 0.28 * point;
                let on = clamp(pen + 0.5 - abs(wavy - n * look.size.x), 0.0, 1.0);
                c = mix(c, look.ripple.rgb, on * (1.0 - land) * (0.75 - 0.6 * (n - 1.0) / look.ripple.w));
            }
        }
    }
    let line = smoothstep(0.25, 0.75, most_land - least_land);
    c = mix(c, look.coast.rgb, line);
    if (!is_there) {
        c = look.paper.rgb * 0.94;
    }
    // Around the globe, or the edge of the map.
    let edge = 1.0 - abs(2.0 * there - 1.0);
    c = mix(c, look.coast.rgb, smoothstep(0.2, 0.7, edge));

    let age = look.paper.w;
    if (age > 0.0) {
        let q = at.xy / point;
        let spots = 2.0 * around.y - 1.0;
        let fibres = 0.6 * cloudy(vec2<f32>(q.x / 5.5, q.y / 1.3)) + 0.4 * cloudy(q / 1.1 + 57.0);
        let rim = 2.0 * abs(at.xy / size - 0.5);
        let dark = smoothstep(0.72, 1.12, max(rim.x, rim.y)) + 0.5 * smoothstep(1.0, 1.45, length(rim));
        c *= 1.0 + age * (0.085 * spots + 0.035 * fibres - 0.16 * dark);
        c = mix(c, c * vec3<f32>(1.0, 0.93, 0.80), age * clamp(0.35 * spots + 0.5 * dark, 0.0, 1.0));
    }
    return vec4<f32>(c, 1.0);
}
