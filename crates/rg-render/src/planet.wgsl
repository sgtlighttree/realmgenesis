// Planet renderer: a 3D globe and flat maps, sharing one layer texture.
//
// Layer texture: equirectangular RGBA8 sRGB albedo (lon -180..180 left→right, lat +90 top).
// Height texture: equirectangular Rg32Float, metres above sea level and the noise of snow edges, read
// with textureLoad (manual bilinear) since 32-bit float textures aren't filterable everywhere.

// What this version of the shader is for (`Version` in planet.rs). The rest of the code drops out, so
// that a pixel doesn't pay for layers and close-ups that aren't there.
// `LayerLook`: 0 a picture, 1 areas of one colour each, 2 climate zones, 3 satellite, 4 drawn by hand.
// rivers.wgsl is always drawn with these values: there `as_photo` goes by `eye.w` alone, and
// `clouds.z` says that the map is drawn by hand.
override LOOK: u32 = 3u;
override HAS_CLOSE_UPS: bool = true;
override HAS_OVERLAYS: bool = true;
override XRAY: u32 = 0u;         // `Xray`

struct Globals {
    view_proj: mat4x4<f32>,
    sun_dir: vec4<f32>,  // xyz towards the sun (planet frame), w: how strongly the sea floor's relief shows
    eye: vec4<f32>,      // xyz camera position (globe), w: 1 to show the satellite layer as a photo (`developed`)
    params: vec4<f32>,   // x: relief shading strength, y: ocean specular on/off, z: radius m, w: exaggeration (globe) / hillshade exaggeration (map)
    map: vec4<f32>,      // x: centre lon (rad), y: centre lat (rad), z: view width (rad of lon), w: aspect (w/h)
    lod: vec4<f32>,      // x: px per radian, y: cell px where tiles show their parent surface, z: morph range px, w: lat/lon grid spacing in degrees (0 = off)
    river: vec4<f32>,    // xyz: river tint (linear), w: viewport width px
    river_lod: vec4<f32>, // strength of x: the river field, y: river lines (rivers.wgsl); z: metres per field texel, w: field texels per px at the view centre
    look: vec4<f32>,     // x: night, 0..1; yzw: beside the map (linear)
    area_sea: vec4<f32>, // the colours of the sea and of lakes on a layer of areas (linear)
    area_lake: vec4<f32>,
    // Overlays: how strong each is (0: not there), and which kind: 0 a picture over
    // land, 1 areas of one colour each, 2 a picture over land and water.
    over_strength: vec4<f32>,
    over_kind: vec4<f32>,
    clouds: vec4<f32>,   // x: how much of the clouds is there, 0..1; y: how high above the ground they are drawn, m; z: 1 for a map drawn by hand; w: 0 if they stand still, else 1 + how far through a round of their drift
};

@group(0) @binding(0) var<uniform> g: Globals;
@group(0) @binding(1) var albedo_tex: texture_2d<f32>;
@group(0) @binding(2) var albedo_smp: sampler;
@group(0) @binding(3) var height_tex: texture_2d<f32>;
// How much the ground rises from one texel of `height_tex` to the next: eastwards, northwards. m
@group(0) @binding(18) var rise_tex: texture_2d<f32>;
// Displayed surface gradient per cube face, [dh/d east, dh/d north] (rg_terrain::gradient).
@group(0) @binding(4) var grad_tex: texture_2d_array<f32>;
@group(0) @binding(5) var grad_smp: sampler;
@group(0) @binding(6) var river_tex: texture_2d<f32>;

// Close-ups (close_ups.rs): windows with finer ground and colours of their own.
struct CloseUp {
    centre: vec4<f32>, // xyz: direction, w: samples per radian
    east: vec4<f32>,   // xyz: axis, w: sine of the centre's latitude
    north: vec4<f32>,  // xyz: axis, w: cosine of it
    place: vec4<f32>,  // centre's latitude and longitude, metres between samples
};
struct CloseUps {
    info: vec4<f32>, // how many, samples along a side, the planet's own cell (m)
    items: array<CloseUp, 8>,
};
@group(0) @binding(7) var<uniform> close_ups: CloseUps;
// Slope towards the window's east and north, height (m), water (1) or not (0).
@group(0) @binding(8) var close_ground: texture_2d_array<f32>;
@group(0) @binding(9) var close_colour: texture_2d_array<f32>;
@group(0) @binding(10) var close_smp: sampler;
// The planet's coast (x) and the shores of its lakes (y): 128/255 on the line, more on land and in
// lakes (rg_pipeline::layers::bake_coast).
@group(0) @binding(11) var coast_tex: texture_2d_array<f32>;
// What the climate's year comes to, everywhere: four images, see year.rs and `Year`.
@group(0) @binding(12) var climate_tex: texture_2d_array<f32>;
struct Zones {
    rule: vec4<f32>,               // how warmth and rain change with height, see `zone`
    colours: array<vec4<f32>, 31>, // linear, by `rg_climate::Koppen`'s numbers
    ground: array<vec4<f32>, 31>,  // what grows there as seen from space, sRGB
};
@group(0) @binding(13) var<uniform> zones: Zones;

// Other layers over the first one (`Overlay` in planet.rs), from the bottom up.
@group(0) @binding(14) var over_a: texture_2d<f32>;
@group(0) @binding(15) var over_b: texture_2d<f32>;
@group(0) @binding(16) var over_c: texture_2d<f32>;
// Clouds on the cube's faces: how much they hide, and how high they stand (rg_pipeline::clouds).
@group(0) @binding(17) var cloud_tex: texture_2d_array<f32>;
// How far they go with the wind within an hour, radians (`cloud_ways.rs`, `axes`).
@group(0) @binding(20) var drift_tex: texture_2d_array<f32>;

// `DrawnStyle` in paper.rs, where paper.wgsl has the same: a map drawn by hand.
struct DrawnStyle {
    paper: vec4<f32>,
    land: vec4<f32>,
    sea: vec4<f32>,
    lake: vec4<f32>,
    coast: vec4<f32>,
    ripple: vec4<f32>,
    shore: vec4<f32>,
    grid: vec4<f32>,
    size: vec4<f32>,
    relief: vec4<f32>,             // y: how much the ground is exaggerated for the light
    heights: array<vec4<f32>, 12>, // w: from this height upward, m
    depths: array<vec4<f32>, 12>,  // w: from this height downward, m
};
@group(0) @binding(19) var<uniform> by_hand: DrawnStyle;
// What the alpha of such a map says is there: 0 nothing, this much water, 1 land.
const WATER: f32 = 0.3;

const PI: f32 = 3.14159265358979;

// Not `asin`: some drivers' has a jump at 30°, which drew that parallel twice.
fn latitude(d: vec3<f32>) -> f32 {
    return atan2(d.z, length(d.xy));
}

fn lonlat_to_uv(lon: f32, lat: f32) -> vec2<f32> {
    return vec2<f32>(fract(lon / (2.0 * PI) + 0.5), clamp(0.5 - lat / PI, 0.0, 1.0));
}

// ---------------------------------------------------------------- close-ups

// Where a place lies in a close-up. weight: 0 outside, 1 well inside.
struct Inside {
    weight: f32,
    k: i32,
    uv: vec2<f32>,
    // The one that shows through, where two overlap, and how much of the picture is the first one's.
    k2: i32,
    uv2: vec2<f32>,
    lod2: f32,
    own: f32,
    lod: f32, // level whose texels are about as big as a pixel
    px: f32,  // how many of that level's texels a pixel covers, up to 1
    // What nearly everything needs, read once (`read_inside`).
    water: vec3<f32>,  // `close_water`
    colour: vec4<f32>, // the layer's; alpha: see `sandy`
};

fn read_inside(p: Inside) -> Inside {
    var o = p;
    if (HAS_CLOSE_UPS && p.weight > 0.0) {
        o.water = close_water(p);
        o.colour = close_colour_at(p, vec2<f32>(0.0));
    }
    return o;
}

// The two that come first at a place: their numbers (-1: none), rank, distance to the edge as a share
// of the size, and texture coordinates.
struct Found {
    k: vec2<i32>,
    rank: vec2<f32>,
    edge: vec2<f32>,
    uv: vec2<f32>,
    uv2: vec2<f32>,
};

// Finer ones lie over coarser ones, and where one fades into the planet the next takes over
// (`rg_geo::layered` has the same rule and numbers).
const FROM: f32 = 0.11;
const FULL: f32 = 0.14;

fn nothing_found() -> Found {
    return Found(vec2<i32>(-1), vec2<f32>(-1.0), vec2<f32>(0.0), vec2<f32>(0.0), vec2<f32>(0.0));
}

// `flat_at`: the place on the window's plane, in radians east and north of its centre.
fn found(before: Found, k: i32, flat_at: vec2<f32>) -> Found {
    let n = close_ups.info.y;
    let at = vec2<f32>(flat_at.x, -flat_at.y) * close_ups.items[k].centre.w + 0.5 * (n - 1.0);
    let edge = min(min(at.x, at.y), n - 1.0 - max(at.x, at.y)) / (n - 1.0);
    if (edge <= 0.0) {
        return before;
    }
    let rank = select(edge, layer_of(k), edge >= FROM);
    let uv = (at + 0.5) / n;
    if (rank > before.rank.x) {
        return Found(vec2<i32>(k, before.k.x), vec2<f32>(rank, before.rank.x), vec2<f32>(edge, before.edge.x), uv, before.uv);
    }
    if (rank > before.rank.y) {
        return Found(vec2<i32>(before.k.x, k), vec2<f32>(before.rank.x, rank), vec2<f32>(before.edge.x, edge), before.uv, uv);
    }
    return before;
}

// Finer ones on top, then those that come first.
fn layer_of(k: i32) -> f32 {
    return 2.0 - close_ups.items[k].place.z * 1e-4 - f32(k) * 1e-4;
}

fn inside_of(two: Found, m_per_px: f32) -> Inside {
    var o: Inside;
    if (!HAS_CLOSE_UPS || two.k.x < 0) {
        return o;
    }
    var f = two;
    if (f.k.y >= 0 && layer_of(max(f.k.y, 0)) > layer_of(f.k.x)) {
        f = Found(two.k.yx, two.rank.yx, two.edge.yx, two.uv2, two.uv);
    }
    let cell = close_ups.items[f.k.x].place.z;
    // New ones come in slowly.
    let there = close_ups.items[f.k.x].place.w;
    o.k = f.k.x;
    o.uv = f.uv;
    o.weight = smoothstep(0.0, 0.02, f.edge.x) * there;
    o.lod = max(log2(m_per_px / cell), 0.0);
    o.px = min(m_per_px / cell, 1.0);
    o.own = 1.0;
    if (f.k.y >= 0) {
        let there2 = close_ups.items[f.k.y].place.w;
        let share = max(smoothstep(FROM, FULL, f.edge.x), 1.0 - smoothstep(-0.015, 0.015, f.edge.y - f.edge.x));
        o.own = mix(share * there, 1.0, 1.0 - there2);
        o.k2 = f.k.y;
        o.uv2 = f.uv2;
        o.lod2 = max(log2(m_per_px / close_ups.items[f.k.y].place.z), 0.0);
        o.weight = 1.0 - (1.0 - o.weight) * (1.0 - smoothstep(0.0, 0.02, f.edge.y) * there2);
    }
    return o;
}

fn close_up_globe(up: vec3<f32>, m_per_px: f32) -> Inside {
    return read_inside(place_on_globe(up, m_per_px));
}

// The same without what `read_inside` adds.
fn place_on_globe(up: vec3<f32>, m_per_px: f32) -> Inside {
    var f = nothing_found();
    for (var k = 0; HAS_CLOSE_UPS && k < i32(close_ups.info.x); k++) {
        let c = close_ups.items[k];
        let ahead = dot(up, c.centre.xyz);
        if (ahead > 0.5) {
            f = found(f, k, vec2<f32>(dot(up, c.east.xyz), dot(up, c.north.xyz)) / ahead);
        }
    }
    return inside_of(f, m_per_px);
}

// Sine and 1 - cosine, to the last digits also for small angles. WGSL promises only 1/2048 for
// its own, which is 3 km on the ground. |x| up to pi.
fn fine_sine(x: f32) -> vec2<f32> {
    let h = 0.5 * x; // at most pi/2
    let h2 = h * h;
    let s = h * (1.0 + h2 * (-1.0 / 6.0 + h2 * (1.0 / 120.0 + h2 * (-1.0 / 5040.0 + h2 * (1.0 / 362880.0 - h2 / 39916800.0)))));
    let c = 1.0 + h2 * (-0.5 + h2 * (1.0 / 24.0 + h2 * (-1.0 / 720.0 + h2 * (1.0 / 40320.0 - h2 / 3628800.0))));
    return vec2<f32>(2.0 * s * c, 2.0 * s * s);
}

// The same from longitude and latitude, by the small differences to the window's centre.
fn close_up_map(lon: f32, lat: f32, m_per_px: f32) -> Inside {
    return read_inside(place_on_map(lon, lat, m_per_px));
}

fn place_on_map(lon: f32, lat: f32, m_per_px: f32) -> Inside {
    var f = nothing_found();
    for (var k = 0; HAS_CLOSE_UPS && k < i32(close_ups.info.x); k++) {
        let c = close_ups.items[k];
        let d_lon = lon - c.place.y;
        let l = fine_sine(d_lon - 2.0 * PI * round(d_lon / (2.0 * PI)));
        let p = fine_sine(lat - c.place.x);
        let cos_lat = c.north.w * (1.0 - p.y) - c.east.w * p.x;
        let ahead = 1.0 - p.y - c.north.w * cos_lat * l.y;
        if (ahead > 0.5) {
            f = found(f, k, vec2<f32>(cos_lat * l.x, p.x + c.east.w * cos_lat * l.y) / ahead);
        }
    }
    return inside_of(f, m_per_px);
}

// The ground `off` beside a place (texture coordinates), `more` levels coarser than a pixel.
fn close_ground_at(p: Inside, off: vec2<f32>, more: f32) -> vec4<f32> {
    let one = textureSampleLevel(close_ground, close_smp, p.uv + off, p.k, p.lod + more);
    if (p.own >= 1.0) {
        return one;
    }
    let a = close_ups.items[p.k];
    let b = close_ups.items[p.k2];
    let finer = a.place.z / b.place.z;
    var two = textureSampleLevel(close_ground, close_smp, p.uv2 + off * finer, p.k2, max(p.lod2, p.lod + more + log2(finer)));
    // Its east and north aren't quite the same.
    let rise = b.east.xyz * two.x + b.north.xyz * two.y;
    two = vec4<f32>(dot(rise, a.east.xyz), dot(rise, a.north.xyz), two.zw);
    return mix(two, one, p.own);
}

fn close_colour_at(p: Inside, off: vec2<f32>) -> vec4<f32> {
    let one = textureSampleLevel(close_colour, close_smp, p.uv + off, p.k, p.lod);
    if (p.own >= 1.0) {
        return one;
    }
    let finer = close_ups.items[p.k].place.z / close_ups.items[p.k2].place.z;
    return mix(textureSampleLevel(close_colour, close_smp, p.uv2 + off * finer, p.k2, p.lod2), one, p.own);
}

// How much of the ground here is beach. A close-up's alpha says how far it is to the inner edge of
// the sand (`rg_pipeline::beaches`, which has the same span).
fn sandy(p: Inside) -> f32 {
    let m_per_px = m_per_px_in(p);
    let past = (p.colour.a - 0.5) * 1200.0;
    // From far off it is thinner than a pixel.
    return clamp(past / max(m_per_px, 12.0) + 0.5, 0.0, 1.0) * (1.0 - smoothstep(120.0, 500.0, m_per_px)) * p.weight;
}

// How much of a pixel in a close-up is water (z), and which way the water lies (x, y: a step of one
// texel, or 0 away from shores). Samples are water or not, so four reads round the shore off, or
// it would run in steps.
fn close_water(p: Inside) -> vec3<f32> {
    // Most places are far from any shore: this one covers all that the four could read.
    let around = close_ground_at(p, vec2<f32>(0.0), 2.0).w;
    if (around <= 0.0 || around >= 1.0) {
        return vec3<f32>(0.0, 0.0, around);
    }
    let texel = exp2(p.lod) / close_ups.info.y;
    var sum = 0.0;
    var way = vec2<f32>(0.0);
    for (var k = 0; k < 4; k++) {
        let side = vec2<f32>(f32(k & 1), f32(k >> 1u)) * 2.0 - 1.0;
        let w = close_ground_at(p, 0.5 * texel * side, 0.0).w;
        sum += 0.25 * w;
        way += w * side;
    }
    let far = length(way);
    if (far > 1e-3) {
        way *= texel / far;
    }
    return vec3<f32>(way, clamp((sum - 0.5) / max(p.px, 0.05) + 0.5, 0.0, 1.0));
}

// Slopes read `more` levels coarser than a pixel. Their texels then cover several pixels, so four
// reads around the place round them off, or their grid would show.
fn close_slope(p: Inside, more: f32) -> vec2<f32> {
    let h = 0.5 * exp2(p.lod + more) / close_ups.info.y * min(more, 1.0);
    var sum = vec2<f32>(0.0);
    for (var k = 0; k < 4; k++) {
        let off = vec2<f32>(f32(k & 1) - 0.5, f32(k >> 1u) - 0.5) * 2.0 * h;
        sum += close_ground_at(p, off, more).xy;
    }
    return 0.25 * sum;
}

// Relief of the sea floor, as `sea_floor_shade`: read as coarsely as the planet's, which looks
// deeper (the strength fits its slopes).
fn close_floor_shade(p: Inside, strength: f32) -> f32 {
    let as_planet = log2(close_ups.info.z / close_ups.items[p.k].place.z);
    let slope = close_slope(p, max(as_planet - p.lod, 0.0));
    return mix(1.0, slope_shade(slope, 25.0), strength);
}

// Metres that a pixel covers. What the light does goes by this and not by the samples of a close-up,
// or there was a straight edge where a finer one took over.
fn m_per_px_in(p: Inside) -> f32 {
    return close_ups.items[p.k].place.z * exp2(p.lod) * p.px;
}

// How much the heights of a close-up are exaggerated for the light. From afar a lot, which suits
// the planet's gentle slopes. Real ones are steep enough by themselves; the more ground a pixel
// covers, the gentler they get and the more they need of it.
fn close_lift(p: Inside) -> f32 {
    let exag = light_lift();
    let real = 100.0; // metres per pixel up to which slopes are shown as they are
    let part = log2(m_per_px_in(p) / real) / max(log2(close_ups.info.z / real), 1.0);
    return min(exag, 1.25 * pow(max(exag, 1.0), clamp(part, 0.0, 1.0)));
}

// How much slopes are exaggerated for the light.
fn light_lift() -> f32 {
    return select(g.params.w, by_hand.relief.y, LOOK == 4u);
}

// Gentle land gets more of it than steep land, up to `1 + GENTLE` times: real hills and plains are so
// flat that the light barely tells their slopes apart. Steeper always stays steeper.
const GENTLE: f32 = 2.6;

fn gentle_lift(slope: vec2<f32>, lift: f32) -> f32 {
    let steep = length(slope) * lift / 0.12;
    return lift * (1.0 + GENTLE / (1.0 + steep * steep));
}

// How much of the sky the ground sees, 1 on a plain: valleys lie in the shade of their sides, which
// the light alone doesn't show. `sides`: how steeply they rise (`sides` in close_ups.rs).
fn open_sky(sides: f32, lift: f32) -> f32 {
    let up = sides * lift;
    return 1.0 - up / sqrt(1.0 + up * up);
}

fn shade_of_sides(open: f32) -> f32 {
    return mix(0.45, 1.06, smoothstep(0.62, 0.99, open));
}

// Relief on the map. Real slopes need less exaggeration than the planet's smooth ones.
fn close_map_shade(p: Inside) -> f32 {
    let ground = close_ground_at(p, vec2<f32>(0.0), 0.0);
    let lift = close_lift(p);
    return mix(1.0, slope_shade(ground.xy, gentle_lift(ground.xy, lift)) * shade_of_sides(open_sky(ground.z, lift)), g.params.x);
}

// Which way north is on the screen (x right, y up), of length 1: not up everywhere on every map.
var<private> north: vec2<f32> = vec2<f32>(0.0, 1.0);

// Sets it. How far east and north each step on the screen leads: on a map that shears the ground those
// two aren't at right angles, so the turn that suits both best (`FlatView::north` does the same).
fn face_north(lon: f32, lat: f32) {
    let east = vec2<f32>(turn(dpdx(lon)), -turn(dpdy(lon))) * cos(lat);
    let climb = vec2<f32>(dpdx(lat), -dpdy(lat));
    let upward = vec2<f32>(climb.x - east.y, climb.y + east.x);
    north = select(vec2<f32>(0.0, 1.0), upward / max(length(upward), 1e-12), length(upward) > 1e-12);
}

// Light from the upper left (the north-west where north is up) on a slope (rise to the east and to
// the north), 1.0 on flat ground.
fn slope_shade(slope: vec2<f32>, ex: f32) -> f32 {
    let on_screen = vec2<f32>(slope.x * north.y + slope.y * north.x, slope.y * north.y - slope.x * north.x);
    let n = normalize(vec3<f32>(-on_screen * ex, 1.0));
    let light = normalize(vec3<f32>(-0.6, 0.6, 0.7));
    let lit = dot(n, light) / light.z;
    // Dark and bright slopes level off softly: cut off, they were flat gray patches with an edge.
    if (lit < 0.7) {
        return 0.3 + 0.4 * exp((lit - 0.7) / 0.4);
    }
    return select(lit, 1.6 - 0.3 * exp((1.3 - lit) / 0.3), lit > 1.3);
}

// The ground at a place on the globe, planet or close-up.
struct GroundAt {
    normal: vec3<f32>, // as the light sees it, exaggerated
    steep: f32,        // 1 - cosine of the slope that shows bare rock
    water: bool,
    wet: f32,          // how much of the pixel is water, in a close-up
    real: f32,         // 1 where the slopes are a close-up's
    open: f32,         // how much of the sky it sees
};

fn ground_at(up: vec3<f32>, st: vec2<f32>, face: u32, land: f32, p: Inside) -> GroundAt {
    let exag = g.params.w;
    var o: GroundAt;
    o.normal = surface_normal(up, st, face, exag);
    o.steep = 1.0 - dot(o.normal, up);
    o.water = land < 0.5;
    o.real = p.weight;
    o.open = 1.0;
    if (p.weight > 0.0) {
        let lift = close_lift(p);
        let here = close_ground_at(p, vec2<f32>(0.0), 0.0);
        let slope = here.xy;
        let axes = close_ups.items[p.k];
        let rise = axes.east.xyz * slope.x + axes.north.xyz * slope.y;
        let own = normalize(up - lift * (rise - up * dot(rise, up)));
        let shown = normalize(up - gentle_lift(slope, lift) * (rise - up * dot(rise, up)));
        o.normal = normalize(mix(o.normal, shown, p.weight));
        o.open = mix(1.0, open_sky(here.z, lift), p.weight);
        // Near, real slopes show rock where they are steep; from afar it is the planet's rule.
        let steep = mix(1.0 - inverseSqrt(1.0 + dot(slope, slope)), 1.0 - dot(own, up), smoothstep(1.5, 8.0, lift));
        o.steep = mix(o.steep, steep, p.weight);
        if (p.weight > 0.5) {
            o.wet = p.water.z;
            o.water = o.wet > 0.5;
        }
    }
    return o;
}

// How many metres of ground a pixel covers, between its longer and its shorter side.
fn pixel_m(up: vec3<f32>) -> f32 {
    let a = length(dpdx(up));
    let b = length(dpdy(up));
    return max(sqrt(a * b), 0.35 * max(a, b)) * g.params.z;
}

// Where a direction meets the cube, as `rg_geo::CubeFace::from_dir`: s and t (0..1), and the face.
fn on_cube(d: vec3<f32>) -> vec3<f32> {
    let a = abs(d);
    var st: vec2<f32>;
    var face: f32;
    if (a.x >= a.y && a.x >= a.z) {
        st = vec2<f32>(d.y / d.x, d.z / a.x);
        face = select(1.0, 0.0, d.x > 0.0);
    } else if (a.y >= a.z) {
        st = vec2<f32>(-d.x / d.y, d.z / a.y);
        face = select(3.0, 2.0, d.y > 0.0);
    } else {
        st = vec2<f32>(d.y / a.z, -d.x / d.z);
        face = select(5.0, 4.0, d.z > 0.0);
    }
    return vec3<f32>(atan(st) * (2.0 / PI) + 0.5, face);
}

// Texture coordinates of face position (s, t) in a texture whose first and last texels' centres
// lie on the face's edges.
fn face_uv(st: vec2<f32>, texels: u32) -> vec2<f32> {
    let n = f32(texels);
    return (st * (n - 1.0) + 0.5) / n;
}

// How much of the pixel at face position (s, t) is land (x), and how much of that a lake (y). Call
// it where derivatives are allowed.
fn land_cover(st: vec2<f32>, face: u32) -> vec2<f32> {
    let at = face_uv(st, textureDimensions(coast_tex).x);
    let c = textureSampleLevel(coast_tex, grad_smp, at, face, 0.0).rg - 128.0 / 255.0;
    let dx = dpdx(c);
    let dy = dpdy(c);
    return clamp(c / max(sqrt(dx * dx + dy * dy), vec2<f32>(1e-5)) + 0.5, vec2<f32>(0.0), vec2<f32>(1.0));
}

// The layer's colour if the place is land, sea or a lake.
struct Sides {
    land: vec3<f32>,
    sea: vec3<f32>,
    lake: vec3<f32>,
    has_lake: bool, // not every layer shows them
};

// The layer's texels are far bigger than a pixel when zoomed in. Each side only takes the texels
// of its own kind (their alpha), so all keep their colours right up to the shore.
// `needed`: which of sea, lake and land the pixel shows; only those are looked for further away.
// (No arrays: with an index that isn't known beforehand they are slow memory on graphics cards.)
fn layer_sides(tex: texture_2d<f32>, uv: vec2<f32>, needed: vec3<bool>) -> Sides {
    var o: Sides;
    if (!any(needed)) {
        return o;
    }
    let size = vec2<i32>(textureDimensions(tex));
    let at = uv * vec2<f32>(size) - 0.5;
    let first = vec2<i32>(floor(at));
    let f = at - floor(at);
    // w: how much of it there is.
    var sea = vec4<f32>(0.0);
    var lake = vec4<f32>(0.0);
    var land = vec4<f32>(0.0);
    for (var k = 0; k < 4; k++) {
        let off = vec2<i32>(k & 1, k >> 1u);
        let w = mix(1.0 - f, f, vec2<f32>(off));
        let t = texel(tex, first + off, size);
        let c = vec4<f32>(t.rgb, 1.0) * w.x * w.y;
        sea += select(vec4<f32>(0.0), c, t.kind == 0);
        lake += select(vec4<f32>(0.0), c, t.kind == 1);
        land += select(vec4<f32>(0.0), c, t.kind == 2);
    }
    if (any((vec3<f32>(sea.w, lake.w, land.w) < vec3<f32>(1e-4)) & needed)) {
        // The others from a little further away, if there are any.
        var far_sea = vec4<f32>(0.0);
        var far_lake = vec4<f32>(0.0);
        var far_land = vec4<f32>(0.0);
        for (var k = 0; k < 16; k++) {
            let off = vec2<i32>(k & 3, k >> 2u) - 1;
            let d = vec2<f32>(off) - f;
            let t = texel(tex, first + off, size);
            let c = vec4<f32>(t.rgb, 1.0) / (0.01 + dot(d, d) * dot(d, d));
            far_sea += select(vec4<f32>(0.0), c, t.kind == 0);
            far_lake += select(vec4<f32>(0.0), c, t.kind == 1);
            far_land += select(vec4<f32>(0.0), c, t.kind == 2);
        }
        sea = select(sea, far_sea, sea.w < 1e-4);
        lake = select(lake, far_lake, lake.w < 1e-4);
        land = select(land, far_land, land.w < 1e-4);
    }
    let all_of_them = sea + lake + land;
    o.has_lake = lake.w > 0.0;
    sea = select(sea, all_of_them, sea.w == 0.0);
    lake = select(lake, all_of_them, lake.w == 0.0);
    land = select(land, all_of_them, land.w == 0.0);
    o.sea = sea.rgb / sea.w;
    o.lake = lake.rgb / lake.w;
    o.land = land.rgb / land.w;
    return o;
}

// A difference of longitudes, the short way round.
fn turn(a: f32) -> f32 {
    return a - 2.0 * PI * round(a / (2.0 * PI));
}

// A layer of areas in one colour each (states, cultures): the colour that most of the texels around
// have, so borders are lines and not blurred. `per_px`: texels per pixel. The result has how much of
// the pixel is anyone's (alpha) in w, and the colour times that. `all_of_it`: whatever the alpha.
fn area(tex: texture_2d<f32>, uv: vec2<f32>, per_px: f32, all_of_it: bool) -> vec4<f32> {
    let size = vec2<i32>(textureDimensions(tex));
    let at = uv * vec2<f32>(size);
    let f = at - floor(at) - 0.5;
    // Most places are far from any border.
    let middle = load(tex, vec2<i32>(floor(at)), size);
    var same = true;
    for (var k = 0; k < 9; k++) {
        same = same && all(load(tex, vec2<i32>(floor(at)) + vec2<i32>(k % 3, k / 3) - 1, size) == middle);
    }
    if (same) {
        return vec4<f32>(middle.rgb, 1.0) * select(0.0, 1.0, all_of_it || middle.a > 0.75);
    }
    var rgb: array<vec4<f32>, 9>;
    var part: array<f32, 9>;
    var mean = vec4<f32>(0.0);
    for (var k = 0; k < 9; k++) {
        let off = vec2<i32>(k % 3, k / 3) - 1;
        // Share of the texel in a smooth 3 x 3 window around the place.
        let side = 0.5 + vec2<f32>(off) * f;
        let w = select(0.5 * side * side, 0.75 - f * f, off == vec2<i32>(0));
        let t = load(tex, vec2<i32>(floor(at)) + off, size);
        rgb[k] = vec4<f32>(t.rgb, 1.0) * select(0.0, 1.0, all_of_it || t.a > 0.75);
        part[k] = w.x * w.y;
        mean += rgb[k] * part[k];
    }
    var most = 0.0;
    var best = rgb[4];
    for (var k = 0; k < 9; k++) {
        var sum = 0.0;
        for (var j = 0; j < 9; j++) {
            sum += select(0.0, part[j], all(rgb[j] == rgb[k]));
        }
        if (sum > most) {
            most = sum;
            best = rgb[k];
        }
    }
    var next = 0.0;
    var other = best;
    for (var k = 0; k < 9; k++) {
        var sum = 0.0;
        for (var j = 0; j < 9; j++) {
            sum += select(0.0, part[j], all(rgb[j] == rgb[k]));
        }
        if (sum > next && any(rgb[k] != best)) {
            next = sum;
            other = rgb[k];
        }
    }
    // Across a straight border the shares part by 1.5 per texel.
    let cover = clamp(0.5 + (most - next) / (1.5 * max(per_px, 1e-4)), 0.5, 1.0);
    return mix(mix(other, best, cover), mean, smoothstep(0.5, 1.0, per_px));
}

// What a year's weather comes to at a place, as year.rs works it out: for the height the climate saw.
struct Year {
    warmth: vec4<f32>, // °C: mean, warmest month, coldest month, fourth warmest
    rain: vec4<f32>,   // mm from April to September, in the other half; that height, m; drought there
    months: vec4<f32>, // mm in the driest month of each half, in the wettest of each
};

fn year_at(uv: vec2<f32>) -> Year {
    return Year(
        textureSampleLevel(climate_tex, albedo_smp, uv, 0, 0.0),
        textureSampleLevel(climate_tex, albedo_smp, uv, 1, 0.0),
        textureSampleLevel(climate_tex, albedo_smp, uv, 2, 0.0),
    );
}

// The same at the ground's own height, as `rg_pipeline::layers::ClimateSample`.
fn at_height(year: Year, height_m: f32) -> Year {
    let up = height_m - year.rain.z;
    let sum = year.rain.x + year.rain.y;
    let more = exp(zones.rule.y * max(1.0 - sum / zones.rule.z, 0.0) * clamp(up, -2000.0, 2000.0));
    return Year(year.warmth - zones.rule.x * up, vec4<f32>(year.rain.xy * more, year.rain.zw), year.months * more);
}

// How dry the months are, 0 to 1. It doesn't simply grow with height, so it is given at five heights.
fn drought_at(uv: vec2<f32>, here: f32, up: f32) -> f32 {
    let other = textureSampleLevel(climate_tex, albedo_smp, uv, 3, 0.0);
    if (up < 0.0) {
        return mix(here, other.x, min(up / -1200.0, 1.0));
    }
    if (up < 1200.0) {
        return mix(here, other.y, up / 1200.0);
    }
    if (up < 2800.0) {
        return mix(other.y, other.z, (up - 1200.0) / 1600.0);
    }
    return mix(other.z, other.w, min((up - 2800.0) / 2200.0, 1.0));
}

// The colour of the climate zones in a pixel on land.
fn zone_colour(uv: vec2<f32>, lat: f32) -> vec3<f32> {
    let year = year_at(uv);
    let height = land_at(uv).x;
    let right = Year(dpdx(year.warmth), dpdx(year.rain), dpdx(year.months));
    let down = Year(dpdy(year.warmth), dpdy(year.rain), dpdy(year.months));
    let higher = vec2<f32>(dpdx(height), dpdy(height));
    let north = vec2<f32>(dpdx(lat), dpdy(lat));
    // Four places in the pixel, for smooth borders.
    var rgb = vec3<f32>(0.0);
    for (var k = 0; k < 4; k++) {
        let s = vec2<f32>(f32(k & 1), f32(k >> 1u)) * 0.5 - 0.25;
        let there = Year(
            year.warmth + s.x * right.warmth + s.y * down.warmth,
            year.rain + s.x * right.rain + s.y * down.rain,
            year.months + s.x * right.months + s.y * down.months,
        );
        rgb += 0.25 * zones.colours[zone(at_height(there, height + dot(s, higher)), lat + dot(s, north))].rgb;
    }
    return rgb;
}

// Ground, what grows on it, bare rock and snow: `rg_pipeline::layers::satellite` for land, in every
// pixel (test `zones_gpu`).
fn satellite_ground(uv: vec2<f32>, lat: f32) -> vec3<f32> {
    let ground = land_at(uv);
    let year = year_at(uv);
    let c = at_height(year, ground.x);
    let mean = c.warmth.x;
    let warmest = c.warmth.y;
    let coldest = c.warmth.z;
    let rain = c.rain.x + c.rain.y;
    let summer = select(c.rain.y, c.rain.x, lat >= 0.0);
    let drought = drought_at(uv, year.rain.w, ground.x - year.rain.z);

    // `ground_tone`. The numbers are Köppen's classes.
    let moist = rain / max(10.0 * (2.0 * mean + 28.0 * summer / max(rain, 1.0)), 80.0);
    let hot = smoothstep(13.0, 22.0, mean);
    let desert = mix(zones.ground[5], zones.ground[4], hot);
    let steppe = mix(zones.ground[7], zones.ground[6], hot);
    let tropical = mix(zones.ground[1], zones.ground[3], smoothstep(0.05, 0.45, drought));
    let mild = mix(mix(zones.ground[15], zones.ground[14], hot), zones.ground[8], smoothstep(0.12, 0.42, drought));
    let cool = mix(zones.ground[27], zones.ground[26], smoothstep(13.0, 19.0, warmest));
    let green = mix(mix(cool, mild, smoothstep(-8.0, 4.0, coldest)), tropical, smoothstep(10.0, 19.0, coldest));
    var tone = mix(mix(desert, steppe, smoothstep(0.25, 0.8, moist)), green, smoothstep(0.7, 1.7, moist));
    let meadow = vec4<f32>(76.0, 88.0, 54.0, 255.0) / 255.0;
    tone = mix(meadow, tone, smoothstep(9.5, 13.5, warmest));
    tone = mix(zones.ground[29], tone, smoothstep(3.0, 9.0, warmest));
    tone = mix(zones.ground[30], tone, smoothstep(-1.0, 1.5, warmest));

    var rgb = tone.rgb;
    let wet = clamp((rain - 400.0) / 1600.0, -1.0, 1.0);
    rgb = select(mix(rgb, vec3<f32>(36.0, 72.0, 34.0) / 255.0, wet * 0.25), mix(rgb, vec3<f32>(150.0, 136.0, 96.0) / 255.0, -wet * 0.35), wet < 0.0);
    rgb = mix(rgb, vec3<f32>(120.0, 112.0, 106.0) / 255.0, clamp((ground.x - 2200.0) / 1200.0, 0.0, 0.8) * (1.0 - smoothstep(4.0, 12.0, warmest)));
    let cold = clamp((10.0 - mean) / 15.0, 0.0, 1.0);
    let ragged = 0.5 * ground.y * cold * cold * (3.0 - 2.0 * cold);
    let snow = max(clamp((-(mean + ragged) - 7.0) / 9.0, 0.0, 0.85), clamp((-(warmest + ragged) + 1.5) / 4.0, 0.0, 1.0));
    rgb = mix(rgb, vec3<f32>(234.0, 238.0, 244.0) / 255.0, snow);
    return select(pow((rgb + 0.055) / 1.055, vec3<f32>(2.4)), rgb / 12.92, rgb <= vec3<f32>(0.04045));
}

// The Köppen class of a year, as `rg_pipeline::layers::ClimateSample` and
// `rg_climate::Koppen::classify` have it (test `zones_gpu`).
fn zone(c: Year, lat: f32) -> u32 {
    // Peel et al. 2007, in the order of `Koppen::classify`.
    let mean_t = c.warmth.x;
    let hot = c.warmth.y;
    let cold = c.warmth.z;
    // Of the winter's months (x) and the summer's (y).
    let north = lat >= 0.0;
    let sum = select(c.rain.xy, c.rain.yx, north);
    let dry = select(c.months.xy, c.months.yx, north);
    let wet = select(c.months.zw, c.months.wz, north);
    let rain = sum.x + sum.y;
    let driest = min(dry.x, dry.y);
    if (hot < 10.0) {
        return select(30u, 29u, hot > 0.0);
    }
    var need = 2.0 * mean_t + 14.0;
    if (sum.x >= 0.7 * rain) {
        need = 2.0 * mean_t;
    } else if (sum.y >= 0.7 * rain) {
        need = 2.0 * mean_t + 28.0;
    }
    need = max(need, 0.0);
    if (rain < 10.0 * need) {
        return select(6u, 4u, rain < 5.0 * need) + select(1u, 0u, mean_t >= 18.0);
    }
    if (cold >= 18.0) {
        return select(select(3u, 2u, driest >= 100.0 - rain / 25.0), 1u, driest >= 60.0);
    }
    let dry_summer = dry.y < 40.0 && dry.y < wet.x / 3.0;
    let dry_winter = dry.x < wet.y / 10.0;
    let second = select(select(2u, 1u, dry_winter), 0u, dry_summer);
    var third = select(select(2u, 1u, c.warmth.w > 10.0), 0u, hot >= 22.0);
    if (cold > 0.0) {
        return 8u + 3u * second + third;
    }
    if (third == 2u && cold <= -38.0) {
        third = 3u;
    }
    return 17u + 4u * second + third;
}

struct Texel {
    rgb: vec3<f32>,
    kind: i32, // 0: sea, 1: lake, 2: land
};

fn load(tex: texture_2d<f32>, at: vec2<i32>, size: vec2<i32>) -> vec4<f32> {
    return textureLoad(tex, vec2<i32>((at.x + size.x) % size.x, clamp(at.y, 0, size.y - 1)), 0);
}

fn texel(tex: texture_2d<f32>, at: vec2<i32>, size: vec2<i32>) -> Texel {
    let t = load(tex, at, size);
    return Texel(t.rgb, i32(t.a * 2.0 + 0.5));
}

// The layer's colours with rivers tinted into the land. In a close-up its own colours; its rivers
// are lines. The planet's rivers come from their own, finer texture as a distance field (s08b,
// `rg_pipeline::layers::bake_rivers`): `r · 8 − 2` = texels from the nearest river's centre line,
// less its size bonus; 1.0 = no river near. A river is drawn about 1.2 px wide on screen at any
// zoom (plus the bonus), not as a baked band that the view magnifies.
// `shore`: see `land_cover`.
fn albedo(lon: f32, lat: f32, shore: vec2<f32>, p: Inside) -> Sides {
    let uv = lonlat_to_uv(lon, lat);
    // In a close-up its own water counts.
    let needed = vec3<bool>(shore.x < 1.0 || p.weight > 0.0, shore.y > 0.0, shore.x > 0.0 || p.weight > 0.0);
    let hidden = p.weight >= 1.0; // under a close-up, which has its own colours
    // What the layer's picture is asked for: some looks have their own land, or everything.
    var o = layer_sides(albedo_tex, uv, needed & vec3<bool>(LOOK != 1u && LOOK != 4u, LOOK != 1u && LOOK != 4u, LOOK == 0u) & vec3<bool>(!hidden));
    let across = vec4<f32>(turn(dpdx(lon)), dpdx(lat), turn(dpdy(lon)), dpdy(lat));
    if (hidden) {
        o.has_lake = true;
    } else if (LOOK == 1u) {
        o.land = area(albedo_tex, uv, texels_per_pixel(albedo_tex, across), true).rgb;
        o.sea = g.area_sea.rgb;
        o.lake = g.area_lake.rgb;
        o.has_lake = true;
    } else if (LOOK == 2u) {
        o.land = zone_colour(uv, lat);
    } else if (LOOK == 3u) {
        if (needed.z) {
            o.land = satellite_ground(uv, lat);
        }
        if (!o.has_lake) {
            // Smaller than the texels of the layer.
            o.lake = g.area_lake.rgb;
            o.has_lake = true;
        }
    } else if (LOOK == 4u) {
        // Many looks have one colour for all heights.
        o.land = by_hand.land.rgb;
        if (by_hand.heights[0].w < 1e8) {
            o.land = height_tint(land_at(uv).x);
        }
        o.sea = by_hand.sea.rgb;
        if (by_hand.depths[0].w > -1e8) {
            o.sea = depth_tint(floor_at(uv));
        }
        o.lake = by_hand.lake.rgb;
        o.has_lake = true;
    }
    let r = textureSampleLevel(river_tex, albedo_smp, uv, 0.0).r;
    // River texels per screen pixel, from how fast lat and lon change across the screen
    // (the lon term is capped: it jumps at the ±180° seam and near the poles).
    let rows = f32(textureDimensions(river_tex).y);
    let t_lat = length(vec2<f32>(dpdx(lat), dpdy(lat))) / PI * rows;
    let t_lon = length(vec2<f32>(dpdx(lon), dpdy(lon))) * cos(lat) / PI * rows;
    let tpp = max(max(t_lat, min(t_lon, 4.0 * t_lat)), 1e-4);
    let d_px = (r * 8.0 - 2.0) / tpp;
    // Half the line's width: 0.6 px, but never under 0.6 texel (a distance field read
    // between texel centres is up to half a texel off, which would break the line up).
    let half_px = max(0.6, 0.6 / tpp);
    // Zoomed far out, lines would crowd the globe: thin them out.
    let fade = clamp(1.5 / tpp, 0.35, 1.0);
    // (No early return: the derivatives above need uniform control flow.)
    let cover = clamp(half_px + 0.5 - d_px, 0.0, 1.0) * fade * step(r, 0.985) * g.river_lod.x;
    o.land = mix(o.land, g.river.xyz, cover);
    if (p.weight > 0.0) {
        // Near a shore each side takes its colour from a little further in.
        let way = p.water.xy;
        var dry = p.colour.rgb;
        var wet = dry;
        if (any(way != vec2<f32>(0.0))) {
            // Not as far as the other bank of a narrow one.
            let beyond = close_ground_at(p, 1.5 * way, 0.0).w;
            dry = close_colour_at(p, -1.5 * way).rgb;
            wet = close_colour_at(p, (0.5 + beyond) * way).rgb;
        }
        o.land = mix(o.land, dry, p.weight);
        o.sea = mix(o.sea, wet, p.weight);
        o.lake = mix(o.lake, wet, p.weight);
    }
    if (HAS_OVERLAYS) {
        o = overlaid(o, over_a, uv, across, needed, g.over_strength.x, g.over_kind.x);
        o = overlaid(o, over_b, uv, across, needed, g.over_strength.y, g.over_kind.y);
        o = overlaid(o, over_c, uv, across, needed, g.over_strength.z, g.over_kind.z);
    }
    return o;
}

// The colours for heights on a map drawn by hand, with sharp borders.
fn height_tint(h: f32) -> vec3<f32> {
    let per_px = max(fwidth(h), 0.01);
    var c = by_hand.land.rgb;
    for (var k = 0; k < 12; k++) {
        let t = by_hand.heights[k];
        if (abs(t.w) > 1e8) { // not used, and none after it
            break;
        }
        c = mix(c, t.rgb, clamp((h - t.w) / per_px + 0.5, 0.0, 1.0));
    }
    return c;
}

fn depth_tint(h: f32) -> vec3<f32> {
    let per_px = max(fwidth(h), 0.01);
    var c = by_hand.sea.rgb;
    for (var k = 0; k < 12; k++) {
        let t = by_hand.depths[k];
        if (abs(t.w) > 1e8) { // not used, and none after it
            break;
        }
        c = mix(c, t.rgb, clamp((t.w - h) / per_px + 0.5, 0.0, 1.0));
    }
    return c;
}

// Height of the ground, on land and in the sea, m.
fn floor_at(uv: vec2<f32>) -> f32 {
    let size = vec2<i32>(textureDimensions(height_tex));
    let at = uv * vec2<f32>(size) - 0.5;
    let first = vec2<i32>(floor(at));
    let f = at - floor(at);
    let above = mix(load(height_tex, first, size).x, load(height_tex, first + vec2<i32>(1, 0), size).x, f.x);
    let below = mix(load(height_tex, first + vec2<i32>(0, 1), size).x, load(height_tex, first + vec2<i32>(1, 1), size).x, f.x);
    return mix(above, below, f.y);
}

fn texels_per_pixel(tex: texture_2d<f32>, across: vec4<f32>) -> f32 {
    return max(abs(across.y), abs(across.w)) / PI * f32(textureDimensions(tex).y);
}

// `under` with another layer over it. `rg_pipeline::layers::overlay` does the same for files.
fn overlaid(under: Sides, tex: texture_2d<f32>, uv: vec2<f32>, across: vec4<f32>, needed: vec3<bool>, strength: f32, kind: f32) -> Sides {
    var o = under;
    if (strength <= 0.0) {
        return o;
    }
    if (kind == 1.0) {
        let own = area(tex, uv, texels_per_pixel(tex, across), false);
        o.land = o.land * (1.0 - strength * own.w) + strength * own.rgb;
        return o;
    }
    let top = layer_sides(tex, uv, needed);
    o.land = mix(o.land, top.land, strength);
    if (kind == 2.0) {
        o.sea = mix(o.sea, top.sea, strength);
        if (top.has_lake) {
            o.lake = mix(o.lake, top.lake, strength);
        }
    }
    return o;
}

// The local (east, north) frame, exactly as `rg_terrain::gradient::east_north` bakes it.
fn east_of(up: vec3<f32>) -> vec3<f32> {
    let e = cross(vec3<f32>(0.0, 0.0, 1.0), up);
    let l = length(e);
    if (l < 1e-6) {
        return vec3<f32>(1.0, 0.0, 0.0);
    }
    return e / l;
}

// Surface normal from the baked gradient at face position (s, t) on `face`, with the
// vertical exaggeration applied to the slope.
fn surface_normal(up: vec3<f32>, st: vec2<f32>, face: u32, exag: f32) -> vec3<f32> {
    let tc = face_uv(st, textureDimensions(grad_tex).x);
    let grad = textureSampleLevel(grad_tex, grad_smp, tc, face, 0.0).xy;
    let east = east_of(up);
    let north = cross(up, east);
    return normalize(up - exag * (grad.x * east + grad.y * north));
}

// Height (m) and snow noise on land, from the texels on land only: next to a deep sea the others
// would bring a mountain's foot down to the shore.
fn land_at(uv: vec2<f32>) -> vec2<f32> {
    let size = vec2<i32>(textureDimensions(height_tex));
    let at = uv * vec2<f32>(size) - 0.5;
    let first = vec2<i32>(floor(at));
    let f = at - floor(at);
    var sum = vec3<f32>(0.0);
    for (var k = 0; k < 4; k++) {
        let off = vec2<i32>(k & 1, k >> 1u);
        let w = mix(1.0 - f, f, vec2<f32>(off));
        sum += land_texel(first + off, size) * w.x * w.y;
    }
    if (sum.z < 1e-4) {
        for (var k = 0; k < 16; k++) {
            let off = vec2<i32>(k & 3, k >> 2u) - 1;
            let d = vec2<f32>(off) - f;
            sum += land_texel(first + off, size) / (0.01 + dot(d, d) * dot(d, d));
        }
    }
    return select(vec2<f32>(0.0), sum.xy / sum.z, sum.z > 0.0);
}

fn land_texel(at: vec2<i32>, size: vec2<i32>) -> vec3<f32> {
    let t = textureLoad(height_tex, vec2<i32>((at.x + size.x) % size.x, clamp(at.y, 0, size.y - 1)), 0).rg;
    return select(vec3<f32>(0.0), vec3<f32>(t, 1.0), t.x > 0.0);
}

// ---------------------------------------------------------------- lat/lon grid
//
// Anti-aliased ~1 px lines every `g.lod.w` degrees; `graticule` returns how far to mix
// towards white. It uses fwidth, so call it from uniform control flow (before any early
// return). The spacing always divides 360, so longitude wrap-around lands on a line.
fn grid_line(x: f32, n_wrap: f32) -> vec2<f32> {
    // x is in grid steps. Returns (line coverage 0..1, 1 if this is the zero line).
    // fwidth(x) spikes where atan2 wraps at the antimeridian; fract(x) stays continuous
    // there, so the smaller of the two is the true screen-space rate.
    let fw = max(min(fwidth(x), fwidth(fract(x))), 1e-6);
    let d = abs(fract(x + 0.5) - 0.5);
    var cover = clamp(1.5 - d / fw, 0.0, 1.0);
    // Lines closer than ~3 px just look like a tint: fade them out.
    cover = cover * (1.0 - smoothstep(0.2, 0.4, fw));
    let k = round(x);
    let zero = select(0.0, 1.0, k - n_wrap * round(k / n_wrap) == 0.0);
    return vec2<f32>(cover, zero);
}

fn graticule(lon: f32, lat: f32) -> f32 {
    let step = g.lod.w;
    if (step <= 0.0) {
        return 0.0;
    }
    let deg = 180.0 / PI;
    let lon_line = grid_line(lon * deg / step, 360.0 / step);
    let lat_line = grid_line(lat * deg / step, 1.0e9);
    // Meridians converge on the poles: fade them out rather than smear.
    let pole_fade = 1.0 - smoothstep(82.0, 87.0, abs(lat) * deg);
    let lon_a = lon_line.x * pole_fade * mix(0.12, 0.28, lon_line.y);
    let lat_a = lat_line.x * mix(0.12, 0.28, lat_line.y);
    // The prime meridian and the antimeridian: thicker and brighter, so the map's wrap
    // point is clear when zoomed (s07, Matt). Distance in degrees to 0° or 180°.
    let a = abs(lon * deg - 360.0 * round(lon * deg / 360.0)); // the map runs on past 180°
    let d_special = min(a, 180.0 - a);
    // Degrees per pixel, from the sine: longitude itself jumps from 180° to -180° there.
    let fw = max(fwidth(sin(lon)) * deg, 1e-6);
    let special = clamp(3.0 - d_special / fw, 0.0, 1.0) * pole_fade * 0.45;
    return max(max(lon_a, lat_a), special);
}

// ---------------------------------------------------------------- globe (streamed tiles)
//
// Camera-relative: g.view_proj has the eye at the origin, and each tile instance carries
// (tile centre − eye) computed in f64 on the CPU. g.eye is the absolute eye (f32, ~0.5 m
// precision), used only for directions (local up, lat/lon), never for positions.
// g.params.w is the vertical exaggeration in globe mode.

struct TileIn {
    @location(0) pos: vec3<f32>,
    @location(1) height_m: f32,
    @location(2) face_uv: vec3<f32>,
    @location(3) parent_height_m: f32,
    @location(4) skirt: f32,
    @location(5) offset: vec3<f32>,
    @location(6) morph: f32,
    @location(7) skirt_m: f32,
    @location(8) cell_m: f32,
};

// Only the shape: what the camera sees of it is coloured afterwards (`fs_globe`), once per pixel.
// Coloured while they are drawn, pixels were worked out again for every triangle that touches them,
// and most triangles are only a few pixels big.
@vertex
fn vs_tile(v: TileIn) -> @builtin(position) vec4<f32> {
    let local = v.offset + v.pos;              // sea-level point relative to the eye
    let up = normalize(g.eye.xyz + local);     // direction only: f32 is plenty
    let exag = g.params.w;
    // Geomorph (CDLOD-style): where this tile's cells project small enough that its parent
    // would be drawn instead, show the parent's surface exactly; blend to full detail as
    // cells grow. Neighbouring tiles of different levels then meet without steps. Combined
    // with the time-based morph-in for freshly streamed tiles.
    let dist = max(length(local), 1.0);
    let cell_px = v.cell_m / dist * g.lod.x;
    let dist_morph = clamp((cell_px - g.lod.y) / max(g.lod.z, 0.01), 0.0, 1.0);
    let h = mix(v.parent_height_m, v.height_m, min(v.morph, dist_morph));
    let lift = max(h, 0.0) * exag - v.skirt * v.skirt_m;
    return g.view_proj * vec4<f32>(local + up * lift, 1.0);
}

// Without the layer's own colours for `Xray::Light`, and with others for `Xray::Detail`.
fn uncoloured(own: Sides, p: Inside) -> Sides {
    var o = own;
    if (XRAY == 1u) {
        o.land = vec3<f32>(0.6);
        o.sea = o.land;
        o.lake = o.land;
    } else if (XRAY == 4u) {
        var c = vec3<f32>(0.25);
        if (p.weight > 0.0) {
            // Blue at 1 km, red at 30 m.
            let fine = clamp(log2(1000.0 / close_ups.items[p.k].place.z) / 5.0, 0.0, 1.0);
            c = mix(c, clamp(vec3<f32>(2.0 * fine - 0.5, 1.0 - abs(2.0 * fine - 1.0), 1.2 - 2.0 * fine), vec3<f32>(0.03), vec3<f32>(1.0)), p.weight);
        }
        o.land = c;
        o.sea = 0.5 * c;
        o.lake = o.sea;
    }
    return o;
}

// How near the ground is, as `vs_tile` left it: 0 where there is only sky.
@group(1) @binding(5) var ground_depth: texture_depth_multisampled_2d;

// Metres of ground that a pixel covers, like `pixel_m`. `rel`: where it is, from the eye.
fn ground_pixel_m(rel: vec3<f32>, up: vec3<f32>, far: f32) -> f32 {
    let right = dpdx(rel);
    let down = dpdy(rel);
    let a = length(right - up * dot(right, up));
    let b = length(down - up * dot(down, up));
    let own = max(sqrt(a * b), 0.35 * max(a, b));
    // Where a ridge hides the ground behind it, the next pixel is somewhere else.
    let across = length(rel) / g.lod.x;
    let guess = across * inverseSqrt(max(dot(up, normalize(-rel)), 0.12));
    return select(guess, own, fwidth(far) < 0.1 * far);
}

@fragment
fn fs_globe(i: SkyOut) -> @location(0) vec4<f32> {
    // The pixel's four samples: how much is ground, and how far that is. Behind a ridge it is much
    // further than on it: the nearer counts then, unless there is little of it.
    let at = vec2<i32>(i.clip.xy);
    let near = vec4<f32>(
        textureLoad(ground_depth, at, 0),
        textureLoad(ground_depth, at, 1),
        textureLoad(ground_depth, at, 2),
        textureLoad(ground_depth, at, 3),
    );
    let seen = vec4<f32>(near > vec4<f32>(0.0));
    let ground_share = 0.25 * dot(seen, vec4<f32>(1.0));
    let most = max(max(near.x, near.y), max(near.z, near.w));
    let front = vec4<f32>(near > vec4<f32>(0.97 * most)) * seen;
    let behind = seen - front;
    let use_front = dot(front, vec4<f32>(1.0)) >= dot(behind, vec4<f32>(1.0));
    let those = select(behind, front, use_front);
    let depth = dot(near, those) / max(dot(those, vec4<f32>(1.0)), 1.0);

    let look = look_through(i.at);
    let m = transpose(g.view_proj);
    // Depth is the near plane's distance by the distance along the camera's axis.
    let along = dot(look, normalize(m[3].xyz));
    let lowest = -dot(look, g.eye.xyz);
    let far = select(max(lowest, 1.0), m[2].w / max(depth, 1e-30) / along, depth > 0.0);
    let rel = look * far;
    let up = normalize(g.eye.xyz + rel);
    let on = on_cube(up);
    let lon = atan2(up.y, up.x);
    let lat = latitude(up);
    let grid = graticule(lon, lat);
    let p = close_up_globe(up, ground_pixel_m(rel, up, far));
    let cover = land_cover(on.xy, u32(on.z + 0.5));
    let colour = uncoloured(albedo(lon, lat, cover, p), p);
    let facet = normalize(cross(dpdy(rel), dpdx(rel)));
    var sky = vec3<f32>(0.0);
    if (ground_share < 1.0) {
        sky = sky_colour(look);
        if (LOOK == 4u && XRAY == 0u) {
            sky = by_hand.paper.rgb;
        }
        if (ground_share == 0.0) {
            if (LOOK == 4u && XRAY == 0u) {
                return vec4<f32>(sky, 0.0);
            }
            return vec4<f32>(sky, 1.0);
        }
    }
    var ground = ground_at(up, on.xy, u32(on.z + 0.5), cover.x, p);
    let part = parts(cover, colour.has_lake, ground.wet, p);
    if (LOOK == 4u && XRAY == 0u) {
        face_north(lon, lat);
        let c = drawn(colour, part, map_hillshade(lonlat_to_uv(lon, lat), lat, p), grid);
        return vec4<f32>(mix(by_hand.paper.rgb, c.rgb, ground_share), c.a * ground_share);
    }
    if (XRAY == 2u || XRAY == 3u) {
        let n = select(facet * sign(dot(facet, -look)), ground.normal, XRAY == 2u);
        let east = east_of(up);
        let seen = 0.5 + 0.5 * vec3<f32>(dot(n, east), dot(n, cross(up, east)), dot(n, up));
        let shown = select(vec3<f32>(clamp(dot(n, normalize(g.sun_dir.xyz)), 0.05, 1.0)), seen * seen, XRAY == 2u);
        return vec4<f32>(mix(sky, shown, ground_share), 1.0);
    }
    // A pixel on a shore is some of both.
    var lit = vec3<f32>(0.0);
    if (part.x > 0.0) {
        ground.water = false;
        var land = colour.land;
        if (as_photo() && p.weight > 0.0) {
            land = beach(textured(land, up, p), p);
            // Sand lies flat before the slopes behind it.
            let flat_part = 0.85 * sandy(p);
            ground.normal = normalize(mix(ground.normal, up, flat_part));
            ground.open = mix(ground.open, 1.0, flat_part);
            ground.steep *= 1.0 - flat_part;
        }
        lit += part.x * shade_ground(land, up, ground, rel, grid);
    }
    // Water is lit as a flat surface; the floor below the sea only tints its colour.
    ground.water = true;
    if (part.y > 0.0) {
        let floor = sea_floor_shade(colour.sea, lon, lat, p);
        lit += part.y * shade_ground(colour.sea * floor, up, ground, rel, grid);
    }
    if (part.z > 0.0) {
        lit += part.z * shade_ground(colour.lake, up, ground, rel, grid);
    }
    return vec4<f32>(mix(sky, lit, ground_share), 1.0);
}

// How much of the pixel is land, sea and lake. In a close-up `wet` of it is water.
fn parts(cover: vec2<f32>, has_lake: bool, wet: f32, p: Inside) -> vec3<f32> {
    if (p.weight > 0.5) {
        return vec3<f32>(1.0 - wet, wet, 0.0);
    }
    let lake = select(0.0, cover.y, has_lake);
    return vec3<f32>(cover.x * (1.0 - lake), 1.0 - cover.x, cover.x * lake);
}

// A pixel of a map drawn by hand. The alpha says what is there; paper.wgsl draws the coast from it.
fn drawn(colour: Sides, part: vec3<f32>, relief: f32, grid: f32) -> vec4<f32> {
    let c = part.x * colour.land * relief + part.y * colour.sea + part.z * colour.lake;
    return vec4<f32>(mix(c, by_hand.grid.rgb, min(1.6 * grid, 1.0)), mix(WATER, 1.0, part.x));
}

// Seen from above water is darker than the land beside it.
const DARK_WATER: f32 = 0.66;

fn as_photo() -> bool {
    return LOOK == 3u && g.eye.w > 0.5;
}

// The satellite layer as a photograph is developed: more contrast between dark and middle tones, while
// the brightest level off, so snow keeps its slopes. Contrast makes colours stronger too, so they lose a
// little first.
fn developed(colour: vec3<f32>) -> vec3<f32> {
    let gray = max(dot(colour, vec3<f32>(0.2126, 0.7152, 0.0722)), 1e-5);
    let toned = pow(gray, 1.25);
    // 0.03 becomes 0.025, 0.09 0.1, 0.3 0.35, 0.7 0.67 and 1 0.82.
    let becomes = 2.12 * toned / (1.0 + 1.59 * toned);
    return mix(vec3<f32>(gray), colour, 0.94) * (becomes / gray);
}

// Rivers on the satellite layer are dark water, not the blue of a map.
fn river_colour() -> vec3<f32> {
    return select(g.river.xyz, mix(g.river.xyz, vec3<f32>(0.022, 0.062, 0.088), 0.65), as_photo());
}

// ---------------------------------------------------------------- air
//
// Thickness of the air if it were all as dense as at the ground, by the planet's radius (8.5 km of the
// Earth's 6371); how much of red, green and blue is scattered on the way straight up; and its colour
// where so much is in between that nothing else is seen: whitish at the horizon.
const AIR: f32 = 0.00133;
const SCATTERS: vec3<f32> = vec3<f32>(0.060, 0.118, 0.262);
const AIR_LIGHT: vec3<f32> = vec3<f32>(0.40, 0.56, 0.76);

struct SkyOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) at: vec2<f32>,
};

@vertex
fn vs_sky(@builtin(vertex_index) vi: u32) -> SkyOut {
    var o: SkyOut;
    o.at = vec2<f32>(f32((vi << 1u) & 2u), f32(vi & 2u)) * 2.0 - 1.0;
    o.clip = vec4<f32>(o.at, 0.0, 1.0);
    return o;
}

// Where the camera looks at a point of the screen.
fn look_through(at: vec2<f32>) -> vec3<f32> {
    // The camera's axes are the rows of the matrix (it only turns, the eye is the origin).
    let m = transpose(g.view_proj);
    let right = m[0].xyz;
    let top = m[1].xyz;
    return normalize(normalize(m[3].xyz) + right * (at.x / dot(right, right)) + top * (at.y / dot(top, top)));
}

// The sky behind the globe: as much air as the look crosses. Whitish at the horizon, blue above it,
// black from high up; from orbit a thin line of light around the planet.
fn sky_colour(look: vec3<f32>) -> vec3<f32> {
    let far = length(g.eye.xyz);
    let radius = g.params.z;
    let rise = dot(look, g.eye.xyz / far);
    // Where the look comes nearest to the ground, if that is ahead.
    let ahead = max(-rise, 0.0) * far;
    let nearest = g.eye.xyz + look * ahead;
    let height = max(length(nearest) - radius, 0.0);
    // At least two pixels, or it would flicker from far off.
    let thick = max(AIR * radius, 2.0 * ahead / g.lod.x);
    // Air crossed along the ground, from its edge to the lowest point.
    let level = sqrt(0.5 * PI * radius / thick);
    let up_from = level / (1.0 + level * max(rise, 0.0));
    let crossed = exp(-height / thick) * up_from * (1.0 + smoothstep(0.0, 0.05, -rise));
    let day = smoothstep(-0.2, 0.2, dot(normalize(nearest), normalize(g.sun_dir.xyz)));
    let space = vec3<f32>(0.0012, 0.0016, 0.0030);
    let through = exp(-SCATTERS * crossed);
    let sky = space * through + by_night(AIR_LIGHT * day * (1.0 - through));
    if (g.look.x == 0.0) {
        return sky;
    }
    // So dark that the steps between two shades would show as bands: noise of one step.
    let noise = mixed_up(vec3<i32>(look * g.lod.x * 2.0)) - 0.5;
    return max(sky + (stars(look) * g.look.x) * through + 2.2 / 255.0 * noise * pow(sky, vec3<f32>(0.545)), vec3<f32>(0.0));
}

// At most one in each cell of a grid around the eye, about one pixel in size.
fn stars(look: vec3<f32>) -> vec3<f32> {
    const CELLS = 70.0;
    let cell = vec3<i32>(floor(look * CELLS));
    let bright = mixed_up(cell);
    let off = vec3<f32>(bright * 7.0, mixed_up(cell.yzx + 5), mixed_up(cell.zxy + 9));
    let star = normalize((vec3<f32>(cell) + 0.2 + 0.6 * fract(off)) / CELLS);
    let away = length(look - star) * g.lod.x;
    let size = 0.6 + 0.6 * pow(bright, 12.0);
    return mix(vec3<f32>(1.0, 0.8, 0.6), vec3<f32>(0.7, 0.85, 1.0), fract(off.x * 3.0)) * (exp(-away * away / (size * size)) * (0.04 + 0.9 * pow(bright, 14.0)));
}

// ---------------------------------------------------------------- texture of the ground
//
// What is too small for the samples of a close-up: clumps of trees, patches of bare ground, gravel. Only
// light and dark, by the place on the planet, so it stays where it is.

fn mixed_up(at: vec3<i32>) -> f32 {
    var h = bitcast<u32>(at.x) * 0x9E3779B1u ^ bitcast<u32>(at.y) * 0x85EBCA77u ^ bitcast<u32>(at.z) * 0xC2B2AE3Du;
    h = (h ^ (h >> 15u)) * 0x2C1B3C6Du;
    h = (h ^ (h >> 12u)) * 0x297A2D39u;
    return f32((h ^ (h >> 15u)) >> 8u) / 16777215.0;
}

// Smooth noise, -1 to 1, one bump per unit.
fn bumps(at: vec3<f32>) -> f32 {
    let first = vec3<i32>(floor(at));
    let f = at - floor(at);
    let w = f * f * (3.0 - 2.0 * f);
    var sum = 0.0;
    for (var k = 0; k < 8; k++) {
        let off = vec3<i32>(k & 1, (k >> 1u) & 1, k >> 2u);
        let share = mix(1.0 - w, w, vec3<f32>(off));
        sum += share.x * share.y * share.z * mixed_up(first + off);
    }
    return 2.0 * sum - 1.0;
}

// A turn about a slanted axis: noise lines up with its grid, which would show as bands.
const TURNED: mat3x3<f32> = mat3x3<f32>(0.0, 0.8, 0.6, -0.8, 0.36, -0.48, -0.6, -0.48, 0.64);

fn textured(colour: vec3<f32>, up: vec3<f32>, p: Inside) -> vec3<f32> {
    let m_per_px = m_per_px_in(p);
    let bright = max(dot(colour, vec3<f32>(0.2126, 0.7152, 0.0722)), 1e-4);
    // Woods are the most uneven, sand little, snow not at all.
    let green = clamp((colour.g - max(colour.r, colour.b)) / bright * 2.5, 0.0, 1.0);
    let much = mix(0.10, 0.24, green) * (1.0 - smoothstep(0.30, 0.55, bright));
    var sum = 0.0;
    var wave = 520.0;
    var at = TURNED * up;
    for (var k = 0; k < 4; k++) {
        // Each only where it is a few pixels wide.
        let seen = smoothstep(2.5, 6.0, wave / m_per_px);
        if (seen > 0.0) {
            sum += seen * bumps(at * (g.params.z / wave) + f32(k) * 17.3);
        }
        at = TURNED * at;
        wave *= 0.42;
    }
    return colour * (1.0 + much * p.weight * clamp(sum, -1.6, 1.6));
}

// Sand over the ground, but not over snow.
fn beach(colour: vec3<f32>, p: Inside) -> vec3<f32> {
    let snow = smoothstep(0.35, 0.6, min(colour.b, colour.r));
    return mix(colour, vec3<f32>(0.672, 0.558, 0.342), 0.85 * sandy(p) * (1.0 - snow));
}

fn rim_light(up: vec3<f32>, view: vec3<f32>, day: f32) -> vec3<f32> {
    let rim = pow(1.0 - max(dot(up, view), 0.0), 3.0);
    return vec3<f32>(0.30, 0.50, 0.90) * rim * 0.16 * (0.2 + 0.8 * day);
}

// Light the ground: `colour` is its own colour, `rel` its position relative to the eye, `grid`
// the lat/lon grid's strength there. River lines (rivers.wgsl) are lit by this too.
// By the light of a full moon: dark, and blue to the eye.
fn by_night(lit: vec3<f32>) -> vec3<f32> {
    let grey = dot(lit, vec3<f32>(0.25, 0.6, 0.15));
    return mix(lit, mix(vec3<f32>(grey), lit, 0.45) * vec3<f32>(0.10, 0.15, 0.27), g.look.x);
}

fn shade_ground(colour: vec3<f32>, up: vec3<f32>, ground: GroundAt, rel: vec3<f32>, grid: f32) -> vec3<f32> {
    var base = colour;
    // Steep slopes show bare rock whatever the biome (the biome layer is ~km-scale).
    if (!ground.water) {
        let rock = smoothstep(0.12, 0.35, ground.steep) * g.params.x;
        base = mix(base, vec3<f32>(0.14, 0.125, 0.11), rock * 0.7);
    }
    let sun = normalize(g.sun_dir.xyz);
    let dist = length(rel);
    let view = -rel / max(dist, 1e-3);
    let ocean = ground.water;
    var n = up;
    if (!ocean) {
        n = normalize(mix(up, ground.normal, g.params.x));
    }
    // Wrapped diffuse keeps the day side readable. Under a high sun a colour looks as on the flat map.
    var diffuse = clamp((dot(n, sun) + 0.25) / 1.25, 0.0, 1.0);
    if (!ocean) {
        // Real slopes: light and shadow have to say more than the colours of forest and rock.
        let level = clamp((dot(up, sun) + 0.25) / 1.25, 0.05, 1.0);
        diffuse = min(level * pow(diffuse / level, 1.0 + 1.1 * ground.real), 1.3);
    }
    let day = smoothstep(-0.2, 0.2, dot(up, sun));
    if (g.clouds.x > 0.0) {
        // Daylight still comes from the rest of the sky.
        diffuse *= 1.0 - 0.6 * cloud_shadow(up, sun);
    }
    var lit = base * (0.03 + 1.05 * diffuse * day);
    if (!ocean) {
        lit *= mix(1.0, shade_of_sides(ground.open), g.params.x);
    }
    if (as_photo()) {
        lit = developed(lit * select(1.0, DARK_WATER, ocean));
    }
    if (ocean && g.params.y > 0.5) {
        let hlf = normalize(sun + view);
        // Waves spread the sun out: a wide shimmer that is a little brighter in the middle.
        let facing = max(dot(n, hlf), 0.0);
        lit += vec3<f32>(1.0, 0.93, 0.80) * (0.030 * pow(facing, 45.0) + 0.022 * pow(facing, 260.0)) * day;
    }
    // Air: a rim at grazing angles from orbit, haze near the ground (all by the planet's radius, so it
    // works for any size).
    lit += rim_light(up, view, day);
    // From orbit the rim alone does.
    let altitude = length(g.eye.xyz) - g.params.z;
    let near_ground = 1.0 - smoothstep(0.004 * g.params.z, 0.03 * g.params.z, altitude);
    // A look down crosses little air from any height, a look along the ground a lot.
    let thick = AIR * g.params.z;
    let above = 1.0 - exp(-max(altitude, 0.0) / thick);
    let crossed = min(dist / thick, above / max(dot(up, view), 0.01));
    // On a clear day: less than the sky has, or contrast would be lost nearby. The horizon still fades.
    let through = exp(-0.2 * SCATTERS * crossed * near_ground);
    lit = lit * through + AIR_LIGHT * day * (1.0 - through);
    return mix(by_night(lit), vec3<f32>(1.0), grid);
}

// ---------------------------------------------------------------- clouds

// Clouds that stand still.
fn clouds_there(d: vec3<f32>) -> vec2<f32> {
    let at = on_cube(d);
    return textureSampleLevel(cloud_tex, grad_smp, face_uv(at.xy, textureDimensions(cloud_tex).x), u32(at.z + 0.5), 0.0).rg;
}

// Which clouds are at a place. When they drift, those of two places upwind: each go with the wind for
// a round and fade in and out on the way, half a round apart. Going on for longer would draw them out
// into threads.
struct Came {
    a: vec3<f32>,
    b: vec3<f32>,
    share: f32, // of b
};

// Hours that a round takes.
const ROUND_H: f32 = 5.0;

fn came_from(d: vec3<f32>) -> Came {
    if (g.clouds.w < 1.0) {
        return Came(d, d, 0.0);
    }
    let at = on_cube(d);
    let face = u32(at.z + 0.5);
    let far = textureSampleLevel(drift_tex, grad_smp, face_uv(at.xy, textureDimensions(drift_tex).x), face, 0.0).rg * ROUND_H;
    var beside = vec3<f32>(1.0, 0.0, 0.0);
    if (face < 2u) {
        beside = vec3<f32>(0.0, 1.0, 0.0);
    } else if (face < 4u) {
        beside = vec3<f32>(0.0, 0.0, 1.0);
    }
    let first = normalize(cross(beside, d));
    let way = first * far.x + cross(d, first) * far.y;
    let a = g.clouds.w - 1.0;
    let b = fract(a + 0.5);
    return Came(normalize(d - way * (a - 0.5)), normalize(d - way * (b - 0.5)), 1.0 - abs(2.0 * b - 1.0));
}

fn clouds_from(c: Came) -> vec2<f32> {
    if (c.share <= 0.0) {
        return clouds_there(c.a);
    }
    return mix(clouds_there(c.a), clouds_there(c.b), c.share);
}

fn clouds_at(d: vec3<f32>) -> vec2<f32> {
    return clouds_from(came_from(d));
}

// The way to the sun along the ground, for each unit of height.
fn sunward(up: vec3<f32>, sun: vec3<f32>) -> vec3<f32> {
    let height = max(dot(up, sun), 0.2);
    return (sun - up * dot(up, sun)) / height;
}

fn cloud_shadow(up: vec3<f32>, sun: vec3<f32>) -> f32 {
    return g.clouds.x * clouds_at(up + sunward(up, sun) * (g.clouds.y / g.params.z)).x;
}

// A shell of clouds around the globe, over everything else.
@fragment
fn fs_clouds(i: SkyOut) -> @location(0) vec4<f32> {
    let look = look_through(i.at);
    let far = length(g.eye.xyz);
    let shell = g.params.z + g.clouds.y;
    // Where the look enters the shell. Beside it, what counts is where it comes nearest, which
    // gives the pixels next to the edge something to blend with.
    let ahead = -dot(look, g.eye.xyz);
    let inside = ahead * ahead - (far - shell) * (far + shell);
    let there = select(ahead, (far - shell) * (far + shell) / max(ahead + sqrt(max(inside, 0.0)), 1.0), inside > 0.0);
    let up = normalize(g.eye.xyz + look * there);
    let m_per_px = max(length(dpdx(up)), length(dpdy(up))) * g.params.z;
    // How far inside the edge, in pixels.
    let edge = (shell - length(g.eye.xyz + look * ahead)) / (ahead / g.lod.x);

    let came = came_from(up);
    let c = clouds_from(came);
    if (c.x <= 0.0 || edge <= -0.5) {
        return vec4<f32>(0.0); // a clear sky, or space
    }
    let thick = with_bumps(c.x, came, m_per_px);

    let sun = normalize(g.sun_dir.xyz);
    let height = dot(up, sun);
    let day = smoothstep(-0.2, 0.2, height);
    // Higher clouds towards the sun throw their shadow on this one.
    let side = sunward(up, sun) * (g.clouds.y / g.params.z);
    let relief = cloud_relief(thick, c.y, clouds_at(up + side));
    let diffuse = clamp((height + 0.25) / 1.25, 0.0, 1.0);
    // Low light is warm.
    let white = mix(vec3<f32>(1.0, 0.91, 0.83), vec3<f32>(0.93, 0.95, 0.98), smoothstep(-0.05, 0.22, height));
    let view = -look;
    let lit = white * (0.02 + 1.12 * diffuse * day * relief) + rim_light(up, view, day);
    // A slanting look crosses more of it.
    let slant = 1.0 / max(dot(up, view), 0.35);
    let hides = 1.0 - pow(1.0 - 0.97 * thick, slant);
    return vec4<f32>(by_night(min(lit, vec3<f32>(1.0))), hides * g.clouds.x * clamp(edge + 0.5, 0.0, 1.0));
}

fn cloud_relief(thick: f32, height: f32, before: vec2<f32>) -> f32 {
    let steps = thick * (0.45 + height) - before.x * (0.45 + before.y);
    return clamp(0.88 + 0.55 * steps, 0.42, 1.06);
}

// Finer than the picture: bumps where a cloud is neither thin nor closed.
fn with_bumps(cover: f32, came: Came, m_per_px: f32) -> f32 {
    var thick = cover;
    var a = came.a * (g.params.z / 9000.0);
    var b = came.b * (g.params.z / 9000.0);
    var length_m = 9000.0;
    var size = 0.26;
    for (var k = 0; k < 3; k++) {
        let share = smoothstep(2.0, 5.0, length_m / max(m_per_px, 1.0));
        if (share > 0.0 && cover < 1.0) {
            var bump = bumps(a);
            if (came.share > 0.0) {
                bump = mix(bump, bumps(b), came.share);
            }
            thick += share * size * bump * 4.0 * cover * (1.0 - cover);
        }
        a = TURNED * a * 2.1 + 17.3;
        b = TURNED * b * 2.1 + 17.3;
        length_m /= 2.1;
        size *= 0.72;
    }
    return clamp(thick, 0.0, 1.0);
}

// Clouds on a flat map, seen from straight above everywhere, in the light of maps: from the upper left.
// Their shadow on the ground is in the same colour: there is nothing to work out twice.
fn map_clouds(up: vec3<f32>, m_per_px: f32) -> vec4<f32> {
    let came = came_from(up);
    let c = clouds_from(came);
    let east = normalize(vec3<f32>(-up.y, up.x, 0.0) + vec3<f32>(0.0, 1e-6, 0.0));
    let light = (cross(up, east) - east) * 0.71;
    // Wide enough to be seen from afar.
    let side = light * (max(1.6 * g.clouds.y, 1.5 * m_per_px) / g.params.z);
    let before = clouds_at(up + side);
    let thick = with_bumps(c.x, came, m_per_px);
    let lit = vec3<f32>(0.93, 0.95, 0.98) * cloud_relief(thick, c.y, before);
    let cloud = 0.97 * thick * g.clouds.x;
    let shadow = 0.4 * before.x * g.clouds.x;
    let hides = cloud + (1.0 - cloud) * shadow;
    return vec4<f32>(lit * (cloud / max(hides, 1e-4)), hides);
}

@fragment
fn fs_map_clouds(i: MapOut) -> @location(0) vec4<f32> {
    let width = g.map.z;
    let lon = g.map.x + i.ndc.x * 0.5 * width;
    let lat = g.map.y + i.ndc.y * 0.5 * width / g.map.w;
    let c = map_clouds(vec3<f32>(cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat)), map_pixel_m());
    return select(c, vec4<f32>(0.0), abs(lat) > PI * 0.5);
}

@fragment
fn fs_flat_clouds(i: FlatOut) -> @location(0) vec4<f32> {
    let up = normalize(i.up);
    return map_clouds(up, pixel_m(up));
}

// ---------------------------------------------------------------- map

struct MapOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) ndc: vec2<f32>,
};

@vertex
fn vs_map(@builtin(vertex_index) vi: u32) -> MapOut {
    // Fullscreen triangle.
    let xy = vec2<f32>(f32((vi << 1u) & 2u), f32(vi & 2u)) * 2.0 - 1.0;
    var o: MapOut;
    o.clip = vec4<f32>(xy, 0.0, 1.0);
    o.ndc = xy;
    return o;
}

// Hillshade from the height texture, lit from the north-west as on printed maps: what to
// multiply the colour by, 1.0 on flat ground.
fn map_hillshade(uv: vec2<f32>, lat: f32, p: Inside) -> f32 {
    var shade = 1.0;
    if (p.weight < 1.0 && g.params.x > 0.0) {
        shade = mix(1.0, hillshade(uv, lat, light_lift()), g.params.x);
    }
    if (p.weight > 0.0) {
        shade = mix(shade, close_map_shade(p), p.weight);
    }
    return shade;
}

// The same for the sea floor, as on maps of the oceans. `colour` is the water's: ice hides it.
fn sea_floor_shade(colour: vec3<f32>, lon: f32, lat: f32, p: Inside) -> f32 {
    let strength = g.sun_dir.w * (1.0 - smoothstep(0.10, 0.25, colour.r));
    if (strength <= 0.0) {
        return 1.0;
    }
    var shade = 1.0;
    if (p.weight < 1.0) {
        shade = mix(1.0, hillshade(lonlat_to_uv(lon, lat), lat, 25.0), strength);
    }
    if (p.weight > 0.0) {
        shade = mix(shade, close_floor_shade(p, strength), p.weight);
    }
    return shade;
}

fn hillshade(uv: vec2<f32>, lat: f32, ex: f32) -> f32 {
    let px_m = g.params.z * 2.0 * PI / f32(textureDimensions(rise_tex).x); // metres per texel along the equator
    let rise = textureSampleLevel(rise_tex, albedo_smp, uv, 0.0).rg / px_m;
    return slope_shade(vec2<f32>(rise.x / max(cos(lat), 0.05), rise.y), ex);
}

// Metres north to south that a pixel of the map covers.
fn map_pixel_m() -> f32 {
    return g.map.z / g.river.w * g.params.z;
}

@fragment
fn fs_map(i: MapOut) -> @location(0) vec4<f32> {
    let width = g.map.z;
    let height = width / g.map.w;
    let lon = g.map.x + i.ndc.x * 0.5 * width;
    let lat = g.map.y + i.ndc.y * 0.5 * height;
    let grid = graticule(lon, lat);
    let at = on_cube(vec3<f32>(cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat)));
    let cover = land_cover(at.xy, u32(at.z + 0.5));
    // Beside the map the colour is worked out too and not used: with an early return here, Mesa's
    // software driver (llvmpipe, in our cloud containers) crashed now and then.
    let colour = map_colour(lon, lat, cover, close_up_map(lon, lat, map_pixel_m()), grid);
    let beside = vec4<f32>(g.look.yzw, select(1.0, 0.0, LOOK == 4u && XRAY == 0u));
    return select(colour, beside, abs(lat) > PI * 0.5);
}

fn map_colour(lon: f32, lat: f32, cover: vec2<f32>, p: Inside, grid: f32) -> vec4<f32> {
    let uv = lonlat_to_uv(lon, lat);
    let colour = uncoloured(albedo(lon, lat, cover, p), p);
    var wet = 0.0;
    if (p.weight > 0.5) {
        wet = p.water.z;
    }
    let part = parts(cover, colour.has_lake, wet, p);
    if (LOOK == 4u && XRAY == 0u) {
        return drawn(colour, part, map_hillshade(uv, lat, p), grid);
    }
    let photo = as_photo();
    var land = colour.land;
    var water = colour.lake * part.z;
    if (part.x > 0.0) {
        if (photo && p.weight > 0.0) {
            // (sine, 1 - cosine)
            let l = fine_sine(turn(lon));
            let b = fine_sine(lat);
            land = beach(textured(land, vec3<f32>((1.0 - b.y) * vec2<f32>(1.0 - l.y, l.x), b.x), p), p);
        }
        var relief = map_hillshade(uv, lat, p);
        if (photo && p.weight > 0.0) {
            relief = mix(relief, 1.0, 0.85 * sandy(p));
        }
        land *= relief;
    }
    if (part.y > 0.0) {
        water += part.y * colour.sea * sea_floor_shade(colour.sea, lon, lat, p);
    }
    // Each developed by itself, as on the globe, or shores would get an edge.
    if (photo) {
        let share = max(part.y + part.z, 1e-4);
        land = developed(land);
        water = developed(water / share * DARK_WATER) * share;
    }
    let c = part.x * land + water;
    return vec4<f32>(mix(c, vec3<f32>(1.0), grid), 1.0);
}

// ---------------------------------------------------------------- maps in other projections
//
// A mesh made on the CPU (flat_map.rs), with the place on the planet at every corner.

struct FlatOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) up: vec3<f32>,
};

@vertex
fn vs_flat(@location(0) at: vec2<f32>, @location(1) up: vec3<f32>) -> FlatOut {
    var o: FlatOut;
    o.clip = vec4<f32>(at, 0.0, 1.0);
    o.up = up;
    return o;
}

@fragment
fn fs_flat(i: FlatOut) -> @location(0) vec4<f32> {
    let up = normalize(i.up);
    let lon = atan2(up.y, up.x);
    let lat = latitude(up);
    let grid = graticule(lon, lat);
    face_north(lon, lat);
    let at = on_cube(up);
    let cover = land_cover(at.xy, u32(at.z + 0.5));
    return map_colour(lon, lat, cover, close_up_globe(up, pixel_m(up)), grid);
}
