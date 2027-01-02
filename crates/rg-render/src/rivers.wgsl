// Rivers as lines, for the near view (docs/design/river-lines.md). This file is appended to
// planet.wgsl and uses its globals and shading functions.
//
// One instance is one straight piece of a river, drawn as a four-corner ribbon whose width is
// set in screen pixels. The point buffer is bound four times, one point further each time, so
// an instance sees the points before, at the start, at the end and after its piece.

struct RiverGroups {
    // xyz: the group's centre, relative to the eye (globe) or to the planet's centre (map).
    // The size is GROUPS in rivers.rs.
    centre: array<vec4<f32>, 384>,
};
@group(1) @binding(0) var<uniform> river_groups: RiverGroups;

struct RiverIn {
    // xyz: sea-level position relative to the group's centre, w: terrain height (m).
    @location(0) before: vec4<f32>,
    @location(1) start: vec4<f32>,
    @location(2) end: vec4<f32>,
    @location(3) after: vec4<f32>,
    // Size bonus in river-field texels; negative marks a guide point, which isn't drawn to.
    @location(4) start_bonus: f32,
    @location(5) end_bonus: f32,
    @location(6) group: u32,
    // Half-width in metres (fjords, rivers of close-ups; else 0). Negative: it fades out towards there. Colour, sRGB, with alpha 1 for
    // water that has a colour of its own (fjords); about 0.4 for what a river of a close-up looks like
    // in a photo, 0.24 for the sand beside it.
    @location(7) start_half_m: f32,
    @location(8) end_half_m: f32,
    @location(9) colour: vec4<f32>,
    // For rivers of close-ups: metres per pixel from which on they show. 0: a river of the planet.
    @location(10) seen_m: f32,
};

struct RiverOut {
    @builtin(position) clip: vec4<f32>,
    // Pixels from the centre line, and the line's half-width there. Linear on the screen, not
    // in perspective: they are screen distances.
    @location(0) @interpolate(linear) across_px: f32,
    @location(1) @interpolate(linear) half_px: f32,
    @location(2) fade: f32,
    // Globe: position relative to the eye. Map: (lon, lat, 0).
    @location(3) at: vec3<f32>,
    // Map: which way north is on the screen (x right, y up).
    @location(4) up: vec3<f32>,
    @location(5) height_m: f32,
    // Linear colour of the water; negative for rivers that take the layer's river tint.
    @location(6) @interpolate(flat) colour: vec3<f32>,
    @location(7) @interpolate(flat) seen_m: f32,
};

// On a photo a river is as clear as it is wide: `half_px` is its real half-width. The line itself is
// never thinner than a pixel, so creeks are fainter instead. Trees along them show a little, too.
// Below 0: it has faded out in the sea.
fn as_seen(half_px: f32, seen_m: f32) -> f32 {
    return select(1.0, select(clamp(0.08 + pow(max(2.0 * half_px, 0.0), 0.75), 0.0, 1.0), 0.0, half_px < 0.0), as_photo() && seen_m > 0.0);
}

fn viewport_px() -> vec2<f32> {
    return vec2<f32>(g.river.w, g.river.w / g.map.w);
}

// Half-width in pixels where one screen pixel covers `tpp` river-field texels: the field's
// own width while a texel is smaller than a pixel, then constant.
fn river_half_px(bonus: f32, tpp: f32) -> f32 {
    return 0.6 + max(bonus, 0.0) / max(tpp, 1.0);
}

// The planet's rivers fade with the zoom, against their distance field; a close-up's each by its
// size.
fn river_strength(seen_m: f32, m_per_px: f32) -> f32 {
    return select(g.river_lod.y, 1.0 - smoothstep(0.6, 1.0, m_per_px / max(seen_m, 1.0)), seen_m > 0.0);
}

// A river of a close-up that is too small to show at either end: it costs nothing then.
fn too_small(seen_m: f32, m_per_px: vec2<f32>) -> bool {
    return seen_m > 0.0 && min(m_per_px.x, m_per_px.y) >= seen_m;
}

// A river's own place is the planet or a close-up, never both.
fn river_place(p: Inside, seen_m: f32, is_wide: bool) -> f32 {
    return select(select(1.0 - p.weight, p.weight, seen_m > 0.0), 1.0, is_wide);
}

// Water of a real width: at least as wide as the thinnest river, and fainter the more that adds.
fn water_half_px(half_m: f32, m_per_px: f32) -> f32 {
    return max(half_m / m_per_px, 0.6);
}

fn water_fade(half_m: f32, m_per_px: f32) -> f32 {
    return clamp(half_m / m_per_px / 0.6, 0.0, 1.0);
}

// As the texture unit decodes the layer, or the water would differ from the sea.
fn from_srgb(c: vec3<f32>) -> vec3<f32> {
    return select(pow((c + 0.055) / 1.055, vec3<f32>(2.4)), c / 12.92, c <= vec3<f32>(0.04045));
}

fn water_colour(colour: vec4<f32>) -> vec3<f32> {
    return select(vec3<f32>(-1.0), from_srgb(colour.rgb), colour.a > 0.5 || (colour.a > 0.2 && as_photo()));
}

// Is it for `LayerLook::Drawn`? Then water has the colours of that map, and no light on it.
fn is_by_hand() -> bool {
    return g.clouds.z > 0.5;
}

fn ink_of(is_wide: bool, grid: f32) -> vec3<f32> {
    return mix(select(g.river.xyz, by_hand.sea.rgb, is_wide), by_hand.grid.rgb, min(1.6 * grid, 1.0));
}

// Sand bars are only in photos.
fn no_sand_here(colour: vec4<f32>) -> bool {
    return colour.a > 0.2 && colour.a < 0.3 && !as_photo();
}

// The offset (px) from joint `b` to the ribbon's corner, between the pieces a–b and b–c. Both
// pieces at a joint call this with the same points, so they share their corners: no gaps, and
// no overlap that would blend twice.
fn river_corner(a: vec2<f32>, b: vec2<f32>, c: vec2<f32>, reach_px: f32) -> vec2<f32> {
    var d_in = b - a;
    var d_out = c - b;
    let l_in = length(d_in);
    let l_out = length(d_out);
    d_in = select(vec2<f32>(1.0, 0.0), d_in / max(l_in, 1e-6), l_in > 1e-3);
    d_out = select(d_in, d_out / max(l_out, 1e-6), l_out > 1e-3);
    if (l_in <= 1e-3) {
        d_in = d_out;
    }
    let sum = d_in + d_out;
    let l = length(sum);
    let along = select(d_out, sum / max(l, 1e-6), l > 0.05); // a hairpin: no usable average
    let normal = vec2<f32>(-along.y, along.x);
    // Longer at a bend, so the ribbon keeps its width; limited, or sharp bends would spike.
    return normal * (reach_px / max(dot(along, d_out), 0.5));
}

// Which corner a vertex is: x = 0 start / 1 end, y = -1 / +1 side.
fn corner_of(vi: u32) -> vec2<f32> {
    return vec2<f32>(f32((vi >> 1u) & 1u), f32(vi & 1u) * 2.0 - 1.0);
}

fn nowhere() -> RiverOut {
    var o: RiverOut;
    o.clip = vec4<f32>(0.0, 0.0, 0.0, 1.0);
    return o;
}

// ---------------------------------------------------------------- globe

// A river point relative to the eye, lifted onto the displayed terrain as `vs_tile` does.
fn river_on_globe(p: vec4<f32>, group: u32) -> vec3<f32> {
    let local = river_groups.centre[group].xyz + p.xyz;
    let up = normalize(g.eye.xyz + local);
    return local + up * (p.w * g.params.w);
}

// Across a river on the ground at `b`, between its neighbours: so long that the band keeps its width of 1
// around a bend (at most twice as long).
fn on_ground(a: vec3<f32>, b: vec3<f32>, c: vec3<f32>, up: vec3<f32>) -> vec3<f32> {
    let least = vec3<f32>(1e-3, 0.0, 0.0);
    let before = normalize(cross(up, b - a + least));
    let after = normalize(cross(up, c - b + least));
    let first = length(b - a) < 0.01;
    let last = length(c - b) < 0.01;
    let one = select(before, after, first);
    let two = select(after, before, last);
    let side = normalize(one + two + 1e-4 * up);
    return side / max(dot(side, one), 0.5);
}

// How far lines are pulled towards the eye, in pixels' worth of distance, so the terrain mesh
// (which is a few pixels off the finest surface at most) doesn't cover them.
const RIVER_PULL_PX: f32 = 8.0;

@vertex
fn vs_river(v: RiverIn, @builtin(vertex_index) vi: u32) -> RiverOut {
    if (v.start_bonus < 0.0 || v.end_bonus < 0.0) {
        return nowhere(); // the step from one line to the next
    }
    let p = array<vec3<f32>, 4>(
        river_on_globe(v.before, v.group),
        river_on_globe(v.start, v.group),
        river_on_globe(v.end, v.group),
        river_on_globe(v.after, v.group),
    );
    if (no_sand_here(v.colour) || too_small(v.seen_m, vec2<f32>(length(p[1]), length(p[2])) / g.lod.x)) {
        return nowhere();
    }
    // Scaling a position towards the eye changes its depth but not its place on the screen.
    // Wide water by half its width more: ground that rises beside it would cover its edges.
    let halves = abs(vec4<f32>(v.start_half_m, v.start_half_m, v.end_half_m, v.end_half_m));
    var clip: array<vec4<f32>, 4>;
    var px: array<vec2<f32>, 4>;
    let half_view = 0.5 * viewport_px();
    for (var k = 0; k < 4; k++) {
        let pull = max(1.0 - RIVER_PULL_PX / g.lod.x - halves[k] / max(length(p[k]), 1.0), 0.5);
        clip[k] = g.view_proj * vec4<f32>(p[k] * pull, 1.0);
        px[k] = clip[k].xy / max(clip[k].w, 1.0) * half_view;
    }
    // Behind the eye (w is the distance in front of it, metres).
    if (clip[1].w < 1.0 || clip[2].w < 1.0) {
        return nowhere();
    }
    if (clip[0].w < 1.0) { px[0] = px[1]; }
    if (clip[3].w < 1.0) { px[3] = px[2]; }

    let which = corner_of(vi);
    let at_end = which.x > 0.5;
    let k = select(1, 2, at_end);
    let dist = max(length(p[k]), 1.0);
    let up = normalize(g.eye.xyz + p[k]);
    let tpp = dist / g.lod.x / g.river_lod.z;
    let signed_half_m = select(v.start_half_m, v.end_half_m, at_end);
    let half_m = abs(signed_half_m);
    let is_wide = v.colour.a > 0.5;
    var half_px = select(max(river_half_px(select(v.start_bonus, v.end_bonus, at_end), tpp), half_m / (dist / g.lod.x)), water_half_px(half_m, dist / g.lod.x), is_wide);
    var corner = clip[k];
    // Wide water lies flat: seen at a slant it is narrower, and its banks are where the ground's are.
    let lies = smoothstep(2.0, 5.0, half_m / (dist / g.lod.x));
    let bank = on_ground(p[k - 1], p[k], p[k + 1], up);
    let bank_clip = g.view_proj * vec4<f32>(p[k] + bank * half_m, 1.0);
    if (lies > 0.0 && bank_clip.w > 1.0) {
        let along = normalize(px[2] - px[1] + vec2<f32>(1e-4, 0.0));
        let out = bank_clip.xy / bank_clip.w * half_view - px[k];
        let flat_px = max(abs(out.x * along.y - out.y * along.x), 0.3);
        half_px = mix(half_px, flat_px, lies);
        // To the side that `river_corner` calls the same.
        let same = sign(dot(out, river_corner(px[k - 1], px[k], px[k + 1], 1.0)));
        let at = p[k] + bank * (half_m * (half_px + 1.0) / flat_px * which.y * same);
        let pull = max(1.0 - RIVER_PULL_PX / g.lod.x - half_m / max(length(at), 1.0), 0.5);
        let there = g.view_proj * vec4<f32>(at * pull, 1.0);
        if (there.w > 1.0) {
            corner = there;
        }
    }
    // One extra pixel for the soft edge.
    let reach = half_px + 1.0;
    if (all(corner == clip[k])) {
        let off = river_corner(px[k - 1], px[k], px[k + 1], reach) * which.y;
        corner.x += off.x / half_view.x * clip[k].w;
        corner.y += off.y / half_view.y * clip[k].w;
    }
    // Seen at a slant (towards the limb) rivers crowd together: thin them out, as the field
    // does when zoomed out.
    let slant = max(dot(up, -p[k] / dist), 0.1);

    var o: RiverOut;
    o.clip = corner;
    o.across_px = reach * which.y;
    o.half_px = half_px;
    o.fade = select(clamp(1.5 * slant / tpp, 0.35, 1.0) * river_strength(v.seen_m, dist / g.lod.x) * as_seen(signed_half_m / (dist / g.lod.x), v.seen_m), water_fade(signed_half_m, dist / g.lod.x), is_wide);
    o.seen_m = v.seen_m;
    o.colour = water_colour(v.colour);
    o.at = p[k];
    o.up = up;
    o.height_m = select(v.start.w, v.end.w, at_end);
    return o;
}

// Position (0..1 each) and index of the cube face `d` points at (rg_geo::CubeFace::from_dir).
fn cube_face(d: vec3<f32>) -> vec3<f32> {
    let a = abs(d);
    var uv: vec2<f32>;
    var face: f32;
    if (a.x >= a.y && a.x >= a.z) {
        face = select(1.0, 0.0, d.x > 0.0);
        uv = vec2<f32>(select(-d.y, d.y, d.x > 0.0), d.z) / a.x;
    } else if (a.y >= a.z) {
        face = select(3.0, 2.0, d.y > 0.0);
        uv = vec2<f32>(select(d.x, -d.x, d.y > 0.0), d.z) / a.y;
    } else {
        face = select(5.0, 4.0, d.z > 0.0);
        uv = vec2<f32>(d.y, select(d.x, -d.x, d.z > 0.0)) / a.z;
    }
    return vec3<f32>(atan(uv) * (2.0 / PI) + 0.5, face);
}

fn river_cover(i: RiverOut) -> f32 {
    return clamp(i.half_px + 0.5 - abs(i.across_px), 0.0, 1.0) * i.fade;
}

@fragment
fn fs_river(i: RiverOut) -> @location(0) vec4<f32> {
    // Lit exactly like the ground it lies on.
    let up = normalize(i.up);
    let lon = atan2(up.y, up.x);
    let lat = latitude(up);
    let grid = graticule(lon, lat);
    let on_face = cube_face(up);
    // Wide water is lit as the sea is: flat.
    let is_wide = i.colour.x >= 0.0 && i.seen_m == 0.0;
    let p = place_on_globe(up, pixel_m(up));
    if (is_by_hand()) {
        return vec4<f32>(ink_of(is_wide, grid), river_cover(i) * river_place(p, i.seen_m, is_wide));
    }
    var ground = ground_at(up, on_face.xy, u32(on_face.z + 0.5), 1.0, p);
    ground.water = is_wide;
    // Among the real slopes of a close-up a river is flat, or it would flicker from bank to bank.
    ground.normal = select(ground.normal, up, i.seen_m > 0.0);
    let lit = shade_ground(select(river_colour(), i.colour, i.colour.x >= 0.0), up, ground, i.at, grid);
    return vec4<f32>(lit, river_cover(i) * river_place(p, i.seen_m, is_wide));
}

// ---------------------------------------------------------------- map

fn wrap_pi(a: f32) -> f32 {
    return a - 2.0 * PI * round(a / (2.0 * PI));
}

fn river_lonlat(p: vec4<f32>, group: u32) -> vec2<f32> {
    let d = normalize(river_groups.centre[group].xyz + p.xyz);
    return vec2<f32>(atan2(d.y, d.x), latitude(d));
}

// Vertices 0–3, 4–7 and 8–11 are the same ribbon one world-width further west, in place, and
// one further east: the view can wrap past ±180°.
@vertex
fn vs_river_map(v: RiverIn, @builtin(vertex_index) vi: u32) -> RiverOut {
    if (v.start_bonus < 0.0 || v.end_bonus < 0.0) {
        return nowhere();
    }
    if (no_sand_here(v.colour) || too_small(v.seen_m, vec2<f32>(g.river_lod.w * g.river_lod.z))) {
        return nowhere();
    }
    var ll = array<vec2<f32>, 4>(
        river_lonlat(v.before, v.group),
        river_lonlat(v.start, v.group),
        river_lonlat(v.end, v.group),
        river_lonlat(v.after, v.group),
    );
    let copy = f32(vi / 4u) - 1.0;
    let half_view = 0.5 * viewport_px();
    let half_span = 0.5 * vec2<f32>(g.map.z, g.map.z / g.map.w);
    let lon0 = g.map.x + wrap_pi(ll[1].x - g.map.x) + copy * 2.0 * PI;
    let base = ll[1].x;
    var px: array<vec2<f32>, 4>;
    for (var k = 0; k < 4; k++) {
        // Unwrapped next to the start point, so a piece across ±180° stays short.
        ll[k].x = lon0 + wrap_pi(ll[k].x - base);
        px[k] = (ll[k] - g.map.xy) / half_span * half_view;
    }
    let which = corner_of(vi);
    let at_end = which.x > 0.5;
    let k = select(1, 2, at_end);
    let tpp = g.river_lod.w;
    let signed_half_m = select(v.start_half_m, v.end_half_m, at_end);
    let half_m = abs(signed_half_m);
    let is_wide = v.colour.a > 0.5;
    let m_per_px = tpp * g.river_lod.z;
    let half_px = select(max(river_half_px(select(v.start_bonus, v.end_bonus, at_end), tpp), half_m / m_per_px), water_half_px(half_m, m_per_px), is_wide);
    let reach = half_px + 1.0;
    // The map stretches east-west away from the equator. Real widths stretch with it.
    let shrink = vec2<f32>(select(1.0, max(cos(ll[k].y), 0.05), is_wide), 1.0);
    let off = river_corner(px[k - 1] * shrink, px[k] * shrink, px[k + 1] * shrink, reach) * which.y / shrink;

    var o: RiverOut;
    o.clip = vec4<f32>((px[k] + off) / half_view, 0.0, 1.0);
    o.across_px = reach * which.y;
    o.half_px = half_px;
    o.fade = select(clamp(1.5 / tpp, 0.35, 1.0) * river_strength(v.seen_m, m_per_px) * as_seen(signed_half_m / m_per_px, v.seen_m), water_fade(signed_half_m, m_per_px), is_wide);
    o.seen_m = v.seen_m;
    o.colour = water_colour(v.colour);
    o.at = vec3<f32>(ll[k], 0.0);
    o.up = vec3<f32>(0.0, 1.0, 0.0);
    o.height_m = select(v.start.w, v.end.w, at_end);
    return o;
}

@fragment
fn fs_river_map(i: RiverOut) -> @location(0) vec4<f32> {
    let grid = graticule(i.at.x, i.at.y);
    let is_wide = i.colour.x >= 0.0 && i.seen_m == 0.0;
    north = normalize(i.up.xy); // a river is lit as the ground beside it
    let p = place_on_map(i.at.x, i.at.y, map_pixel_m());
    if (is_by_hand()) {
        return vec4<f32>(ink_of(is_wide, grid), river_cover(i) * river_place(p, i.seen_m, is_wide));
    }
    let shade = select(map_hillshade(lonlat_to_uv(i.at.x, i.at.y), i.at.y, p), 1.0, i.seen_m > 0.0);
    var water = select(river_colour() * shade, i.colour, i.colour.x >= 0.0);
    if (as_photo()) {
        water = developed(water * select(1.0, DARK_WATER, is_wide));
    }
    let c = water;
    return vec4<f32>(mix(c, vec3<f32>(1.0), grid), river_cover(i) * river_place(p, i.seen_m, is_wide));
}

// ---------------------------------------------------------------- maps in other projections

// The same four points of a line, which the CPU has put on the map and cut at its edges.
struct FlatRiverIn {
    // Pixels from the middle of the view, y up.
    @location(0) before: vec2<f32>,
    @location(1) start: vec2<f32>,
    @location(2) end: vec2<f32>,
    @location(3) after: vec2<f32>,
    @location(4) start_bonus: f32,
    @location(5) end_bonus: f32,
    // Half-widths as in RiverIn, but in pixels.
    @location(6) start_half: f32,
    @location(7) end_half: f32,
    // Longitude and latitude.
    @location(8) start_place: vec2<f32>,
    @location(9) end_place: vec2<f32>,
    @location(10) colour: vec4<f32>,
    @location(11) seen_m: f32,
    // Which way north is on the screen, y up.
    @location(12) north: vec2<f32>,
};

@vertex
fn vs_river_flat(v: FlatRiverIn, @builtin(vertex_index) vi: u32) -> RiverOut {
    if (v.start_bonus < 0.0 || v.end_bonus < 0.0 || no_sand_here(v.colour)) {
        return nowhere();
    }
    let px = array<vec2<f32>, 4>(v.before, v.start, v.end, v.after);
    let which = corner_of(vi);
    let at_end = which.x > 0.5;
    let k = select(1, 2, at_end);
    let tpp = g.river_lod.w;
    let own = select(v.start_half, v.end_half, at_end);
    let is_wide = v.colour.a > 0.5;
    let half_px = select(max(river_half_px(select(v.start_bonus, v.end_bonus, at_end), tpp), abs(own)), water_half_px(abs(own), 1.0), is_wide);
    let reach = half_px + 1.0;
    let off = river_corner(px[k - 1], px[k], px[k + 1], reach) * which.y;

    var o: RiverOut;
    o.clip = vec4<f32>((px[k] + off) / (0.5 * viewport_px()), 0.0, 1.0);
    o.across_px = reach * which.y;
    o.half_px = half_px;
    o.fade = select(clamp(1.5 / tpp, 0.35, 1.0) * river_strength(v.seen_m, tpp * g.river_lod.z) * as_seen(own, v.seen_m), water_fade(own, 1.0), is_wide);
    o.seen_m = v.seen_m;
    o.colour = water_colour(v.colour);
    // Unwrapped next to the start point, for a piece across 180 degrees.
    let lon = v.start_place.x + select(0.0, wrap_pi(v.end_place.x - v.start_place.x), at_end);
    o.at = vec3<f32>(lon, select(v.start_place.y, v.end_place.y, at_end), 0.0);
    o.up = vec3<f32>(v.north, 0.0);
    return o;
}
