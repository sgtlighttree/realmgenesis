//! Colour ramps. Colours are sRGB bytes.

pub type Rgb = [u8; 3];

/// Piecewise-linear ramp over (value, colour) stops, sorted by value.
pub fn ramp(stops: &[(f32, Rgb)], v: f32) -> Rgb {
    if v <= stops[0].0 {
        return stops[0].1;
    }
    for w in stops.windows(2) {
        let (a, ca) = w[0];
        let (b, cb) = w[1];
        if v <= b {
            let t = (v - a) / (b - a);
            return mix(ca, cb, t);
        }
    }
    stops[stops.len() - 1].1
}

pub fn mix(a: Rgb, b: Rgb, t: f32) -> Rgb {
    let t = t.clamp(0.0, 1.0);
    [
        (a[0] as f32 + (b[0] as f32 - a[0] as f32) * t).round() as u8,
        (a[1] as f32 + (b[1] as f32 - a[1] as f32) * t).round() as u8,
        (a[2] as f32 + (b[2] as f32 - a[2] as f32) * t).round() as u8,
    ]
}

/// Elevation (hypsometric tints, cartographic convention).
pub fn elevation(h: f32) -> Rgb {
    const STOPS: &[(f32, Rgb)] = &[
        (-9000.0, [8, 20, 52]),
        (-5000.0, [18, 46, 96]),
        (-3000.0, [30, 74, 132]),
        (-1000.0, [52, 112, 170]),
        (-150.0, [96, 158, 204]),
        (-1.0, [150, 196, 226]),
        (0.0, [92, 140, 84]),
        (300.0, [138, 170, 100]),
        (800.0, [200, 196, 128]),
        (1600.0, [190, 150, 98]),
        (2800.0, [150, 108, 80]),
        (4200.0, [170, 160, 156]),
        (5500.0, [245, 245, 250]),
    ];
    ramp(STOPS, h)
}

/// Hue that runs from red to violet over 200 m of height and then starts again.
pub fn height_band(h: f32) -> Rgb {
    const STOPS: &[(f32, Rgb)] = &[
        (0.0, [255, 25, 25]),
        (40.0, [255, 255, 25]),
        (80.0, [25, 255, 25]),
        (120.0, [25, 255, 255]),
        (160.0, [25, 25, 255]),
        (200.0, [230, 25, 255]),
    ];
    // 200 itself stays at the end of the scale, for the legend.
    ramp(STOPS, if h == 200.0 { h } else { h.rem_euclid(200.0) })
}

/// Temperature, °C: diverging blue–white–red.
pub fn temperature(t: f32) -> Rgb {
    const STOPS: &[(f32, Rgb)] = &[
        (-45.0, [40, 20, 90]),
        (-25.0, [52, 84, 180]),
        (-10.0, [110, 166, 222]),
        (0.0, [232, 240, 246]),
        (10.0, [250, 222, 140]),
        (20.0, [240, 150, 70]),
        (30.0, [200, 60, 44]),
        (40.0, [110, 16, 30]),
    ];
    ramp(STOPS, t)
}

// The scales below get darker (or lighter) all the way and by about the same with each stop, so
// that more is more for every eye, in grey print too; `scales_are_even` checks it. A legend shows
// their stops.

/// Rain and snow of a year, mm: sand, green, dark blue.
pub const RAIN_YEAR: [(f32, Rgb); 7] = [
    (0.0, [254, 243, 217]),
    (100.0, [212, 213, 155]),
    (250.0, [125, 191, 143]),
    (500.0, [21, 160, 164]),
    (1000.0, [0, 122, 169]),
    (2000.0, [0, 83, 147]),
    (4000.0, [15, 47, 109]),
];

/// Of a month: the same colours for a tenth.
pub const RAIN_MONTH: [(f32, Rgb); 7] = [
    (0.0, RAIN_YEAR[0].1),
    (10.0, RAIN_YEAR[1].1),
    (25.0, RAIN_YEAR[2].1),
    (50.0, RAIN_YEAR[3].1),
    (100.0, RAIN_YEAR[4].1),
    (200.0, RAIN_YEAR[5].1),
    (400.0, RAIN_YEAR[6].1),
];

/// Wind, m/s.
pub const WIND: [(f32, Rgb); 6] = [
    (0.0, [243, 241, 231]),
    (2.0, [185, 220, 207]),
    (4.0, [126, 193, 195]),
    (6.0, [70, 162, 181]),
    (8.0, [5, 129, 165]),
    (12.0, [0, 94, 147]),
];

/// Speed of the sea's currents, m/s: the climate model's, the mean of the upper 500 m, so slower
/// than at the surface. Pale, because warm and cold lines go on top.
pub const CURRENT: [(f32, Rgb); 5] = [
    (0.0, [233, 242, 247]),
    (0.005, [203, 224, 234]),
    (0.01, [170, 203, 220]),
    (0.02, [140, 183, 204]),
    (0.04, [111, 162, 190]),
];

/// Days of the year on which things grow.
pub const GROWING: [(f32, Rgb); 7] = [
    (0.0, [253, 239, 210]),
    (60.0, [226, 209, 149]),
    (120.0, [181, 184, 104]),
    (180.0, [129, 160, 78]),
    (240.0, [83, 134, 64]),
    (300.0, [48, 106, 52]),
    (365.0, [28, 78, 39]),
];

/// What plants grow in a year, tonnes on a hectare. 30 is the most that the formula gives.
pub const PLANTS: [(f32, Rgb); 7] = [
    (0.0, GROWING[0].1),
    (3.0, GROWING[1].1),
    (6.0, GROWING[2].1),
    (10.0, GROWING[3].1),
    (15.0, GROWING[4].1),
    (20.0, GROWING[5].1),
    (25.0, GROWING[6].1),
];

/// People that a square kilometre can feed. Medieval farmers reach 60 at the best, early industry 190.
pub const FOOD: [(f32, Rgb); 7] = [
    (0.0, [252, 243, 226]),
    (1.0, [243, 212, 178]),
    (3.0, [232, 176, 140]),
    (10.0, [212, 134, 116]),
    (25.0, [177, 92, 104]),
    (60.0, [130, 58, 92]),
    (150.0, [80, 30, 74]),
];

/// Rain against what could evaporate (`rg_climate::derived::aridity`). Its stops are the limits
/// between the classes of the World Atlas of Desertification.
pub const DRYNESS: [(f32, Rgb); 6] = [
    (0.05, [96, 40, 22]),
    (0.2, [145, 67, 23]),
    (0.5, [181, 105, 40]),
    (0.65, [208, 145, 74]),
    (1.0, [227, 190, 133]),
    (2.0, [242, 242, 226]),
];

/// Snow on the ground at the end of a month, mm of water.
pub const SNOW: [(f32, Rgb); 6] = [
    (0.0, [107, 105, 85]),
    (10.0, [136, 135, 121]),
    (50.0, [164, 163, 154]),
    (100.0, [188, 194, 194]),
    (200.0, [219, 224, 229]),
    (400.0, [251, 252, 254]),
];

/// Months of the year with snow on the ground.
pub const SNOW_MONTHS: [(f32, Rgb); 6] = [(0.0, SNOW[0].1), (2.0, SNOW[1].1), (4.0, SNOW[2].1), (6.0, SNOW[3].1), (9.0, SNOW[4].1), (12.0, SNOW[5].1)];

/// Share of the sea under ice.
pub const SEA_ICE: [(f32, Rgb); 5] = [(0.0, [50, 94, 123]), (0.15, [83, 124, 150]), (0.5, [143, 170, 188]), (0.8, [193, 208, 218]), (1.0, [243, 247, 250])];

/// Ocean colour for the satellite layer by depth (m, negative).
pub fn sat_ocean(h: f32) -> Rgb {
    const STOPS: &[(f32, Rgb)] = &[
        (-7000.0, [10, 26, 62]),
        (-4000.0, [16, 40, 84]),
        (-1500.0, [22, 60, 108]),
        (-200.0, [32, 96, 136]),
        (-40.0, [52, 136, 156]),
        (0.0, [78, 160, 166]),
    ];
    ramp(STOPS, h)
}

/// The sea on layers whose colours go on over it: paler, or nobody finds the coast.
pub fn at_sea(c: Rgb) -> Rgb {
    mix(c, [255, 255, 255], 0.45)
}

/// Plate colours: well-separated muted hues from an id.
pub fn plate(id: u16) -> Rgb {
    let h = (id as f32 * 0.618_034).fract();
    hsv(h, 0.45, 0.78)
}

pub fn hsv(h: f32, s: f32, v: f32) -> Rgb {
    let i = (h * 6.0).floor();
    let f = h * 6.0 - i;
    let (p, q, t) = (v * (1.0 - s), v * (1.0 - f * s), v * (1.0 - (1.0 - f) * s));
    let (r, g, b) = match i as i32 % 6 {
        0 => (v, t, p),
        1 => (q, v, p),
        2 => (p, v, t),
        3 => (p, q, v),
        4 => (t, p, v),
        _ => (v, p, q),
    };
    [(r * 255.0) as u8, (g * 255.0) as u8, (b * 255.0) as u8]
}

#[cfg(test)]
mod tests {
    use super::*;
    use rg_geo::DetMath;

    /// How light a colour looks, 0 to 100 (CIE L*).
    fn lightness(c: Rgb) -> f32 {
        let [r, g, b] = c.map(|v| {
            let v = v as f32 / 255.0;
            if v <= 0.04045 { v / 12.92 } else { ((v + 0.055) / 1.055).powf_det(2.4) }
        });
        let y = 0.2126 * r + 0.7152 * g + 0.0722 * b;
        if y > 0.008856 { 116.0 * y.powf_det(1.0 / 3.0) - 16.0 } else { 903.3 * y }
    }

    #[test]
    fn scales_are_even() {
        let scales: [(&str, &[(f32, Rgb)]); 10] = [
            ("rain", &RAIN_YEAR),
            ("rain of a month", &RAIN_MONTH),
            ("wind", &WIND),
            ("currents", &CURRENT),
            ("growing", &GROWING),
            ("food", &FOOD),
            ("dryness", &DRYNESS),
            ("snow", &SNOW),
            ("snow months", &SNOW_MONTHS),
            ("ice", &SEA_ICE),
        ];
        for (name, stops) in scales {
            let light: Vec<f32> = stops.iter().map(|s| lightness(s.1)).collect();
            let steps: Vec<f32> = light.windows(2).map(|w| w[1] - w[0]).collect();
            assert!(steps.iter().all(|s| s.signum() == steps[0].signum()), "{name} turns round: {light:?}");
            let (least, most) = steps.iter().fold((f32::MAX, 0.0f32), |(a, b), s| (a.min(s.abs()), b.max(s.abs())));
            assert!(least > 6.0 && most < 2.0 * least, "{name} is uneven: {light:?}");
        }
        // Temperature is lightest at the freezing point and darker both ways.
        let light = |t: i32| lightness(temperature(t as f32));
        assert!((-44..=0).all(|t| light(t) > light(t - 1)) && (1..=40).all(|t| light(t) < light(t - 1)));
    }
}
