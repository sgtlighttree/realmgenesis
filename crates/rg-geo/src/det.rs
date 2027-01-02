//! Mathematics that gives the same result on every computer.
//!
//! `x.sin()` in Rust calls the maths library of the system, and those differ in the last digit:
//! between macOS, Windows and Linux, and even between two versions of one. A world is thousands
//! of steps built on each other, so the last digit decides where a river turns, and the same seed
//! gave a slightly different world on another machine (ARCHITECTURE §5).
//!
//! So everything that makes a world calls `x.sin_det()` and so on: the pure Rust versions in the
//! `libm` crate. `clippy.toml` forbids the others. What needs no replacement: `+ - * /`, `sqrt`,
//! `floor`, `round`, `min` and the like, which are exact by definition everywhere.
//!
//! The app and the renderer may use the usual ones: what they work out is only shown.

pub trait DetMath: Copy {
    fn sin_det(self) -> Self;
    fn cos_det(self) -> Self;
    fn sin_cos_det(self) -> (Self, Self);
    fn tan_det(self) -> Self;
    fn asin_det(self) -> Self;
    fn acos_det(self) -> Self;
    fn atan_det(self) -> Self;
    fn atan2_det(self, x: Self) -> Self;
    fn tanh_det(self) -> Self;
    fn exp_det(self) -> Self;
    /// The natural logarithm.
    fn ln_det(self) -> Self;
    fn log2_det(self) -> Self;
    fn log10_det(self) -> Self;
    fn powf_det(self, n: Self) -> Self;
    fn powi_det(self, n: i32) -> Self;
    fn hypot_det(self, y: Self) -> Self;
}

impl DetMath for f64 {
    #[inline]
    fn sin_det(self) -> f64 {
        libm::sin(self)
    }
    #[inline]
    fn cos_det(self) -> f64 {
        libm::cos(self)
    }
    #[inline]
    fn sin_cos_det(self) -> (f64, f64) {
        libm::sincos(self)
    }
    #[inline]
    fn tan_det(self) -> f64 {
        libm::tan(self)
    }
    #[inline]
    fn asin_det(self) -> f64 {
        libm::asin(self)
    }
    #[inline]
    fn acos_det(self) -> f64 {
        libm::acos(self)
    }
    #[inline]
    fn atan_det(self) -> f64 {
        libm::atan(self)
    }
    #[inline]
    fn atan2_det(self, x: f64) -> f64 {
        libm::atan2(self, x)
    }
    #[inline]
    fn tanh_det(self) -> f64 {
        libm::tanh(self)
    }
    #[inline]
    fn exp_det(self) -> f64 {
        libm::exp(self)
    }
    #[inline]
    fn ln_det(self) -> f64 {
        libm::log(self)
    }
    #[inline]
    fn log2_det(self) -> f64 {
        libm::log2(self)
    }
    #[inline]
    fn log10_det(self) -> f64 {
        libm::log10(self)
    }
    #[inline]
    fn powf_det(self, n: f64) -> f64 {
        libm::pow(self, n)
    }
    #[inline]
    fn powi_det(self, n: i32) -> f64 {
        // By squaring. The order of the multiplications is ours, not the compiler's.
        let (mut out, mut square, mut left) = (1.0, self, n.unsigned_abs());
        while left > 0 {
            if left & 1 == 1 {
                out *= square;
            }
            square *= square;
            left >>= 1;
        }
        if n < 0 { 1.0 / out } else { out }
    }
    #[inline]
    fn hypot_det(self, y: f64) -> f64 {
        libm::hypot(self, y)
    }
}

impl DetMath for f32 {
    #[inline]
    fn sin_det(self) -> f32 {
        libm::sinf(self)
    }
    #[inline]
    fn cos_det(self) -> f32 {
        libm::cosf(self)
    }
    #[inline]
    fn sin_cos_det(self) -> (f32, f32) {
        libm::sincosf(self)
    }
    #[inline]
    fn tan_det(self) -> f32 {
        libm::tanf(self)
    }
    #[inline]
    fn asin_det(self) -> f32 {
        libm::asinf(self)
    }
    #[inline]
    fn acos_det(self) -> f32 {
        libm::acosf(self)
    }
    #[inline]
    fn atan_det(self) -> f32 {
        libm::atanf(self)
    }
    #[inline]
    fn atan2_det(self, x: f32) -> f32 {
        libm::atan2f(self, x)
    }
    #[inline]
    fn tanh_det(self) -> f32 {
        libm::tanhf(self)
    }
    #[inline]
    fn exp_det(self) -> f32 {
        libm::expf(self)
    }
    #[inline]
    fn ln_det(self) -> f32 {
        libm::logf(self)
    }
    #[inline]
    fn log2_det(self) -> f32 {
        libm::log2f(self)
    }
    #[inline]
    fn log10_det(self) -> f32 {
        libm::log10f(self)
    }
    #[inline]
    fn powf_det(self, n: f32) -> f32 {
        libm::powf(self, n)
    }
    #[inline]
    fn powi_det(self, n: i32) -> f32 {
        (self as f64).powi_det(n) as f32
    }
    #[inline]
    fn hypot_det(self, y: f32) -> f32 {
        libm::hypotf(self, y)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// To the last bit: the same on every system, or this fails there.
    #[test]
    fn the_same_everywhere() {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        let mut add = |v: u64| h = (h ^ v).wrapping_mul(0x0100_0000_01b3);
        for k in 1..2000 {
            let far = (k as f64 - 1000.0) * 1.7;
            let (s, c) = far.sin_cos_det();
            let all = [s, c, far.tan_det(), far.atan_det(), far.atan2_det(-3.0), (far * 0.1).tanh_det(), (far * 0.1).exp_det(), far.powi_det(3), far.hypot_det(2.0)];
            all.iter().for_each(|v| add(v.to_bits()));
            let far = far as f32;
            let (s, c) = far.sin_cos_det();
            let all = [s, c, far.tan_det(), far.atan_det(), far.atan2_det(-3.0), (far * 0.01).exp_det(), far.hypot_det(2.0)];
            all.iter().for_each(|v| add(v.to_bits() as u64));
            let x = k as f64 * 0.001;
            let (s, c) = x.sin_cos_det();
            let all = [x.sin_det(), x.cos_det(), s, c, x.tan_det(), (x * 0.5).asin_det(), (x * 0.5).acos_det(), x.atan_det(), x.atan2_det(0.7), x.tanh_det()];
            let more = [x.exp_det(), x.ln_det(), x.log2_det(), x.log10_det(), x.powf_det(1.37), x.powi_det(-3), x.hypot_det(0.3)];
            all.iter().chain(&more).for_each(|v| add(v.to_bits()));
            let x = x as f32;
            let all = [x.sin_det(), x.cos_det(), x.tan_det(), x.exp_det(), x.ln_det(), x.powf_det(1.37), x.tanh_det(), x.atan2_det(0.7), x.powi_det(5), (x * 0.5).asin_det(), (x * 0.5).acos_det(), x.atan_det(), x.log2_det(), x.log10_det()];
            all.iter().for_each(|v| add(v.to_bits() as u64));
        }
        assert_eq!(h, 0x137e7703e0fc9500);
    }

    #[test]
    fn whole_powers() {
        assert_eq!((3f64.powi_det(4), 2f64.powi_det(-2), 5f64.powi_det(0), 10f32.powi_det(3)), (81.0, 0.25, 1.0, 1000.0));
    }
}
