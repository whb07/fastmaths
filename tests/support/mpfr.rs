//! MPFR references for binary64 tests. Keep the direction of MPFR's own
//! rounding so comparisons at a binary64 endpoint or midpoint remain exact.
use core::cmp::Ordering;
use rug::{Float, float::Round};

pub const PREC: u32 = 256;

pub struct Reference(Float);

impl Reference {
    pub fn unary(x: f64, op: impl FnOnce(&mut Float, Round) -> Ordering) -> Self {
        let mut value = Float::with_val(PREC, x);
        let direction = op(&mut value, Round::Nearest);
        Self::new(value, direction)
    }

    #[allow(dead_code)]
    pub fn binary(x: f64, y: f64, op: impl FnOnce(&mut Float, &Float, Round) -> Ordering) -> Self {
        let mut value = Float::with_val(PREC, x);
        let rhs = Float::with_val(PREC, y);
        let direction = op(&mut value, &rhs, Round::Nearest);
        Self::new(value, direction)
    }

    pub fn new(mut value: Float, direction: Ordering) -> Self {
        // Move into the open interval between adjacent working-precision
        // numbers on the side containing the true result. All binary64
        // midpoints and the nearby ULP test thresholds fit in PREC bits.
        // This also distinguishes saturation from an exact 0, 1 or infinity.
        if direction != Ordering::Equal {
            value.set_prec(value.prec() + 2);
            if direction == Ordering::Less {
                value.next_up();
            } else {
                value.next_down();
            }
        }
        Self(value)
    }

    pub fn rounded(&self, round: Round) -> f64 {
        self.0.to_f64_round(round)
    }

    fn ulp_exponent(&self) -> i32 {
        (self.0.get_exp().unwrap_or(-1021) - 1).max(-1022) - 52
    }

    /// Diagnostic error. Acceptance at the limit is decided before rounding
    /// the distance to f64 in within().
    pub fn error(&self, actual: f64) -> f64 {
        let nearest = self.rounded(Round::Nearest);
        if !actual.is_finite() || !nearest.is_finite() {
            return if actual == nearest || (actual.is_nan() && nearest.is_nan()) {
                0.0
            } else {
                f64::INFINITY
            };
        }
        if (self.0.is_zero() && actual != 0.0)
            || (actual == 0.0 && actual.is_sign_negative() != self.0.is_sign_negative())
        {
            return f64::INFINITY;
        }
        let diff = Float::with_val(self.0.prec(), &self.0 - actual);
        (diff.abs() >> self.ulp_exponent()).to_f64()
    }

    pub fn within(&self, actual: f64, limit: f64) -> bool {
        let error = self.error(actual);
        if error != limit {
            return error < limit;
        }
        // Around the cutoff, compare the reference directly to the cutoff
        // point. Subtracting an extremely small exact result from one
        // subnormal unit can round to that unit even in MPFR.
        let tolerance = Float::with_val(PREC, limit) << self.ulp_exponent();
        let point = Float::with_val(PREC, actual);
        let cmp = if self.0 > point {
            self.0.partial_cmp(&(point + tolerance))
        } else {
            (point - tolerance).partial_cmp(&self.0)
        };
        cmp == Some(Ordering::Less) || (limit != 1.0 && cmp == Some(Ordering::Equal))
    }
}

impl From<f64> for Reference {
    fn from(value: f64) -> Self {
        Self(Float::with_val(PREC, value))
    }
}
