//! Generic multi-limb binary floating point `Mp<N>` (`N` 64-bit limbs, `N <= 8`).
//!
//! Used by the special functions (Bessel, `lgamma`) with a Ziv strategy: evaluate
//! with `N = 3` (192 bits) and an error bound; if the result is too close to a
//! zero of the function for that bound, re-evaluate with `N = 8` (512 bits).
//! Pure integer arithmetic (no floating-point hardware, so no IEEE flags).

use super::ExtFloat;
use super::data::{LN2_MP, Limbs, PI_MP, TWO_OVER_PI_EXT};
use core::cmp::Ordering;

/// Largest supported limb count (size of the constant tables).
pub(crate) const MAXL: usize = 8;

/// `(-1)^sign * (m / 2^(64N - 1)) * 2^exp` with `m[0]` the most significant limb;
/// nonzero values are normalized (`m[0] >> 63 == 1`), zero has `m[0] == 0`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Mp<const N: usize> {
    pub sign: bool,
    pub exp: i32,
    pub m: [u64; N],
}

impl<const N: usize> Mp<N> {
    pub const ZERO: Self = Self {
        sign: false,
        exp: 0,
        m: [0; N],
    };

    /// Precision in bits.
    pub const BITS: i32 = 64 * N as i32;

    #[inline]
    pub fn one() -> Self {
        let mut m = [0u64; N];
        m[0] = 1 << 63;
        Self {
            sign: false,
            exp: 0,
            m,
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.m[0] == 0
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::ZERO;
        }
        let lz = v.leading_zeros();
        let mut m = [0u64; N];
        m[0] = v << lz;
        Self {
            sign: false,
            exp: 63 - lz as i32,
            m,
        }
    }

    pub fn from_i64(v: i64) -> Self {
        let mut r = Self::from_u64(v.unsigned_abs());
        r.sign = v < 0;
        r
    }

    /// Exact widening of an `ExtFloat` (`N >= 3`).
    pub fn from_ext(e: ExtFloat) -> Self {
        debug_assert!(N >= 3);
        if e.is_zero() {
            return Self::ZERO;
        }
        let mut m = [0u64; N];
        m[0] = (e.hi >> 64) as u64;
        m[1] = e.hi as u64;
        m[2] = e.lo;
        Self {
            sign: e.sign,
            exp: e.exp,
            m,
        }
    }

    /// Round to nearest 192-bit `ExtFloat`.
    pub fn to_ext(self) -> ExtFloat {
        if self.is_zero() {
            return ExtFloat::ZERO;
        }
        let r = Mp::<3>::from_buf(self.sign, self.exp, &self.m);
        ExtFloat {
            sign: r.sign,
            exp: r.exp,
            hi: ((r.m[0] as u128) << 64) | r.m[1] as u128,
            lo: r.m[2],
        }
    }

    /// Truncation of a 512-bit constant to `N` limbs.
    pub fn from_limbs(c: &Limbs) -> Self {
        let mut m = [0u64; N];
        m.copy_from_slice(&c.m[..N]);
        Self {
            sign: c.sign,
            exp: c.exp,
            m,
        }
    }

    #[inline]
    pub fn neg(mut self) -> Self {
        self.sign = !self.sign;
        self
    }

    #[inline]
    pub fn abs(mut self) -> Self {
        self.sign = false;
        self
    }

    #[inline]
    pub fn ldexp(mut self, k: i32) -> Self {
        if !self.is_zero() {
            self.exp += k;
        }
        self
    }

    pub fn cmp_abs(&self, other: &Self) -> Ordering {
        match (self.is_zero(), other.is_zero()) {
            (true, true) => Ordering::Equal,
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            _ => self.exp.cmp(&other.exp).then_with(|| self.m.cmp(&other.m)),
        }
    }

    /// Normalize a big-endian limb buffer whose bit 63 of `buf[0]` has weight
    /// `2^exp`, rounding to nearest (ties away) at `N` limbs.
    fn from_buf(sign: bool, exp: i32, buf: &[u64]) -> Self {
        let Some(i) = buf.iter().position(|&w| w != 0) else {
            return Self::ZERO;
        };
        let lz = buf[i].leading_zeros();
        let get = |j: usize| -> u64 {
            let a = buf.get(j).copied().unwrap_or(0);
            if lz == 0 {
                a
            } else {
                (a << lz) | (buf.get(j + 1).copied().unwrap_or(0) >> (64 - lz))
            }
        };
        let mut m = [0u64; N];
        for (k, slot) in m.iter_mut().enumerate() {
            *slot = get(i + k);
        }
        let mut e = exp - (64 * i as i32 + lz as i32);
        if get(i + N) >> 63 != 0 {
            let mut carry = true;
            for slot in m.iter_mut().rev() {
                let (v, c) = slot.overflowing_add(1);
                *slot = v;
                if !c {
                    carry = false;
                    break;
                }
            }
            if carry {
                m[0] = 1 << 63;
                e += 1;
            }
        }
        Self { sign, exp: e, m }
    }

    pub fn add(self, rhs: Self) -> Self {
        if self.is_zero() {
            return rhs;
        }
        if rhs.is_zero() {
            return self;
        }
        let (a, b) = if self.cmp_abs(&rhs) != Ordering::Less {
            (self, rhs)
        } else {
            (rhs, self)
        };
        let d = (a.exp as i64 - b.exp as i64) as u64;
        if d > 64 * N as u64 + 2 {
            return a;
        }
        // buf = [0, a.m..., 0] (N + 2 limbs); b is read shifted right by d on the fly.
        let len = N + 2;
        let mut buf = [0u64; MAXL + 2];
        buf[1..=N].copy_from_slice(&a.m);
        let q = (d / 64) as usize;
        let r = (d % 64) as u32;
        // source limbs of b's buffer [0, b.m..., 0]: index t maps to b.m[t - 1].
        let src = |t: isize| -> u64 {
            if t >= 1 && (t as usize) <= N {
                b.m[t as usize - 1]
            } else {
                0
            }
        };
        let b_at = |j: usize| -> u64 {
            let t = j as isize - q as isize;
            if r == 0 {
                src(t)
            } else {
                (src(t) >> r) | (src(t - 1) << (64 - r))
            }
        };
        if a.sign == b.sign {
            let mut carry = 0u64;
            for j in (0..len).rev() {
                let (s1, c1) = buf[j].overflowing_add(b_at(j));
                let (s2, c2) = s1.overflowing_add(carry);
                buf[j] = s2;
                carry = u64::from(c1 || c2);
            }
        } else {
            let mut borrow = 0u64;
            for j in (0..len).rev() {
                let (s1, b1) = buf[j].overflowing_sub(b_at(j));
                let (s2, b2) = s1.overflowing_sub(borrow);
                buf[j] = s2;
                borrow = u64::from(b1 || b2);
            }
        }
        Self::from_buf(a.sign, a.exp + 64, &buf[..len])
    }

    #[inline]
    pub fn sub(self, rhs: Self) -> Self {
        self.add(rhs.neg())
    }

    pub fn mul(self, rhs: Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::ZERO;
        }
        let mut p = [0u64; 2 * MAXL];
        for i in (0..N).rev() {
            let ai = self.m[i] as u128;
            let mut carry = 0u128;
            for j in (0..N).rev() {
                let t = ai * (rhs.m[j] as u128) + p[i + j + 1] as u128 + carry;
                p[i + j + 1] = t as u64;
                carry = t >> 64;
            }
            p[i] = carry as u64;
        }
        Self::from_buf(self.sign ^ rhs.sign, self.exp + rhs.exp + 1, &p[..2 * N])
    }

    /// Product with an integer: one pass over the limbs (the same value and
    /// rounding as `self.mul(Self::from_u64(k))`).
    pub fn mul_u64(self, k: u64) -> Self {
        if self.is_zero() || k == 0 {
            return Self::ZERO;
        }
        let mut be = [0u64; MAXL + 1];
        let mut carry = 0u128;
        for i in (0..N).rev() {
            let t = u128::from(self.m[i]) * u128::from(k) + carry;
            be[i + 1] = t as u64;
            carry = t >> 64;
        }
        be[0] = carry as u64;
        Self::from_buf(self.sign, self.exp + 64, &be[..N + 1])
    }

    /// Division by a small integer (`k < 2^32`: exact long division in 32-bit digits).
    pub fn div_u64(self, k: u64) -> Self {
        debug_assert!(k != 0);
        if self.is_zero() {
            return Self::ZERO;
        }
        if k >> 32 != 0 {
            return self.div(Self::from_u64(k));
        }
        let mut out = [0u64; MAXL + 1];
        let mut rem = 0u64;
        for idx in 0..2 * (N + 1) {
            let limb = if idx / 2 < N { self.m[idx / 2] } else { 0 };
            let digit = if idx % 2 == 0 {
                limb >> 32
            } else {
                limb & 0xffff_ffff
            };
            let cur = (rem << 32) | digit;
            let q = cur / k;
            rem = cur - q * k;
            out[idx / 2] = (out[idx / 2] << 32) | q;
        }
        Self::from_buf(self.sign, self.exp, &out[..N + 1])
    }

    /// `1 / self` by integer-seeded Newton iteration.
    pub fn recip(self) -> Self {
        debug_assert!(!self.is_zero());
        let d32 = self.m[0] >> 32;
        let seed = ((1u64 << 63) / d32).min(u32::MAX as u64);
        let mut r = Self::from_u64(seed).ldexp(-32);
        let x = Self {
            sign: false,
            exp: 0,
            m: self.m,
        };
        let two = Self::from_u64(2);
        let mut bits = 30;
        while bits < Self::BITS + 8 {
            r = r.mul(two.sub(x.mul(r)));
            bits *= 2;
        }
        r.sign = self.sign;
        r.ldexp(-self.exp)
    }

    #[inline]
    pub fn div(self, rhs: Self) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        self.mul(rhs.recip())
    }

    /// Square root of a nonnegative value.
    pub fn sqrt(self) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        let odd = self.exp & 1 != 0;
        let x = Self {
            sign: false,
            exp: i32::from(odd),
            m: self.m,
        };
        let x64 = self.m[0] >> (1 - u32::from(odd));
        let s = x64.isqrt().max(1);
        let mut r = Self::from_u64(((1u64 << 63) / s).min(u32::MAX as u64)).ldexp(-32);
        let three = Self::from_u64(3);
        let mut bits = 30;
        while bits < Self::BITS + 8 {
            r = r.mul(three.sub(x.mul(r.mul(r)))).ldexp(-1);
            bits *= 2;
        }
        x.mul(r).ldexp(self.exp >> 1)
    }

    /// Nearest integer (ties away) as `i64` (`|self| < 2^62`).
    pub fn round_i64(self) -> i64 {
        if self.is_zero() || self.exp < -1 {
            return 0;
        }
        let half = Self::one().ldexp(-1);
        let s = self.abs().add(half);
        let k = (s.m[0] >> (63 - s.exp as u32)) as i64;
        if self.sign { -k } else { k }
    }

    /// Floor as `i64`, saturating for `|self| >= 2^62`.
    pub fn floor_i64_sat(self) -> i64 {
        if !self.is_zero() && self.exp >= 62 {
            return if self.sign { i64::MIN } else { i64::MAX };
        }
        self.floor_i64()
    }

    /// Floor as `i64` (`|self| < 2^62`).
    pub fn floor_i64(self) -> i64 {
        if self.is_zero() {
            return 0;
        }
        if self.exp < 0 {
            return if self.sign { -1 } else { 0 };
        }
        let sh = 63 - self.exp as u32;
        let mag = (self.m[0] >> sh) as i64;
        let frac = (sh > 0 && (self.m[0] << (64 - sh)) != 0) || self.m[1..].iter().any(|&w| w != 0);
        if self.sign {
            if frac { -mag - 1 } else { -mag }
        } else {
            mag
        }
    }
}

// ---- Elementary functions at `N` limbs ----

pub(crate) fn pi<const N: usize>() -> Mp<N> {
    Mp::from_limbs(&PI_MP)
}

pub(crate) fn ln2<const N: usize>() -> Mp<N> {
    Mp::from_limbs(&LN2_MP)
}

/// `ln(x)` for `x > 0`.
pub(crate) fn ln<const N: usize>(x: Mp<N>) -> Mp<N> {
    debug_assert!(!x.sign && !x.is_zero());
    let mut e = x.exp;
    let mut m = Mp {
        sign: false,
        exp: 0,
        m: x.m,
    };
    // sqrt(2) ~= 0xb504f333f9de6484...
    if m.m[0] > 0xb504_f333_f9de_6484 {
        m.exp = -1;
        e += 1;
    }
    let one = Mp::<N>::one();
    let t = m.sub(one).div(m.add(one));
    let mut sum = t;
    if !t.is_zero() {
        let t2 = t.mul(t);
        let mut pow = t;
        let mut k = 3u64;
        loop {
            pow = pow.mul(t2);
            let term = pow.div_u64(k);
            sum = sum.add(term);
            if term.is_zero() || sum.exp - term.exp > Mp::<N>::BITS + 4 {
                break;
            }
            k += 2;
        }
    }
    let lm = sum.ldexp(1);
    if e == 0 {
        lm
    } else {
        ln2::<N>().mul(Mp::from_i64(e as i64)).add(lm)
    }
}

/// `(sin r, cos r)` for `|r| <= pi/4`.
fn sincos_reduced<const N: usize>(r: Mp<N>) -> (Mp<N>, Mp<N>) {
    if r.is_zero() {
        return (Mp::ZERO, Mp::one());
    }
    let h = 3;
    let u = r.ldexp(-h);
    let neg_u2 = u.mul(u).neg();
    let mut s_term = u;
    let mut s_sum = u;
    let mut c_term = neg_u2.ldexp(-1);
    let mut c_m1 = c_term;
    let mut k = 1u64;
    loop {
        let k2 = 2 * k;
        s_term = s_term.mul(neg_u2).div_u64(k2 * (k2 + 1));
        s_sum = s_sum.add(s_term);
        c_term = c_term.mul(neg_u2).div_u64((k2 + 1) * (k2 + 2));
        c_m1 = c_m1.add(c_term);
        if s_term.is_zero() || s_sum.exp - s_term.exp > Mp::<N>::BITS + 4 {
            break;
        }
        k += 1;
    }
    let one = Mp::<N>::one();
    let mut s = s_sum;
    let mut c = one.add(c_m1);
    for _ in 0..h {
        let s2 = s.mul(c).ldexp(1);
        let c2 = one.sub(s.mul(s).ldexp(1));
        s = s2;
        c = c2;
    }
    (s, c)
}

/// `x mod pi/2` as `(quadrant, r)`, `|r| <= pi/4`. Arguments with `|x| >= 4` must
/// carry at most 128 significant bits (exact Payne-Hanek against `2/pi`).
pub(crate) fn reduce_pio2<const N: usize>(x: Mp<N>) -> (u8, Mp<N>) {
    if x.is_zero() || x.exp < -1 {
        return (0, x);
    }
    if x.exp < 2 {
        // |x| < 4: subtract k * pi/2 at full precision. Fall through to
        // Payne-Hanek on heavy cancellation when `x` fits in 128 bits.
        let pio2 = pi::<N>().ldexp(-1);
        let k = x.div(pio2).round_i64();
        let r = x.sub(pio2.mul(Mp::from_i64(k)));
        if r.is_zero() || x.exp - r.exp < 30 || x.m[2..].iter().any(|&w| w != 0) {
            return ((k & 3) as u8, r);
        }
    }
    reduce_pio2_exact(x)
}

/// Exact Payne-Hanek reduction of a 128-bit significand (`x.m[2..] == 0`)
/// modulo `pi/2` using the 17,280-bit `TWO_OVER_PI_EXT` table.
pub(crate) fn reduce_pio2_exact<const N: usize>(x: Mp<N>) -> (u8, Mp<N>) {
    debug_assert!(x.m[2..].iter().all(|&w| w == 0));
    let pio2 = pi::<N>().ldexp(-1);
    let mant = ((x.m[0] as u128) << 64) | x.m[1] as u128;
    let w_len = N + 4;
    let bit_start = (x.exp - 130).max(0) as usize;
    let word_idx = bit_start >> 6;
    let bit_sh = (bit_start & 63) as u32;
    // Window of 2/pi bits [bit_start, bit_start + 64 w_len), big-endian words.
    let mut w = [0u64; MAXL + 4];
    for (i, slot) in w.iter_mut().take(w_len).enumerate() {
        let a = TWO_OVER_PI_EXT.get(word_idx + i).copied().unwrap_or(0);
        let b = TWO_OVER_PI_EXT.get(word_idx + i + 1).copied().unwrap_or(0);
        *slot = if bit_sh == 0 {
            a
        } else {
            (a << bit_sh) | (b >> (64 - bit_sh))
        };
    }
    // prod = mant * W, little-endian limbs (w_len + 2).
    let m_lo = mant as u64 as u128;
    let m_hi = mant >> 64;
    let mut prod = [0u64; MAXL + 6];
    for i in 0..w_len {
        let wi = w[w_len - 1 - i] as u128;
        let p0 = wi * m_lo + prod[i] as u128;
        prod[i] = p0 as u64;
        let p1 = wi * m_hi + prod[i + 1] as u128 + (p0 >> 64);
        prod[i + 1] = p1 as u64;
        let mut c = p1 >> 64;
        let mut j = i + 2;
        while c != 0 && j < w_len + 2 {
            let s = prod[j] as u128 + c;
            prod[j] = s as u64;
            c = s >> 64;
            j += 1;
        }
    }
    // Weight of prod bit 0 is 2^(exp - 127 - bit_start - 64 w_len); unit bit position:
    let unit_pos = (bit_start as i32 + 64 * w_len as i32 + 127 - x.exp) as usize;
    let total = 64 * (w_len + 2);
    let bit = |pos: usize| -> u64 {
        if pos >= total {
            0
        } else {
            (prod[pos >> 6] >> (pos & 63)) & 1
        }
    };
    // 64-bit slice whose MSB is at bit position `top`.
    let slice = |top: usize| -> u64 {
        let lo = top as isize - 63;
        if lo < 0 {
            return prod[0] << (63 - top);
        }
        let (wi, bi) = ((lo as usize) >> 6, (lo as usize) & 63);
        let a = if wi < w_len + 2 { prod[wi] } else { 0 };
        let b = if wi + 1 < w_len + 2 { prod[wi + 1] } else { 0 };
        if bi == 0 {
            a
        } else {
            (a >> bi) | (b << (64 - bi))
        }
    };
    let mut q = ((bit(unit_pos + 1) << 1) | bit(unit_pos)) as u8;
    // Extract 64 * (N + 3) fractional bits (384 for N = 3, 704 for N = 8):
    // retains full N-limb precision even after 192 bits of cancellation.
    let flen = N + 3;
    let mut frac = [0u64; MAXL + 3];
    for (k, slot) in frac.iter_mut().take(flen).enumerate() {
        *slot = slice(unit_pos - 1 - 64 * k);
    }
    let neg_f = frac[0] >> 63 != 0;
    if neg_f {
        q = (q + 1) & 3;
        let mut borrow = 0u64;
        for slot in frac.iter_mut().take(flen).rev() {
            let (v1, b1) = 0u64.overflowing_sub(*slot);
            let (v2, b2) = v1.overflowing_sub(borrow);
            *slot = v2;
            borrow = u64::from(b1 || b2);
        }
    }
    let f = Mp::<N>::from_buf(neg_f ^ x.sign, -1, &frac[..flen]);
    if x.sign {
        q = (4 - q) & 3;
    }
    (q, f.mul(pio2))
}

/// `(sin x, cos x)`.
pub(crate) fn sincos<const N: usize>(x: Mp<N>) -> (Mp<N>, Mp<N>) {
    let (q, r) = reduce_pio2(x);
    let (s, c) = sincos_reduced(r);
    match q & 3 {
        0 => (s, c),
        1 => (c, s.neg()),
        2 => (s.neg(), c.neg()),
        _ => (c.neg(), s),
    }
}
