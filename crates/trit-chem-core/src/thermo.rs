//! Standard-state thermochemistry.
//!
//! Standard state: ideal gas at 1 bar, solutes at 1 mol/L, pure condensed
//! phases at unit activity. The Shomate equations follow NIST WebBook:
//!
//! ```text
//! Cp = A + B*t + C*t^2 + D*t^3 + E/t^2
//! H  - H(298.15) = A*t + B*t^2/2 + C*t^3/3 + D*t^4/4 - E/t + F - H
//! S  = A*ln(t) + B*t + C*t^2/2 + D*t^3/3 - E/(2*t^2) + G
//! t = T / 1000
//! ```
//!
//! Note the two same-named coefficients: `F` and `H` are entries 5 and 7 of
//! the eight-number block.

/// Molar gas constant, J/(mol K).
pub const R: f64 = 8.314_462_618_153_24;
/// Thermochemical reference temperature, K.
pub const T0: f64 = 298.15;
/// Standard pressure, Pa.
pub const P0_PA: f64 = 1.0e5;

/// One fitted Shomate range `[lo, hi]` in kelvin.
#[derive(Clone, Copy, Debug)]
pub struct ShomateBlock {
    /// Lower temperature bound, K.
    pub lo: f64,
    /// Upper temperature bound, K.
    pub hi: f64,
    /// Coefficients `[A, B, C, D, E, F, G, H]`.
    pub a: [f64; 8],
}

impl ShomateBlock {
    fn t(&self, t: f64) -> f64 {
        t / 1000.0
    }

    /// Heat capacity at `t`, J/(mol K).
    pub fn cp(&self, t: f64) -> f64 {
        let x = self.t(t);
        self.a[0] + self.a[1] * x + self.a[2] * x * x + self.a[3] * x * x * x + self.a[4] / (x * x)
    }

    /// `H(T) - H(298.15)` in kJ/mol.
    fn h_rel(&self, t: f64) -> f64 {
        let x = self.t(t);
        self.a[0] * x
            + self.a[1] * x * x / 2.0
            + self.a[2] * x * x * x / 3.0
            + self.a[3] * x * x * x * x / 4.0
            - self.a[4] / x
            + self.a[5]
            - self.a[7]
    }

    /// Absolute standard entropy in J/(mol K) at `t`, this block's own
    /// antiderivative of `Cp/T` up to an additive constant.
    fn s_abs(&self, t: f64) -> f64 {
        let x = self.t(t);
        self.a[0] * x.ln() + self.a[1] * x + self.a[2] * x * x / 2.0 + self.a[3] * x * x * x / 3.0
            - self.a[4] / (2.0 * x * x)
            + self.a[6]
    }
}

/// One NASA-7 polynomial range `[lo, hi]` in kelvin.
///
/// `Cp/R = a1 + a2 T + a3 T^2 + a4 T^3 + a5 T^4`, `H/RT` and `S/R` as below.
/// This is the format every combustion mechanism ships (GRI-Mech, NASA Glenn),
/// and it carries a `T^4` term that Shomate does not, so it gets its own variant
/// instead of being squeezed into the Shomate fit.
#[derive(Clone, Copy, Debug)]
pub struct Nasa7Block {
    /// Lower temperature bound, K.
    pub lo: f64,
    /// Upper temperature bound, K.
    pub hi: f64,
    /// Coefficients `[a1 .. a7]`.
    pub a: [f64; 7],
}

impl Nasa7Block {
    fn h_over_rt(&self, t: f64) -> f64 {
        let a = &self.a;
        a[0] + a[1] * t / 2.0
            + a[2] * t * t / 3.0
            + a[3] * t * t * t / 4.0
            + a[4] * t.powi(4) / 5.0
            + a[5] / t
    }

    fn s_over_r(&self, t: f64) -> f64 {
        let a = &self.a;
        a[0] * t.ln()
            + a[1] * t
            + a[2] * t * t / 2.0
            + a[3] * t * t * t / 3.0
            + a[4] * t.powi(4) / 4.0
            + a[6]
    }

    /// Heat capacity at `t`, J/(mol K).
    pub fn cp(&self, t: f64) -> f64 {
        let a = &self.a;
        R * (a[0] + a[1] * t + a[2] * t * t + a[3] * t * t * t + a[4] * t.powi(4))
    }

    /// Absolute standard entropy, J/(mol K).
    fn s_abs(&self, t: f64) -> f64 {
        R * self.s_over_r(t)
    }
}

/// Temperature model for one species.
#[derive(Clone, Copy, Debug)]
pub enum Cp {
    /// Temperature-independent heat capacity, J/(mol K).
    Const(f64),
    /// Piecewise Shomate fits, ordered by `lo`.
    Shomate(&'static [ShomateBlock]),
    /// Piecewise NASA-7 polynomials, ordered by `lo`.
    Nasa7(&'static [Nasa7Block]),
}

impl Cp {
    /// Pick the fit covering `t`, or the nearest one when `t` is outside every
    /// fitted range (M0 extrapolates instead of refusing; DESIGN.md says so).
    ///
    /// Rows whose fits do not reach 298.15 K carry a generated bridge segment,
    /// so the extrapolation that matters in practice is the one above `hi`.
    pub fn block_for(&self, t: f64) -> Option<&'static ShomateBlock> {
        match self {
            Cp::Const(_) | Cp::Nasa7(_) => None,
            Cp::Shomate(blocks) => {
                let dist = |b: &ShomateBlock| (b.lo - t).max(t - b.hi).max(0.0);
                blocks
                    .iter()
                    .find(|b| t >= b.lo && t <= b.hi)
                    .or_else(|| blocks.iter().min_by(|x, y| dist(x).total_cmp(&dist(y))))
            }
        }
    }

    /// Pick the NASA-7 range covering `t`, or the nearest one.
    pub fn nasa_at(&self, t: f64) -> Option<&'static Nasa7Block> {
        match self {
            Cp::Nasa7(blocks) => {
                let dist = |b: &Nasa7Block| (b.lo - t).max(t - b.hi).max(0.0);
                blocks
                    .iter()
                    .find(|b| t >= b.lo && t <= b.hi)
                    .or_else(|| blocks.iter().min_by(|x, y| dist(x).total_cmp(&dist(y))))
            }
            _ => None,
        }
    }

    /// Heat capacity at `t`, J/(mol K).
    pub fn cp(&self, t: f64) -> f64 {
        match self {
            Cp::Const(c) => *c,
            Cp::Shomate(_) => self.block_for(t).map_or(0.0, |b| b.cp(t)),
            Cp::Nasa7(_) => self.nasa_at(t).map_or(0.0, |b| b.cp(t)),
        }
    }

    /// `H(T) - H(298.15)` in kJ/mol.
    pub fn h_rel_kj(&self, t: f64) -> f64 {
        match self {
            Cp::Const(c) => c * (t - T0) / 1000.0,
            // Each NIST block is already referenced to H(298.15), so use it
            // directly. Subtracting a value from the *same* block at 298.15
            // would extrapolate that block outside its range and put a step in
            // H(T) at every range boundary (measured: 3.1 kJ/mol for CO2 at
            // 1200 K before this fix).
            Cp::Shomate(_) => match self.block_for(t) {
                Some(b) => b.h_rel(t),
                None => 0.0,
            },
            // NASA-7 ranges carry their own `a6`/`a7`, so their zero of H and S
            // differs slightly (O atom: `a6` shifts by 95 K between ranges, and
            // evaluating each range against its own 298 K reference put a
            // 0.09 kJ/mol step in H at the 1000 K seam). Anchor both to the
            // range that contains 298.15 K, which is also the row's hf/s source.
            Cp::Nasa7(blocks) => match (self.nasa_at(t), blocks.first()) {
                (Some(b), Some(first)) => {
                    R * (t * b.h_over_rt(t) - T0 * first.h_over_rt(T0)) / 1000.0
                }
                _ => 0.0,
            },
        }
    }

    /// `S(T) - S(298.15)` in J/(mol K).
    ///
    /// Shomate blocks give absolute entropy, but only the first block's `G`
    /// constant equals the tabulated `S(298.15)`; taking a higher block's value
    /// at 298.15 extrapolates it outside its range and steps S at every
    /// boundary. So the integral is taken per fitted range and the block
    /// constants cancel between segments: the antiderivative of `Cp/T` is
    /// `s_abs` itself, which makes the result continuous with derivative exactly
    /// `Cp/T`.
    ///
    /// A 48-point Simpson pass over the whole interval was tried first and
    /// measured worse: its nodes move with T, so S wobbled by about 1 J/(mol K)
    /// between neighbouring temperatures - enough to put the
    /// Clausius-Clapeyron slope of molten NaCl 8% off at 1800 K
    /// (`tests/vapor.rs::clapeyron_slope_matches_the_latent_heat`).
    pub fn s_rel(&self, t: f64) -> f64 {
        match self {
            Cp::Const(c) => c * (t / T0).ln(),
            Cp::Shomate(blocks) => {
                let (a, b) = (T0.min(t), T0.max(t));
                let mut edges = vec![a, b];
                edges.extend(
                    blocks
                        .iter()
                        .flat_map(|x| [x.lo, x.hi])
                        .filter(|x| *x > a && *x < b),
                );
                edges.sort_unstable_by(|x, y| x.total_cmp(y));
                edges.dedup_by(|x, y| (*x - *y).abs() < 1e-9);
                let sum: f64 = edges
                    .windows(2)
                    .map(|w| {
                        self.block_for(0.5 * (w[0] + w[1]))
                            .map_or(0.0, |blk| blk.s_abs(w[1]) - blk.s_abs(w[0]))
                    })
                    .sum();
                if t < T0 { -sum } else { sum }
            }
            // The NASA-7 fits carry no (T0) offsets, so the difference of the
            // two antiderivatives is exactly S(T) - S(298.15).
            // Same reference convention as H: one zero for the whole row.
            Cp::Nasa7(blocks) => match (self.nasa_at(t), blocks.first()) {
                (Some(b), Some(first)) => b.s_abs(t) - first.s_abs(T0),
                _ => 0.0,
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // NIST WebBook, H2 gas, first fit.
    const H2: [f64; 8] = [
        33.066_178,
        -11.363_417,
        11.432_816,
        -2.772_874,
        -0.158_558,
        -9.980_797,
        172.707_974,
        0.0,
    ];

    #[test]
    fn shomate_reproduces_reference_entropy() {
        let b = ShomateBlock {
            lo: 298.0,
            hi: 1000.0,
            a: H2,
        };
        assert!(
            (b.s_abs(298.15) - 130.68).abs() < 0.05,
            "{}",
            b.s_abs(298.15)
        );
        assert!(b.h_rel(298.15).abs() < 0.01, "{}", b.h_rel(298.15));
        assert!((b.cp(298.15) - 28.836).abs() < 0.05, "{}", b.cp(298.15));
    }

    #[test]
    fn constant_cp_integrates_correctly() {
        let cp = Cp::Const(75.291);
        assert!((cp.cp(400.0) - 75.291).abs() < 1e-12);
        let dh = cp.h_rel_kj(373.15);
        assert!((dh - 75.291 * 75.0 / 1000.0).abs() < 1e-9, "{dh}");
        let ds = cp.s_rel(373.15);
        assert!(
            (ds - 75.291 * (373.15_f64 / 298.15).ln()).abs() < 1e-9,
            "{ds}"
        );
    }

    /// The radical rows are GRI's own NASA-7 fits: H and S must be continuous
    /// across the 1000 K seam, the table's 298.15 K values must be the fit's,
    /// and H2O2 must carry a real heat capacity (43 J/(mol K) at room
    /// temperature, 61 J/(mol K) at 1000 K) instead of a constant.
    #[test]
    fn nasa7_radicals_carry_gri_fits() {
        let db = crate::species::Db::standard();
        for id in ["H(g)", "O(g)", "OH(g)", "HO2(g)", "H2O2(g)"] {
            let i = db.index(id).unwrap_or_else(|| panic!("{id} missing"));
            let sp = db.get(i);
            assert!(matches!(sp.cp, Cp::Nasa7(_)), "{id} is not a NASA-7 row");
            assert!(sp.cp.h_rel_kj(T0).abs() < 1e-9, "{id}: H(298) != hf298");
            assert!(sp.cp.s_rel(T0).abs() < 1e-9, "{id}: S(298) != s298");
            let dh = sp.cp.h_rel_kj(1000.1) - sp.cp.h_rel_kj(999.9);
            let ds = sp.cp.s_rel(1000.1) - sp.cp.s_rel(999.9);
            assert!(
                dh.abs() < 0.05,
                "{id}: H jumps {dh} kJ across the 1000 K seam"
            );
            assert!(
                ds.abs() < 0.5,
                "{id}: S jumps {ds} J across the 1000 K seam"
            );
        }
        let i = db.index("H2O2(g)").unwrap();
        let cp298 = db.get(i).cp.cp(T0);
        assert!((cp298 - 43.0).abs() < 1.5, "Cp(H2O2, 298) = {cp298}");
        let cp1000 = db.get(i).cp.cp(1000.0);
        assert!((cp1000 - 61.4).abs() < 2.0, "Cp(H2O2, 1000) = {cp1000}");
    }

    /// NIST fits some phases only from their melting or boiling point upward
    /// (Fe gas: 3133.345-6000 K, NaCl liquid: 1074-2500 K). Run the polynomial
    /// down to 298.15 K and its `E/t^2` term takes over - measured 79 J/(mol K)
    /// for iron vapour against the real 25.15, and 428 J/(mol K) for molten salt
    /// against 70.4 at the fit's own lower edge. The generator bridges those rows.
    #[test]
    fn no_row_extrapolates_a_runaway_heat_capacity_down_to_298_k() {
        let db = crate::species::Db::standard();
        let mut bridged = 0;
        for sp in db.species() {
            let Cp::Shomate(blocks) = sp.cp else { continue };
            let first = &blocks[0];
            if first.lo > T0 {
                let edge = first.cp(first.lo);
                let at298 = sp.cp.cp(T0);
                assert!(
                    edge > 0.0 && (at298 / edge - 1.0).abs() <= 0.3,
                    "{}: Cp(298.15) = {at298} against {edge} at the lower edge {} K",
                    sp.id,
                    first.lo
                );
            } else if first.a[1] == 0.0 && first.a[4] == 0.0 && blocks.len() > 1 {
                bridged += 1;
                let seam = first.hi;
                // The bridge's Cp is an effective constant, so it does not have
                // to meet the fit's own value at the seam - but the gap must
                // stay a rounding of the same physics, not a new phase.
                let below = sp.cp.cp(seam - 1e-6);
                let above = sp.cp.cp(seam + 1e-6);
                assert!(
                    above > 0.0 && (below / above - 1.0).abs() < 0.2,
                    "{}: Cp jumps {below} -> {above} at the bridge seam {seam} K",
                    sp.id
                );
                assert!(
                    (sp.cp.h_rel_kj(seam - 1e-6) - sp.cp.h_rel_kj(seam + 1e-6)).abs() < 0.1,
                    "{}: H step at the bridge seam {seam} K",
                    sp.id
                );
            }
        }
        assert!(
            bridged >= 2,
            "expected at least two bridged rows, got {bridged}"
        );
    }
}
