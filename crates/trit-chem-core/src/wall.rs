//! Radical loss at the vessel wall, and the diffusion coefficient behind it.
//!
//! The 0.6.0 chain module had no wall: a carrier could only be removed by
//! chemistry, so the net branching factor fell monotonically with pressure and
//! the mechanism reproduced the second explosion limit alone. A real vessel is a
//! sink too. At low pressure the H atom reaches the wall faster than it can
//! branch, and the chain dies below a *first* limit. Adding that sink gives the
//! classical two-limit picture (explosive only between `P1` and `P2`) from the
//! same four GRI-Mech rows.
//!
//! # The model
//!
//! A sphere of radius `R` whose wall removes every H atom that arrives
//! (`gamma = 1`, the strongest possible sink). The lowest diffusion mode of a
//! sphere decays at `D (pi/R)^2`, so the wall is a pseudo-first-order loss with
//!
//! ```text
//! k_w(T, c) = D_mix(T, p) * (pi/R)^2
//! ```
//!
//! `D_mix` is Chapman-Enskog with the Lennard-Jones parameters GRI-Mech 3.0
//! publishes in its transport section (also in Cantera's `data/gri30.yaml`),
//! and the collision integral is Neufeld's correlation. Nothing here is fitted
//! to the answer: the diffusion coefficient is computed, `k_w` follows from the
//! vessel radius, and the first limit falls out of the same `f(P)` that already
//! produced the second one.
//!
//! # What it does not model
//!
//! * A real wall is not a perfect absorber. `gamma = 1` is an upper bound on
//!   the loss; a coated or seasoned wall is less effective and pushes `P1`
//!   down. `P1` here is a demonstration of the mechanism, not a vessel rating.
//! * Only H is lost. O, OH and HO2 also recombine at walls, but H carries the
//!   chain, and the classically tabulated first limit is the H-loss balance.
//! * Sphere geometry. A cylinder has eigenvalue `(2.4048/R)^2`, about 0.59 of
//!   the sphere's, so a cylinder of the same radius has a lower `P1`.
//! * The bath is held at its initial composition for the diffusion coefficient,
//!   and H2O is not counted as a third bath gas.
//! * Continuum diffusion. At `P1` the mean free path is a few microns against a
//!   centimetre-scale vessel, so the slip regime is four orders of magnitude
//!   away.

use crate::chain::Mechanism;
use crate::thermo::R;

/// Lennard-Jones parameters from GRI-Mech 3.0's transport section:
/// (diameter / angstrom, well depth / K, molar mass / g mol^-1).
const LJ_H: (f64, f64, f64) = (2.05, 145.0, 1.008);
const LJ_H2: (f64, f64, f64) = (2.92, 38.0, 2.016);
const LJ_O2: (f64, f64, f64) = (3.458, 107.4, 31.998);

/// One atmosphere, Pa.
const ATM: f64 = 101_325.0;

/// Neufeld, Janzen and Aziz (1972) correlation for the `(1,1)` collision
/// integral, as a function of `T* = kT/eps`.
fn collision_integral(t_star: f64) -> f64 {
    const A: f64 = 1.060_36;
    const B: f64 = 0.156_10;
    const C: f64 = 0.193_00;
    const D: f64 = 0.476_35;
    const E: f64 = 1.035_87;
    const F: f64 = 1.529_96;
    const G: f64 = 1.764_74;
    const H: f64 = 3.894_11;
    A / t_star.powf(B) + C / (D * t_star).exp() + E / (F * t_star).exp() + G / (H * t_star).exp()
}

/// Binary diffusion coefficient, cm^2/s, at `t` K and `p_atm` atm.
///
/// `a` and `b` are `(sigma, eps/k, molar mass)` for the two species.
fn binary_diffusion(t: f64, p_atm: f64, a: (f64, f64, f64), b: (f64, f64, f64)) -> f64 {
    let sigma = 0.5 * (a.0 + b.0);
    let eps = (a.1 * b.1).sqrt();
    let omega = collision_integral(t / eps);
    0.001_858_3 * t.powf(1.5) * (1.0 / a.2 + 1.0 / b.2).sqrt() / (p_atm * sigma * sigma * omega)
}

/// Diffusion coefficient of H through an H2/O2 bath, cm^2/s.
///
/// `x_h2` and `x_o2` are the bath mole fractions; they are renormalised, so
/// passing `(2.0, 1.0)` and `(2.0/3.0, 1.0/3.0)` gives the same number.
/// Chapman-Enskog with the GRI transport parameters above; the mixture rule is
/// the standard `1/D = sum x_j / D_ij`.
pub fn h_diffusion(t: f64, p_atm: f64, x_h2: f64, x_o2: f64) -> f64 {
    let bath = x_h2 + x_o2;
    if bath <= 0.0 || p_atm <= 0.0 || t <= 0.0 {
        return 0.0;
    }
    let d_h2 = binary_diffusion(t, p_atm, LJ_H, LJ_H2);
    let d_o2 = binary_diffusion(t, p_atm, LJ_H, LJ_O2);
    1.0 / (x_h2 / bath / d_h2 + x_o2 / bath / d_o2)
}

/// First-order loss of the chain carrier at a spherical wall, 1/s.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallLoss {
    /// Vessel radius, cm.
    pub radius_cm: f64,
    /// Bath composition used for the diffusion coefficient: pairs of
    /// `(mole fraction)` for H2 and O2, in that order.
    pub bath: (f64, f64),
}

impl WallLoss {
    /// A 2:1 H2/O2 bath in a sphere of `radius_cm`.
    pub const fn h2_o2(radius_cm: f64) -> Self {
        Self {
            radius_cm,
            bath: (2.0, 1.0),
        }
    }

    /// Wall rate constant at `temperature` K and total concentration
    /// `c_total` mol/L.
    pub fn rate(&self, temperature: f64, c_total: f64) -> f64 {
        if c_total <= 0.0 || self.radius_cm <= 0.0 {
            return 0.0;
        }
        let p_pa = c_total * 1000.0 * R * temperature;
        let d = h_diffusion(temperature, p_pa / ATM, self.bath.0, self.bath.1);
        d * (std::f64::consts::PI / self.radius_cm).powi(2)
    }
}

/// `mechanism` with a wall attached. The chain module keeps the field public,
/// so this is just a copy with `wall` set.
pub fn with_wall(mut mechanism: Mechanism, wall: WallLoss) -> Mechanism {
    mechanism.wall = Some(wall);
    mechanism
}

/// Pressure in `[p_a, p_b]` where the net branching factor changes sign.
///
/// Returns `None` when the interval does not bracket a crossing. The direction
/// is not assumed: this finds the first limit (rising net with pressure) as
/// well as the second one (falling net).
pub fn crossing(
    mechanism: &Mechanism,
    mix: &[(&'static str, f64)],
    temperature: f64,
    p_a: f64,
    p_b: f64,
) -> Option<f64> {
    let net_at = |p: f64| {
        let c = mechanism.state_at_pressure(mix, temperature, p);
        mechanism.branching_report(&c, temperature).map(|r| r.net)
    };
    let (a, b) = (net_at(p_a)?, net_at(p_b)?);
    if !(a > 0.0 && b < 0.0) && !(a < 0.0 && b > 0.0) {
        return None;
    }
    let mut lo = p_a;
    let mut hi = p_b;
    let lo_sign = a > 0.0;
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        let sign = net_at(mid)? > 0.0;
        if sign == lo_sign {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Both explosion limits at `temperature`, or `None` when the window is closed.
///
/// Scans a logarithmic pressure grid for a rising net-branching crossing (the
/// first limit), then bisects between it and 1e7 Pa for the falling one (the
/// second limit). A single bracket cannot be used: the net factor changes sign
/// twice, so a bracket that spans both crossings has the same sign at its ends.
pub fn peninsula(
    mechanism: &Mechanism,
    mix: &[(&'static str, f64)],
    temperature: f64,
) -> Option<(f64, f64)> {
    let net = |p: f64| {
        let c = mechanism.state_at_pressure(mix, temperature, p);
        mechanism.branching_report(&c, temperature).map(|r| r.net)
    };
    let bisect = |mut lo: f64, mut hi: f64| -> Option<f64> {
        let mut sl = net(lo)? > 0.0;
        let sh = net(hi)? > 0.0;
        if sl == sh {
            return None;
        }
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if mid == lo || mid == hi {
                break;
            }
            let sm = net(mid)? > 0.0;
            if sm == sl {
                lo = mid;
                sl = sm;
            } else {
                hi = mid;
            }
        }
        Some(0.5 * (lo + hi))
    };

    // Rising crossing on a logarithmic grid from 1 Pa to 1e8 Pa.
    let mut p1 = None;
    let mut lo = 1.0_f64;
    let mut lo_net = net(lo)?;
    for k in 1..=320 {
        let p = 10.0_f64.powf(k as f64 * 8.0 / 320.0);
        let n = net(p)?;
        if lo_net < 0.0 && n > 0.0 {
            p1 = bisect(lo, p);
            break;
        }
        lo = p;
        lo_net = n;
    }
    let p1 = p1?;
    // Just inside the window the net factor is positive; from there up, find
    // the falling crossing. If it never turns over below 1e8 Pa there is no
    // second limit in range.
    let p2 = bisect(p1 * 1.01, 1e8)?;
    Some((p1, p2))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chain::mechanisms;

    const MIX: &[(&str, f64)] = &[("H2", 2.0 / 3.0), ("O2", 1.0 / 3.0)];

    #[test]
    fn collision_integral_matches_the_published_table() {
        // Neufeld's table: omega(1) = 1.440, omega(2) = 1.075, omega(5) = 0.843,
        // omega(10) = 0.742.
        assert!((collision_integral(1.0) - 1.440).abs() < 0.02);
        assert!((collision_integral(2.0) - 1.075).abs() < 0.02);
        assert!((collision_integral(5.0) - 0.843).abs() < 0.02);
        assert!((collision_integral(10.0) - 0.742).abs() < 0.02);
    }

    #[test]
    fn h_atom_diffusion_at_800_k_is_a_few_cm2_per_s() {
        let d = h_diffusion(800.0, 1.0, 2.0, 1.0);
        assert!(
            (9.0..14.0).contains(&d),
            "D(H in 2:1 H2/O2) at 800 K, 1 atm = {d} cm2/s"
        );
    }

    #[test]
    fn diffusion_falls_as_pressure_rises() {
        let one = h_diffusion(800.0, 1.0, 2.0, 1.0);
        let ten = h_diffusion(800.0, 10.0, 2.0, 1.0);
        assert!((ten / one - 0.1).abs() < 1e-12);
    }

    #[test]
    fn wall_rate_scales_like_one_over_radius_squared() {
        let small = WallLoss::h2_o2(2.5);
        let large = WallLoss::h2_o2(5.0);
        let c = 5.0e-4;
        assert!((small.rate(800.0, c) / large.rate(800.0, c) - 4.0).abs() < 1e-9);
    }

    #[test]
    fn wall_rate_is_inversely_proportional_to_pressure() {
        // c_total doubles with pressure at fixed T, and D ~ 1/p, so k_w ~ 1/p.
        let w = WallLoss::h2_o2(2.5);
        let low = w.rate(800.0, 5.0e-4);
        let high = w.rate(800.0, 1.0e-3);
        assert!((low / high - 2.0).abs() < 1e-9, "{low} vs {high}");
    }

    #[test]
    fn the_wall_adds_a_first_limit_below_the_second_one() {
        let m = with_wall(mechanisms::H2_O2, WallLoss::h2_o2(2.5));
        let p1 = crossing(&m, MIX, 800.0, 10.0, 5_000.0).expect("first limit");
        let p2 = crossing(&m, MIX, 800.0, 5_000.0, 1e6).expect("second limit");
        assert!(p1 < p2, "P1 = {p1} Pa, P2 = {p2} Pa");
        // Order of magnitude of the classical H2/O2 first limit in a 5 cm vessel.
        assert!(
            (600.0..3_500.0).contains(&p1),
            "P1 = {p1} Pa = {} Torr",
            p1 / 133.322
        );
        // The wall barely moves the second limit: k_w there is ~1% of the
        // third-body term.
        assert!((p2 - 14_804.6).abs() < 300.0, "P2 = {p2} Pa");
    }

    #[test]
    fn first_limit_moves_inversely_with_radius() {
        let a = with_wall(mechanisms::H2_O2, WallLoss::h2_o2(2.5));
        let b = with_wall(mechanisms::H2_O2, WallLoss::h2_o2(5.0));
        let p1a = crossing(&a, MIX, 800.0, 10.0, 5_000.0).expect("first limit");
        let p1b = crossing(&b, MIX, 800.0, 10.0, 5_000.0).expect("first limit");
        assert!((p1a / p1b - 2.0).abs() < 0.1, "{} vs {}", p1a, p1b);
    }

    #[test]
    fn the_peninsula_widens_with_temperature() {
        let m = with_wall(mechanisms::H2_O2, WallLoss::h2_o2(2.5));
        let (p1_800, p2_800) = peninsula(&m, MIX, 800.0).expect("800 K window");
        let (p1_900, p2_900) = peninsula(&m, MIX, 900.0).expect("900 K window");
        // The first limit follows the branching rate down, the second one up.
        assert!(p1_900 < p1_800, "P1 {p1_900} vs {p1_800}");
        assert!(p2_900 > p2_800, "P2 {p2_900} vs {p2_800}");
    }

    #[test]
    fn the_window_closes_at_low_temperature() {
        let m = with_wall(mechanisms::H2_O2, WallLoss::h2_o2(2.5));
        assert!(peninsula(&m, MIX, 700.0).is_none());
        assert!(peninsula(&m, MIX, 800.0).is_some());
    }

    #[test]
    fn nitrogen_dilution_raises_both_limits() {
        let m = with_wall(mechanisms::H2_O2, WallLoss::h2_o2(2.5));
        let neat = [("H2", 2.0 / 3.0), ("O2", 1.0 / 3.0)];
        let half = [("H2", 1.0 / 3.0), ("O2", 1.0 / 6.0), ("N2", 0.5)];
        let (p1n, p2n) = peninsula(&m, &neat, 800.0).expect("neat window");
        let (p1h, p2h) = peninsula(&m, &half, 800.0).expect("diluted window");
        // M = [H2] (GRI zeroes N2), so halving [H2] doubles the total
        // concentration at the second limit, i.e. doubles P2.
        assert!((p2h / p2n - 2.0).abs() < 0.05, "P2 ratio {}", p2h / p2n);
        // Branching is linear in [O2] while wall loss is not, so P1 ~ sqrt(2).
        assert!((p1h / p1n - std::f64::consts::SQRT_2).abs() < 0.1);
    }

    #[test]
    fn the_chain_dies_below_the_first_limit_and_grows_inside_the_window() {
        use crate::stiff::StiffConfig;

        let m = with_wall(mechanisms::H2_O2, WallLoss::h2_o2(2.5));
        let cfg = StiffConfig {
            rtol: 1e-8,
            atol: 1e-16,
            h_init: 1e-10,
            h_min: 1e-16,
            h_max: 1e-4,
            max_steps: 100_000,
            newton_tol: 1e-12,
            nonnegative: true,
            ..StiffConfig::default()
        };
        let p1 = crossing(&m, MIX, 800.0, 10.0, 5_000.0).expect("first limit");
        let p2 = crossing(&m, MIX, 800.0, 5_000.0, 1e6).expect("second limit");
        let growth = |p: f64| {
            let c = m.state_at_pressure(MIX, 800.0, p);
            let i = m.index("H").expect("carrier");
            let seed = c[i];
            let run = m
                .simulate(&c, 0.0, 2e-3, 800.0, &cfg)
                .expect("simulation runs");
            run.c[i] / seed
        };
        // Half the first limit: wall loss wins by ~2x, so 2 ms must shrink the pool.
        assert!(growth(0.5 * p1) < 0.5, "ratio {}", growth(0.5 * p1));
        // Middle of the window: branching wins by a factor ~2.
        assert!(
            growth(0.5 * (p1 + p2)) > 10.0,
            "ratio {}",
            growth(0.5 * (p1 + p2))
        );
        // Above the second limit the third body wins and the chain dies again.
        assert!(growth(2.0 * p2) < 0.01);
    }
}
