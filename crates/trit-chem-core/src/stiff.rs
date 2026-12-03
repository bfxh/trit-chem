//! Adaptive implicit integration for stiff mass-action systems.
//!
//! [`sdirk2`] is a two-stage, second-order, L-stable singly diagonally implicit
//! Runge-Kutta method (Alexander's SDIRK2, `gamma = 1 - 1/sqrt(2)`). It solves
//! each stage with a simplified Newton iteration using a frozen numerical
//! Jacobian and a dense LU factorisation, and controls the step with step
//! doubling: one full step against two half steps, error `(y_half2 - y_full)/3`.
//!
//! Why not RK4: combustion and radical chemistry have eigenvalues spanning many
//! decades (radical lifetimes of nanoseconds against millisecond or longer
//! product build-up). [`crate::kinetics::rk4`] is explicit; its step is bounded
//! by the fastest eigenvalue and it is therefore unusable there. This module is
//! the stiff counterpart, with the same `f(t, y, dy)` shape.
//!
//! Limits, stated rather than implied:
//!   * dense `O(n^3)` LU per attempted step, so this is for small networks
//!     (tens of species), not for detailed mechanisms with hundreds of species;
//!   * the Jacobian is numerical (central differences) and frozen per step,
//!     which is fine for small steps but can slow Newton convergence on
//!     strongly non-linear systems;
//!   * no event detection, no root finding, no dense output;
//!   * step doubling means three stage pairs per attempted step.

use core::fmt;

/// `gamma = 1 - 1/sqrt(2)`, the diagonal coefficient of Alexander's SDIRK2.
const GAMMA: f64 = 1.0 - core::f64::consts::FRAC_1_SQRT_2;

/// Step-size and tolerance control for [`sdirk2`].
#[derive(Clone, Copy, Debug)]
pub struct StiffConfig {
    /// Relative tolerance on every component.
    pub rtol: f64,
    /// Absolute tolerance on every component.
    pub atol: f64,
    /// First attempted step, seconds.
    pub h_init: f64,
    /// Smallest step the controller will try before giving up, seconds.
    pub h_min: f64,
    /// Largest step, seconds.
    pub h_max: f64,
    /// Maximum number of attempted steps (accepted and rejected).
    pub max_steps: usize,
    /// Maximum Newton iterations per stage.
    pub newton_max: usize,
    /// Newton convergence: `||delta|| <= newton_tol * (1 + ||y||)`.
    pub newton_tol: f64,
    /// Clamp negative components to zero (molar amounts and concentrations).
    pub nonnegative: bool,
}

impl Default for StiffConfig {
    fn default() -> Self {
        StiffConfig {
            rtol: 1e-6,
            atol: 1e-10,
            h_init: 1e-6,
            h_min: 1e-15,
            h_max: 1.0,
            max_steps: 200_000,
            newton_max: 8,
            newton_tol: 1e-12,
            nonnegative: false,
        }
    }
}

/// Why the integration stopped.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum StiffError {
    /// The right-hand side or a state component became non-finite.
    NonFinite,
    /// Newton did not converge for a stage at this step.
    NewtonFailed {
        /// Time at the start of the attempted step.
        t: f64,
        /// Attempted step size.
        h: f64,
    },
    /// The controller needs a step below `h_min`.
    StepUnderflow {
        /// Time at which the step failed.
        t: f64,
    },
    /// `max_steps` attempts were used before `t_end`.
    MaxSteps,
}

impl fmt::Display for StiffError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            StiffError::NonFinite => write!(f, "non-finite value"),
            StiffError::NewtonFailed { t, h } => {
                write!(f, "Newton failed at t={t:.6e}, h={h:.3e}")
            }
            StiffError::StepUnderflow { t } => write!(f, "step underflow at t={t:.6e}"),
            StiffError::MaxSteps => write!(f, "step budget exhausted"),
        }
    }
}

impl std::error::Error for StiffError {}

/// What the integrator did.
#[derive(Clone, Copy, Debug, Default)]
pub struct StiffReport {
    /// Accepted steps.
    pub steps: usize,
    /// Rejected attempts.
    pub rejected: usize,
    /// Size of the last accepted step, seconds.
    pub h_last: f64,
    /// Smallest accepted step, seconds.
    pub h_min_used: f64,
}

/// Integrate `dy/dt = f(t, y)` from `t0` to `t_end` in place.
///
/// `y` is updated to the state at `t_end`. On error the state is left at the
/// last accepted step, not rolled back.
pub fn sdirk2<F>(
    y: &mut [f64],
    t0: f64,
    t_end: f64,
    cfg: &StiffConfig,
    f: F,
) -> Result<StiffReport, StiffError>
where
    F: Fn(f64, &[f64], &mut [f64]),
{
    let n = y.len();
    if n == 0 {
        return Ok(StiffReport::default());
    }
    if t_end.is_nan() || t_end <= t0 {
        return Ok(StiffReport::default());
    }
    for v in y.iter() {
        if !v.is_finite() {
            return Err(StiffError::NonFinite);
        }
    }
    let mut report = StiffReport {
        h_min_used: f64::INFINITY,
        ..StiffReport::default()
    };
    let mut t = t0;
    let mut h = cfg
        .h_init
        .clamp(cfg.h_min, cfg.h_max)
        .min(t_end - t0)
        .max(f64::MIN_POSITIVE);
    let mut attempts = 0usize;
    while t < t_end - 1e-12 * t_end.abs().max(1.0) {
        if attempts >= cfg.max_steps {
            return Err(StiffError::MaxSteps);
        }
        attempts += 1;
        let remaining = t_end - t;
        let h_try = h.min(remaining);
        let outcome = step_doubling(&f, y, t, h_try, cfg);
        match outcome {
            Ok((y_new, err_norm)) if err_norm <= 1.0 => {
                y.copy_from_slice(&y_new);
                if cfg.nonnegative {
                    for v in y.iter_mut() {
                        if *v < 0.0 {
                            *v = 0.0;
                        }
                    }
                }
                t += h_try;
                report.steps += 1;
                report.h_last = h_try;
                report.h_min_used = report.h_min_used.min(h_try);
                let grow = if err_norm <= 1e-12 {
                    2.0
                } else {
                    (0.9 * err_norm.powf(-0.5)).clamp(0.2, 2.0)
                };
                h = (h_try * grow).clamp(cfg.h_min, cfg.h_max);
                if t + h > t_end {
                    h = t_end - t;
                }
            }
            Ok((_, err_norm)) => {
                report.rejected += 1;
                let shrink = (0.9 * err_norm.powf(-0.5)).clamp(0.1, 0.5);
                h *= shrink;
                if h < cfg.h_min {
                    if h_try <= cfg.h_min * 4.0 {
                        return Err(StiffError::StepUnderflow { t });
                    }
                    h = cfg.h_min;
                }
            }
            Err(StiffError::NewtonFailed { .. }) => {
                report.rejected += 1;
                h *= 0.25;
                if h < cfg.h_min {
                    if h_try <= cfg.h_min * 4.0 {
                        return Err(StiffError::NewtonFailed { t, h: h_try });
                    }
                    h = cfg.h_min;
                }
            }
            Err(e) => return Err(e),
        }
    }
    if report.steps == 0 {
        report.h_min_used = 0.0;
    }
    Ok(report)
}

/// One full step and two half steps; returns the two-half-step state and the
/// scaled error norm.
fn step_doubling<F>(
    f: &F,
    y: &[f64],
    t: f64,
    h: f64,
    cfg: &StiffConfig,
) -> Result<(Vec<f64>, f64), StiffError>
where
    F: Fn(f64, &[f64], &mut [f64]),
{
    let y_full = attempt(f, y, t, h, cfg)?;
    let y_half = attempt(f, y, t, 0.5 * h, cfg)?;
    let y_two = attempt(f, &y_half, t + 0.5 * h, 0.5 * h, cfg)?;
    let mut norm = 0.0_f64;
    for i in 0..y.len() {
        let err = (y_two[i] - y_full[i]) / 3.0;
        let scale = cfg.atol + cfg.rtol * y_two[i].abs().max(y_full[i].abs());
        let ratio = if scale > 0.0 {
            err.abs() / scale
        } else {
            err.abs()
        };
        if !ratio.is_finite() {
            return Err(StiffError::NonFinite);
        }
        norm = norm.max(ratio);
    }
    Ok((y_two, norm))
}

/// A single SDIRK2 step: two implicit stages, frozen Jacobian at `(t, y)`.
fn attempt<F>(f: &F, y: &[f64], t: f64, h: f64, cfg: &StiffConfig) -> Result<Vec<f64>, StiffError>
where
    F: Fn(f64, &[f64], &mut [f64]),
{
    let n = y.len();
    let mut jac = vec![0.0; n * n];
    jacobian(f, t, y, &mut jac)?;
    let mut mat = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            mat[i * n + j] = if i == j { 1.0 } else { 0.0 } - h * GAMMA * jac[i * n + j];
        }
    }
    let mut piv = vec![0usize; n];
    if !lu_factor(&mut mat, n, &mut piv) {
        return Err(StiffError::NewtonFailed { t, h });
    }

    // Stage 1: Y1 = y + h*gamma*f(t+gamma h, Y1).
    let base = vec![0.0; n];
    let mut y1 = y.to_vec();
    let k1 = newton_stage(f, t + GAMMA * h, h, y, &base, &mat, &piv, cfg, &mut y1)?;

    // Stage 2: Y2 = y + h[(1-2gamma) K1 + gamma K2].
    let mut base2 = vec![0.0; n];
    for i in 0..n {
        base2[i] = h * (1.0 - 2.0 * GAMMA) * k1[i];
    }
    let mut y2 = vec![0.0; n];
    for i in 0..n {
        y2[i] = y[i] + base2[i];
    }
    let k2 = newton_stage(
        f,
        t + (1.0 - GAMMA) * h,
        h,
        y,
        &base2,
        &mat,
        &piv,
        cfg,
        &mut y2,
    )?;

    let mut out = vec![0.0; n];
    for i in 0..n {
        out[i] = y[i] + h * 0.5 * (k1[i] + k2[i]);
        if !out[i].is_finite() {
            return Err(StiffError::NonFinite);
        }
        if cfg.nonnegative && out[i] < 0.0 {
            out[i] = 0.0;
        }
    }
    Ok(out)
}

/// Solve one SDIRK stage with simplified Newton; returns `f` at the stage point.
#[allow(clippy::too_many_arguments)]
fn newton_stage<F>(
    f: &F,
    t_stage: f64,
    h: f64,
    y: &[f64],
    base: &[f64],
    mat: &[f64],
    piv: &[usize],
    cfg: &StiffConfig,
    y_stage: &mut [f64],
) -> Result<Vec<f64>, StiffError>
where
    F: Fn(f64, &[f64], &mut [f64]),
{
    let n = y.len();
    let mut fs = vec![0.0; n];
    let mut res = vec![0.0; n];
    let mut delta = vec![0.0; n];
    for _ in 0..cfg.newton_max {
        f(t_stage, y_stage, &mut fs);
        let mut ynorm = 0.0_f64;
        for i in 0..n {
            if !fs[i].is_finite() || !y_stage[i].is_finite() {
                return Err(StiffError::NonFinite);
            }
            ynorm = ynorm.max(y_stage[i].abs());
            res[i] = y_stage[i] - y[i] - base[i] - h * GAMMA * fs[i];
        }
        let res_norm = res.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        if res_norm <= cfg.newton_tol * (1.0 + ynorm) {
            return Ok(fs);
        }
        for i in 0..n {
            delta[i] = -res[i];
        }
        lu_solve(mat, n, piv, &mut delta);
        let mut dnorm = 0.0_f64;
        for i in 0..n {
            if !delta[i].is_finite() {
                return Err(StiffError::NonFinite);
            }
            y_stage[i] += delta[i];
            if cfg.nonnegative && y_stage[i] < 0.0 {
                y_stage[i] = 0.0;
            }
            dnorm = dnorm.max(delta[i].abs());
        }
        if dnorm <= cfg.newton_tol * (1.0 + ynorm) {
            f(t_stage, y_stage, &mut fs);
            return Ok(fs);
        }
    }
    Err(StiffError::NewtonFailed { t: t_stage, h })
}

/// Central-difference Jacobian at `(t, y)`, row-major `n*n`.
fn jacobian<F>(f: &F, t: f64, y: &[f64], out: &mut [f64]) -> Result<(), StiffError>
where
    F: Fn(f64, &[f64], &mut [f64]),
{
    let n = y.len();
    let mut yp = y.to_vec();
    let mut ym = y.to_vec();
    let mut fp = vec![0.0; n];
    let mut fm = vec![0.0; n];
    for j in 0..n {
        let d = f64::EPSILON.sqrt() * y[j].abs().max(1.0);
        yp[j] = y[j] + d;
        ym[j] = y[j] - d;
        f(t, &yp, &mut fp);
        f(t, &ym, &mut fm);
        for i in 0..n {
            if !fp[i].is_finite() || !fm[i].is_finite() {
                return Err(StiffError::NonFinite);
            }
            out[i * n + j] = (fp[i] - fm[i]) / (2.0 * d);
        }
        yp[j] = y[j];
        ym[j] = y[j];
    }
    Ok(())
}

/// In-place LU factorisation with partial pivoting. `false` if singular.
fn lu_factor(a: &mut [f64], n: usize, piv: &mut [usize]) -> bool {
    for k in 0..n {
        let mut p = k;
        for i in k + 1..n {
            if a[i * n + k].abs() > a[p * n + k].abs() {
                p = i;
            }
        }
        let pivot = a[p * n + k];
        if pivot == 0.0 || !pivot.is_finite() {
            return false;
        }
        if p != k {
            for j in 0..n {
                a.swap(k * n + j, p * n + j);
            }
        }
        piv[k] = p;
        let d = a[k * n + k];
        for i in k + 1..n {
            let m = a[i * n + k] / d;
            a[i * n + k] = m;
            for j in k + 1..n {
                a[i * n + j] -= m * a[k * n + j];
            }
        }
    }
    true
}

/// Solve `A x = b` with the factorisation from [`lu_factor`].
fn lu_solve(a: &[f64], n: usize, piv: &[usize], b: &mut [f64]) {
    for (k, &pk) in piv.iter().enumerate() {
        if pk != k {
            b.swap(k, pk);
        }
    }
    for i in 0..n {
        let mut s = b[i];
        for j in 0..i {
            s -= a[i * n + j] * b[j];
        }
        b[i] = s;
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in i + 1..n {
            s -= a[i * n + j] * b[j];
        }
        b[i] = s / a[i * n + i];
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetics;

    fn cfg(rtol: f64, atol: f64) -> StiffConfig {
        StiffConfig {
            rtol,
            atol,
            h_init: 1e-3,
            h_max: 10.0,
            max_steps: 50_000,
            ..StiffConfig::default()
        }
    }

    #[test]
    fn decay_matches_the_analytic_solution() {
        let mut y = vec![1.0];
        let f = |_t: f64, y: &[f64], dy: &mut [f64]| dy[0] = -y[0];
        let rep = sdirk2(&mut y, 0.0, 10.0, &cfg(1e-8, 1e-12), f).unwrap();
        let exact = (-10.0_f64).exp();
        assert!((y[0] - exact).abs() / exact < 1e-5, "{} vs {exact}", y[0]);
        assert!(rep.steps < 2000, "{rep:?}");
    }

    #[test]
    fn stiff_two_mode_system_matches_the_analytic_solution() {
        // y1' = -1001 y1 + 1000 y2, y2' = 999 y1 - 1000 y2. Eigenvalues -1 and
        // -2000; the exact solution from y0 = (1, 0) is
        // y1 = 999/1999 e^-t + 1000/1999 e^-2000t and y2 = 999/1999 (e^-t - e^-2000t).
        let f = |_t: f64, y: &[f64], dy: &mut [f64]| {
            dy[0] = -1001.0 * y[0] + 1000.0 * y[1];
            dy[1] = 999.0 * y[0] - 1000.0 * y[1];
        };
        let mut y = vec![1.0, 0.0];
        let rep = sdirk2(&mut y, 0.0, 10.0, &cfg(1e-8, 1e-12), f).unwrap();
        let e1 = (-10.0_f64).exp();
        let e2 = (-20_000.0_f64).exp();
        let y1 = 999.0 / 1999.0 * e1 + 1000.0 / 1999.0 * e2;
        let y2 = 999.0 / 1999.0 * (e1 - e2);
        assert!((y[0] - y1).abs() < 1e-8, "{} vs {y1}", y[0]);
        assert!((y[1] - y2).abs() < 1e-8, "{} vs {y2}", y[1]);
        assert!(rep.steps < 2000, "{rep:?}");
    }

    #[test]
    fn implicit_step_is_not_limited_by_the_fast_eigenvalue() {
        // Same system, but now with a fast eigenvalue of -1e6: an explicit
        // method would need dt < 2e-6 s, i.e. millions of steps over 10 s.
        // SDIRK2 must reach the answer in a small number of steps.
        let f = |_t: f64, y: &[f64], dy: &mut [f64]| {
            dy[0] = -500_001.0 * y[0] + 500_000.0 * y[1];
            dy[1] = 499_999.0 * y[0] - 500_000.0 * y[1];
        };
        let mut y = vec![1.0, 0.0];
        let rep = sdirk2(&mut y, 0.0, 10.0, &cfg(1e-8, 1e-12), f).unwrap();
        // Eigenvalues -1 and -1e6: y1 -> 1/2 e^-t at large t.
        let e1 = (-10.0_f64).exp();
        assert!((y[0] - 0.5 * e1).abs() < 1e-8, "{}", y[0]);
        assert!(rep.steps < 2000, "{rep:?}");
        let _ = kinetics::rk4;
    }

    #[test]
    fn robertson_conserves_mass_and_stays_positive() {
        // The classic stiff test (Robertson 1966). Time to 1e5 s with a fast
        // eigenvalue around 1e7/s and a slow one around 1e-5/s.
        let f = |_t: f64, y: &[f64], dy: &mut [f64]| {
            dy[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
            dy[1] = 0.04 * y[0] - 1e4 * y[1] * y[2] - 3e7 * y[1] * y[1];
            dy[2] = 3e7 * y[1] * y[1];
        };
        let mut y = vec![1.0, 0.0, 0.0];
        let mut c = cfg(1e-7, 1e-10);
        c.nonnegative = true;
        c.h_init = 1e-8;
        c.max_steps = 200_000;
        let rep = sdirk2(&mut y, 0.0, 1e5, &c, f).unwrap();
        let mass: f64 = y.iter().sum();
        assert!((mass - 1.0).abs() < 1e-9, "mass {mass}");
        assert!(y.iter().all(|v| *v >= 0.0), "{y:?}");
        // An explicit method is stable only for dt < 2/1e7 s = 2e-7 s here,
        // i.e. 5e11 steps to t = 1e5 s. The implicit one is four orders of
        // magnitude cheaper and needs no stability argument.
        assert!(rep.steps < 20_000, "{rep:?}");
        assert!(y[2] > 0.9, "y3 should approach 1: {y:?}");
    }

    #[test]
    fn robertson_is_tolerance_consistent() {
        let f = |_t: f64, y: &[f64], dy: &mut [f64]| {
            dy[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
            dy[1] = 0.04 * y[0] - 1e4 * y[1] * y[2] - 3e7 * y[1] * y[1];
            dy[2] = 3e7 * y[1] * y[1];
        };
        let run = |rtol: f64| {
            let mut y = vec![1.0, 0.0, 0.0];
            let mut c = cfg(rtol, 1e-11);
            c.nonnegative = true;
            c.h_init = 1e-8;
            sdirk2(&mut y, 0.0, 1.0, &c, f).unwrap();
            y
        };
        let loose = run(1e-5);
        let tight = run(1e-9);
        for i in 0..3 {
            assert!((loose[i] - tight[i]).abs() < 1e-4, "{loose:?} vs {tight:?}");
        }
    }
}
