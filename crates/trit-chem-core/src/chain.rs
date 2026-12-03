//! Radical chain reactions: elementary-step bookkeeping, net branching, and
//! stiff simulation.
//!
//! A chain reaction is a network in which a small population of radicals
//! (the *chain carriers*) converts reactants into products while reproducing
//! itself. The vocabulary is standard:
//!
//! | role | meaning | typical carrier delta |
//! | --- | --- | --- |
//! | initiation | creates carriers from stable molecules | `+1` |
//! | propagation | consumes one carrier and returns one | `0` |
//! | branching | one event leaves more carriers behind | `+1`, or `+2` when both fragments regenerate the carrier |
//! | termination | removes a carrier into a stable molecule | `-1` |
//!
//! The delta is an explicit field on each step, not derived from the role.
//! Real mechanism authors label `H + O2 -> O + OH` as branching because, after
//! the two fast propagation steps `O + H2` and `OH + H2`, one H atom has
//! become two: the step itself creates O and OH, and *each* of them returns
//! an H, so one event leaves `+2` H behind. Counting only "radicals in vs
//! radicals out" would give `+1` and half the true critical pressure. The
//! declared delta is justified against the ODE by
//! `reported_net_matches_the_growth_rate_after_the_radical_transient`.
//!
//! The net branching factor is the textbook quantity
//!
//! ```text
//! f = sum(rate_i * carrier_delta_i) / [carrier]
//! ```
//!
//! in `1/s`. `f > 0` means the carrier pool grows exponentially (a chain
//! explosion), `f < 0` means it decays, and `f = 0` is the critical condition
//! that produces an explosion limit.
//!
//! Rate constants are stored exactly as published, in the source's own units
//! (cm, mol, s, cal), and converted to mol/L in [`ChainStep::k`]. This keeps
//! every number auditable against its source line.
//!
//! Deliberate limits: isothermal, constant volume, ideal gas; forward rates
//! only; no fall-off/Troe pressure dependence; no thermal initiation (the
//! caller seeds the carrier); no temperature evolution. See
//! `docs/CHAIN.md` for the chemistry and the reduced mechanism's boundaries.

use core::fmt;

use crate::stiff::{StiffConfig, StiffError, StiffReport, sdirk2};

/// Gas constant in cal/(mol K): `8.31446261815324 J/(mol K) / 4.184 J/cal`.
pub const R_CAL: f64 = 1.987_204_258_6;

/// The role of an elementary step in a chain mechanism.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChainRole {
    /// Creates chain carriers from stable molecules.
    Initiation,
    /// Consumes one carrier and returns one (the chain is carried forward).
    Propagation,
    /// One carrier event produces more than one carrier.
    Branching,
    /// Removes a carrier into a stable molecule.
    Termination,
}

impl ChainRole {
    /// Human-readable label.
    pub const fn label(self) -> &'static str {
        match self {
            ChainRole::Initiation => "initiation",
            ChainRole::Propagation => "propagation",
            ChainRole::Branching => "branching",
            ChainRole::Termination => "termination",
        }
    }
}

/// One elementary step with a published modified-Arrhenius rate constant.
#[derive(Clone, Copy, Debug)]
pub struct ChainStep {
    /// Human-readable equation, e.g. `"H + O2 -> O + OH"`.
    pub label: &'static str,
    /// Reactants; a name of `"M"` is the third-body concentration.
    pub reactants: &'static [(&'static str, f64)],
    /// Products; `"M"` is ignored (the third body is unchanged).
    pub products: &'static [(&'static str, f64)],
    /// Published pre-exponential factor in the source's cm-based units.
    pub a: f64,
    /// Temperature exponent.
    pub n: f64,
    /// Activation energy in cal/mol, as published.
    pub ea_cal: f64,
    /// Net carrier multiplication per reaction event, *after* the fast
    /// propagation partners of this step are counted. `H + O2 -> O + OH`
    /// carries `+2`: it creates O and OH, and in this reduced mechanism each
    /// of them regenerates one H, so one event leaves two extra H behind.
    pub carrier_delta: f64,
    /// Role in the chain.
    pub role: ChainRole,
    /// Where this row comes from, e.g. `"GRI-Mech 3.0 r38"`.
    pub source: &'static str,
}

impl ChainStep {
    /// Total molecularity, counting the third body.
    pub fn order(&self) -> usize {
        self.reactants.len()
    }

    /// Rate constant in `(mol/L)^(1-order) s^-1` at `t` K.
    ///
    /// The published `A` uses cm-based concentrations; one factor of `1e-3`
    /// converts each concentration beyond the first from mol/L to mol/cm^3.
    pub fn k(&self, t: f64) -> f64 {
        let order = self.order();
        let conversion = if order <= 1 {
            1.0
        } else {
            1e-3_f64.powi(order as i32 - 1)
        };
        self.a * conversion * t.powf(self.n) * (-self.ea_cal / (R_CAL * t)).exp()
    }
}

/// A chain mechanism: species, carrier, third-body efficiencies and steps.
#[derive(Clone, Copy, Debug)]
pub struct Mechanism {
    /// Short identifier.
    pub name: &'static str,
    /// Species names, in the order of the concentration vector.
    pub species: &'static [&'static str],
    /// The chain carrier used for bookkeeping (e.g. `"H"`).
    pub carrier: &'static str,
    /// Third-body efficiencies; species not listed default to 1.0.
    pub third_body: &'static [(&'static str, f64)],
    /// Elementary steps.
    pub steps: &'static [ChainStep],
    /// Optional carrier loss at the vessel wall (`crate::wall::WallLoss`).
    pub wall: Option<crate::wall::WallLoss>,
    /// Provenance of the whole mechanism.
    pub source: &'static str,
    /// What the reduction does and does not model.
    pub notes: &'static str,
}

/// A mechanism that cannot be evaluated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MechanismError {
    /// No steps.
    Empty,
    /// A species name appears twice.
    DuplicateSpecies(&'static str),
    /// A step names a species that is not in `species`.
    UnknownSpecies(&'static str),
    /// The carrier is not in `species`.
    MissingCarrier(&'static str),
}

impl fmt::Display for MechanismError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            MechanismError::Empty => write!(f, "mechanism has no steps"),
            MechanismError::DuplicateSpecies(s) => write!(f, "duplicate species {s}"),
            MechanismError::UnknownSpecies(s) => write!(f, "unknown species {s}"),
            MechanismError::MissingCarrier(s) => write!(f, "carrier {s} is not a species"),
        }
    }
}

impl std::error::Error for MechanismError {}

/// Why a simulation failed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ChainError {
    /// The mechanism is malformed.
    Mechanism(MechanismError),
    /// The initial state has the wrong length.
    StateLength {
        /// Expected number of species.
        expected: usize,
        /// Supplied number of species.
        got: usize,
    },
    /// The stiff integrator failed.
    Stiff(StiffError),
}

impl fmt::Display for ChainError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ChainError::Mechanism(e) => write!(f, "mechanism: {e}"),
            ChainError::StateLength { expected, got } => {
                write!(f, "state has {got} components, expected {expected}")
            }
            ChainError::Stiff(e) => write!(f, "integrator: {e}"),
        }
    }
}

impl std::error::Error for ChainError {}

/// Verdict of a branching analysis at one state.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BranchVerdict {
    /// `net > 0`: the carrier pool grows exponentially.
    Explosive,
    /// `net = 0` within tolerance: the critical condition.
    Critical,
    /// `net < 0`: the carrier pool decays.
    Decaying,
}

/// Net branching at one state, all rates per unit carrier concentration.
#[derive(Clone, Copy, Debug)]
pub struct BranchingReport {
    /// Sum of `carrier_delta * rate` over steps with a positive delta,
    /// divided by `[carrier]`, 1/s.
    pub branching: f64,
    /// Sum of `-carrier_delta * rate` over steps with a negative delta,
    /// divided by `[carrier]`, 1/s.
    pub termination: f64,
    /// `branching - termination`, 1/s.
    pub net: f64,
    /// Sign verdict with a relative tolerance.
    pub verdict: BranchVerdict,
}

/// Result of a chain simulation.
#[derive(Clone, Debug)]
pub struct ChainRun {
    /// Time reached, seconds.
    pub t: f64,
    /// Concentrations, mol/L, in `species` order.
    pub c: Vec<f64>,
    /// Integrator statistics.
    pub report: StiffReport,
}

impl Mechanism {
    /// Index of a species name.
    pub fn index(&self, name: &str) -> Option<usize> {
        self.species.iter().position(|s| *s == name)
    }

    /// Check names and the carrier.
    pub fn validate(&self) -> Result<(), MechanismError> {
        if self.steps.is_empty() {
            return Err(MechanismError::Empty);
        }
        for (i, name) in self.species.iter().enumerate() {
            if self.species[..i].contains(name) {
                return Err(MechanismError::DuplicateSpecies(name));
            }
        }
        if self.index(self.carrier).is_none() {
            return Err(MechanismError::MissingCarrier(self.carrier));
        }
        for step in self.steps {
            for (name, _) in step.reactants.iter().chain(step.products) {
                if *name != "M" && self.index(name).is_none() {
                    return Err(MechanismError::UnknownSpecies(name));
                }
            }
        }
        Ok(())
    }

    /// Effective third-body concentration, mol/L.
    ///
    /// Species not listed in `third_body` count with efficiency 1.0.
    pub fn third_body_concentration(&self, c: &[f64]) -> f64 {
        let mut m = 0.0;
        for (i, name) in self.species.iter().enumerate() {
            let efficiency = self
                .third_body
                .iter()
                .find(|(n, _)| n == name)
                .map_or(1.0, |(_, e)| *e);
            m += efficiency * c[i];
        }
        m
    }

    /// One rate per step, mol/(L s).
    pub fn step_rates(&self, c: &[f64], temperature: f64) -> Vec<f64> {
        let m = self.third_body_concentration(c);
        let mut rates = Vec::with_capacity(self.steps.len());
        for step in self.steps {
            let mut rate = step.k(temperature);
            for (name, nu) in step.reactants {
                let concentration = if *name == "M" {
                    m
                } else {
                    self.index(name).map_or(0.0, |i| c[i])
                };
                rate *= concentration.powf(*nu);
            }
            rates.push(rate);
        }
        rates
    }

    /// `d c / d t` at `t`, mol/(L s), written into `out`.
    pub fn derivatives_into(&self, temperature: f64, c: &[f64], out: &mut [f64]) {
        out.fill(0.0);
        let m = self.third_body_concentration(c);
        for step in self.steps {
            let mut rate = step.k(temperature);
            let mut reactant_indices: Vec<(usize, f64)> = Vec::with_capacity(step.reactants.len());
            for (name, nu) in step.reactants {
                let concentration = if *name == "M" {
                    m
                } else {
                    match self.index(name) {
                        Some(i) => c[i],
                        None => 0.0,
                    }
                };
                rate *= concentration.powf(*nu);
                if *name != "M"
                    && let Some(i) = self.index(name)
                {
                    reactant_indices.push((i, *nu));
                }
            }
            for (i, nu) in reactant_indices {
                out[i] -= nu * rate;
            }
            for (name, nu) in step.products {
                if *name == "M" {
                    continue;
                }
                if let Some(i) = self.index(name) {
                    out[i] += nu * rate;
                }
            }
        }
        if let Some(wall) = self.wall
            && let Some(i) = self.index(self.carrier)
        {
            let c_total: f64 = c.iter().sum();
            out[i] -= wall.rate(temperature, c_total) * c[i];
        }
    }

    /// Net branching at `c`, or `None` when the carrier is absent.
    pub fn branching_report(&self, c: &[f64], temperature: f64) -> Option<BranchingReport> {
        let carrier = self.index(self.carrier)?;
        if c[carrier] <= 0.0 {
            return None;
        }
        let rates = self.step_rates(c, temperature);
        let mut branching = 0.0;
        let mut termination = 0.0;
        for (step, rate) in self.steps.iter().zip(&rates) {
            if step.carrier_delta > 0.0 {
                branching += step.carrier_delta * rate / c[carrier];
            } else if step.carrier_delta < 0.0 {
                termination += -step.carrier_delta * rate / c[carrier];
            }
        }
        if let Some(wall) = self.wall {
            let c_total: f64 = c.iter().sum();
            termination += wall.rate(temperature, c_total);
        }
        let net = branching - termination;
        let tolerance = 1e-6 * (branching.abs() + termination.abs()).max(1.0);
        let verdict = if net > tolerance {
            BranchVerdict::Explosive
        } else if net < -tolerance {
            BranchVerdict::Decaying
        } else {
            BranchVerdict::Critical
        };
        Some(BranchingReport {
            branching,
            termination,
            net,
            verdict,
        })
    }

    /// Ideal-gas concentrations at `pressure_pa` for a mole-fraction mixture.
    ///
    /// The carrier is seeded at `1e-9` mol/L so that a branching report can be
    /// evaluated before any radical exists; every other species follows
    /// `x_i * p/(R T)`.
    pub fn state_at_pressure(
        &self,
        mole_fractions: &[(&'static str, f64)],
        temperature: f64,
        pressure_pa: f64,
    ) -> Vec<f64> {
        let total = pressure_pa / (crate::thermo::R * temperature) / 1000.0;
        let mut c = vec![0.0; self.species.len()];
        for (name, x) in mole_fractions {
            if let Some(i) = self.index(name) {
                c[i] = x * total;
            }
        }
        if let Some(i) = self.index(self.carrier) {
            c[i] = 1e-9;
        }
        c
    }

    /// Pressure where the net branching factor crosses zero, in Pa.
    ///
    /// Bisects `[p_lo, p_hi]` assuming explosive at `p_lo` and quenched at
    /// `p_hi` (the second explosion limit is a decrease of the net factor with
    /// pressure). Returns `None` when the bracket does not change sign.
    pub fn critical_pressure(
        &self,
        mole_fractions: &[(&'static str, f64)],
        temperature: f64,
        p_lo: f64,
        p_hi: f64,
    ) -> Option<f64> {
        let net_at = |p: f64| {
            let c = self.state_at_pressure(mole_fractions, temperature, p);
            self.branching_report(&c, temperature).map(|r| r.net)
        };
        let mut lo = p_lo;
        let mut hi = p_hi;
        if !(net_at(lo)? > 0.0 && net_at(hi)? < 0.0) {
            return None;
        }
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if net_at(mid)? > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some(0.5 * (lo + hi))
    }

    /// Integrate `c0` from `t0` to `t_end` with the stiff integrator.
    pub fn simulate(
        &self,
        c0: &[f64],
        t0: f64,
        t_end: f64,
        temperature: f64,
        cfg: &StiffConfig,
    ) -> Result<ChainRun, ChainError> {
        if c0.len() != self.species.len() {
            return Err(ChainError::StateLength {
                expected: self.species.len(),
                got: c0.len(),
            });
        }
        let mut c = c0.to_vec();
        let report = sdirk2(&mut c, t0, t_end, cfg, |_time, y, dy| {
            self.derivatives_into(temperature, y, dy)
        })
        .map_err(ChainError::Stiff)?;
        Ok(ChainRun {
            t: t_end,
            c,
            report,
        })
    }
}

pub mod mechanisms {
    //! Reduced mechanisms with published rate constants.

    use super::{ChainRole, ChainStep, Mechanism};

    const H2_O2_SPECIES: &[&str] = &["H2", "O2", "H", "O", "OH", "H2O", "HO2", "N2"];

    /// GRI-Mech 3.0 third-body efficiencies for `H + O2 + M <=> HO2 + M`:
    /// O2, H2O, N2 and AR do not count; every other species counts as 1.
    const H2_O2_THIRD_BODY: &[(&str, f64)] = &[("O2", 0.0), ("H2O", 0.0), ("N2", 0.0), ("AR", 0.0)];

    const H2_O2_STEPS: &[ChainStep] = &[
        ChainStep {
            label: "H + O2 -> O + OH",
            reactants: &[("H", 1.0), ("O2", 1.0)],
            products: &[("O", 1.0), ("OH", 1.0)],
            a: 2.650e16,
            n: -0.6707,
            ea_cal: 17041.0,
            carrier_delta: 2.0,
            role: ChainRole::Branching,
            source: "GRI-Mech 3.0 r38 (2.650E+16, -0.6707, 17041 cal/mol)",
        },
        ChainStep {
            label: "O + H2 -> H + OH",
            reactants: &[("O", 1.0), ("H2", 1.0)],
            products: &[("H", 1.0), ("OH", 1.0)],
            a: 3.870e4,
            n: 2.700,
            ea_cal: 6260.0,
            carrier_delta: 0.0,
            role: ChainRole::Propagation,
            source: "GRI-Mech 3.0 r2 (3.870E+04, 2.700, 6260 cal/mol)",
        },
        ChainStep {
            label: "OH + H2 -> H2O + H",
            reactants: &[("OH", 1.0), ("H2", 1.0)],
            products: &[("H2O", 1.0), ("H", 1.0)],
            a: 2.160e8,
            n: 1.510,
            ea_cal: 3430.0,
            carrier_delta: 0.0,
            role: ChainRole::Propagation,
            source: "GRI-Mech 3.0 r3 (2.160E+08, 1.510, 3430 cal/mol)",
        },
        ChainStep {
            label: "H + O2 + M -> HO2 + M",
            reactants: &[("H", 1.0), ("O2", 1.0), ("M", 1.0)],
            products: &[("HO2", 1.0), ("M", 1.0)],
            a: 2.800e18,
            n: -0.860,
            ea_cal: 0.0,
            carrier_delta: -1.0,
            role: ChainRole::Termination,
            source: "GRI-Mech 3.0 r33 (2.800E+18, -0.860, 0 cal/mol)",
        },
    ];

    /// Reduced H2/O2 second-limit skeleton: one branching step, two
    /// propagation steps and one third-body termination step.
    ///
    /// What it reproduces: the competition between `H + O2 -> O + OH` and
    /// `H + O2 + M -> HO2 + M` that produces the classical second explosion
    /// limit, including its pressure dependence.
    ///
    /// What it leaves out: thermal initiation (the caller seeds H), all HO2
    /// chemistry (HO2 is a terminal sink here), reverse reactions, fall-off
    /// pressure dependence, and any temperature evolution. It is a
    /// two-reaction reduction of the limit, not a combustion mechanism.
    pub const H2_O2: Mechanism = Mechanism {
        name: "h2_o2_second_limit",
        species: H2_O2_SPECIES,
        carrier: "H",
        third_body: H2_O2_THIRD_BODY,
        steps: H2_O2_STEPS,
        wall: None,
        source: "GRI-Mech 3.0 (Smith et al., 1999), reactions 2, 3, 33 and 38",
        notes: "Reduced second-limit skeleton; HO2 is a terminal sink; no thermal initiation.",
    };
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::thermo::R;

    fn h2_o2() -> &'static Mechanism {
        &mechanisms::H2_O2
    }

    fn mixture() -> [(&'static str, f64); 2] {
        [("H2", 2.0 / 3.0), ("O2", 1.0 / 3.0)]
    }

    fn atoms(species: &str) -> (f64, f64) {
        match species {
            "H2" => (2.0, 0.0),
            "O2" => (0.0, 2.0),
            "H" => (1.0, 0.0),
            "O" => (0.0, 1.0),
            "OH" => (1.0, 1.0),
            "H2O" => (2.0, 1.0),
            "HO2" => (1.0, 2.0),
            // Inert diluent: carries no H or O, and no step touches it.
            "N2" => (0.0, 0.0),
            other => panic!("atoms: unknown species {other}"),
        }
    }

    #[test]
    fn mechanism_is_well_formed() {
        let m = h2_o2();
        m.validate().unwrap();
        assert_eq!(m.species.len(), 8);
        assert_eq!(m.steps.len(), 4);
        for step in m.steps {
            assert!(step.order() >= 2 && step.order() <= 3, "{}", step.label);
            assert!(!step.source.is_empty(), "{}", step.label);
        }
    }

    #[test]
    fn every_step_conserves_hydrogen_and_oxygen_atoms() {
        let m = h2_o2();
        for step in m.steps {
            let (mut h, mut o) = (0.0, 0.0);
            for (name, nu) in step.reactants {
                if *name == "M" {
                    continue;
                }
                let (dh, do_) = atoms(name);
                h -= nu * dh;
                o -= nu * do_;
            }
            for (name, nu) in step.products {
                if *name == "M" {
                    continue;
                }
                let (dh, do_) = atoms(name);
                h += nu * dh;
                o += nu * do_;
            }
            assert!(h.abs() < 1e-12, "H residual {h} in {}", step.label);
            assert!(o.abs() < 1e-12, "O residual {o} in {}", step.label);
        }
    }

    #[test]
    fn rate_constant_conversion_matches_the_published_value() {
        // GRI-Mech 3.0 r38 at 800 K: 2.65e16 * 800^-0.6707 *
        // exp(-17041/(1.9872*800)) = 6.61e9 cm3 mol-1 s-1 = 6.61e6 L mol-1 s-1.
        let m = h2_o2();
        let k = m.steps[0].k(800.0);
        assert!((k - 6.61e6).abs() / 6.61e6 < 0.02, "k = {k:e}");
        // Third-order: 2.8e18 * 800^-0.86 = 8.9e15 cm6 mol-2 s-1 = 8.9e9
        // L2 mol-2 s-1.
        let k3 = m.steps[3].k(800.0);
        assert!((k3 - 8.9e9).abs() / 8.9e9 < 0.02, "k3 = {k3:e}");
    }

    #[test]
    fn critical_pressure_matches_the_two_reaction_identity() {
        let m = h2_o2();
        let t = 800.0;
        let x_h2 = 2.0 / 3.0;
        let expected = 2.0 * m.steps[0].k(t) / m.steps[3].k(t) * 1000.0 * R * t / x_h2;
        let found = m
            .critical_pressure(&mixture(), t, 1e2, 1e6)
            .expect("bracket");
        assert!(
            (found - expected).abs() / expected < 1e-6,
            "{found:e} vs {expected:e}"
        );
        // Sanity: around 100 Torr, well below one atmosphere.
        assert!(found > 1e3 && found < 1e5, "Pc = {found:e} Pa");
        assert!(
            (found / 133.322 - 110.0).abs() < 40.0,
            "Pc = {} Torr",
            found / 133.322
        );
    }

    #[test]
    fn net_branching_flips_sign_across_the_limit() {
        let m = h2_o2();
        let t = 800.0;
        let pc = m.critical_pressure(&mixture(), t, 1e2, 1e6).unwrap();
        let below = m.state_at_pressure(&mixture(), t, pc * 0.5);
        let at = m.state_at_pressure(&mixture(), t, pc);
        let above = m.state_at_pressure(&mixture(), t, pc * 2.0);
        assert_eq!(
            m.branching_report(&below, t).unwrap().verdict,
            BranchVerdict::Explosive
        );
        assert_eq!(
            m.branching_report(&at, t).unwrap().verdict,
            BranchVerdict::Critical
        );
        assert_eq!(
            m.branching_report(&above, t).unwrap().verdict,
            BranchVerdict::Decaying
        );
        let net_at = m.branching_report(&at, t).unwrap().net;
        assert!(net_at.abs() < 1e-3, "net at Pc = {net_at:e}");
    }

    fn chain_config() -> StiffConfig {
        StiffConfig {
            rtol: 1e-9,
            atol: 1e-14,
            h_init: 1e-9,
            h_min: 1e-15,
            h_max: 1e-4,
            max_steps: 200_000,
            newton_tol: 1e-13,
            nonnegative: true,
            ..StiffConfig::default()
        }
    }

    #[test]
    fn chain_grows_below_the_limit_and_dies_above_it() {
        let m = h2_o2();
        let t = 800.0;
        let pc = m.critical_pressure(&mixture(), t, 1e2, 1e6).unwrap();
        for (factor, want_growth) in [(0.5, true), (2.0, false)] {
            let c0 = m.state_at_pressure(&mixture(), t, pc * factor);
            let h0 = c0[m.index("H").unwrap()];
            let run = m.simulate(&c0, 0.0, 2e-3, t, &chain_config()).unwrap();
            let h1 = run.c[m.index("H").unwrap()];
            if want_growth {
                assert!(h1 > 5.0 * h0, "P={factor} Pc: {h0:e} -> {h1:e}");
            } else {
                assert!(h1 < h0 / 5.0, "P={factor} Pc: {h0:e} -> {h1:e}");
            }
            assert!(run.report.steps > 10, "{:?}", run.report);
            // Nothing negative, and the integrator did not hit its budget.
            assert!(run.c.iter().all(|v| *v >= 0.0), "{:?}", run.c);
        }
    }

    #[test]
    fn chain_conserves_hydrogen_and_oxygen_atoms() {
        let m = h2_o2();
        let t = 800.0;
        let pc = m.critical_pressure(&mixture(), t, 1e2, 1e6).unwrap();
        let c0 = m.state_at_pressure(&mixture(), t, pc * 0.5);
        let h_before: f64 = m
            .species
            .iter()
            .enumerate()
            .map(|(i, s)| atoms(s).0 * c0[i])
            .sum();
        let o_before: f64 = m
            .species
            .iter()
            .enumerate()
            .map(|(i, s)| atoms(s).1 * c0[i])
            .sum();
        let run = m.simulate(&c0, 0.0, 2e-3, t, &chain_config()).unwrap();
        let h_after: f64 = m
            .species
            .iter()
            .enumerate()
            .map(|(i, s)| atoms(s).0 * run.c[i])
            .sum();
        let o_after: f64 = m
            .species
            .iter()
            .enumerate()
            .map(|(i, s)| atoms(s).1 * run.c[i])
            .sum();
        assert!(
            (h_after - h_before).abs() / h_before < 1e-9,
            "H {h_before:e} -> {h_after:e}"
        );
        assert!(
            (o_after - o_before).abs() / o_before < 1e-9,
            "O {o_before:e} -> {o_after:e}"
        );
    }

    #[test]
    fn reported_net_matches_the_growth_rate_after_the_radical_transient() {
        // The declared carrier delta must agree with what the ODE actually
        // does once O and OH have reached their quasi-steady state. This is
        // the test that keeps the +2 on the branching step honest.
        let m = h2_o2();
        let t = 800.0;
        let pc = m.critical_pressure(&mixture(), t, 1e2, 1e6).unwrap();
        let c0 = m.state_at_pressure(&mixture(), t, pc * 0.5);
        let cfg = chain_config();
        // The O/OH transient lasts about 1/(k(O+H2)[H2]) ~ 30 us here, so the
        // measurement window starts well after it.
        let a = m.simulate(&c0, 0.0, 1e-3, t, &cfg).unwrap();
        let b = m.simulate(&a.c, 1e-3, 1.2e-3, t, &cfg).unwrap();
        let i = m.index("H").unwrap();
        let measured = (b.c[i] / a.c[i]).ln() / 2e-4;
        let reported = m.branching_report(&b.c, t).unwrap().net;
        // `reported` is the textbook quasi-steady-state factor 2k1[O2] -
        // k2[O2][M]. It is exact at the critical point, but away from it the
        // finite speed of O + H2 (here ~16x the branching rate, not infinite)
        // costs about 12%: the measured mode is slower. A factor-of-two or
        // sign error still fails this bound.
        assert!(
            (measured - reported).abs() / reported.abs() < 0.15,
            "measured {measured:e} vs reported {reported:e}"
        );
    }

    #[test]
    fn absent_carrier_has_no_branching_report() {
        let m = h2_o2();
        let mut c = m.state_at_pressure(&mixture(), 800.0, 1e4);
        c[m.index("H").unwrap()] = 0.0;
        assert!(m.branching_report(&c, 800.0).is_none());
    }
}
