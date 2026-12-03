# Changelog

## 0.9.0 (2026-12-03) - the radicals enter the library

### Added

- `Cp::Nasa7`: NASA-7 polynomials (7 coefficients, two ranges) as a second
  temperature model next to Shomate. Shomate has no `T^4` term, so the format
  every combustion mechanism ships cannot be squeezed into it.
- Five species rows taken from GRI-Mech 3.0's own thermo section:
  `H(g)`, `O(g)`, `OH(g)`, `HO2(g)`, `H2O2(g)`. `hf298`/`s298`/`dgf298` are
  evaluated from those fits at 298.15 K, so the `dGf` consistency gate is exact
  instead of a rounding contest. 56 -> 61 species.
- `scripts/fetch_nasa7.py` (network, or `--file` for a local `gri30.yaml`)
  and `data/external/nasa7.json`.

### Verified

- H and S are continuous across the 1000 K seam to better than 0.05 kJ/mol and
  0.5 J/(mol K) for all five rows. The first version referenced each range to
  its own 298.15 K value and put a 0.09 kJ/mol step in H for the O atom: the
  ranges carry slightly different `a6`. Both are now anchored to the range that
  contains 298.15 K.
- `Cp(H2O2, 298.15 K) = 42.4 J/(mol K)` and `Cp(H2O2, 1000 K) = 61.4`, i.e. a
  real heat capacity, not a constant.
- Bond-energy cross-check from the new rows: `H2O2 -> 2 OH` costs 214.6 kJ/mol
  and `HO2 -> H + O2` costs 205.4 kJ/mol, the peroxide O-O and the H-O2 bond
  strengths.

### Notes

- The chain mechanism still uses the four-step skeleton; these rows exist so a
  peroxide branch can be added with a defensible reverse rate
  (`dGf(H2O2)` was the missing input). That is the next step, not this one.

## 0.8.0 (2026-12-03) - the inert diluent, and GRI's N2 quirk

### Added

- `N2` is a tracked species in the H2/O2 mechanism, so a run can carry a diluent
  instead of assuming the vessel is all reactants. No step touches it and the
  atom bookkeeping counts it as carrying nothing, but it sets the total
  concentration and therefore the pressure seen by the wall model.
- CLI `chain dilution [radius_cm]`: both limits against the N2 fraction at 800 K.

### Verified

| x_N2 | P1/Torr | P2/Torr |
| ---: | ---: | ---: |
| 0.00 | 11.9 | 109.9 |
| 0.25 | 13.7 | 146.9 |
| 0.50 | 16.6 | 220.9 |
| 0.75 | 23.2 | 443.0 |
| 0.90 | 36.3 | 1109.3 |

- Halving the reactants with N2 **doubles** `P2` (109.9 -> 220.9 Torr), because
  GRI's reaction-33 line zeroes N2 and O2 and leaves `M = [H2]`: half the `[H2]`
  means twice the total concentration at the crossing. The test pins the factor
  at 2 within 5%.
- `P1` rises by `sqrt(2)` (11.9 -> 16.6 Torr), pinned to 10%: branching is linear
  in `[O2]`, wall loss is not.
- At 90% N2 the window is still open, 36-1109 Torr.

### Notes

The quirk belongs to GRI's efficiency line, not to nitrogen: real N2 does
stabilize HO2, and a mechanism with `N2/1.0` would move the other way. That is
why the table is explicit and sourced. See `docs/CHAIN.md` §5.

## 0.7.1 (2026-12-03) - the explosion peninsula over temperature

### Added

- `wall::peninsula` - both limits at once, or `None` when the window is closed.
  A single bracket cannot find them: `f(P)` changes sign twice, so a bracket
  spanning both crossings has the same sign at its ends. The scan walks a
  logarithmic grid from 1 Pa to 1e8 Pa for the rising crossing, then bisects
  downward for the falling one.
- CLI `chain peninsula [radius_cm]`: the pair from 700 to 1600 K in 50 K steps.

### Verified

| T/K | P1/Torr | P2/Torr | width |
| ---: | ---: | ---: | ---: |
| 750 | 18.1 | 45.2 | 2.5x |
| 800 | 11.9 | 109.9 | 9.2x |
| 900 | 7.6 | 420 | 55x |
| 1200 | 3.7 | 6407 | 1722x |
| 1600 | 2.5 | 53846 | 21900x |

- `P1` falls with temperature (`k38` grows) and `P2` rises faster, so the window
  widens monotonically; tests pin both directions at 800 -> 900 K.
- The window closes below about 750 K: at 700 K no pressure in range has a
  positive net factor. That is the four-step reduction losing the HO2/H2O2
  low-temperature branch, not a property of H2/O2; the test pins the closure so
  a future mechanism change cannot hide it.

## 0.7.0 (2026-12-03) - the first explosion limit

### Added

- **`wall`** - diffusion-limited loss of H at a spherical vessel wall:
  `k_w = D_mix (pi/R)^2`, with `D_mix` from Chapman-Enskog on GRI-Mech's own
  Lennard-Jones parameters (H 2.05 A / 145 K, H2 2.92 A / 38 K,
  O2 3.458 A / 107.4 K) and Neufeld's `(1,1)` collision integral.
  `WallLoss::h2_o2(r)`, `wall::with_wall`, `wall::crossing`.
- `Mechanism.wall: Option<WallLoss>` - wall-free mechanisms keep the 0.6.0
  numbers exactly; `derivatives_into` and `branching_report` add the wall term
  only when it is set.
- CLI `chain window [radius_cm] [T]`: the f(P) sweep with branch / third-body /
  wall columns, and both roots.

### Verified

- 800 K, H2:O2 = 2:1, sphere r = 2.5 cm: **P1 = 1593 Pa = 11.9 Torr**,
  **P2 = 14648 Pa = 109.9 Torr**, explosive window 12-110 Torr (ratio 9.2).
- The wall moves P2 by about 1% (14805 -> 14648 Pa): `k_w` there is ~100 1/s
  against ~9800 1/s of third-body loss, so the new term perturbs the upper
  limit and owns the lower one.
- `D(H in 2:1 H2/O2) = 11.3 cm2/s` at 800 K, 1 atm. Tests pin `D ~ 1/P`,
  `k_w ~ 1/R^2` (exact) and `P1 ~ 1/R` (10%).
- Simulation: 2 ms from a 1e-9 M H seed - 0.5 P1 shrinks the pool below 0.5x,
  mid-window grows more than 10x, 2 P2 decays more than 100x.

### Limits

`gamma = 1` (a perfect absorber) is an upper bound on the loss, so a real wall
gives a lower `P1`; only H is lost; sphere geometry; the bath is frozen at 2:1;
continuum diffusion. `P1` demonstrates the mechanism, not a vessel rating.
Still no third limit: that needs the energy equation.

## 0.6.0 (2026-12-03) - chain reactions and a stiff integrator

### Added

- **`stiff::sdirk2`** - two-stage, second-order, L-stable SDIRK2 (Alexander,
  `gamma = 1 - 1/sqrt(2)`), with step-doubling error control, simplified Newton
  on a frozen numerical Jacobian, dense LU with partial pivoting, and optional
  non-negativity clamping. Built for radical networks whose fastest mode is
  nanoseconds against a millisecond window, where fixed-step RK4 is unusable.
- **`chain`** - elementary steps tagged initiation / propagation / branching /
  termination with an explicit `carrier_delta`; `validate`, `step_rates`,
  `derivatives_into`, `branching_report`, `state_at_pressure`,
  `critical_pressure` and `simulate` on the stiff integrator.
- **`mechanisms::H2_O2`** - a reduced four-step H2/O2 skeleton (GRI-Mech 3.0
  reactions 2, 3, 33 and 38) that reproduces the second explosion limit.
- CLI `chain steps | limit | run [T]`; `docs/CHAIN.md`; DESIGN section 5.

### Decisions that carry numbers

- The branching step `H + O2 -> O + OH` carries `delta = +2`, not `+1`: one
  event plus `O + H2` and two `OH + H2` turns one H into three. Counting the
  naive "radicals out minus in" gives +1 and **half** the critical pressure.
  The declaration is pinned against the ODE by
  `reported_net_matches_the_growth_rate_after_the_radical_transient`.
- The third-body efficiencies are GRI's own line (`O2 0, H2O 0, CO 0.75,
  CO2 1.5, C2H6 1.5, N2 0, AR 0`), so in a pure H2/O2 mixture `M = [H2]`;
  this is what puts Pc at 111 Torr rather than 55 Torr.
- Away from criticality the quasi-steady `f` overstates the true growth mode by
  about 12% at 0.5 Pc, because `O + H2` runs at only ~16x the branching rate.
  At `f = 0` the correction vanishes, so Pc is exact for the mechanism; the
  test bound is 15%.

### Verified

- Pc(800 K, H2:O2 = 2:1) = **14804.6 Pa = 111.0 Torr = 0.1461 atm**, with the
  net branching factor changing sign across it.
- 2 ms from a 1e-9 M H seed: 68x growth at 0.5 Pc, flat at 1.0 Pc, six orders of
  decay at 2.0 Pc.
- `stiff` tests: analytic decay, eigenvalues -1/-2000, fast eigenvalue -1e6 not
  limiting the step, Robertson to 1e5 s (mass to 1e-9, non-negative, y3 -> 1),
  tolerance consistency.
- Workspace: 85 tests pass; `cargo fmt --check`, clippy `-D warnings` and
  `scripts/module_budget.py` clean.

### Fixed

- `Cargo.toml` and the README now say `MIT OR Apache-2.0`, matching `NOTICE.md`
  and the `LICENSE-APACHE` file restored in 253263a; the manifests had been left
  at MIT-only.

### Limits

- Isothermal, constant volume, forward-only; HO2 is a terminal sink; no thermal
  initiation, no wall termination (so no first limit), no third limit, no
  fall-off, no transport. Pc is a reduced-mechanism demonstration, not a safety
  number.
- SDIRK2 is second order with dense `O(n^3)` LU and a frozen Jacobian: fine for
  tens of species, not for detailed mechanisms.

## 0.5.1 (2026-11-01) - boiling test batch; the entropy integral was the defect

### Fixed

- **`S(T)` is now integrated analytically over each fitted range it crosses.**
  The 48-point Simpson pass used a fixed interval count between 298.15 K and T, so
  its nodes moved with T and S wobbled by ~1 J/(mol K) between neighbouring
  temperatures. Measured consequence: `d ln p_sat / d(1/T)` was 2.9% off
  `-dH_vap/R` at 1400 K and **8.3% at 1800 K** for molten NaCl. The segment sum
  agrees to 0.002% and the test pins it at 0.1%. Per-block `G` constants cancel
  between segments, so no fit is evaluated outside its own range.
- Supersedes the 0.5.0 bullet that recorded the segmented integral as rejected:
  it was closer to the converged value than the single pass (+0.05 against
  -0.11 J/(mol K) at 1738 K), but neither variant is node-stable, and neither is
  what ships now.

### Added

- `tests/vapor.rs` went from 6 to 15 tests: monotone `p_sat` sweep to 2800 K,
  exactly 1 bar at the bisected boiling point, Clausius-Clapeyron slope against
  the latent heat, sublimation identity over a 24-point sweep, both directions of
  a pair straddling zero, bitwise-identical cascade when the same path runs twice,
  vapour amount independent of pool size, nothing moves without matter, and a
  shared NaCl+Fe network conserving Na/Cl/Fe atoms to 1e-12.
- `trit-chem-cli boil` prints `dH_vap` alongside `dG`.
- Defect found by the monotonicity sweep and recorded instead of tuned away:
  above the last fitted range the polynomial runs free, so `NaCl(s)` (its only fit
  ends at 1073 K) gives a **falling** vapour pressure - 77.1 bar at 2972 K down to
  39.2 bar at 3566 K, i.e. dS < 0. Nothing shipped uses that region; the fix is an
  upper plateau mirroring the lower bridge.

### Verified

- Readings re-taken under the analytic integral: NaCl Tb 1788 K (+2.9% against
  1738 K), Fe Tb 3003 K (-4.2% against 3134 K); latent heats unchanged,
  dH_vap(1738) = 166.50 and dH_vap(3134) = 358.69 kJ/mol. `Fe(l)` anchors
  re-derived with it (S298 8.761, dGf 8.792); `NaCl(l)` unchanged.
- The two mutation falsifications from 0.5.0 were re-run after each change; the
  Clapeyron test is the new one that discriminates the numerical scheme.

### Changed

- `bfxh/trit-chem` is **public** now (A126, user decided 2026-11-01). Checked
  before flipping: no credentials (the only 48+ base64-shaped strings are SHA-256
  digests and PyPI URLs), no local absolute paths in tracked files, licences
  already MIT-compatible. Anonymous API returns 200.

## 0.5.0 (2026-11-01) — boiling and sublimation of the salt and the metal

### Fixed

- **NIST scientific notation is parsed.** `fetch_shomate.py` carried an exponent
  helper that no call site used, so cells rendered as `-1.884667×10-8` were read
  as `-1.884667` plus two stray integers: the value truncated by up to eight
  orders of magnitude *and* every later column shifted. `shomate.json` held
  truncated liquid fits for Al2O3, CaO, Fe, SiO2 and Zn; nothing shipped was
  wrong only because phase filtering discarded those blocks until boiling needed
  a liquid fit. The parser now requires exactly one value per fitted range and
  drops the block otherwise. Falsified: re-fetching with the old parser fails
  `iron_melts_near_1811_k_with_the_measured_latent_heat` and
  `cascade_keeps_the_phase_that_is_stable`.
- **Heat capacity is no longer extrapolated as a polynomial below a fit's
  range.** `Cp(Fe gas, 298.15 K)` came out 79 J/(mol K) against the real 25.15,
  `Cp(NaCl liquid, 298.15 K)` 428 against 70.4 at the fit's own lower edge.
  `gen_thermo.py` prepends a constant-Cp bridge (298.15 K to the first fit)
  whenever a row's backward extrapolation misses that boundary value by more
  than 25%; the bridge constant is what makes `H` meet the published fit exactly
  at the seam. Falsified: with the bridge disabled the new data-shape gate goes
  red.

### Added

- `NaCl(g)` and `Fe(g)` species rows. `NaCl(l)` and `Fe(l)` now take their Cp
  shape from NIST's own liquid fits (1074-2500 K and 1809-3133 K) instead of a
  constant taken at the melting point, with the fusion anchors re-derived.
- `rules::phase_transitions` replaces `fusion_transitions` and
  `water_transitions`: one helper emitting both directions of any `(a, b)` phase
  pair, with `rules::water_pairs` for the three water pairs.
- `trit-chem-cli boil`: model boiling point, dG of vaporisation and sublimation,
  and the vapour pressure they imply.
- `scripts/derive_liquid_anchors.py` recomputes the `NaCl(l)` / `Fe(l)`
  `dHf`/`S`/`dGf` anchors from the fetched fits plus the measured latent heat, so
  the two hand-embedded rows stay recomputable instead of folklore.
- `tests/vapor.rs` (6 tests) plus `thermo::tests::no_row_extrapolates_a_runaway_
  heat_capacity_down_to_298_k` as a data-shape gate.
- Rejected experiment, recorded: splitting the entropy integral at every range
  edge. Against a 4000-slice reference (molten NaCl, 1738 K) the single 48-point
  pass is out by +0.05 J/(mol K) and the split by -0.11, because each segment's
  endpoint still samples the block claiming the boundary. The simpler code stays.

### Verified

| quantity | model | reference |
| --- | ---: | ---: |
| NaCl Tb (dG_vap = 0) | 1791 K (+3.1%) | 1738 K |
| NaCl dH_vap(1738 K) | 166.5 kJ/mol | 171 |
| NaCl dH_sub(298.15 K) | 229.7 kJ/mol | 229.7 |
| Fe Tb (dG_vap = 0) | 3001 K (-4.3%) | 3134 K |
| Fe dH_vap(3134 K) | 358.7 kJ/mol | 349.9 |
| Fe dH_sub(298.15 K) | 415.5 kJ/mol | 416.3 |
| dG_sub - (dG_fus + dG_vap) | < 1e-9 kJ | identity |
| 1 mol NaCl(l) in 1000 L | all vapour at 1900 K; stops at p_sat within 2% at 1200 K | - |

NaCl and Fe melting readings are unchanged (dG_fus still brackets 1074 K and
1811.15 K, dH_fus 28.0 and 13.8 kJ/mol) and the water validation table in
`docs/DESIGN.md` §4 still passes.

### Known gap

Iron's solid entropy path lands 8.0 J/(mol K) below the absolute entropy of the
fit that covers it (engine 84.2 against 92.2 at 1811 K), because NIST publishes
five overlapping solid ranges; the liquid row inherits the offset through its
fusion anchor, which is most of the -4.3% on iron's boiling point. See
`docs/DATA.md` and DESIGN §4.

## 0.4.0 (2026-10-31) — salt and metal melting; Shomate phase filter

### Fixed

- **Shomate fits are filtered by phase.** A NIST page for a solid also lists its
  liquid and gas fits; the generator kept them all, so above the melting point
  the "solid" species used liquid Cp and the phase change silently vanished.
  `gen_thermo.py` now keeps only the fits matching the species phase, and
  `tests/fusion.rs` pins the solid Cp just below melting.

### Added

- `NaCl(l)` and `Fe(l)`, derived from the measured heats of fusion
  (28.0 kJ/mol at 1074 K; 13.8 kJ/mol at 1811 K). Published 298 K liquid values
  are extrapolations that disagree with those enthalpies, so they are replaced
  by values anchored at the melting point.
- `rules::fusion_transitions` and `trit-chem-cli melt`.

### Verified

- NaCl: dG_fus > 0 at 1073 K, < 0 at 1075 K, dH_fus = 28.0 kJ/mol.
- Fe: dG_fus > 0 at 1810 K, < 0 at 1812 K, dH_fus = 13.8 kJ/mol.
- Cascade keeps the stable phase 50 K on either side of both melting points.
- Mutation: changing the NaCl liquid Cp from 70.4 to 100.0 fails two tests.

## 0.3.0 (2026-10-31) — water phase transitions

### Added

- `H2O(s)` (ice Ih) and the six water transitions as reactions
  (`rules::water_transitions`): melting/freezing, evaporation/condensation,
  sublimation/deposition. Both directions are present because the cascade only
  moves downhill.
- `trit-chem-cli phase`: equilibrium composition of 1 mol water in a 10 L
  headspace from 250 to 450 K.
- `tests/phase.rs`: ice stable below 0 C, liquid above, melting bracketed within
  0.3 K, saturation pressure at five temperatures, triple-point pressure,
  transition enthalpies.

### Verified

- p_sat: 0.0317 bar at 25 C (ref 0.03169), 0.9988 at 100 C (ref 1.01325),
  triple point 0.0061 bar (ref 0.00611).
- dH_fus = 6.01 kJ/mol (ref 6.008), dH_vap ~ 40.7 (ref 40.66).

### Notes

- Ice is not stable at 298 K, so its dGf(298.15) is anchored to the measured
  melting point rather than extrapolated. The dGf recomputation check still
  passes.
- Limits: ice Ih only, no volume change, no supercooling.

## 0.2.1 (2026-10-31) — Shomate boundary fix, lime-kiln demo

### Fixed

- `H(T)-H(298.15)` no longer subtracts a same-block value at 298.15 K. Each NIST
  block is already referenced to 298.15; the old code extrapolated the block
  covering T back to 298.15 and produced a step at every range boundary
  (CO2 at 1200 K: 3.1 kJ/mol).
- `S(T)-S(298.15)` is now integrated as `integral Cp/T` (48-point Simpson)
  instead of subtracting block entropies, for the same reason. Matches
  NIST-JANAF S(1000 K) for CO2 and H2O(g) within 0.1 J/(mol K).

### Added

- `CaO(s)` (NBS 25 C values + NIST Shomate fit).
- `trit-chem-cli kiln`: CaCO3 -> CaO + CO2 over 298-1600 K. dG(298) = +130.4
  kJ/mol, zero crossing at 1073 K, endothermic throughout.
- `tests/calcination.rs`: standard values, monotone dG, crossing bracket,
  entropy check against JANAF.

## 0.2.0 (2026-10-31) — ionic-strength activity coefficients

### Added

- `ActivityModel::{Ideal, Davies}`; `State` defaults to Davies.
- `State::ionic_strength()` and `State::activity_coefficient()`; the CLI prints
  both the ionic strength and the coefficients.
- `tests/activity.rs`: Davies reproduces measured NaCl mean activity
  coefficients (0.965 / 0.902 / 0.778 at 0.001 / 0.01 / 0.1 M); the correction
  cancels exactly in the acid reaction and shifts the water reaction by
  `4 RT ln(gamma)`; both models reach the same final state in the F0 scenario.

### Changed

- `solve_extent` no longer assumes Q is monotone: it scans 32 points for the
  first sign change and bisects inside that bracket (activity coefficients make
  Q non-monotone for high-charge ions).

### Known limits

- Davies is good to I <= 0.1 M, indicative to 0.5 M, unusable above; Pitzer/SIT
  is the next step.
- A is fixed at the 25 C value (0.509); at 100 C this costs ~20% in
  log10(gamma).
- Neutral solutes have no salting-out term.

## 0.1.1 (2026-10-31) — element source and licence

### Changed

- Element table rebuilt from **mendeleev 1.3.0** (MIT, (c) Lukasz Mentel) instead
  of Bowserinator/Periodic-Table-JSON (**CC BY-SA 3.0**). ShareAlike would have
  propagated into this MIT repository and into downstream game code.
- `scripts/fetch_elements.py` downloads a pinned wheel, verifies its SHA-256
  (`76f41576...218d1c`) and reads the SQLite database without installing the
  package. Only derived facts are committed (`data/external/elements.json`);
  the MIT notice is kept in `data/external/MENDELEEV-LICENSE`.
- Ionization energies are now taken directly in eV (no kJ/mol conversion).
- `phase_298` is derived from melting/boiling points; subliming elements with no
  melting point (carbon) are classified solid.
- Oxidation states remain a curated CRC overlay because mendeleev's main set is
  sparse for some metals (Cu: [2] only). Generation asserts that mendeleev's
  main set is a subset of the overlay; Se/Te gained +2 from that check.

### Added

- `tests/data_license.rs`: the MIT notice, the pinned hash and the absence of
  the CC BY-SA file are now test-enforced.

### Data deltas worth knowing

- Null coverage after the swap: electronegativity 33, first IE 10, radius 28,
  melting point 17, boiling point 30 (mostly superheavy elements).
- Densities for gases are g/cm3 (e.g. H = 8.2e-5), same unit as before.

## 0.1.0 (2026-10-31) — M0

First slice of the chemistry foundation for AE-ENGINE F0.

### Added

- `trit-chem-core`: 118-element table, formula parser, Shomate/constant-Cp
  thermochemistry, balance-checked reactions, dG/dH/dS/K, downhill reaction
  cascade, Arrhenius + RK4 kinetics, rule-based candidate reactions, 38
  reduction half-reactions with Nernst.
- `trit-chem-cli`: `demo` (F0 acceptance scenario), `check` (data
  self-consistency), `elements`, `thermo`.
- Data generators: `gen_elements.py`, `fetch_shomate.py`, `gen_thermo.py`,
  `module_budget.py`.

### Verified

- 2Na + 2H+ -> 2Na+ + H2: **-523.82 kJ per extent** (-261.91 per mol Na).
- 2Na + 2H2O -> 2Na+ + 2OH- + H2: **-364.04 kJ per extent** (-182.02 per mol Na).
- H+ + OH- -> H2O: -79.89 kJ.
- Cascade consumes HCl first, then water; mass and charge conserved.
- `dGf` recomputed from `dHf`, `S` and element references for 33 species:
  worst deviation 0.65 kJ/mol (AgCl(s), source rounding).

### Corrections to the design draft

- The draft's `-402 / -368 kJ` for the two sodium reactions do not reproduce;
  see `docs/DESIGN.md` §4.
- "Standard electrode potential" is a half-reaction property, not an element
  property (`redox::HALF_REACTIONS`).
- "Valence electrons" for d-block elements is not the outer-shell population;
  both are stored separately.

### Retracted during development

- An earlier draft of `docs/DESIGN.md` claimed that using `dG = dH - T*S`
  instead of anchoring at `dGf` would break electrolyte reactions by
  ~19 kJ/mol. Mutation testing showed the per-species offset cancels in
  charge-balanced reactions (reaction-level difference 0.03 kJ/mol). The anchor
  is still required for per-species correctness; the claim was narrowed.

### Known gaps

Listed in `README.md` and `docs/DESIGN.md` §6: no activity coefficients, zero
ion Cp, no phase transitions, forward-only cascade, non-stiff RK4, data licence
gate before publishing.
