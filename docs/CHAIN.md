# Chain reactions: both explosion limits

`chain.rs` adds radical chain bookkeeping and a reduced H2/O2 mechanism;
`stiff.rs` adds the implicit integrator that makes the simulation possible.
This document records the numbers, their sources, and what the model
deliberately does not answer.

## 1. Vocabulary

A chain reaction carries itself with a small population of radicals, the
**chain carriers**. Four roles, in the usual kinetics vocabulary:

| role | definition | example in this mechanism |
| --- | --- | --- |
| initiation | stable molecules -> carriers | not present (the caller seeds H) |
| propagation | consumes a carrier, returns a carrier | `O + H2 -> H + OH` |
| branching | one carrier event leaves more than one | `H + O2 -> O + OH` |
| termination | carrier -> stable molecule | `H + O2 + M -> HO2 + M` |

The **net branching factor** is the per-carrier exponential rate

```text
f = sum(rate_i * delta_i) / [carrier]      [1/s]
```

where `delta_i` is the declared carrier change of step `i`. `f > 0` means the
carrier pool grows exponentially (chain explosion), `f < 0` means it decays,
and `f = 0` is the critical condition that produces an explosion limit.

`delta_i` is an explicit field, not a rule derived from the role label. A
mechanism author declares it and has to justify it, the same way a CHEMKIN
mechanism comment does. Section 3 shows why the naive count is wrong here by a
factor of two.

## 2. The mechanism

Four elementary steps, forward only, isothermal, constant volume:

| # | step | role | A | n | Ea (cal/mol) | k(800 K) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| 1 | `H + O2 -> O + OH` | branching, delta +2 | 2.650e16 | -0.6707 | 17041 | 6.620e6 L/(mol s) |
| 2 | `O + H2 -> H + OH` | propagation, delta 0 | 3.870e4 | 2.700 | 6260 | 5.199e7 L/(mol s) |
| 3 | `OH + H2 -> H2O + H` | propagation, delta 0 | 2.160e8 | 1.510 | 3430 | 6.041e8 L/(mol s) |
| 4 | `H + O2 + M -> HO2 + M` | termination, delta -1 | 2.800e18 | -0.860 | 0 | 8.923e9 L2/(mol2 s) |

`A` values are transcribed in the source's own cm-based units (cm3 for
bimolecular, cm6 for termolecular). `ChainStep::k` converts to mol/L with one
factor `1e-3` per concentration beyond the first, so the numbers above are
directly comparable to CHEMKIN output while staying auditable against the
source line.

Third-body efficiencies are GRI-Mech 3.0's for reaction 33:

```text
O2 0.00   H2O 0.00   CO 0.75   CO2 1.50   C2H6 1.50   N2 0.00   AR 0.00
```

Unlisted species count as 1.0, so H2 counts 1.0. CO, CO2 and C2H6 are not in
the reduced species list. In a pure H2/O2 mixture the effective third body is
therefore `[H2] + [H] + [O] + [OH] + [HO2]`; the radical terms are ~1e-6 of
`[H2]` at the states used here and are kept in the sum rather than dropped.

## 3. Why one branching event leaves +2 H

Stoichiometry, not hand-waving. Take one `H + O2 -> O + OH` event, one
`O + H2 -> H + OH` (to consume the O), and two `OH + H2 -> H2O + H` (to
consume both OH):

```text
        H + O2     -> O + OH
        O + H2     -> H + OH
   2 x (OH + H2    -> H2O + H)
-----------------------------------------
        H + O2 + 3 H2 -> 3 H + 2 H2O
```

Atom count: left H = 1 + 6 = 7, right H = 3 + 4 = 7; O = 2 on both sides.
One H entering leaves three H behind: **net +2 per branching event**.

The quasi-steady-state algebra says the same thing. With O and OH at steady
state, `r2 = k38[O2][H]` and `r3 = 2 k38[O2][H]`, so the H production is
`r2 + r3 = 3 k38[O2][H]`, the branching consumption is `k38[O2][H]`, and the
net is `2 k38[O2][H] - k33[O2][M][H]`. Counting the step as +1 would predict
half the pressure of the limit.

This is why the test
`reported_net_matches_the_growth_rate_after_the_radical_transient` exists: it
compares the declared bookkeeping against `d ln[H]/dt` measured by the ODE
after the O/OH transient (about 30 us here). The measured mode is 12% below
the reported factor at 0.5 Pc; section 4 explains why that gap is expected and
why it does not move the critical pressure.

## 4. The second limit

Setting `f = 0`:

```text
2 k38 [O2] = k33 [O2] [M]     ->     [M]c = 2 k38 / k33
```

At 800 K, `k38/k33 = 7.420e-4 mol/L`, so `[M]c = 1.484e-3 mol/L`. With
`x_H2 = 2/3` and `M = [H2]`, the total concentration is `2.226e-3 mol/L` and

```text
Pc = 14804 Pa = 111.0 Torr = 0.1461 atm
```

which is the textbook scale of the H2/O2 second limit near 800 K (~100 Torr).
`trit-chem-cli chain limit` sweeps the pressure:

| P/atm | branching 1/s | termination 1/s | net 1/s | verdict |
| ---: | ---: | ---: | ---: | --- |
| 0.02 | 1344.6 | 184.0 | +1160.5 | explosive |
| 0.05 | 3361.4 | 1150.3 | +2211.1 | explosive |
| 0.10 | 6722.8 | 4601.2 | +2121.6 | explosive |
| 0.15 | 10084.3 | 10352.8 | -268.5 | decaying |
| 0.20 | 13445.7 | 18404.9 | -4959.2 | decaying |
| 0.50 | 33614.2 | 115030.5 | -81416.3 | decaying |

The net factor is not monotonic in pressure. At low pressure the branching
term dominates and `f` grows linearly with P; as termination (quadratic in P
through `[O2][M]`) catches up, `f` turns over and crosses zero at Pc.

**The gap between `f` and the true growth rate.** `f` is the zero-frequency
quasi-steady-state factor. The actual linear mode is the eigenvalue of the
3-species radical system, and because `O + H2` runs at only ~16x the branching
rate, its finite speed costs about 12% at 0.5 Pc: `f = 2455 1/s` against a
measured `d ln[H]/dt = 2171 1/s`. At `f = 0` the correction vanishes
identically, so **Pc is exact for this mechanism**. The test tolerance is 15%,
which still rejects a factor-of-two or a sign error.

**The first limit is in §5.** The 0.6.0 skeleton had no wall, so `f` had one
zero. A real vessel loses H to the wall; that sink turns the same `f(P)` into a
two-limit curve, and 0.7.0 adds it.

**No third limit.** The model is isothermal; the thermal-explosion branch that
closes the peninsula at high pressure requires the energy equation, which this
crate does not integrate.

## 5. The first limit: wall loss

A vessel is a sink as well as a volume. H atoms that reach the wall recombine
there, and at low pressure that loss outruns branching, so the chain dies below
a pressure `P1` and only lives between `P1` and `P2`.

**The model.** A sphere of radius `R` whose wall removes every arriving H
(`gamma = 1`, the strongest possible sink). The slowest diffusion mode of a
sphere decays at `D (pi/R)^2`, so the wall is a pseudo-first-order loss:

```text
k_w(T, c) = D_mix(T, p) * (pi/R)^2
```

`D_mix` is Chapman-Enskog with GRI-Mech's own Lennard-Jones parameters for H,
H2 and O2 (transport section of `gri30.yaml`: 2.05 A / 145 K, 2.92 A / 38 K,
3.458 A / 107.4 K) and Neufeld's `(1,1)` collision integral. Nothing is fitted:
`D` is computed, `k_w` follows from geometry, and `P1` falls out of the same
`f = 0` that gave `P2`.

At 800 K and 1 atm, `D_H = 11.3 cm^2/s`; in a sphere of radius 2.5 cm,
`k_w = 17.8 1/s` at 1 atm, scaling as `1/P` because `D` does. With branching
linear in `P` and wall loss falling as `1/P`:

```text
f(P) = 2 k38 [O2] - k33 [O2] [M] - k_w(P)
```

has two zeros, one rising and one falling. At 800 K, H2:O2 = 2:1, r = 2.5 cm:

| quantity | value |
| --- | ---: |
| `P1` (wall loss = branching) | 1593 Pa = 11.9 Torr |
| `P2` (third body = branching) | 14648 Pa = 109.9 Torr |
| explosive window | 11.9 - 109.9 Torr (ratio 9.2) |

The wall moves `P2` by about 1% (14805 -> 14648 Pa) because `k_w` there is
~100 1/s against ~9800 1/s of third-body loss. That is the check that the new
term is a perturbation at the upper limit and the whole story at the lower one.

Scaling laws the tests pin:

- `P1 ∝ 1/R`: doubling the radius halves `k_w` and halves `P1` (pinned to 10%).
- `P1 ∝ 1/sqrt(k38)`: a slower branching step lowers the first limit, which is
  why weak mixtures are harder to ignite at low pressure.
- `k_w ∝ 1/P` and `k_w ∝ 1/R^2`, both exact to `1e-9`.

**The peninsula vs temperature.** `chain peninsula` sweeps both limits:

| T/K | P1/Torr | P2/Torr | width |
| ---: | ---: | ---: | ---: |
| 750 | 18.1 | 45.2 | 2.5x |
| 800 | 11.9 | 109.9 | 9.2x |
| 900 | 7.6 | 420 | 55x |
| 1200 | 3.7 | 6407 | 1722x |
| 1600 | 2.5 | 53846 | 21900x |

`P1` falls because `k38` grows with temperature; `P2` rises because the branching
rate grows faster than the third-body step. Below about 750 K the window closes:
at 700 K no pressure in 1 Pa - 1e8 Pa has a positive net factor. That closure is
a property of the four-step reduction, not of H2/O2 - the real system keeps a
low-temperature branch alive through HO2 and H2O2 chemistry (`HO2 + H2`,
`H2O2 + M`), which this skeleton deliberately lacks. Read the map as "where this
reduction explodes", not as a phase diagram of hydrogen combustion.

**Mixture and dilution.** GRI-Mech 3.0 zeroes the O2 and N2 efficiencies for
`H + O2 + M` (`O2/ .00/ H2O/ .00/ CO/ .75/ CO2/1.50/ C2H6/1.50/ N2/ .00/
AR/ .00/`), so in an H2/O2/N2 mixture the effective third body is just H2.
Replacing half the reactants with N2 halves `[H2]`, which doubles the total
concentration at the second limit and therefore doubles `P2`; `P1` rises by
`sqrt(2)` because branching is linear in `[O2]` while wall loss is not.

| x_N2 | P1/Torr | P2/Torr | width |
| ---: | ---: | ---: | ---: |
| 0.00 | 11.9 | 109.9 | 9.2x |
| 0.25 | 13.7 | 146.9 | 10.7x |
| 0.50 | 16.6 | 220.9 | 13.3x |
| 0.75 | 23.2 | 443.0 | 19.1x |
| 0.90 | 36.3 | 1109.3 | 30.6x |

`chain dilution` prints the sweep. The counter-intuitive part is a property of
GRI's efficiency line, not of nitrogen: real N2 does collisionally stabilize
HO2, and a mechanism with `N2/1.0` would move the other way. That is why the
mechanism carries an explicit, sourced efficiency table and why the diluent is
a tracked species rather than a footnote.

**What this model does not model.** `gamma = 1` is an upper bound: a seasoned
or coated wall is less effective, which *lowers* `P1`; only H is lost (O, OH
and HO2 also recombine, but H carries the chain); sphere geometry (a cylinder
has eigenvalue `(2.4048/R)^2`, ~0.59 of the sphere's, so the same radius gives
a lower `P1`); the bath stays at its initial 2:1 composition; continuum
diffusion (the mean free path at `P1` is a few microns against a centimetre
vessel). `P1` here demonstrates the mechanism; it is not a vessel rating.

## 6. The integrator

`stiff.rs` implements Alexander's two-stage SDIRK2:

- `gamma = 1 - 1/sqrt(2)`, second order, A- and L-stable; the fast radical
  modes are damped instead of forcing `dt` below their lifetime.
- Each stage is solved by a simplified Newton iteration with a Jacobian frozen
  at the start of the step and refreshed by central differences. The linear
  solve is a dense LU factorisation with partial pivoting.
- Step control is step doubling: one full step against two half steps, error
  estimate `(y_half2 - y_full) / 3`, scaled by `atol + rtol*|y|`. Growth is
  capped at 2x per accepted step, shrink at 0.5x per rejected one.
- `nonnegative` clamps negative concentrations to zero after each accepted
  step; concentrations are the only quantities this crate integrates.

Costs and limits, stated rather than implied: three stage pairs per attempted
step, dense `O(n^3)` LU, numerical Jacobian, no event detection, no dense
output. It is built for the tens-of-species networks in this crate, not for
detailed mechanisms with hundreds of species.

Verification in `stiff.rs` (5 tests):

| test | what it pins |
| --- | --- |
| analytic decay | 1e-8 relative error on `y' = -y` over 10 s |
| two-mode stiff system | eigenvalues -1 and -2000, both components to 1e-8 |
| fast eigenvalue -1e6 | implicit step is not limited by stability; <2000 steps where explicit needs ~5e6 |
| Robertson | mass conserved to 1e-9, all components non-negative, y3 -> 1, <2e4 steps to t = 1e5 s |
| tolerance consistency | loose vs tight rtol agree to 1e-4 |

## 7. What the model does not answer

- **Thermal initiation.** The caller seeds the carrier; there is no
  `H2 + M -> 2 H + M`, so no ignition delay. Wall loss exists (§5) but only for
  H and only as a perfect absorber.
- **HO2 chemistry.** HO2 is a terminal sink. `HO2 + H2`, `H2O2` formation and
  decomposition, and the chain-propagation role of HO2 are absent.
- **Reverse reactions, fall-off, Troe.** All steps are forward and the
  third-body step is a plain three-body rate. No pressure-dependent fall-off.
- **Energy equation.** Isothermal, constant volume. No adiabatic compression,
  no thermal runaway, no flame.
- **Transport.** Well-mixed cell only.

Consequently `P1` and `P2` here are reduced-mechanism demonstrations, not design
or safety correlations for real hardware.

## 8. Sources

**GRI-Mech 3.0** — G. P. Smith, D. M. Golden, M. Frenklach, N. W. Moriarty,
B. Eiteneer, M. Goldenberg, C. T. Bowman, R. K. Hanson, S. Song,
W. C. Gardiner, Jr., V. V. Lissianski, Z. Qin.
<http://combustion.berkeley.edu/gri-mech/>
Reactions 2, 3, 33 and 38, transcribed from `grimech30.dat` (version 3.0,
1999-07-30) and cross-checked against Cantera's `data/gri30.yaml`. Efficiency
line for reaction 33: `O2/ .00/ H2O/ .00/ CO/ .75/ CO2/1.50/ C2H6/1.50/
N2/ .00/ AR/ .00/`.
The rate constants are published scientific values; no GRI-Mech file is
redistributed in this repository.

**Transport data** — the Lennard-Jones parameters for H, H2 and O2 are GRI-Mech
3.0's own transport section (`gri30.yaml`, `transport:` block); the `(1,1)`
collision integral is Neufeld's correlation: E. A. Neufeld, A. R. Janzen,
R. A. Aziz, *Empirical equations to calculate 16 of the transport collision
integrals for the Lennard-Jones potential*, J. Chem. Phys. 57, 1100 (1972).
The mixture rule and the `0.0018583` prefactor are the standard Chapman-Enskog
form: R. B. Bird, W. E. Stewart, E. N. Lightfoot, *Transport Phenomena*, 2nd
ed., Wiley (2002), eq. (17.3-16).

**SDIRK2** — R. Alexander, *Diagonally implicit Runge-Kutta methods for
stiff ODEs*, SIAM J. Numer. Anal. 14, 1006 (1977).
**Stiff integration practice** — E. Hairer, G. Wanner, *Solving Ordinary
Differential Equations II: Stiff and Differential-Algebraic Problems*,
2nd ed., Springer (1996).
**Robertson test** — H. H. Robertson, *Numerical integration of systems of
stiff ordinary differential equations with sparse Jacobians*, in
*Numerical Analysis* (ed. R. K. Willoughby), Plenum (1966).

## 9. Reproduce

```text
cargo run -p trit-chem-cli -- chain steps          # the four rows and k(800 K)
cargo run -p trit-chem-cli -- chain limit          # f(P) sweep and Pc
cargo run -p trit-chem-cli -- chain window         # wall loss, P1, P2, the window
cargo run -p trit-chem-cli -- chain window 5.0     # same in a 10 cm diameter sphere
cargo run -p trit-chem-cli -- chain peninsula      # both limits from 700 to 1600 K
cargo run -p trit-chem-cli -- chain dilution       # both limits vs N2 fraction
cargo run -p trit-chem-cli -- chain run            # SDIRK2 at 0.5 / 1 / 2 Pc
```

`chain run` output at 800 K, 2 ms (seed `[H] = 1e-9 M`):

| P/Pc | [H] final | ratio |
| ---: | ---: | ---: |
| 0.5 | 6.83e-8 | 68x growth |
| 1.0 | 8.79e-10 | flat after the induction dip |
| 2.0 | 5.21e-16 | 6 orders of decay |
