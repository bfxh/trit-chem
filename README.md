# trit-chem

Deterministic, dependency-free thermochemistry and reaction engine in Rust.
Built as the chemistry foundation (AE-ENGINE `F0`) for the simulation game: real
elements, real formation energies, reactions ranked by Gibbs energy instead of a
hand-written recipe table.

Status: **0.9.0, public.** 97 tests pass (`cargo test --workspace`).

## What works today

```text
$ cargo run -p trit-chem-cli -- demo
cargo run -p trit-chem-cli -- kiln      # CaCO3 -> CaO + CO2 over temperature
cargo run -p trit-chem-cli -- phase     # ice / liquid / vapour equilibrium vs T
cargo run -p trit-chem-cli -- melt      # NaCl and Fe melting, phase at each T
cargo run -p trit-chem-cli -- boil      # NaCl and Fe boiling / sublimation vs T
cargo run -p trit-chem-cli -- chain limit  # H2/O2 second explosion limit
cargo run -p trit-chem-cli -- chain window # wall loss: first limit and the window
cargo run -p trit-chem-cli -- chain peninsula # both limits from 700 to 1600 K
cargo run -p trit-chem-cli -- chain dilution # both limits vs N2 fraction
cargo run -p trit-chem-cli -- chain run    # stiff SDIRK2 chain simulation

== ranked by standard dG at 298.15 K (kJ per extent unit) ==
 -523.820  2Na(s) + 2H+(aq) -> 2Na+(aq) + H2(g)
 -364.040  2Na(s) + 2H2O(l) -> 2Na+(aq) + 2OH-(aq) + H2(g)
  -79.890  H+(aq) + OH-(aq) -> H2O(l)

== cascade: 2 moves, 2 sweeps, converged=true ==
  +0.02500 mol  2Na(s) + 2H+(aq) -> 2Na+(aq) + H2(g)
  +0.02500 mol  2Na(s) + 2H2O(l) -> 2Na+(aq) + 2OH-(aq) + H2(g)
```

That is the F0 acceptance scenario from the game design: hydrochloric acid is
consumed first, then the remaining sodium reacts with water. Mass and charge are
conserved to machine precision.

Delivered in M0:

| Piece | Content |
| --- | --- |
| Elements | all 118, with Pauling electronegativity, first ionization energy, radius, outer-shell electrons, oxidation states, phase/melt/boil/density |
| Thermodynamics | standard-state H, S, Cp, G; NIST Shomate fits where available, NASA-7 for the GRI radical rows, constant Cp otherwise |
| Species | 61 species (inorganic gases, H/O/OH/HO2/H2O2, metals, oxides, aqueous ions, molten and vapour salt/iron) with dHf/dGf/S at 25 C |
| Activities | Davies ionic-strength correction (switchable to ideal); ionic strength reported by the CLI |
| Reactions | element + charge balance checking, dG/dH/dS, K, reaction quotient |
| Kinetics | Arrhenius rate constants, mass action, fixed-step RK4, adaptive L-stable SDIRK2 for stiff networks, radical chain bookkeeping |
| Equilibrium | forward-only downhill cascade limited by the first exhausted reagent |
| Rules | acid + metal, metal + water, neutralization, combustion, precipitation, displacement, water/salt/metal phase transitions (melt, boil, sublime and the reverse) |
| Redox | 38 half-reactions with E0, Nernst equation, cell potential |
| CLI | `demo`, `check`, `elements`, `thermo`, `kiln`, `phase`, `melt`, `boil`, `chain` |

### Chain reactions

The first stiff-kinetics path in the crate: elementary steps are tagged
initiation / propagation / branching / termination and carry an explicit
`carrier_delta`, and the network is integrated with an L-stable SDIRK2. A four
step H2/O2 skeleton reproduces the second explosion limit:

```text
$ cargo run -p trit-chem-cli -- chain limit
   P/atm       P/Pa      [H2]/M     branch/s       term/s     net 1/s  verdict
   0.020       2026    2.031e-4       1344.6        184.0      1160.5  Explosive
   0.100      10132    1.016e-3       6722.8       4601.2      2121.6  Explosive
   0.150      15199    1.523e-3      10084.3      10352.8      -268.5  Decaying
Pc = 14804.6 Pa = 111.0 Torr = 0.1461 atm
```

`chain window` adds a diffusion-limited wall sink, which brings in the lower
limit as well, so the skeleton has the full peninsula:

```text
$ cargo run -p trit-chem-cli -- chain window
P1 = 1592.8 Pa = 11.9 Torr = 0.0157 atm
P2 = 14648.4 Pa = 109.9 Torr = 0.1446 atm
explosive window: 12-110 Torr (ratio 9.20)
```

`chain peninsula` sweeps both limits over temperature. The window opens above
about 750 K (closed at 700 K in this reduction) and widens fast: 7.6-420 Torr at
900 K, 3.7 Torr-8.4 atm at 1200 K, 2.5 Torr-71 atm at 1600 K.

`chain dilution` is the counter-intuitive one: GRI zeroes the N2 efficiency for
`H + O2 + M`, so replacing half the reactants with nitrogen doubles the second
limit (109.9 -> 220.9 Torr) instead of lowering it. That is GRI's line, not a
claim about nitrogen; `docs/CHAIN.md` §5 spells it out.

`docs/CHAIN.md` carries the derivations (including why the branching step is
`+2`, not `+1`, and why `P1 ∝ 1/R`) and the limits.

## Quick start

```text
cargo test --workspace
cargo run -p trit-chem-cli -- demo
cargo run -p trit-chem-cli -- kiln      # CaCO3 -> CaO + CO2 over temperature
cargo run -p trit-chem-cli -- phase     # ice / liquid / vapour equilibrium vs T
cargo run -p trit-chem-cli -- melt      # NaCl and Fe melting, phase at each T
cargo run -p trit-chem-cli -- boil      # NaCl and Fe boiling / sublimation vs T
cargo run -p trit-chem-cli -- chain steps  # the four H2/O2 rows with k(800 K)
cargo run -p trit-chem-cli -- chain limit  # net branching factor vs pressure; Pc
cargo run -p trit-chem-cli -- chain run    # 0.5 / 1 / 2 Pc through SDIRK2
cargo run -p trit-chem-cli -- thermo "H2O(l)" "NaCl(s)"
cargo run -p trit-chem-cli -- check     # data self-consistency
```

## Honest limits

- **Activity coefficients.** Ions use the Davies equation (a few percent at
  I <= 0.1 M, approximate to ~0.5 M); neutral solutes and gases are ideal.
  Above 0.5 M, Pitzer or SIT is needed and is not implemented.
- **Constant Cp for ions.** Aqueous ions assume Cp = 0, so their temperature
  dependence is flat. Fine near 25 C, wrong near boiling.
- **Phase transitions are partial.** Water (ice Ih / liquid / vapour) and the
  fusion, boiling and sublimation of NaCl and Fe are modelled as separate
  species with both directions in the network; the transition temperature is
  where the model's own condensed-to-gas dG crosses zero rather than a table
  entry. Boiling: NaCl 1738 -> 1788 K (+2.9%), Fe 3134 -> 3003 K (-4.2%).
  Latent heats of vaporisation are within 2.6% (salt) and 2.5% (iron); the
  sublimation enthalpies at 25 C are within 0.2%. No nucleation barrier (no
  supercooled water), no volume change, no polymorphs, and the iron gap is an
  entropy-path error explained in `docs/DESIGN.md` §4.
- **The cascade is not a Gibbs minimiser.** It only moves downhill, one reaction
  at a time, and is path dependent. A White-Johnson-Dantzig element-potential
  solve is the M2 target; see `docs/PAPERS.md`.
- **Stiff integration is deliberately small.** `sdirk2` is L-stable and adaptive
  but second-order with a dense `O(n^3)` LU and a frozen numerical Jacobian, so
  it is for the tens-of-species networks here, not detailed mechanisms. The
  H2/O2 chain skeleton is isothermal and forward-only, lacks HO2 chemistry and
  thermal initiation, and its first limit assumes a spherical vessel whose wall
  removes every H that arrives (`gamma = 1`, an upper bound on the loss). Both
  limits are demonstrations, not safety numbers. See `docs/CHAIN.md`.
- **Element data** comes from mendeleev 1.3.0 (MIT). The build script
  downloads a pinned wheel, verifies its SHA-256 and commits only derived
  facts. The CC BY-SA source used in the first draft has been removed; see
  `docs/DATA.md`.

## Layout

```
crates/trit-chem-core/    engine (std only, no dependencies)
crates/trit-chem-cli/     probe binary
docs/DESIGN.md            model choices, error bands, audit of the v7.1 draft
docs/CHAIN.md             chain bookkeeping, H2/O2 second limit, SDIRK2
docs/PAPERS.md            annotated bibliography
docs/DATA.md              data provenance and regeneration
scripts/                  data generators (run from the repo root)
```

## Regenerating data

```text
python scripts/fetch_elements.py   # pinned mendeleev wheel -> elements.json
python scripts/gen_elements.py     # elements.json -> elements_data.rs
python scripts/fetch_shomate.py    # NIST WebBook -> shomate.json
python scripts/fetch_nasa7.py      # GRI-Mech 3.0 thermo -> nasa7.json (--file for an offline copy)
python scripts/gen_thermo.py       # curated table + shomate.json + nasa7.json -> species_data.rs
cargo test --workspace
```

Licence: MIT OR Apache-2.0, at your option. See `LICENSE`, `LICENSE-APACHE` and `NOTICE.md`.
