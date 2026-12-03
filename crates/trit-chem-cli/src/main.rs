//! Command-line probes for `trit-chem-core`.

use trit_chem_core::element;
use trit_chem_core::equilibrium;
use trit_chem_core::reaction::{Reaction, Term};
use trit_chem_core::rules;
use trit_chem_core::species::Db;
use trit_chem_core::state::State;
use trit_chem_core::thermo::{R, T0};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cmd = args.first().map(String::as_str).unwrap_or("demo");
    match cmd {
        "demo" => demo(),
        "kiln" => kiln(),
        "phase" => phase(),
        "melt" => melt(),
        "boil" => boil(),
        "check" => check(),
        "chain" => chain(&args[1..]),
        "elements" => {
            for a in &args[1..] {
                match element::by_symbol(a) {
                    Some(e) => println!(
                        "{:>3} {:<3} {:<12} mass={:<10.5} EN={:?} IE1={:?} eV r={:?} pm shells={} ox={:?} zone={}",
                        e.z,
                        e.symbol,
                        e.name,
                        e.mass,
                        e.electronegativity,
                        e.first_ie_ev,
                        e.atomic_radius_pm,
                        e.outer_shell_electrons,
                        e.oxidation_states,
                        e.category
                    ),
                    None => println!("no element: {a}"),
                }
            }
        }
        "thermo" => {
            let db = Db::standard();
            for id in &args[1..] {
                match db.index(id) {
                    Some(i) => {
                        let s = db.get(i);
                        println!(
                            "{:<16} H(298)={:9.2} S(298)={:8.2} G(298)={:9.2}  H(373)={:9.2} G(373)={:9.2}",
                            s.id,
                            s.h(T0),
                            s.s(T0),
                            s.g(T0),
                            s.h(373.15),
                            s.g(373.15)
                        );
                    }
                    None => println!("no species: {id}"),
                }
            }
        }
        other => {
            eprintln!(
                "unknown command {other:?}; use demo | kiln | phase | melt | boil | check | chain | elements | thermo"
            );
            std::process::exit(2);
        }
    }
}

fn demo() {
    let db = Db::standard();
    let ideal = std::env::args().nth(2).as_deref() == Some("ideal");
    let mut st = if ideal {
        State::ideal(&db, T0, 1.0, 1.0)
    } else {
        State::new(&db, T0, 1.0, 1.0)
    };
    println!(
        "activity model: {:?}
",
        st.activity_model
    );
    let na = db.require("Na(s)");
    let hp = db.require("H+(aq)");
    let cl = db.require("Cl-(aq)");
    let water = db.require("H2O(l)");
    st.add(na, 0.10);
    st.add(hp, 0.05);
    st.add(cl, 0.05);
    st.add(water, 55.5);

    let acid = rules::acid_metal(&db, 11, 1).expect("Na + acid rule");
    let wet = rules::metal_water(&db, 11, 1).expect("Na + water rule");
    let neut = rules::neutralization(&db).expect("neutralisation rule");
    let network = [acid, wet, neut];

    println!("== ranked by standard dG at 298.15 K (kJ per extent unit) ==");
    println!("(standard, not the live quotient: products start at zero, so the live");
    println!(" quotient is -inf until the first move -- it is reported per move instead)");
    let mut ranked: Vec<_> = network
        .iter()
        .map(|r| (r.dg_standard(&db, st.t), r))
        .collect();
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
    for (dg, r) in &ranked {
        println!("{dg:9.3}  {}", r.label);
    }

    let before_mass = st.mass_g(&db);
    let before_charge = st.net_charge(&db);
    let rep = equilibrium::relax(&db, &mut st, &network, 64, 1e-12);
    println!(
        "\n== cascade: {} moves, {} sweeps, converged={} ==",
        rep.steps.len(),
        rep.sweeps,
        rep.converged
    );
    for s in &rep.steps {
        println!(
            "{:+10.5} mol  (dG0 {:9.3}, live at move {:9.3})  {}",
            s.extent, s.dg_standard, s.dg_before, s.label
        );
    }

    println!("\n== final composition ==");
    for (i, n) in st.n.iter().enumerate() {
        if *n > 1e-12 {
            println!("{:>10.6} mol  {}", n, db.get(i).id);
        }
    }
    let h = st.n[hp] / st.liquid_l;
    let oh = st.n[db.require("OH-(aq)")] / st.liquid_l;
    // The M0 network has no water autoionisation pair, so H+ and OH- are not
    // tied by Kw. Report pH from whichever is present and say which one.
    let ph = if h > 1e-12 {
        format!("{:.3} (from H+)", -h.log10())
    } else if oh > 1e-12 {
        format!("{:.3} (from OH-, assuming Kw=1e-14)", 14.0 + oh.log10())
    } else {
        "undefined (no H+ or OH-)".to_string()
    };
    let ph2 = st.n[db.require("H2(g)")] * 8.314_462_618_153_24 * st.t / (st.gas_l * 1e-3) / 1e5;
    println!("\npH = {ph}   p(H2) = {ph2:.4} bar");
    println!(
        "ionic strength = {:.4} mol/L   gamma(Na+) = {:.4}   gamma(Cl-) = {:.4}",
        st.ionic_strength(&db),
        st.activity_coefficient(&db, db.require("Na+(aq)")),
        st.activity_coefficient(&db, db.require("Cl-(aq)")),
    );
    println!(
        "mass {:.6} -> {:.6} g (delta {:.2e}); charge {:.3e} -> {:.3e}",
        before_mass,
        st.mass_g(&db),
        st.mass_g(&db) - before_mass,
        before_charge,
        st.net_charge(&db)
    );
}

fn check() {
    let db = Db::standard();
    let mut worst = (0.0_f64, "");
    let mut n = 0;
    for (i, sp) in db.species().iter().enumerate() {
        let Some(tab) = sp.dgf298 else { continue };
        if sp.phase == trit_chem_core::Phase::Aqueous {
            continue;
        }
        let Some(implied) = db.implied_dgf298(i) else {
            println!("{:>16}: no element reference entropy", sp.id);
            continue;
        };
        let err = (implied - tab).abs();
        if err > worst.0 {
            worst = (err, sp.id);
        }
        n += 1;
    }
    println!(
        "checked {n} condensed/gas species; worst |dGcalc - dGtab| = {:.3} kJ/mol ({})",
        worst.0, worst.1
    );
}

fn kiln() {
    let db = Db::standard();
    let rxn = Reaction::new(
        &db,
        "CaCO3(s) -> CaO(s) + CO2(g)",
        vec![
            Term::new(db.require("CaCO3(s,calcite)"), -1.0),
            Term::new(db.require("CaO(s)"), 1.0),
            Term::new(db.require("CO2(g)"), 1.0),
        ],
    )
    .expect("calcination balances");
    println!("{}  (lime kiln)", rxn.label);
    println!(
        "{:>8}  {:>10}  {:>10}  {:>10}",
        "T/K", "dG/kJ", "dH/kJ", "T*dS/kJ"
    );
    for t in [298.15, 600.0, 800.0, 1000.0, 1100.0, 1200.0, 1400.0, 1600.0] {
        println!(
            "{:8.1}  {:10.2}  {:10.2}  {:10.2}",
            t,
            rxn.dg_standard(&db, t),
            rxn.dh_standard(&db, t),
            t * rxn.ds_standard(&db, t) / 1000.0
        );
    }
    let (mut lo, mut hi) = (298.15_f64, 2000.0_f64);
    if rxn.dg_standard(&db, hi) > 0.0 {
        println!("no zero crossing below 2000 K");
        return;
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if rxn.dg_standard(&db, mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    println!("dG0 crosses zero at {:.0} K", 0.5 * (lo + hi));
}

fn phase() {
    let db = Db::standard();
    let (ice, liq, gas) = (
        db.require("H2O(s)"),
        db.require("H2O(l)"),
        db.require("H2O(g)"),
    );
    let net = rules::phase_transitions(&db, &rules::water_pairs(&db));
    println!("1 mol water, 10 L headspace, six phase transitions");
    println!(
        "{:>8}  {:>10}  {:>10}  {:>10}  {:>9}",
        "T/K", "ice/mol", "liq/mol", "gas/mol", "p/bar"
    );
    for t in [
        250.0, 263.15, 273.15, 283.15, 298.15, 323.15, 353.15, 373.15, 400.0, 450.0,
    ] {
        let mut st = State::new(&db, t, 0.018, 10.0);
        st.add(liq, 1.0);
        let rep = equilibrium::relax(&db, &mut st, &net, 128, 1e-14);
        assert!(rep.converged, "{t}: {rep:?}");
        let p = st.n[gas] * R * t / (st.gas_l * 1e-3) / 1e5;
        println!(
            "{:8.2}  {:10.6}  {:10.6}  {:10.6}  {:9.4}",
            t, st.n[ice], st.n[liq], st.n[gas], p
        );
    }
}

fn melt() {
    let db = Db::standard();
    let cases = [
        ("NaCl", 1074.0, 1000.0, 1100.0),
        ("Fe", 1811.15, 1750.0, 1850.0),
    ];
    for (name, tm, below, above) in cases {
        let solid = db.require(&format!("{name}(s)"));
        let liquid = db.require(&format!("{name}(l)"));
        let net = rules::phase_transitions(&db, &[(solid, liquid)]);
        println!("{name}: melting point {tm} K");
        for t in [below, tm, above] {
            let mut st = State::new(&db, t, 1.0, 0.0);
            st.add(solid, 1.0);
            let rep = equilibrium::relax(&db, &mut st, &net, 16, 1e-14);
            assert!(rep.converged, "{name} {t}: {rep:?}");
            println!(
                "  {:7.1} K  solid {:.4}  liquid {:.4}",
                t, st.n[solid], st.n[liquid]
            );
        }
    }
}

/// Boiling and sublimation: the temperature where each condensed-to-gas dG
/// reaches zero (that is the normal boiling point, because the gas side sits at
/// 1 bar) and the vapour pressure the same dG predicts below it.
fn boil() {
    let db = Db::standard();
    let cases = [
        (
            "NaCl",
            1738.0,
            [800.0, 1074.0, 1300.0, 1500.0, 1738.0, 2000.0, 2500.0],
        ),
        (
            "Fe",
            3134.0,
            [1500.0, 1811.15, 2000.0, 2500.0, 3000.0, 3134.0, 3500.0],
        ),
    ];
    for (name, tb, grid) in cases {
        let (solid, liquid, gas) = (
            db.require(&format!("{name}(s)")),
            db.require(&format!("{name}(l)")),
            db.require(&format!("{name}(g)")),
        );
        let vap = Reaction::new(
            &db,
            "vap",
            vec![Term::new(liquid, -1.0), Term::new(gas, 1.0)],
        )
        .unwrap();
        let sub = Reaction::new(
            &db,
            "sub",
            vec![Term::new(solid, -1.0), Term::new(gas, 1.0)],
        )
        .unwrap();
        // dG falls monotonically with T for a condensed-to-gas pair, so a
        // bisection on the sign change is enough.
        let crossing = |r: &Reaction| {
            let (mut lo, mut hi) = (400.0, 6000.0);
            for _ in 0..60 {
                let mid = (lo + hi) / 2.0;
                if r.dg_standard(&db, mid) > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            (lo + hi) / 2.0
        };
        println!(
            "{name}: measured Tb {tb} K, model Tb {:.1} K ({:+.1}%)",
            crossing(&vap),
            (crossing(&vap) - tb) / tb * 100.0
        );
        println!(
            "{:>8}  {:>9}  {:>9}  {:>9}  {:>12}  {:>12}",
            "T/K", "dG_vap", "dH_vap", "dG_sub", "p_liq/bar", "p_sol/bar"
        );
        for t in grid {
            let (dg_v, dg_s) = (vap.dg_standard(&db, t), sub.dg_standard(&db, t));
            let p = |dg: f64| (-dg * 1000.0 / (R * t)).exp();
            println!(
                "{:8.1}  {:9.2}  {:9.2}  {:9.2}  {:12.3e}  {:12.3e}",
                t,
                dg_v,
                vap.dh_standard(&db, t),
                dg_s,
                p(dg_v),
                p(dg_s)
            );
        }
    }
}

fn chain(args: &[String]) {
    use trit_chem_core::chain::mechanisms;
    use trit_chem_core::stiff::StiffConfig;

    let m = &mechanisms::H2_O2;
    m.validate()
        .expect("built-in mechanism must be well formed");
    let sub = args.first().map(String::as_str).unwrap_or("limit");
    let t: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(800.0);
    let mix = [("H2", 2.0 / 3.0), ("O2", 1.0 / 3.0)];

    match sub {
        "steps" => {
            println!("mechanism: {} at {t} K", m.name);
            println!("carrier:   {}", m.carrier);
            println!("species:   {}", m.species.join(", "));
            println!("source:    {}", m.source);
            println!();
            println!(
                "{:<3} {:<24} {:<12} {:>11} {:>11} {:>6} {:>9}  source",
                "#", "step", "role", "k(T)", "A", "n", "Ea/cal"
            );
            for (i, s) in m.steps.iter().enumerate() {
                let eq: String = s
                    .reactants
                    .iter()
                    .map(|(name, nu)| {
                        if *nu == 1.0 {
                            (*name).to_string()
                        } else {
                            format!("{nu} {name}")
                        }
                    })
                    .collect::<Vec<_>>()
                    .join(" + ");
                let prod: String = s
                    .products
                    .iter()
                    .map(|(name, nu)| {
                        if *nu == 1.0 {
                            (*name).to_string()
                        } else {
                            format!("{nu} {name}")
                        }
                    })
                    .collect::<Vec<_>>()
                    .join(" + ");
                println!(
                    "{:<3} {:<24} {:<12} {:>11.3e} {:>11.3e} {:>6.2} {:>9.0}  {}",
                    i + 1,
                    format!("{eq} -> {prod}"),
                    s.role.label(),
                    s.k(t),
                    s.a,
                    s.n,
                    s.ea_cal,
                    s.source
                );
                println!("    carrier delta: {:+.0}", s.carrier_delta);
            }
            println!("\n{}", m.notes);
        }
        "limit" => {
            println!("H2/O2 net branching factor at {t} K, H2:O2 = 2:1\n");
            println!(
                "{:>8} {:>10} {:>11} {:>12} {:>12} {:>11}  verdict",
                "P/atm", "P/Pa", "[H2]/M", "branch/s", "term/s", "net 1/s"
            );
            for p_atm in [0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0] {
                let p = p_atm * 101_325.0;
                let c = m.state_at_pressure(&mix, t, p);
                let rep = m.branching_report(&c, t).expect("carrier present");
                println!(
                    "{:8.3} {:10.0} {:11.3e} {:12.1} {:12.1} {:11.1}  {:?}",
                    p_atm,
                    p,
                    c[m.index("H2").unwrap()],
                    rep.branching,
                    rep.termination,
                    rep.net,
                    rep.verdict
                );
            }
            let pc = m.critical_pressure(&mix, t, 1e2, 1e6).expect("bracket");
            println!(
                "\nPc = {pc:.1} Pa = {:.1} Torr = {:.4} atm",
                pc / 133.322,
                pc / 101_325.0
            );
            println!("below Pc the H pool grows; above it H + O2 + M wins and the chain dies.");
        }
        "dilution" => {
            use trit_chem_core::wall::{WallLoss, peninsula, with_wall};

            let radius: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(2.5);
            let mw = with_wall(*m, WallLoss::h2_o2(radius));
            println!("N2 dilution of H2:O2 = 2:1 at 800 K, sphere r = {radius} cm\n");
            println!(
                "{:>7} {:>8} {:>8} {:>11} {:>11} {:>10}  window",
                "x_N2", "x_H2", "x_O2", "P1/Torr", "P2/Torr", "P2/P1"
            );
            for f in [0.0, 0.1, 0.25, 0.5, 0.75, 0.9] {
                let x_h2 = 2.0 / 3.0 * (1.0 - f);
                let x_o2 = 1.0 / 3.0 * (1.0 - f);
                let mix = [("H2", x_h2), ("O2", x_o2), ("N2", f)];
                match peninsula(&mw, &mix, 800.0) {
                    Some((p1, p2)) => println!(
                        "{:7.2} {:8.3} {:8.3} {:11.1} {:11.1} {:10.2}  open",
                        f,
                        x_h2,
                        x_o2,
                        p1 / 133.322,
                        p2 / 133.322,
                        p2 / p1
                    ),
                    None => println!(
                        "{:7.2} {:8.3} {:8.3} {:>11} {:>11} {:>10}  closed",
                        f, x_h2, x_o2, "-", "-", "-"
                    ),
                }
            }
            println!("\nGRI-Mech 3.0 zeroes the O2 and N2 efficiencies for H + O2 + M,");
            println!("so nitrogen is not a third body here: dilution lowers the reactant");
            println!("partial pressures but leaves M = [H2], which raises both limits.");
        }
        "peninsula" => {
            use trit_chem_core::wall::{WallLoss, peninsula, with_wall};

            let radius: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(2.5);
            let mw = with_wall(*m, WallLoss::h2_o2(radius));
            println!("H2/O2 explosion peninsula, H2:O2 = 2:1, sphere r = {radius} cm\n");
            println!(
                "{:>6} {:>11} {:>11} {:>10}  window",
                "T/K", "P1/Torr", "P2/Torr", "P2/P1"
            );
            for k in 0..=18 {
                let tk = 700.0 + 50.0 * k as f64;
                match peninsula(&mw, &mix, tk) {
                    Some((p1, p2)) => println!(
                        "{tk:6.0} {:11.1} {:11.1} {:10.2}  open",
                        p1 / 133.322,
                        p2 / 133.322,
                        p2 / p1
                    ),
                    None => println!("{tk:6.0} {:>11} {:>11} {:>10}  closed", "-", "-", "-"),
                }
            }
            println!("\nBelow the closing temperature no pressure explodes: wall loss");
            println!("(1/P) and third-body loss (P^2) overlap before branching wins.");
        }
        "window" => {
            use trit_chem_core::wall::{WallLoss, crossing, with_wall};

            let radius: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(2.5);
            let tw: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(800.0);
            let mw = with_wall(*m, WallLoss::h2_o2(radius));
            println!("H2/O2 chain with wall loss at {tw} K, H2:O2 = 2:1, sphere r = {radius} cm\n");
            println!(
                "{:>8} {:>9} {:>10} {:>10} {:>10} {:>11}  verdict",
                "P/Pa", "P/Torr", "branch/s", "term/s", "wall/s", "net 1/s"
            );
            for p in [
                100.0, 300.0, 600.0, 1_000.0, 1_500.0, 2_000.0, 3_000.0, 5_000.0, 8_000.0,
                12_000.0, 14_804.6, 20_000.0, 30_000.0, 50_000.0, 101_325.0,
            ] {
                let c = mw.state_at_pressure(&mix, tw, p);
                let rep = mw.branching_report(&c, tw).expect("carrier present");
                let c_total: f64 = c.iter().sum();
                let wall = mw.wall.map_or(0.0, |w| w.rate(tw, c_total));
                println!(
                    "{:8.0} {:9.1} {:10.1} {:10.1} {:10.1} {:11.1}  {:?}",
                    p,
                    p / 133.322,
                    rep.branching,
                    rep.termination - wall,
                    wall,
                    rep.net,
                    rep.verdict
                );
            }
            let p1 = crossing(&mw, &mix, tw, 10.0, 5_000.0);
            let p2 = crossing(&mw, &mix, tw, 5_000.0, 1e6);
            match (p1, p2) {
                (Some(p1), Some(p2)) => {
                    println!(
                        "\nP1 = {p1:.1} Pa = {:.1} Torr = {:.4} atm",
                        p1 / 133.322,
                        p1 / 101_325.0
                    );
                    println!(
                        "P2 = {p2:.1} Pa = {:.1} Torr = {:.4} atm",
                        p2 / 133.322,
                        p2 / 101_325.0
                    );
                    println!(
                        "explosive window: {:.0}-{:.0} Torr (ratio {:.2})",
                        p1 / 133.322,
                        p2 / 133.322,
                        p2 / p1
                    );
                    println!(
                        "outside the window the H pool decays: wall loss below P1, H + O2 + M above P2."
                    );
                }
                _ => println!("\nno wall bracket: the mechanism has no first limit at this radius"),
            }
        }
        "run" => {
            let pc = m.critical_pressure(&mix, t, 1e2, 1e6).expect("bracket");
            println!("SDIRK2 integration of the 4-step H2/O2 mechanism at {t} K");
            println!("Pc = {pc:.1} Pa; seed [H] = 1e-9 M\n");
            println!(
                "{:>6} {:>7} {:>11} {:>11} {:>11} {:>11} {:>11} {:>12}",
                "P/Pc", "t/ms", "[H]", "[O]", "[OH]", "[H2O]", "[HO2]", "steps"
            );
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
            for factor in [0.5, 1.0, 2.0] {
                let p = pc * factor;
                let mut c = m.state_at_pressure(&mix, t, p);
                let mut prev = 0.0;
                for target in [2.5e-4, 5.0e-4, 1.0e-3, 2.0e-3] {
                    let run = m.simulate(&c, prev, target, t, &cfg).expect("simulation");
                    c = run.c;
                    let g = |name: &str| c[m.index(name).unwrap()];
                    println!(
                        "{:6.2} {:7.3} {:11.3e} {:11.3e} {:11.3e} {:11.3e} {:11.3e} {:>6} (+{} rej)",
                        factor,
                        target * 1e3,
                        g("H"),
                        g("O"),
                        g("OH"),
                        g("H2O"),
                        g("HO2"),
                        run.report.steps,
                        run.report.rejected
                    );
                    prev = target;
                }
                println!();
            }
        }
        other => {
            eprintln!(
                "unknown chain subcommand {other:?}; use steps | limit | window [r_cm] [T] | peninsula [r_cm] | dilution [r_cm] | run [T]"
            );
            std::process::exit(2);
        }
    }
}
