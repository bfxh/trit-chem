//! Deterministic, dependency-free thermochemistry and reaction engine.
//!
//! Scope of M0:
//!   * 118 elements with the properties the AE-ENGINE F0 design asks for;
//!   * standard-state thermochemistry at 1 bar / 1 M, with NIST Shomate
//!     temperature dependence where available and constant Cp elsewhere;
//!   * reaction construction with element and charge balance checks;
//!   * dG ranking, mass-action kinetics (Arrhenius + RK4), a
//!     thermodynamically downhill reaction cascade, and radical chain
//!     bookkeeping with an adaptive L-stable SDIRK2 integrator for stiff
//!     networks.
//!
//! Deliberate omissions (see docs/DESIGN.md): Pitzer/SIT activity
//! coefficients, phase equilibrium beyond pure condensed phases, and detailed
//! mechanisms with hundreds of species.
#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod chain;
pub mod element;
pub mod equilibrium;
pub mod formula;
pub mod kinetics;
pub mod reaction;
pub mod redox;
pub mod rules;
pub mod species;
pub mod state;
pub mod stiff;
pub mod thermo;
pub mod wall;

mod elements_data;
mod species_data;

pub use chain::{BranchVerdict, ChainRun, ChainStep, Mechanism};
pub use element::{Element, Phase};
pub use formula::{Formula, FormulaError};
pub use reaction::{Reaction, ReactionError, Term};
pub use species::{Db, SPECIES, Species};
pub use state::{ActivityModel, State};
pub use stiff::{StiffConfig, StiffError, StiffReport, sdirk2};
pub use thermo::{Cp, Nasa7Block, R, ShomateBlock, T0};
pub use wall::WallLoss;

/// Crate version, mirrored into CLI diagnostics.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
