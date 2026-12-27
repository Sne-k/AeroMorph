//! AeroMorph: a compiler that understands aerodynamics.
//!
//! Source text goes through `syntax` (is it written correctly?), then
//! `sema` (does it make physical sense?), which produces the cases in `ir`.
//! `solver` runs each case and `plot` draws the result.

pub mod geometry;
pub mod ir;
pub mod plot;
pub mod sema;
pub mod solver;
pub mod syntax;
