//! AeroMorph: a compiler that understands aerodynamics.
//!
//! Source text goes through `syntax` (is it written correctly?), then
//! `sema` (does it make physical sense?), which produces the cases in `ir`.
//! `solver` runs each case and `plot` draws the result.
//!
//! `app` is a window on the same solvers, for exploring without writing files.

pub mod airfoil_file;
pub mod app;
pub mod geometry;
pub mod improve;
pub mod ir;
pub mod plot;
pub mod sema;
pub mod solver;
mod spline;
pub mod syntax;
