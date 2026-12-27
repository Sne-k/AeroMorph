//! AeroIR: a checked simulation, independent of how it was written
//! and of which solver will run it.

use crate::geometry::Airfoil;

#[derive(Debug, Clone, PartialEq)]
pub struct Case {
    /// The name the wing shape was given in the source.
    pub name: String,
    pub airfoil: Airfoil,
    pub mach: f64,
    /// Angle of attack in radians.
    pub alpha: f64,
    pub outputs: Vec<Quantity>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Quantity {
    /// Lift coefficient.
    Cl,
    /// Drag coefficient, from shock waves only.
    Cd,
    /// Pressure coefficient around the surface.
    Cp,
}
