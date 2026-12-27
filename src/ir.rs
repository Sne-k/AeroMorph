//! AeroIR: a checked simulation, independent of how it was written
//! and of which solver will run it.

use crate::geometry::Airfoil;

/// One thing to calculate, in the order the source asks for it.
#[derive(Debug, Clone, PartialEq)]
pub enum Run {
    Single(Case),
    Sweep(Sweep),
}

/// One or more wings, each tried at the same angles so they can be compared.
#[derive(Debug, Clone, PartialEq)]
pub struct Sweep {
    /// Angles of attack in radians, increasing.
    pub alphas: Vec<f64>,
    pub wings: Vec<SweptWing>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct SweptWing {
    pub name: String,
    pub airfoil: Airfoil,
    pub mach: f64,
    pub outputs: Vec<Quantity>,
}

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
