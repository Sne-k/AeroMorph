//! Runs a case with the method that suits its speed.

pub mod panel;
pub mod shock;

use std::fmt;

use crate::geometry::Airfoil;
use crate::ir::Case;

#[derive(Debug, Clone, PartialEq)]
pub struct Solution {
    pub cl: f64,
    /// Drag from shock waves. `None` where the method cannot give any drag.
    pub cd: Option<f64>,
    /// Points in outline order: first the lower surface from the trailing edge
    /// forwards, then as many on the upper surface from the leading edge back.
    pub pressure: Vec<PressurePoint>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PressurePoint {
    pub x: f64,
    pub cp: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub enum SolveError {
    /// Air speeds up to the speed of sound somewhere on a subsonic wing.
    LocallySupersonic { mach: f64 },
    /// The nose turns the air too sharply for the shock wave to stay attached,
    /// or the shock slows the air to below the speed of sound.
    ShockDetached { mach: f64 },
    /// The air would have to turn further than it can expand.
    ExpandedTooFar,
    /// No method handles this shape at this speed.
    Unsupported,
    /// The equations have no usable solution.
    Singular,
}

impl fmt::Display for SolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::LocallySupersonic { mach } => write!(
                f,
                "at mach {mach} the air goes supersonic over part of this wing, which this solver cannot handle; try a lower mach or a smaller alpha"
            ),
            Self::ShockDetached { mach } => write!(
                f,
                "at mach {mach} this wing is too blunt or too tilted for the shock wave to stay attached to its nose, which this solver needs; try a higher mach, a thinner wing or a smaller alpha"
            ),
            Self::ExpandedTooFar => write!(
                f,
                "the air cannot turn sharply enough to follow this wing; try a thinner wing or a smaller alpha"
            ),
            Self::Unsupported => write!(f, "no solver handles this wing shape at this speed"),
            Self::Singular => write!(
                f,
                "the airflow equations could not be solved for this shape"
            ),
        }
    }
}

impl std::error::Error for SolveError {}

pub fn solve(case: &Case) -> Result<Solution, SolveError> {
    match case.airfoil {
        Airfoil::Naca(shape) if case.mach < 1.0 => panel::solve(&shape, case.mach, case.alpha),
        Airfoil::Diamond(shape) if case.mach > 1.0 => shock::solve(&shape, case.mach, case.alpha),
        _ => Err(SolveError::Unsupported),
    }
}
