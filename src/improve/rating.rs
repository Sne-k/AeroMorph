//! AeroMorph's own verdict on a shape, from its airflow and friction calculations.

use super::cst::{self, Weights};
use crate::solver::friction;
use crate::solver::panel::{PANELS_PER_SIDE, Wing};

/// The only one the network knows.
pub const REYNOLDS: f64 = 1e6;
/// Where the disturbed flow is made turbulent.
pub const TRIP: f64 = 0.05;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rating {
    /// Best lift-to-drag ratio over all angles in smooth flow, and in disturbed flow.
    pub smooth: f64,
    pub disturbed: f64,
    /// Nose-up moment coefficient about the quarter chord at zero degrees.
    pub moment: f64,
}

impl Rating {
    pub fn score(&self) -> f64 {
        0.5 * (self.smooth + self.disturbed)
    }
}

pub fn rate(weights: &Weights) -> Option<Rating> {
    let wing = Wing::new(&cst::outline(weights, PANELS_PER_SIDE)).ok()?;
    let best = |trip: Option<f64>| {
        (-4..=24)
            .filter_map(|half| {
                let alpha = (0.5 * f64::from(half)).to_radians();
                let cd = friction::analyze_tripped(&wing, alpha, REYNOLDS, trip).cd?;
                Some(wing.solve_incompressible(alpha).cl / cd)
            })
            .fold(None, |best: Option<f64>, v| {
                Some(best.map_or(v, |b| b.max(v)))
            })
    };
    Some(Rating {
        smooth: best(None)?,
        disturbed: best(Some(TRIP))?,
        moment: wing.moment(0.0),
    })
}

/// The nose-up moment at zero degrees, without the slow part of [`rate`].
pub fn moment(weights: &Weights) -> Option<f64> {
    let wing = Wing::new(&cst::outline(weights, PANELS_PER_SIDE)).ok()?;
    Some(wing.moment(0.0))
}
