//! Supersonic airflow by shock-expansion theory.
//!
//! Where a surface turns into the air, a shock wave raises the pressure. Where it
//! turns away, the air expands smoothly and the pressure falls. On a wing made of
//! flat faces this is exact for air without friction, as long as the shock waves
//! stay attached to the nose and the air stays supersonic.

use super::{Method, PressurePoint, Solution, SolveError};
use crate::geometry::Diamond;

const GAMMA: f64 = 1.4; // air
/// Plotted points on each of the four faces, minus one.
const STEPS_PER_FACE: usize = 10;

pub fn solve(shape: &Diamond, mach: f64, alpha: f64) -> Result<Solution, SolveError> {
    let slope = shape.face_angle();
    let free = Flow {
        mach,
        pressure: 1.0,
    };
    let cp = |flow: Flow| 2.0 / (GAMMA * mach * mach) * (flow.pressure - 1.0);

    // The front faces turn the air by their slope, less or more by the tilt of the
    // wing. The rear faces then turn it back by twice the slope.
    let upper_front = free.turn(slope - alpha)?;
    let upper_rear = upper_front.turn(-2.0 * slope)?;
    let lower_front = free.turn(slope + alpha)?;
    let lower_rear = lower_front.turn(-2.0 * slope)?;
    let [uf, ur, lf, lr] = [upper_front, upper_rear, lower_front, lower_rear].map(cp);

    // Push across and along the chord. Each face covers half of it.
    let across = 0.5 * (lf + lr - uf - ur);
    let along = 0.5 * slope.tan() * (uf + lf - ur - lr);
    let (sin, cos) = alpha.sin_cos();

    let face = |from: f64, to: f64, cp: f64| {
        (0..=STEPS_PER_FACE).map(move |i| PressurePoint {
            x: from + (to - from) * i as f64 / STEPS_PER_FACE as f64,
            cp,
        })
    };
    Ok(Solution {
        cl: across * cos - along * sin,
        cd: Some(across * sin + along * cos),
        pressure: face(1.0, 0.5, lr)
            .chain(face(0.5, 0.0, lf))
            .chain(face(0.0, 0.5, uf))
            .chain(face(0.5, 1.0, ur))
            .collect(),
        method: Method::ShockExpansion,
    })
}

/// Supersonic air. The pressure is relative to the undisturbed air ahead.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Flow {
    pub mach: f64,
    pub pressure: f64,
}

impl Flow {
    /// The flow after following a surface that turns by `angle` radians:
    /// positive is into the air, negative is away from it.
    pub fn turn(self, angle: f64) -> Result<Flow, SolveError> {
        if angle > 0.0 {
            self.compress(angle)
        } else {
            self.expand(-angle)
        }
    }

    fn compress(self, angle: f64) -> Result<Flow, SolveError> {
        let detached = SolveError::ShockDetached { mach: self.mach };
        let steepest = steepest_attached_shock(self.mach);
        if angle >= deflection(self.mach, steepest) {
            return Err(detached);
        }
        // A steeper shock turns the air further, up to the steepest attached one.
        let shock = bisect((1.0 / self.mach).asin(), steepest, |shock| {
            deflection(self.mach, shock) < angle
        });

        let normal2 = (self.mach * shock.sin()).powi(2);
        let after2 = (1.0 + 0.5 * (GAMMA - 1.0) * normal2)
            / (GAMMA * normal2 - 0.5 * (GAMMA - 1.0))
            / (shock - angle).sin().powi(2);
        if after2 <= 1.0 {
            return Err(detached);
        }
        Ok(Flow {
            mach: after2.sqrt(),
            pressure: self.pressure * (1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (normal2 - 1.0)),
        })
    }

    fn expand(self, angle: f64) -> Result<Flow, SolveError> {
        const FASTEST: f64 = 50.0;
        let target = expansion_angle(self.mach) + angle;
        if target >= expansion_angle(FASTEST) {
            return Err(SolveError::ExpandedTooFar);
        }
        let mach = bisect(self.mach, FASTEST, |mach| expansion_angle(mach) < target);
        let warmth = |mach: f64| 1.0 + 0.5 * (GAMMA - 1.0) * mach * mach;
        Ok(Flow {
            mach,
            pressure: self.pressure
                * (warmth(self.mach) / warmth(mach)).powf(GAMMA / (GAMMA - 1.0)),
        })
    }
}

/// How far a shock at angle `shock` turns the air.
fn deflection(mach: f64, shock: f64) -> f64 {
    let m2 = mach * mach;
    let turned = 2.0 / shock.tan() * (m2 * shock.sin().powi(2) - 1.0);
    (turned / (m2 * (GAMMA + (2.0 * shock).cos()) + 2.0)).atan()
}

/// The angle of the shock that turns the air as far as possible.
fn steepest_attached_shock(mach: f64) -> f64 {
    let m2 = mach * mach;
    let g = GAMMA + 1.0;
    let root = (g * (g * m2 * m2 / 16.0 + 0.5 * (GAMMA - 1.0) * m2 + 1.0)).sqrt();
    ((0.25 * g * m2 - 1.0 + root) / (GAMMA * m2)).sqrt().asin()
}

/// The Prandtl-Meyer function: the turn that speeds air up from Mach 1 to `mach`.
fn expansion_angle(mach: f64) -> f64 {
    let g = ((GAMMA + 1.0) / (GAMMA - 1.0)).sqrt();
    let s = (mach * mach - 1.0).max(0.0).sqrt();
    g * (s / g).atan() - s.atan()
}

/// Finds where `is_below` changes from true to false between `low` and `high`.
fn bisect(mut low: f64, mut high: f64, is_below: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if is_below(middle) {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}
