//! Subsonic airflow by the vortex panel method (Kuethe and Chow).
//!
//! The outline is split into short straight panels. Each carries a sheet of
//! tiny vortices, whose strengths are chosen so that no air crosses the surface
//! and the flow leaves the trailing edge smoothly.
//!
//! Friction is ignored, so there is no drag and no stall.

use std::f64::consts::PI;
use std::fmt;

use crate::geometry::Point;
use crate::ir::Case;

/// Panels on each of the upper and lower surfaces.
const PANELS_PER_SIDE: usize = 100;

#[derive(Debug, Clone, PartialEq)]
pub struct Solution {
    pub cl: f64,
    /// One value per panel, in outline order: the lower surface from the trailing
    /// edge forwards, then the upper surface from the leading edge back.
    pub pressure: Vec<PressurePoint>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PressurePoint {
    pub x: f64,
    pub cp: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub enum SolveError {
    /// Air speeds up to the speed of sound somewhere on the surface.
    LocallySupersonic { mach: f64 },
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
            Self::Singular => write!(
                f,
                "the airflow equations could not be solved for this shape"
            ),
        }
    }
}

impl std::error::Error for SolveError {}

/// Runs a case, including the effect of air compressing at higher speeds.
pub fn solve(case: &Case) -> Result<Solution, SolveError> {
    let outline = case.airfoil.outline(PANELS_PER_SIDE);
    let mut solution = solve_incompressible(&outline, case.alpha)?;

    // Prandtl-Glauert: slightly squeezable air strengthens every pressure change.
    let factor = 1.0 / (1.0 - case.mach.powi(2)).sqrt();
    solution.cl *= factor;
    for point in &mut solution.pressure {
        point.cp *= factor;
    }

    let lowest = solution
        .pressure
        .iter()
        .map(|p| p.cp)
        .fold(f64::INFINITY, f64::min);
    if case.mach > 0.0 && lowest < critical_cp(case.mach) {
        return Err(SolveError::LocallySupersonic { mach: case.mach });
    }
    Ok(solution)
}

/// The pressure coefficient at which air reaches the speed of sound.
fn critical_cp(mach: f64) -> f64 {
    const GAMMA: f64 = 1.4; // air
    let m2 = mach * mach;
    let ratio = (2.0 + (GAMMA - 1.0) * m2) / (GAMMA + 1.0);
    2.0 / (GAMMA * m2) * (ratio.powf(GAMMA / (GAMMA - 1.0)) - 1.0)
}

/// Solves the flow around any closed outline with a chord of 1. The points run from
/// the trailing edge along the lower surface, then back along the upper one.
pub fn solve_incompressible(outline: &[Point], alpha: f64) -> Result<Solution, SolveError> {
    let panels: Vec<Panel> = outline
        .windows(2)
        .map(|ends| Panel::new(ends[0], ends[1]))
        .collect();
    let n = panels.len();

    // One row per panel saying that no air crosses it. The unknowns are the
    // vortex strengths at the n + 1 outline points.
    let mut matrix = vec![vec![0.0; n + 1]; n + 1];
    let mut along = vec![vec![0.0; n + 1]; n];
    let mut rhs = vec![0.0; n + 1];
    for (i, target) in panels.iter().enumerate() {
        for (j, source) in panels.iter().enumerate() {
            let influence = if i == j {
                Influence::OWN
            } else {
                source.influence_on(target)
            };
            matrix[i][j] += influence.normal[0];
            matrix[i][j + 1] += influence.normal[1];
            along[i][j] += influence.tangent[0];
            along[i][j + 1] += influence.tangent[1];
        }
        rhs[i] = (target.angle - alpha).sin();
    }
    // Kutta condition: the flow leaves the trailing edge smoothly.
    matrix[n][0] = 1.0;
    matrix[n][n] = 1.0;

    let strengths = solve_linear(matrix, rhs).ok_or(SolveError::Singular)?;

    let pressure = panels
        .iter()
        .zip(&along)
        .map(|(panel, row)| {
            let induced: f64 = row.iter().zip(&strengths).map(|(a, g)| a * g).sum();
            let speed = (panel.angle - alpha).cos() + induced;
            PressurePoint {
                x: panel.middle.x,
                cp: 1.0 - speed * speed,
            }
        })
        .collect();

    // Kutta-Joukowski: lift is proportional to the total circulation.
    let circulation: f64 = panels
        .iter()
        .zip(strengths.windows(2))
        .map(|(panel, ends)| 0.5 * (ends[0] + ends[1]) * panel.length)
        .sum();
    Ok(Solution {
        cl: 4.0 * PI * circulation,
        pressure,
    })
}

struct Panel {
    start: Point,
    middle: Point,
    length: f64,
    angle: f64,
}

/// The air speed one panel causes at the middle of another, per unit of vortex
/// strength at its start and at its end.
struct Influence {
    normal: [f64; 2],
    tangent: [f64; 2],
}

impl Influence {
    /// A panel's effect on itself.
    const OWN: Self = Self {
        normal: [-1.0, 1.0],
        tangent: [PI / 2.0, PI / 2.0],
    };
}

impl Panel {
    fn new(start: Point, end: Point) -> Self {
        let (dx, dy) = (end.x - start.x, end.y - start.y);
        Self {
            start,
            middle: Point {
                x: start.x + 0.5 * dx,
                y: start.y + 0.5 * dy,
            },
            length: dx.hypot(dy),
            angle: dy.atan2(dx),
        }
    }

    /// The letters follow Kuethe and Chow, "Foundations of Aerodynamics".
    fn influence_on(&self, target: &Panel) -> Influence {
        let (dx, dy) = (
            target.middle.x - self.start.x,
            target.middle.y - self.start.y,
        );
        let (sin_j, cos_j) = self.angle.sin_cos();
        let (sin_t, cos_t) = (target.angle - 2.0 * self.angle).sin_cos();
        let s = self.length;

        let a = -dx * cos_j - dy * sin_j;
        let b = dx * dx + dy * dy;
        let (c, d) = (target.angle - self.angle).sin_cos();
        let e = dx * sin_j - dy * cos_j;
        let f = (1.0 + s * (s + 2.0 * a) / b).ln();
        let g = (e * s).atan2(b + a * s);
        let p = dx * sin_t + dy * cos_t;
        let q = dx * cos_t - dy * sin_t;

        let normal_end = d + 0.5 * q * f / s - (a * c + d * e) * g / s;
        let tangent_end = c + 0.5 * p * f / s + (a * d - c * e) * g / s;
        Influence {
            normal: [0.5 * d * f + c * g - normal_end, normal_end],
            tangent: [0.5 * c * f - d * g - tangent_end, tangent_end],
        }
    }
}

/// Gaussian elimination with partial pivoting. `None` if there is no unique solution.
fn solve_linear(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let pivot = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if !a[pivot][col].is_finite() || a[pivot][col].abs() < 1e-12 {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);

        let (done, below) = a.split_at_mut(col + 1);
        let pivot_row = &done[col];
        for (offset, row) in below.iter_mut().enumerate() {
            let factor = row[col] / pivot_row[col];
            for (value, above) in row[col..].iter_mut().zip(&pivot_row[col..]) {
                *value -= factor * above;
            }
            b[col + 1 + offset] -= factor * b[col];
        }
    }
    for row in (0..n).rev() {
        let known: f64 = (row + 1..n).map(|k| a[row][k] * b[k]).sum();
        b[row] = (b[row] - known) / a[row][row];
    }
    Some(b)
}
