//! Subsonic airflow by the vortex panel method (Kuethe and Chow).
//!
//! The outline is split into short straight panels. Each carries a sheet of
//! tiny vortices, whose strengths are chosen so that no air crosses the surface
//! and the flow leaves the trailing edge smoothly.
//!
//! Friction is ignored, so there is no drag and no stall.

use std::f64::consts::PI;

use super::{Method, PressurePoint, Solution, SolveError};
use crate::geometry::{Naca4, Point};

/// Panels on each of the upper and lower surfaces.
pub const PANELS_PER_SIDE: usize = 100;

/// Places along the chord where the wing's centre line can be bent. See [`bend_places`].
pub(super) const BENDS: usize = 16;
/// Level air, air from below, and one for each place the centre line can be bent.
const FLOWS: usize = 2 + BENDS;

/// Prepares a NACA shape. This is the slow part, and it is the same at any speed or angle.
pub fn prepare(shape: &Naca4) -> Result<Wing, SolveError> {
    Wing::new(&shape.outline(PANELS_PER_SIDE))
}

/// Solves the flow around a prepared wing, including the effect of air compressing
/// at higher speeds.
pub fn solve(wing: &Wing, mach: f64, alpha: f64) -> Result<Solution, SolveError> {
    let mut solution = wing.solve_incompressible(alpha);

    // Prandtl-Glauert: slightly squeezable air strengthens every pressure change.
    let factor = 1.0 / (1.0 - mach.powi(2)).sqrt();
    solution.cl *= factor;
    for point in &mut solution.pressure {
        point.cp *= factor;
    }

    let lowest = solution
        .pressure
        .iter()
        .map(|p| p.cp)
        .fold(f64::INFINITY, f64::min);
    if mach > 0.0 && lowest < critical_cp(mach) {
        return Err(SolveError::LocallySupersonic { mach });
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

/// Closer together at both ends. The front itself is never bent.
pub(super) fn bend_places() -> [f64; BENDS] {
    std::array::from_fn(|i| bend_place(i + 1))
}

fn bend_place(i: usize) -> f64 {
    0.5 * (1.0 - (PI * i as f64 / BENDS as f64).cos())
}

/// How much of the bend at place `i` is felt at `x`: all of it there, and none from
/// the neighbouring places on.
fn share_of_bend(i: usize, x: f64) -> f64 {
    let (before, here) = (bend_place(i), bend_place(i + 1));
    if x <= here {
        ((x - before) / (here - before)).max(0.0)
    } else if i + 1 < BENDS {
        ((bend_place(i + 2) - x) / (bend_place(i + 2) - here)).max(0.0)
    } else {
        1.0
    }
}

/// The airflow around one shape, ready to be evaluated at any angle.
///
/// Air arriving at an angle is a mix of air arriving level and air arriving straight
/// from below. So the equations are solved once for those two, and every angle is
/// then a weighted sum of the two answers.
#[derive(Debug, Clone, PartialEq)]
pub struct Wing {
    outline: Vec<Point>,
    panels: Vec<PanelFlow>,
    /// Total circulation in level air, and in air from below.
    circulation: [f64; 2],
    /// Change in circulation for each unit of slope added at the bend places.
    bend_circulation: [f64; BENDS],
}

#[derive(Debug, Clone, PartialEq)]
struct PanelFlow {
    x: f64,
    /// Air speed along the panel in level air, and in air from below.
    speed: [f64; 2],
    /// Change in speed for each unit of slope added at the bend places.
    bend_speed: [f64; BENDS],
}

impl Wing {
    /// Prepares any closed outline with a chord of 1. The points run from the
    /// trailing edge along the lower surface, then back along the upper one.
    pub fn new(outline: &[Point]) -> Result<Self, SolveError> {
        let panels: Vec<Panel> = outline
            .windows(2)
            .map(|ends| Panel::new(ends[0], ends[1]))
            .collect();
        let n = panels.len();

        // One row per panel saying that no air crosses it. The unknowns are the
        // vortex strengths at the n + 1 outline points.
        let mut matrix = vec![vec![0.0; n + 1]; n + 1];
        let mut along = vec![vec![0.0; n + 1]; n];
        let mut rhs = vec![[0.0; FLOWS]; n + 1];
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
            rhs[i][0] = target.angle.sin();
            rhs[i][1] = -target.angle.cos();
            // Bending the centre line turns both surfaces by the same small angle.
            for bend in 0..BENDS {
                rhs[i][2 + bend] = target.angle.cos() * share_of_bend(bend, target.middle.x);
            }
        }
        // Kutta condition: the flow leaves the trailing edge smoothly.
        matrix[n][0] = 1.0;
        matrix[n][n] = 1.0;

        let strengths = solve_linear(matrix, rhs).ok_or(SolveError::Singular)?;

        let flows = panels
            .iter()
            .zip(&along)
            .map(|(panel, row)| {
                let mut speed = [0.0; FLOWS];
                speed[0] = panel.angle.cos();
                speed[1] = panel.angle.sin();
                for (influence, strength) in row.iter().zip(&strengths) {
                    for (sum, strength) in speed.iter_mut().zip(strength) {
                        *sum += influence * strength;
                    }
                }
                PanelFlow {
                    x: panel.middle.x,
                    speed: [speed[0], speed[1]],
                    bend_speed: std::array::from_fn(|i| speed[2 + i]),
                }
            })
            .collect();
        let circulation: [f64; FLOWS] = std::array::from_fn(|flow| {
            panels
                .iter()
                .zip(strengths.windows(2))
                .map(|(panel, ends)| 0.5 * (ends[0][flow] + ends[1][flow]) * panel.length)
                .sum()
        });
        Ok(Self {
            outline: outline.to_vec(),
            panels: flows,
            circulation: [circulation[0], circulation[1]],
            bend_circulation: std::array::from_fn(|i| circulation[2 + i]),
        })
    }

    pub(super) fn outline(&self) -> &[Point] {
        &self.outline
    }

    /// The air speed at the middle of each panel, positive in outline order.
    pub(super) fn surface_speeds(&self, alpha: f64) -> Vec<f64> {
        let (sin, cos) = alpha.sin_cos();
        let mix = |panel: &PanelFlow| panel.speed[0] * cos + panel.speed[1] * sin;
        self.panels.iter().map(mix).collect()
    }

    /// Like [`Self::surface_speeds`], and the lift, with slope added to the centre line
    /// at the bend places.
    pub(super) fn bent(&self, alpha: f64, slopes: &[f64; BENDS]) -> (Vec<f64>, f64) {
        let sum = |flow: &[f64; BENDS]| flow.iter().zip(slopes).map(|(f, s)| f * s).sum::<f64>();
        let mut speeds = self.surface_speeds(alpha);
        for (speed, panel) in speeds.iter_mut().zip(&self.panels) {
            *speed += sum(&panel.bend_speed);
        }
        let (sin, cos) = alpha.sin_cos();
        let [level, below] = self.circulation;
        let circulation = level * cos + below * sin + sum(&self.bend_circulation);
        (speeds, 4.0 * PI * circulation)
    }

    /// The nose-up moment coefficient about the quarter chord, if air could not be
    /// compressed.
    pub fn moment(&self, alpha: f64) -> f64 {
        self.outline
            .windows(2)
            .zip(self.surface_speeds(alpha))
            .map(|(ends, speed)| {
                let (a, b) = (ends[0], ends[1]);
                let cp = 1.0 - speed * speed;
                cp * ((0.5 * (a.x + b.x) - 0.25) * (b.x - a.x) + 0.5 * (a.y + b.y) * (b.y - a.y))
            })
            .sum()
    }

    /// The angle that gives this lift coefficient, if air could not be compressed.
    /// `None` if no angle does.
    pub fn angle_for_lift(&self, cl: f64) -> Option<f64> {
        let [level, below] = self.circulation;
        let share = cl / (4.0 * PI * level.hypot(below));
        (share.abs() <= 1.0).then(|| share.asin() - level.atan2(below))
    }

    /// The flow at one angle, as if air could not be compressed.
    pub fn solve_incompressible(&self, alpha: f64) -> Solution {
        let (sin, cos) = alpha.sin_cos();
        let mix = |[level, below]: [f64; 2]| level * cos + below * sin;
        Solution {
            // Kutta-Joukowski: lift is proportional to the total circulation.
            cl: 4.0 * PI * mix(self.circulation),
            cd: None,
            method: Method::Panel,
            pressure: self
                .panels
                .iter()
                .map(|panel| PressurePoint {
                    x: panel.x,
                    cp: 1.0 - mix(panel.speed).powi(2),
                })
                .collect(),
        }
    }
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

/// Gaussian elimination with partial pivoting, for several right-hand sides at once.
/// `None` if there is no unique solution.
pub(crate) fn solve_linear<const M: usize>(
    mut a: Vec<Vec<f64>>,
    mut b: Vec<[f64; M]>,
) -> Option<Vec<[f64; M]>> {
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
        let pivot_rhs = b[col];
        for (row, rhs) in below.iter_mut().zip(&mut b[col + 1..]) {
            let factor = row[col] / pivot_row[col];
            for (value, above) in row[col..].iter_mut().zip(&pivot_row[col..]) {
                *value -= factor * above;
            }
            for (value, above) in rhs.iter_mut().zip(&pivot_rhs) {
                *value -= factor * above;
            }
        }
    }
    for row in (0..n).rev() {
        for side in 0..M {
            let known: f64 = (row + 1..n).map(|k| a[row][k] * b[k][side]).sum();
            b[row][side] = (b[row][side] - known) / a[row][row];
        }
    }
    Some(b)
}
