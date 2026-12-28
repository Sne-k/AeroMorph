//! Runs a case with the method that suits its speed.

mod bubble;
pub mod friction;
pub mod panel;
pub mod shock;
pub mod transonic;
pub mod wing3d;

use std::fmt;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use crate::geometry::{Airfoil, Naca4};
use crate::ir::Case;

#[derive(Debug, Clone, PartialEq)]
pub struct Solution {
    pub cl: f64,
    /// Drag from shock waves. `None` where the method cannot give any drag.
    pub cd: Option<f64>,
    /// Points in outline order: first the lower surface from the trailing edge
    /// forwards, then as many on the upper surface from the leading edge back.
    pub pressure: Vec<PressurePoint>,
    pub method: Method,
}

/// How a solution was found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Method {
    /// The air is slower than sound everywhere.
    Panel,
    /// The air is slower than sound in some places and faster in others.
    Transonic,
    /// The air is faster than sound everywhere.
    ShockExpansion,
}

impl Method {
    /// How many decimals of the lift coefficient are worth showing.
    pub fn lift_decimals(self) -> usize {
        if self == Self::Transonic { 2 } else { 4 }
    }

    /// How many decimals of the drag coefficient are worth showing.
    pub fn drag_decimals(self) -> usize {
        if self == Self::ShockExpansion { 4 } else { 3 }
    }
}

impl Solution {
    /// Drag from shock waves, which is 0 where the air is slower than sound everywhere.
    pub fn shock_drag(&self) -> Option<f64> {
        match self.method {
            Method::Panel => Some(0.0),
            Method::Transonic | Method::ShockExpansion => self.cd,
        }
    }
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
    /// Part of the air goes supersonic, at a speed or angle or around a shape for which
    /// the solver for that has not been checked.
    OutsideTransonicRange { mach: f64 },
    /// The calculation never reached a steady flow.
    NotSettled { mach: f64 },
    /// A finer grid still changes the answer too much.
    TooCoarse { mach: f64 },
    /// The space around the shape could not be divided into cells.
    NoGrid,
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
            Self::OutsideTransonicRange { mach } => write!(
                f,
                "at mach {mach} the air goes supersonic over part of this wing, which is only calculated from mach {} to {}, up to {} degrees either way, for wings up to {}% thick and {}% curved; try a lower mach, a smaller alpha or a thinner wing",
                transonic::MACH.start(),
                transonic::MACH.end(),
                transonic::STEEPEST,
                100.0 * transonic::THICKEST,
                100.0 * transonic::MOST_CAMBER
            ),
            Self::NotSettled { mach } => write!(
                f,
                "at mach {mach} the calculated airflow never became steady, so there is no answer to trust; try a lower mach or a smaller alpha"
            ),
            Self::TooCoarse { mach } => write!(
                f,
                "at mach {mach} the answer still changes too much when it is worked out in finer detail, so it is not shown; try a lower mach or a smaller alpha"
            ),
            Self::NoGrid => write!(
                f,
                "the solver for partly supersonic air cannot fit its grid around this shape; try another wing"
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

/// Runs one case on its own.
pub fn solve(case: &Case) -> Result<Solution, SolveError> {
    Solver::default().solve(&case.airfoil, case.mach, case.alpha)
}

/// Remembers the slow, shape-only part of the calculations below Mach 1, so that each
/// wing shape is prepared once however many speeds and angles it is tried at.
#[derive(Debug, Default)]
pub struct Solver {
    prepared: Vec<(Naca4, panel::Wing)>,
    meshes: Vec<(Naca4, transonic::Mesh)>,
}

impl Solver {
    pub fn solve(
        &mut self,
        airfoil: &Airfoil,
        mach: f64,
        alpha: f64,
    ) -> Result<Solution, SolveError> {
        match airfoil {
            Airfoil::Naca(shape) if mach < 1.0 => {
                match panel::solve(self.wing(shape)?, mach, alpha) {
                    Err(SolveError::LocallySupersonic { .. }) => {
                        if !transonic::is_in_range(shape, mach, alpha) {
                            return Err(SolveError::OutsideTransonicRange { mach });
                        }
                        transonic::solve(self.mesh(shape)?, mach, alpha)
                    }
                    result => result,
                }
            }
            // Supersonic cases have no slow part worth remembering.
            Airfoil::Diamond(shape) if mach > 1.0 => shock::solve(shape, mach, alpha),
            _ => Err(SolveError::Unsupported),
        }
    }

    /// Solves many angles, with the same answers as one at a time. Partly supersonic
    /// cases take seconds each, so a few are run side by side.
    pub fn solve_all(
        &mut self,
        airfoil: &Airfoil,
        mach: f64,
        alphas: &[f64],
    ) -> Vec<Result<Solution, SolveError>> {
        const MOST_THREADS: usize = 4;
        let Airfoil::Naca(shape) = airfoil else {
            return alphas
                .iter()
                .map(|&alpha| self.solve(airfoil, mach, alpha))
                .collect();
        };
        let slow: Vec<bool> = alphas
            .iter()
            .map(|&alpha| self.is_partly_supersonic(airfoil, mach, alpha))
            .collect();
        let is_wanted = |i: usize| slow[i] && transonic::is_in_range(shape, mach, alphas[i]);
        let mut results: Vec<Option<Result<Solution, SolveError>>> = vec![None; alphas.len()];
        if let Some(mesh) = (0..alphas.len())
            .any(is_wanted)
            .then(|| self.mesh(shape).ok())
            .flatten()
        {
            let next = AtomicUsize::new(0);
            let threads = thread::available_parallelism().map_or(1, |n| n.get().min(MOST_THREADS));
            let work = || {
                let mut done = Vec::new();
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= alphas.len() {
                        return done;
                    }
                    if is_wanted(i) {
                        done.push((i, transonic::solve(mesh, mach, alphas[i])));
                    }
                }
            };
            thread::scope(|scope| {
                let workers: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
                for (i, result) in workers.into_iter().filter_map(|w| w.join().ok()).flatten() {
                    results[i] = Some(result);
                }
            });
        }
        results
            .into_iter()
            .zip(alphas)
            .map(|(result, &alpha)| result.unwrap_or_else(|| self.solve(airfoil, mach, alpha)))
            .collect()
    }

    /// Whether part of the air around a subsonic wing goes supersonic.
    pub fn is_partly_supersonic(&mut self, airfoil: &Airfoil, mach: f64, alpha: f64) -> bool {
        let Airfoil::Naca(shape) = airfoil else {
            return false;
        };
        mach < 1.0
            && self.wing(shape).is_ok_and(|wing| {
                matches!(
                    panel::solve(wing, mach, alpha),
                    Err(SolveError::LocallySupersonic { .. })
                )
            })
    }

    /// How many wing shapes have been prepared so far.
    pub fn prepared_shapes(&self) -> usize {
        self.prepared.len()
    }

    fn wing(&mut self, shape: &Naca4) -> Result<&panel::Wing, SolveError> {
        remembered(&mut self.prepared, shape, panel::prepare)
    }

    fn mesh(&mut self, shape: &Naca4) -> Result<&transonic::Mesh, SolveError> {
        remembered(&mut self.meshes, shape, |shape| {
            transonic::Mesh::new(shape, transonic::SIZE)
        })
    }
}

/// Finds what was prepared for this shape, preparing it if it is new.
fn remembered<'a, T>(
    known: &'a mut Vec<(Naca4, T)>,
    shape: &Naca4,
    prepare: impl Fn(&Naca4) -> Result<T, SolveError>,
) -> Result<&'a T, SolveError> {
    let index = match known.iter().position(|(other, _)| other == shape) {
        Some(index) => index,
        None => {
            known.push((*shape, prepare(shape)?));
            known.len() - 1
        }
    };
    Ok(&known[index].1)
}
