//! Airflow that is slower than sound in some places and faster in others.
//!
//! Solves the Euler equations, which describe air without friction exactly, shock
//! waves included. `grid` wraps the airfoil in cells and `euler` marches the air in
//! them until it stops changing. Every case is solved on two grids, and the answer
//! is refused if the finer one changes it too much.
//!
//! Without friction, shocks are stronger and further back than on a real wing, and
//! the air never leaves the surface or shakes the wing.

use std::ops::RangeInclusive;

pub mod euler;
pub mod grid;

use super::{Method, PressurePoint, Solution, SolveError};
use crate::geometry::Naca4;
use euler::{Air, Far, Level, Progress, Role, advance};
use grid::{Grid, Size};

/// The grid behind every answer. Halving it twice gives the grids for the check and
/// for the first guess.
pub const SIZE: Size = Size {
    around: 256,
    outward: 96,
    radius: 50.0,
};

/// Speeds, angles (in degrees, either way) and shapes for which answers have been
/// checked. Thickness and camber are shares of the chord.
pub const MACH: RangeInclusive<f64> = 0.5..=0.85;
pub const STEEPEST: f64 = 4.0;
pub const THICKEST: f64 = 0.18;
pub const MOST_CAMBER: f64 = 0.04;

/// The most that the finer grid may change lift and drag. Halving the cells about
/// halves the error, so what is left is about as large as this change.
const MOST_LIFT_CHANGE: f64 = 0.01;
const MOST_DRAG_CHANGE: f64 = 0.001;

/// Strengths of the smoothing on helper grids. The first is faster, and the second
/// gets through difficult starts.
const HELPER_SMOOTHING: [f64; 2] = [0.25, 0.5];
const GUESS_CYCLES: usize = 60;
const MAX_CYCLES: usize = 400;

/// The flow has settled when this little mass is out of balance, and lift and drag
/// have moved less than this over the last few cycles.
const SETTLED_IMBALANCE: f64 = 2e-4;
const SETTLED_LIFT: f64 = 2e-5;
const SETTLED_DRAG: f64 = 5e-6;
const SETTLED_CYCLES: usize = 15;

/// Whether answers for this shape, speed and angle (in radians) have been checked.
pub fn is_in_range(shape: &Naca4, mach: f64, alpha: f64) -> bool {
    // Adding up the steps of a sweep can overshoot a limit by a rounding error.
    const ROUNDING: f64 = 1e-6;
    MACH.contains(&mach)
        && alpha.to_degrees().abs() <= STEEPEST + ROUNDING
        && shape.thickness <= THICKEST + ROUNDING
        && shape.camber <= MOST_CAMBER + ROUNDING
}

/// Solves one case, or explains why there is no answer to trust. Ask [`is_in_range`]
/// first.
pub fn solve(mesh: &Mesh, mach: f64, alpha: f64) -> Result<Solution, SolveError> {
    let [flow, coarse] = mesh.solve(mach, alpha)?;
    let Progress { cl, cd, .. } = flow.progress;
    if (cl - coarse.progress.cl).abs() > MOST_LIFT_CHANGE
        || (cd - coarse.progress.cd).abs() > MOST_DRAG_CHANGE
    {
        return Err(SolveError::TooCoarse { mach });
    }
    Ok(Solution {
        cl,
        // A shock can only add drag. Anything below 0 is a rounding-sized error.
        cd: Some(cd.max(0.0)),
        pressure: flow.pressure(mesh.grid()),
        method: Method::Transonic,
    })
}

/// Grids around one shape, from fine to coarse, ready for any speed and angle.
#[derive(Debug, Clone, PartialEq)]
pub struct Mesh {
    grids: Vec<Grid>,
}

/// A settled flow.
#[derive(Debug, Clone)]
pub struct Flow {
    level: Level,
    far: Far,
    pub progress: Progress,
}

impl Mesh {
    pub fn new(shape: &Naca4, size: Size) -> Result<Self, SolveError> {
        let mut grids = vec![Grid::new(shape, size).ok_or(SolveError::NoGrid)?];
        while let Some(last) = grids.last()
            && last.around > 16
            && last.outward % 2 == 0
        {
            grids.push(last.coarser());
        }
        Ok(Self { grids })
    }

    /// The grid used for answers.
    pub fn grid(&self) -> &Grid {
        &self.grids[0]
    }

    /// Finds the flow on the finest grid, and on the next one to compare it with.
    pub fn solve(&self, mach: f64, alpha: f64) -> Result<[Flow; 2], SolveError> {
        // Every start is from undisturbed air, so that an answer never depends on
        // what was solved before it.
        HELPER_SMOOTHING
            .into_iter()
            .find_map(|strength| self.attempt(mach, alpha, strength).transpose())
            .unwrap_or(Err(SolveError::NotSettled { mach }))
    }

    /// `None` if the flow broke down on the way.
    fn attempt(
        &self,
        mach: f64,
        alpha: f64,
        strength: f64,
    ) -> Result<Option<[Flow; 2]>, SolveError> {
        let far = Far {
            mach,
            alpha,
            lift: 0.0,
        };
        let mut levels = self.levels(2, Role::Guess, strength, &far);
        let mut guess = far;
        for _ in 0..GUESS_CYCLES {
            if advance(&mut levels, &mut guess).is_none() {
                return Ok(None);
            }
        }
        let first = Flow {
            level: levels.swap_remove(0),
            far: guess,
            progress: Progress::default(),
        };
        let Some(coarse) = self.settle(1, &first, strength)? else {
            return Ok(None);
        };
        let Some(fine) = self.settle(0, &coarse, strength)? else {
            return Ok(None);
        };
        Ok(Some([fine, coarse]))
    }

    /// Finds the flow at another speed or angle, starting from one already found on
    /// the finest grid.
    pub fn solve_from(&self, start: &Flow, mach: f64, alpha: f64) -> Result<Flow, SolveError> {
        let far = Far {
            mach,
            alpha,
            ..start.far
        };
        let strength = HELPER_SMOOTHING[1];
        let mut levels = self.levels(0, Role::Answer, strength, &far);
        levels[0].restore(start.level.states());
        run(levels, far)?.ok_or(SolveError::NotSettled { mach })
    }

    fn settle(
        &self,
        finest: usize,
        from: &Flow,
        strength: f64,
    ) -> Result<Option<Flow>, SolveError> {
        let mut levels = self.levels(finest, Role::Answer, strength, &from.far);
        levels[0].begin_from(&from.level);
        run(levels, from.far)
    }

    fn levels(&self, finest: usize, role: Role, strength: f64, far: &Far) -> Vec<Level> {
        self.grids[finest..]
            .iter()
            .enumerate()
            .map(|(depth, grid)| {
                let role = if depth == 0 {
                    role
                } else {
                    Role::Helper(strength)
                };
                Level::new(grid, role, far.state())
            })
            .collect()
    }
}

/// Runs until the flow has settled. `None` if it broke down.
fn run(mut levels: Vec<Level>, mut far: Far) -> Result<Option<Flow>, SolveError> {
    let mut history: Vec<Progress> = Vec::new();
    for _ in 0..MAX_CYCLES {
        let Some(progress) = advance(&mut levels, &mut far) else {
            return Ok(None);
        };
        history.push(progress);
        let recent = &history[history.len().saturating_sub(SETTLED_CYCLES)..];
        let spread = |value: fn(&Progress) -> f64| {
            let values = recent.iter().map(value);
            values.clone().fold(f64::MIN, f64::max) - values.fold(f64::MAX, f64::min)
        };
        if recent.len() == SETTLED_CYCLES
            && progress.imbalance < SETTLED_IMBALANCE
            && spread(|p| p.cl) < SETTLED_LIFT
            && spread(|p| p.cd) < SETTLED_DRAG
        {
            return Ok(Some(Flow {
                level: levels.swap_remove(0),
                far,
                progress,
            }));
        }
    }
    Err(SolveError::NotSettled { mach: far.mach })
}

impl Flow {
    /// The air in a cell: `i` runs around from the lower side of the trailing edge,
    /// and `j` outwards.
    pub fn air(&self, i: usize, j: usize) -> &Air {
        self.level.air(i, j)
    }

    /// Pressure coefficients along the airfoil.
    pub fn pressure(&self, grid: &Grid) -> Vec<PressurePoint> {
        (0..grid.around)
            .map(|i| PressurePoint {
                x: 0.5 * (grid.point(i, 0).x + grid.point(i + 1, 0).x),
                cp: self.level.wall_cp(i, &self.far),
            })
            .collect()
    }
}
