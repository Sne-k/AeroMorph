//! Whole wings, by the vortex lattice method.
//!
//! The wing is treated as a thin curved sheet, split into a grid. Each cell carries a
//! horseshoe-shaped vortex: one part along the wing, and two legs trailing far behind.
//! Their strengths are chosen so that no air passes through the sheet. The trailing
//! legs are the swirling wake that costs a wing of limited span its induced drag.

use std::f64::consts::PI;

use super::panel::solve_linear;

const CHORDWISE: usize = 8;
const SPANWISE: usize = 24;

/// A left-right symmetric wing with straight edges. Lengths in metres, angles in radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Planform {
    pub span: f64,
    pub root_chord: f64,
    pub tip_chord: f64,
    /// How far the front edge is swept back.
    pub sweep: f64,
    pub dihedral: f64,
    /// How much further nose-up the tip points than the root.
    pub twist: f64,
}

impl Planform {
    pub fn area(&self) -> f64 {
        0.5 * self.span * (self.root_chord + self.tip_chord)
    }

    pub fn aspect_ratio(&self) -> f64 {
        self.span * self.span / self.area()
    }

    pub fn mean_chord(&self) -> f64 {
        let taper = self.tip_chord / self.root_chord;
        2.0 / 3.0 * self.root_chord * (1.0 + taper + taper * taper) / (1.0 + taper)
    }

    fn chord(&self, y: f64) -> f64 {
        self.root_chord + (self.tip_chord - self.root_chord) * 2.0 * y / self.span
    }

    /// The point a fraction `along` of the way back from the front edge at `y`.
    pub fn point(&self, along: f64, y: f64) -> [f64; 3] {
        let x = y * self.sweep.tan() + along * self.chord(y);
        [x, y, y * self.dihedral.tan()]
    }
}

/// A wing whose slow part is done, ready to be evaluated at any angle.
#[derive(Debug, Clone)]
pub struct PreparedWing {
    pub planform: Planform,
    cells: Vec<Cell>,
    /// Vortex strengths in level air, and in air from straight below.
    strengths: Vec<[f64; 2]>,
}

/// Coefficients are based on the wing's area.
#[derive(Debug, Clone, PartialEq)]
pub struct WingSolution {
    pub cl: f64,
    /// Drag from the wake. Friction is separate.
    pub induced_cd: f64,
    /// From the middle of the right half-wing outwards.
    pub strips: Vec<Strip>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Strip {
    /// Inner and outer edge, in metres from the middle.
    pub edges: [f64; 2],
    pub chord: f64,
    /// Lift coefficient of this strip alone.
    pub cl: f64,
}

#[derive(Debug, Clone)]
struct Cell {
    inner: [f64; 3],
    outer: [f64; 3],
    control: [f64; 3],
    normal: [f64; 3],
}

impl PreparedWing {
    /// `camber_slope` says how steeply the airfoil's centre line rises at each fraction
    /// of the chord. `None` if the equations have no usable solution.
    pub fn new(planform: Planform, camber_slope: impl Fn(f64) -> f64) -> Option<Self> {
        let cells = cells(&planform, camber_slope);
        let matrix = cells
            .iter()
            .map(|to| {
                cells
                    .iter()
                    .map(|from| dot(from.push_at(to.control), to.normal))
                    .collect()
            })
            .collect();
        let rhs = cells.iter().map(|c| [-c.normal[0], -c.normal[2]]).collect();
        let strengths = solve_linear(matrix, rhs)?;
        Some(Self {
            planform,
            cells,
            strengths,
        })
    }

    pub fn solve(&self, alpha: f64) -> WingSolution {
        let (sin, cos) = alpha.sin_cos();
        let wing = &self.planform;
        let mut circulation = [0.0; SPANWISE];
        for (i, [level, below]) in self.strengths.iter().enumerate() {
            circulation[i % SPANWISE] += level * cos + below * sin;
        }

        let front_row = &self.cells[..SPANWISE];
        let mut lift = 0.0;
        let mut drag = 0.0;
        for (cell, strength) in front_row.iter().zip(circulation) {
            let (dy, dz) = (cell.outer[1] - cell.inner[1], cell.outer[2] - cell.inner[2]);
            lift += strength * dy;
            // Far behind the wing only the trailing legs matter. The air they
            // push down across each strip is what costs drag.
            let checked = [0.0, cell.control[1], cell.control[2]];
            let push: f64 = front_row
                .iter()
                .zip(circulation)
                .map(|(from, other)| {
                    let v = from.wake_at(checked);
                    other * (v[2] * dy - v[1] * dz)
                })
                .sum();
            drag -= strength * push;
        }
        let strips = front_row
            .iter()
            .zip(circulation)
            .map(|(cell, strength)| {
                let edges = [cell.inner[1], cell.outer[1]];
                let chord = wing.chord(0.5 * (edges[0] + edges[1]));
                Strip {
                    edges,
                    chord,
                    cl: 2.0 * strength / chord,
                }
            })
            .collect();
        // Both halves carry the same, hence twice the usual factors.
        WingSolution {
            cl: 4.0 * lift / wing.area(),
            induced_cd: 2.0 * drag / wing.area(),
            strips,
        }
    }

    /// Where extra lift acts when the angle grows, in metres behind the front of the
    /// middle of the wing. A plane's centre of gravity must be ahead of its neutral point.
    pub fn neutral_point(&self) -> f64 {
        let (mut lift, mut moment) = (0.0, 0.0);
        for (cell, [_, below]) in self.cells.iter().zip(&self.strengths) {
            let extra = below * (cell.outer[1] - cell.inner[1]);
            lift += extra;
            moment += extra * 0.5 * (cell.inner[0] + cell.outer[0]);
        }
        moment / lift
    }
}

/// The right half of the wing, front row first, each row from the middle outwards.
fn cells(wing: &Planform, camber_slope: impl Fn(f64) -> f64) -> Vec<Cell> {
    // Strips get narrower towards the tip, where the lift changes fastest.
    // Each is checked halfway in the same uneven spacing, not at its middle. Without
    // that, the wake drag comes out too low.
    let place = |j: f64| 0.5 * wing.span * (0.5 * PI * j / SPANWISE as f64).sin();
    let mut cells = Vec::with_capacity(CHORDWISE * SPANWISE);
    for i in 0..CHORDWISE {
        // The vortex sits a quarter of the way into the cell, the checkpoint three quarters.
        let along = |part: f64| (i as f64 + part) / CHORDWISE as f64;
        for j in 0..SPANWISE {
            let (inner, outer) = (place(j as f64), place(j as f64 + 1.0));
            let y = place(j as f64 + 0.5);
            let tilt = wing.twist * 2.0 * y / wing.span - camber_slope(along(0.75)).atan();
            let (sin, cos) = tilt.sin_cos();
            cells.push(Cell {
                inner: wing.point(along(0.25), inner),
                outer: wing.point(along(0.25), outer),
                control: wing.point(along(0.75), y),
                normal: [sin, -wing.dihedral.sin() * cos, wing.dihedral.cos() * cos],
            });
        }
    }
    cells
}

impl Cell {
    /// The air speed this cell and its mirror image cause at `p`, per unit of strength.
    fn push_at(&self, p: [f64; 3]) -> [f64; 3] {
        let one_side = |p: [f64; 3]| {
            let (a, b) = (sub(p, self.inner), sub(p, self.outer));
            let mut total = add(leg(b), scale(leg(a), -1.0));
            let cross = cross(a, b);
            let size2 = dot(cross, cross);
            if size2 > 1e-18 {
                let along = sub(self.outer, self.inner);
                let k = dot(along, a) / length(a) - dot(along, b) / length(b);
                total = add(total, scale(cross, k / size2));
            }
            scale(total, 0.25 / PI)
        };
        mirrored(p, one_side)
    }

    /// The same for the trailing legs alone, far behind the wing.
    fn wake_at(&self, p: [f64; 3]) -> [f64; 3] {
        let swirl = |r: [f64; 3]| {
            let size2 = r[1] * r[1] + r[2] * r[2];
            scale([0.0, -r[2], r[1]], 0.5 / (PI * size2))
        };
        mirrored(p, |p| {
            sub(swirl(sub(p, self.outer)), swirl(sub(p, self.inner)))
        })
    }
}

/// Adds the effect of the left half-wing, which is the right one seen in a mirror.
fn mirrored(p: [f64; 3], effect: impl Fn([f64; 3]) -> [f64; 3]) -> [f64; 3] {
    let left = effect([p[0], -p[1], p[2]]);
    add(effect(p), [left[0], -left[1], left[2]])
}

/// A straight vortex running from the wing to far behind it; `r` is measured from its start.
fn leg(r: [f64; 3]) -> [f64; 3] {
    let size2 = r[1] * r[1] + r[2] * r[2];
    if size2 < 1e-18 {
        return [0.0; 3];
    }
    scale([0.0, -r[2], r[1]], (1.0 + r[0] / length(r)) / size2)
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: [f64; 3], k: f64) -> [f64; 3] {
    [a[0] * k, a[1] * k, a[2] * k]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn length(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}
