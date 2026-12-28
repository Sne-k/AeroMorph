//! Whole wings, with or without a tail, by the vortex lattice method.
//!
//! The wing is treated as a thin curved sheet, split into a grid. Each cell carries a
//! horseshoe-shaped vortex: one part along the wing, and two legs trailing far behind.
//! Their strengths are chosen so that no air passes through the sheet. The trailing
//! legs are the swirling wake that costs a wing of limited span its induced drag.
//!
//! A tail is a second, smaller sheet. Both are solved together, so the tail feels the
//! air the wing pushes down. The body and propeller are left out.
//!
//! In straight flight both halves carry the same, and an upright fin in the middle carries
//! nothing. Flying slightly sideways is worked out separately, in `sideways`.

mod sideways;

use std::f64::consts::PI;

pub use sideways::{Sideways, SurfaceShare};

use super::panel::solve_linear;

const CHORDWISE: usize = 8;
const SPANWISE: usize = 24;
const TAIL_SPANWISE: usize = 12;
/// The range searched for a balanced angle, in degrees.
const BALANCE_ANGLES: [f64; 2] = [-10.0, 16.0];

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

    pub fn chord(&self, y: f64) -> f64 {
        self.root_chord + (self.tip_chord - self.root_chord) * 2.0 * y / self.span
    }

    /// The point a fraction `along` of the way back from the front edge at `y`.
    pub fn point(&self, along: f64, y: f64) -> [f64; 3] {
        let x = y * self.sweep.tan() + along * self.chord(y);
        [x, y, y * self.dihedral.tan()]
    }
}

/// A horizontal tail. Lengths in metres, angles in radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tail {
    pub planform: Planform,
    /// From the front of the wing to the front of the tail, both in the middle.
    pub back: f64,
    /// How far above the wing it sits.
    pub height: f64,
    /// How much further nose-up it points than the wing.
    pub incidence: f64,
}

/// An upright fin in the middle of the plane, with a symmetric airfoil. Lengths in metres,
/// angles in radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fin {
    /// From its bottom to its top.
    pub height: f64,
    pub root_chord: f64,
    pub tip_chord: f64,
    /// How far the front edge is swept back.
    pub sweep: f64,
    /// From the front of the wing in the middle to the front of the fin's bottom.
    pub back: f64,
    /// How far its bottom is above the wing in the middle.
    pub base: f64,
}

impl Fin {
    pub fn area(&self) -> f64 {
        0.5 * self.height * (self.root_chord + self.tip_chord)
    }

    pub fn aspect_ratio(&self) -> f64 {
        self.height * self.height / self.area()
    }

    /// The chord `up` metres above the bottom.
    pub fn chord(&self, up: f64) -> f64 {
        self.root_chord + (self.tip_chord - self.root_chord) * up / self.height
    }

    /// The point a fraction `along` of the way back from the front edge, `up` metres
    /// above the bottom.
    pub fn point(&self, along: f64, up: f64) -> [f64; 3] {
        let x = self.back + up * self.sweep.tan() + along * self.chord(up);
        [x, 0.0, self.base + up]
    }
}

/// How the lift of a real airfoil compares with that of a thin sheet of the same camber:
/// `slope` times the sheet's, plus `extra`. Thickness adds lift and slowed air takes some away.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Section {
    pub slope: f64,
    pub extra: f64,
}

impl Section {
    pub const THIN: Self = Self {
        slope: 1.0,
        extra: 0.0,
    };

    /// The straight line that best fits pairs of a sheet's lift and the real one.
    pub fn fitted(pairs: &[[f64; 2]]) -> Self {
        let mean = |i: usize| pairs.iter().map(|p| p[i]).sum::<f64>() / pairs.len() as f64;
        let (thin, real) = (mean(0), mean(1));
        let (mut both, mut square) = (0.0, 0.0);
        for p in pairs {
            both += (p[0] - thin) * (p[1] - real);
            square += (p[0] - thin).powi(2);
        }
        let slope = both / square;
        Self {
            slope,
            extra: real - slope * thin,
        }
    }

    /// A strip gives this lift if it is turned nose-up by a little, which depends on how much
    /// lift it carries. This is that turn for each unit of vortex strength in the strip.
    fn turn(&self, chord: f64) -> f64 {
        (1.0 - 1.0 / self.slope) / (PI * chord)
    }

    /// The part of the turn that is always there.
    fn fixed_turn(&self) -> f64 {
        self.extra / (2.0 * PI * self.slope)
    }
}

/// The lift coefficient of a thin sheet with an endless span, by thin airfoil theory.
pub fn thin_lift(camber_slope: impl Fn(f64) -> f64, alpha: f64) -> f64 {
    const STEPS: usize = 400;
    let camber: f64 = (0..STEPS)
        .map(|i| {
            let cos = (PI * (i as f64 + 0.5) / STEPS as f64).cos();
            camber_slope(0.5 * (1.0 - cos)) * (cos - 1.0)
        })
        .sum();
    2.0 * PI * (alpha + camber / STEPS as f64)
}

/// The airfoils of a plane. A tail or fin that is not there does not matter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sections {
    pub wing: Section,
    pub tail: Section,
    pub fin: Section,
}

impl Sections {
    pub const THIN: Self = Self {
        wing: Section::THIN,
        tail: Section::THIN,
        fin: Section::THIN,
    };
}

/// A wing whose slow part is done, ready to be evaluated at any angle.
#[derive(Debug, Clone)]
pub struct PreparedWing {
    pub planform: Planform,
    pub tail: Option<Tail>,
    pub fin: Option<Fin>,
    /// The wing's cells, then the tail's.
    cells: Vec<Cell>,
    sections: Sections,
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
    /// The same for the tail, if there is one.
    pub tail_strips: Vec<Strip>,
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
    is_tail: bool,
    inner: [f64; 3],
    outer: [f64; 3],
    control: [f64; 3],
    normal: [f64; 3],
}

impl PreparedWing {
    /// `camber_slope` says how steeply the airfoil's centre line rises at each fraction
    /// of the chord. `None` if the equations have no usable solution.
    pub fn new(planform: Planform, camber_slope: impl Fn(f64) -> f64) -> Option<Self> {
        let cells = cells(&planform, camber_slope, SPANWISE);
        Self::from_cells(planform, None, cells, Sections::THIN)
    }

    /// The same for a wing with a tail, each with its own airfoil.
    pub fn with_tail(
        planform: Planform,
        camber_slope: impl Fn(f64) -> f64,
        tail: Tail,
        tail_camber_slope: impl Fn(f64) -> f64,
    ) -> Option<Self> {
        let mut cells = cells(&planform, camber_slope, SPANWISE);
        let tail_cells = self::cells(&tail.planform, tail_camber_slope, TAIL_SPANWISE);
        cells.extend(tail_cells.into_iter().map(|c| c.moved_to(&tail)));
        Self::from_cells(planform, Some(tail), cells, Sections::THIN)
    }

    /// The same plane with airfoils that lift differently from thin sheets.
    pub fn with_sections(&self, sections: Sections) -> Option<Self> {
        let solved = Self::from_cells(self.planform, self.tail, self.cells.clone(), sections)?;
        Some(Self {
            fin: self.fin,
            ..solved
        })
    }

    fn from_cells(
        planform: Planform,
        tail: Option<Tail>,
        cells: Vec<Cell>,
        sections: Sections,
    ) -> Option<Self> {
        let core = core(&cells);
        let mut matrix: Vec<Vec<f64>> = cells
            .iter()
            .map(|to| {
                cells
                    .iter()
                    .map(|from| dot(from.push_at(to, core), to.normal))
                    .collect()
            })
            .collect();
        let mut rhs: Vec<[f64; 2]> = cells.iter().map(|c| [-c.normal[0], -c.normal[2]]).collect();
        for (start, spanwise, planform, section) in surfaces(&planform, &tail, &sections) {
            for i in 0..CHORDWISE * spanwise {
                let strip = i % spanwise;
                let cell = &cells[start + strip];
                let chord = planform.chord(0.5 * (cell.inner[1] + cell.outer[1]));
                rhs[start + i][0] -= section.fixed_turn();
                for row in 0..CHORDWISE {
                    matrix[start + i][start + row * spanwise + strip] += section.turn(chord);
                }
            }
        }
        let strengths = solve_linear(matrix, rhs)?;
        Some(Self {
            planform,
            tail,
            fin: None,
            cells,
            sections,
            strengths,
        })
    }

    /// Adds a fin. Nothing changes in straight flight, where the fin carries no load.
    pub fn with_fin(mut self, fin: Fin) -> Self {
        self.fin = Some(fin);
        self
    }

    pub fn solve(&self, alpha: f64) -> WingSolution {
        // One entry per strip: the cell at its front, and the strength of its whole row.
        let strengths = self.strengths_at(alpha);
        let wing_cells = CHORDWISE * SPANWISE;
        let row = |start: usize, count: usize, j: usize| {
            let strength = (0..CHORDWISE)
                .map(|i| strengths[start + i * count + j])
                .sum();
            (&self.cells[start + j], strength)
        };
        let tail_strips = if self.tail.is_some() {
            TAIL_SPANWISE
        } else {
            0
        };
        let rows: Vec<(&Cell, f64)> = (0..SPANWISE)
            .map(|j| row(0, SPANWISE, j))
            .chain((0..tail_strips).map(|j| row(wing_cells, TAIL_SPANWISE, j)))
            .collect();

        let core = core(&self.cells);
        let mut lift = 0.0;
        let mut drag = 0.0;
        for (cell, strength) in &rows {
            let (dy, dz) = (cell.outer[1] - cell.inner[1], cell.outer[2] - cell.inner[2]);
            lift += strength * dy;
            // Far behind the wing only the trailing legs matter. The air they
            // push down across each strip is what costs drag.
            let push: f64 = rows
                .iter()
                .map(|(from, other)| {
                    let v = from.wake_at(cell, core);
                    other * (v[2] * dy - v[1] * dz)
                })
                .sum();
            drag -= strength * push;
        }
        let strip = |planform: &Planform, (cell, strength): &(&Cell, f64)| {
            let edges = [cell.inner[1], cell.outer[1]];
            let chord = planform.chord(0.5 * (edges[0] + edges[1]));
            Strip {
                edges,
                chord,
                cl: 2.0 * strength / chord,
            }
        };
        let (wing, tail) = rows.split_at(SPANWISE);
        // Both halves carry the same, hence twice the usual factors.
        let area = self.planform.area();
        WingSolution {
            cl: 4.0 * lift / area,
            induced_cd: 2.0 * drag / area,
            strips: wing.iter().map(|r| strip(&self.planform, r)).collect(),
            tail_strips: self.tail.map_or(Vec::new(), |t| {
                tail.iter().map(|r| strip(&t.planform, r)).collect()
            }),
        }
    }

    fn strengths_at(&self, alpha: f64) -> Vec<f64> {
        let (sin, cos) = alpha.sin_cos();
        let mix = |[level, below]: &[f64; 2]| level * cos + below * sin;
        self.strengths.iter().map(mix).collect()
    }

    /// The nose-up moment coefficient about a balance point `back` metres behind the
    /// front of the middle of the wing, based on the wing's area and mean chord.
    pub fn moment(&self, alpha: f64, back: f64) -> f64 {
        let (sin, cos) = alpha.sin_cos();
        let total: f64 = self
            .cells
            .iter()
            .zip(self.strengths_at(alpha))
            .map(|(cell, strength)| {
                let x = 0.5 * (cell.inner[0] + cell.outer[0]) - back;
                let z = 0.5 * (cell.inner[2] + cell.outer[2]);
                // Lift is square to the oncoming air, not to the wing.
                -strength * (cell.outer[1] - cell.inner[1]) * (x * cos + z * sin)
            })
            .sum();
        4.0 * total / (self.planform.area() * self.planform.mean_chord())
    }

    /// The angle at which nothing tips the nose up or down, if there is one in reach.
    pub fn balanced_angle(&self, back: f64) -> Option<f64> {
        let [mut low, mut high] = BALANCE_ANGLES.map(f64::to_radians);
        let at_low = self.moment(low, back);
        if at_low * self.moment(high, back) > 0.0 {
            return None;
        }
        for _ in 0..50 {
            let middle = 0.5 * (low + high);
            if self.moment(middle, back) * at_low > 0.0 {
                low = middle;
            } else {
                high = middle;
            }
        }
        Some(0.5 * (low + high))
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

/// For the wing and the tail: the first cell, the number of strips, the shape and the airfoil.
fn surfaces(
    wing: &Planform,
    tail: &Option<Tail>,
    sections: &Sections,
) -> Vec<(usize, usize, Planform, Section)> {
    let mut all = vec![(0, SPANWISE, *wing, sections.wing)];
    if let Some(tail) = tail {
        let start = CHORDWISE * SPANWISE;
        all.push((start, TAIL_SPANWISE, tail.planform, sections.tail));
    }
    all
}

/// Where the wing's wake passes close to the tail, its separate vortices are blurred over
/// this distance: the width of a strip in the middle of the wing. The real wake is a
/// continuous sheet, and a tail edge that happened to touch one vortex would be thrown off.
fn core(cells: &[Cell]) -> f64 {
    cells[0].outer[1] - cells[0].inner[1]
}

/// The right half of the wing, front row first, each row from the middle outwards.
fn cells(wing: &Planform, camber_slope: impl Fn(f64) -> f64, spanwise: usize) -> Vec<Cell> {
    // Strips get narrower towards the tip, where the lift changes fastest.
    // Each is checked halfway in the same uneven spacing, not at its middle. Without
    // that, the wake drag comes out too low.
    let place = |j: f64| 0.5 * wing.span * (0.5 * PI * j / spanwise as f64).sin();
    let mut cells = Vec::with_capacity(CHORDWISE * spanwise);
    for i in 0..CHORDWISE {
        // The vortex sits a quarter of the way into the cell, the checkpoint three quarters.
        let along = |part: f64| (i as f64 + part) / CHORDWISE as f64;
        for j in 0..spanwise {
            let (inner, outer) = (place(j as f64), place(j as f64 + 1.0));
            let y = place(j as f64 + 0.5);
            let tilt = wing.twist * 2.0 * y / wing.span - camber_slope(along(0.75)).atan();
            let (sin, cos) = tilt.sin_cos();
            cells.push(Cell {
                is_tail: false,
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
    /// Turns a cell of a wing at the origin into one of a tail.
    fn moved_to(self, tail: &Tail) -> Self {
        let shift = [tail.back, 0.0, tail.height];
        let (sin, cos) = tail.incidence.sin_cos();
        let [x, y, z] = self.normal;
        Self {
            is_tail: true,
            inner: add(self.inner, shift),
            outer: add(self.outer, shift),
            control: add(self.control, shift),
            normal: [x * cos + z * sin, y, z * cos - x * sin],
        }
    }

    /// The air speed this cell and its mirror image cause at the checkpoint of `to`,
    /// per unit of strength.
    fn push_at(&self, to: &Cell, core: f64) -> [f64; 3] {
        let blur = if self.is_tail == to.is_tail {
            0.0
        } else {
            core
        };
        mirrored(to.control, |p| {
            let (a, b) = (sub(p, self.inner), sub(p, self.outer));
            let mut total = sub(leg(b, blur), leg(a, blur));
            let cross = cross(a, b);
            let size2 = dot(cross, cross);
            if size2 > 1e-18 {
                let along = sub(self.outer, self.inner);
                let k = dot(along, a) / length(a) - dot(along, b) / length(b);
                total = add(total, scale(cross, k / size2));
            }
            scale(total, 0.25 / PI)
        })
    }

    /// The same for the trailing legs alone, far behind the wing.
    fn wake_at(&self, to: &Cell, core: f64) -> [f64; 3] {
        let blur = if self.is_tail == to.is_tail {
            0.0
        } else {
            core
        };
        let swirl = |r: [f64; 3]| scale([0.0, -r[2], r[1]], 0.5 / PI * closeness(r, blur));
        mirrored(to.control, |p| {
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
/// `blur` spreads it out, so that it stays gentle close by.
fn leg(r: [f64; 3], blur: f64) -> [f64; 3] {
    if r[1].hypot(r[2]) < 1e-9 {
        return [0.0; 3];
    }
    let strength = (1.0 + r[0] / length(r)) * closeness(r, blur);
    scale([0.0, -r[2], r[1]], strength)
}

/// One over the squared distance from a trailing vortex, levelled off within `blur`.
///
/// Simply adding `blur` to the distance would weaken the whole wake noticeably. Combining
/// two amounts of blur cancels most of that.
fn closeness(r: [f64; 3], blur: f64) -> f64 {
    blurred_inverse(r[1] * r[1] + r[2] * r[2], blur)
}

fn blurred_inverse(size2: f64, blur: f64) -> f64 {
    let blur2 = blur * blur;
    2.0 / (size2 + blur2) - 1.0 / (size2 + 4.0 * blur2)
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
