//! What happens when the plane slips slightly sideways.
//!
//! Directions: x points back, y to the right and z up. A positive sideslip means that the
//! air comes a little from the right, so it moves as (cos a, -sideslip, sin a) for an
//! angle of attack a. Results are given in the usual way for aircraft:
//!
//! - side force is positive to the right,
//! - roll is positive when the right wing goes down,
//! - yaw is positive when the nose goes right.
//!
//! So a plane that points itself back into the wind has a positive `yaw`, and one that
//! rolls away from the slip has a negative `roll`. Both are about axes lined up with the
//! oncoming air (stability axes).
//!
//! For a small slip, whatever one half of the plane gains the other loses. So, as in
//! straight flight, only the right half has to be solved, now with a mirror image of
//! opposite strength. The fin stands in the mirror and has no image. Three things
//! disturb the air in a slip: the sideways wind on tilted surfaces and on the fin, the
//! sideways wind along the vortices already there, and the wake, which drifts sideways.

use std::f64::consts::PI;

use super::super::panel::solve_linear;
use super::{
    CHORDWISE, Cell, Fin, Planform, PreparedWing, SPANWISE, Section, Strip, TAIL_SPANWISE, add,
    blurred_inverse, core, cross, dot, length, scale, sub, surfaces,
};

const FIN_SPANWISE: usize = 12;
/// The fin carries nothing in straight flight, so a few strips are enough for friction.
const FIN_FRICTION_STRIPS: usize = 4;

/// Change per radian of sideslip, based on the wing's area and span.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SurfaceShare {
    pub side_force: f64,
    pub roll: f64,
    pub yaw: f64,
}

/// Which surface the forces act on. Each is worked out with the others present.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Sideways {
    pub wing: SurfaceShare,
    pub tail: SurfaceShare,
    pub fin: SurfaceShare,
}

impl Sideways {
    pub fn total(&self) -> SurfaceShare {
        let sum = |part: fn(&SurfaceShare) -> f64| {
            [&self.wing, &self.tail, &self.fin]
                .into_iter()
                .map(part)
                .sum()
        };
        SurfaceShare {
            side_force: sum(|s| s.side_force),
            roll: sum(|s| s.roll),
            yaw: sum(|s| s.yaw),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Surface {
    Wing,
    Tail,
    Fin,
}

/// A cell with what else is needed in a slip. "Inner" is the bottom for the fin.
struct Piece {
    surface: Surface,
    inner: [f64; 3],
    outer: [f64; 3],
    /// Where the air leaves the back edge behind the inner and outer end.
    leaves: [[f64; 3]; 2],
    /// The point on the vortex level with the checkpoint.
    middle: [f64; 3],
    control: [f64; 3],
    normal: [f64; 3],
    /// How far the surface leans to the right, including what twist, camber and sweep
    /// do together. In straight flight only `normal` matters.
    lean: f64,
}

/// How far vortices are blurred where they pass another surface; see `core`.
struct Blur {
    wing: f64,
    fin: f64,
}

impl Blur {
    fn between(&self, a: Surface, b: Surface) -> f64 {
        if a == b {
            0.0
        } else if a == Surface::Wing || b == Surface::Wing {
            self.wing
        } else {
            self.fin
        }
    }
}

impl PreparedWing {
    /// The fin's strips from the bottom up. It carries nothing in straight flight.
    pub fn fin_strips(&self) -> Vec<Strip> {
        let Some(fin) = &self.fin else {
            return Vec::new();
        };
        let place = |j: usize| fin.height * j as f64 / FIN_FRICTION_STRIPS as f64;
        (0..FIN_FRICTION_STRIPS)
            .map(|j| {
                let edges = [place(j), place(j + 1)];
                Strip {
                    edges,
                    chord: fin.chord(0.5 * (edges[0] + edges[1])),
                    cl: 0.0,
                }
            })
            .collect()
    }

    /// Side force, roll and yaw per radian of sideslip, about a balance point `back` metres
    /// behind the front of the middle of the wing and level with it.
    /// `None` if the equations have no usable solution.
    pub fn sideways(&self, alpha: f64, back: f64) -> Option<Sideways> {
        let pieces = self.pieces();
        let blur = Blur {
            wing: core(&self.cells),
            fin: self.fin.map_or(0.0, |f| f.height / FIN_SPANWISE as f64),
        };
        // The fin has no strength in straight flight.
        let mut level = self.strengths_at(alpha);
        level.resize(pieces.len(), 0.0);
        // All cells of a strip leave the back edge at the same place, so their wakes can be
        // counted as one, here with the front cell.
        let mut shed = vec![0.0; pieces.len()];
        for (i, strength) in level.iter().enumerate() {
            let wing_cells = CHORDWISE * SPANWISE;
            let front = if i < wing_cells {
                i % SPANWISE
            } else {
                wing_cells + (i - wing_cells) % TAIL_SPANWISE
            };
            shed[front] += strength;
        }

        // The air pushed at `to` by all cells in straight flight, and by their wakes
        // drifting sideways, per radian.
        let straight = |to: Surface, p| {
            total(&pieces, &level, |from| {
                from.push(p, 1.0, blur.between(from.surface, to))
            })
        };
        let drift = |to: Surface, p| {
            total(&pieces, &shed, |from| {
                from.drift(p, blur.between(from.surface, to))
            })
        };
        let slip = |to: Surface, p, extra: &[f64]| {
            let pushed = total(&pieces, extra, |from| {
                from.push(p, -1.0, blur.between(from.surface, to))
            });
            add(pushed, drift(to, p))
        };

        let mut matrix: Vec<Vec<f64>> = pieces
            .iter()
            .map(|to| {
                let push = |from: &Piece| {
                    let blur = blur.between(from.surface, to.surface);
                    dot(from.push(to.control, -1.0, blur), to.normal)
                };
                pieces.iter().map(push).collect()
            })
            .collect();
        // Real airfoils answer a slip with a little more or less lift than thin sheets.
        let mut strips: Vec<(usize, usize, Vec<f64>, Section)> =
            surfaces(&self.planform, &self.tail, &self.sections)
                .into_iter()
                .map(|(start, spanwise, planform, section)| {
                    let middle = |j: usize| {
                        let cell = &self.cells[start + j];
                        0.5 * (cell.inner[1] + cell.outer[1])
                    };
                    let chords = (0..spanwise).map(|j| planform.chord(middle(j))).collect();
                    (start, spanwise, chords, section)
                })
                .collect();
        if let Some(fin) = &self.fin {
            let start = self.cells.len();
            let chords = (0..FIN_SPANWISE)
                .map(|j| {
                    let piece = &pieces[start + j];
                    fin.chord(0.5 * (piece.inner[2] + piece.outer[2]) - fin.base)
                })
                .collect();
            strips.push((start, FIN_SPANWISE, chords, self.sections.fin));
        }
        for (start, spanwise, chords, section) in strips {
            for i in 0..CHORDWISE * spanwise {
                let strip = i % spanwise;
                for row in 0..CHORDWISE {
                    matrix[start + i][start + row * spanwise + strip] +=
                        section.turn(chords[strip]);
                }
            }
        }
        let rhs = pieces
            .iter()
            .map(|to| [to.lean - dot(drift(to.surface, to.control), to.normal)])
            .collect();
        let extra: Vec<f64> = solve_linear(matrix, rhs)?.iter().map(|[x]| *x).collect();

        // Force is strength times air speed times length, square to both. Two things
        // change in a slip: the strength, and the air.
        let (sin, cos) = alpha.sin_cos();
        let (wind, side_wind) = ([cos, 0.0, sin], [0.0, -1.0, 0.0]);
        let mut result = Sideways::default();
        for (i, piece) in pieces.iter().enumerate() {
            let mut load = Load::new(back);
            let along = sub(piece.outer, piece.inner);
            let air = add(wind, straight(piece.surface, piece.middle));
            load.push(piece.middle, scale(cross(air, along), extra[i]));
            if level[i] != 0.0 {
                let air = add(side_wind, slip(piece.surface, piece.middle, &extra));
                load.push(piece.middle, scale(cross(air, along), level[i]));
            }
            // The vortices running back along the surface feel the air flowing across
            // them. The surface can only be pushed squarely.
            let across = add(scale(wind, extra[i]), scale(side_wind, level[i]));
            let ends = [(piece.inner, -1.0), (piece.outer, 1.0)];
            for ((start, sign), leaves) in ends.into_iter().zip(piece.leaves) {
                let push = dot(cross(across, sub(leaves, start)), piece.normal);
                let middle = scale(add(start, leaves), 0.5);
                load.push(middle, scale(piece.normal, sign * push));
            }
            let (share, halves) = match piece.surface {
                Surface::Wing => (&mut result.wing, 2.0),
                Surface::Tail => (&mut result.tail, 2.0),
                Surface::Fin => (&mut result.fin, 1.0),
            };
            // Speed and density are 1, so the pressure of the oncoming air is a half.
            let size = 0.5 * self.planform.area();
            let [roll, _, yaw] = scale(load.moment, -halves / (size * self.planform.span));
            share.side_force += halves * load.force[1] / size;
            share.roll += roll * cos + yaw * sin;
            share.yaw += yaw * cos - roll * sin;
        }
        Some(result)
    }

    /// The cells of the right half of the wing and tail, in their usual order, then the
    /// fin's.
    fn pieces(&self) -> Vec<Piece> {
        let (wing, tail) = self.cells.split_at(CHORDWISE * SPANWISE);
        let mut pieces: Vec<Piece> = wing
            .iter()
            .enumerate()
            .map(|(i, cell)| half_piece(cell, i / SPANWISE, &self.planform, [0.0; 3], 0.0))
            .collect();
        if let Some(t) = &self.tail {
            let shift = [t.back, 0.0, t.height];
            pieces.extend(tail.iter().enumerate().map(|(i, cell)| {
                half_piece(cell, i / TAIL_SPANWISE, &t.planform, shift, t.incidence)
            }));
        }
        if let Some(fin) = &self.fin {
            pieces.extend(fin_pieces(fin));
        }
        pieces
    }
}

/// Adds up a force and its moment about the balance point.
struct Load {
    balance: [f64; 3],
    force: [f64; 3],
    moment: [f64; 3],
}

impl Load {
    fn new(back: f64) -> Self {
        Self {
            balance: [back, 0.0, 0.0],
            force: [0.0; 3],
            moment: [0.0; 3],
        }
    }

    fn push(&mut self, at: [f64; 3], force: [f64; 3]) {
        self.force = add(self.force, force);
        self.moment = add(self.moment, cross(sub(at, self.balance), force));
    }
}

/// What a cell in the given row of a wing or tail needs in a slip.
fn half_piece(
    cell: &Cell,
    row: usize,
    planform: &Planform,
    shift: [f64; 3],
    incidence: f64,
) -> Piece {
    let leaves = [cell.inner, cell.outer].map(|end| {
        let x = shift[0] + planform.point(1.0, end[1])[0];
        [x, end[1], end[2]]
    });
    let y = cell.control[1];
    let part = (y - cell.inner[1]) / (cell.outer[1] - cell.inner[1]);
    let middle = add(cell.inner, scale(sub(cell.outer, cell.inner), part));

    // The height of the surface is its front edge, less what twist takes off further
    // back, plus the camber. Its slope to the right at a fixed distance back follows.
    let along = (row as f64 + 0.75) / CHORDWISE as f64;
    let [x, n_y, n_z] = cell.normal;
    let twist = planform.twist * 2.0 * y / planform.span + incidence;
    let camber_slope = -(x.atan2(n_y.hypot(n_z)) - twist).tan();
    let sweep = planform.sweep.tan();
    let widening = 2.0 * (planform.tip_chord - planform.root_chord) / planform.span;
    let slope = planform.dihedral.tan() + twist.tan() * sweep
        - along * planform.chord(y) * planform.twist * 2.0 / planform.span
        - camber_slope * (sweep + along * widening);
    Piece {
        surface: if cell.is_tail {
            Surface::Tail
        } else {
            Surface::Wing
        },
        inner: cell.inner,
        outer: cell.outer,
        leaves,
        middle,
        control: cell.control,
        normal: cell.normal,
        lean: -slope * n_z,
    }
}

/// Both ends of the fin are free, so its strips get narrower towards both.
fn fin_place(fin: &Fin, j: f64) -> f64 {
    0.5 * fin.height * (1.0 - (PI * j / FIN_SPANWISE as f64).cos())
}

fn fin_pieces(fin: &Fin) -> Vec<Piece> {
    let mut pieces = Vec::with_capacity(CHORDWISE * FIN_SPANWISE);
    for i in 0..CHORDWISE {
        let along = |part: f64| (i as f64 + part) / CHORDWISE as f64;
        for j in 0..FIN_SPANWISE {
            let ends = [fin_place(fin, j as f64), fin_place(fin, j as f64 + 1.0)];
            let up = fin_place(fin, j as f64 + 0.5);
            pieces.push(Piece {
                surface: Surface::Fin,
                inner: fin.point(along(0.25), ends[0]),
                outer: fin.point(along(0.25), ends[1]),
                leaves: ends.map(|up| fin.point(1.0, up)),
                middle: fin.point(along(0.25), up),
                control: fin.point(along(0.75), up),
                // To the left, so that a positive strength pushes that way, as a
                // positive strength pushes the wing up.
                normal: [0.0, -1.0, 0.0],
                lean: -1.0,
            });
        }
    }
    pieces
}

/// Adds up what every cell causes, each times its strength.
fn total(pieces: &[Piece], strengths: &[f64], effect: impl Fn(&Piece) -> [f64; 3]) -> [f64; 3] {
    pieces
        .iter()
        .zip(strengths)
        .filter(|(_, strength)| **strength != 0.0)
        .fold([0.0; 3], |sum, (from, strength)| {
            add(sum, scale(effect(from), *strength))
        })
}

impl Piece {
    /// The air speed this cell causes at `p` per unit of strength. Its mirror image, if it
    /// has one, has the strength `image`.
    fn push(&self, p: [f64; 3], image: f64, blur: f64) -> [f64; 3] {
        // Where the fin meets the tail, the vortices along the span need blurring too.
        self.with_image(p, image, |p| {
            let legs = sub(
                leg(sub(p, self.outer), 0.0, blur),
                leg(sub(p, self.inner), 0.0, blur),
            );
            let (a, b) = (sub(p, self.inner), sub(p, self.outer));
            let along = sub(self.outer, self.inner);
            let cross = cross(a, b);
            let length2 = dot(along, along);
            let away2 = dot(cross, cross) / length2;
            if away2 < 1e-18 {
                return legs;
            }
            let k = dot(along, a) / length(a) - dot(along, b) / length(b);
            add(
                legs,
                scale(cross, k * blurred_inverse(away2, blur) / length2),
            )
        })
    }

    /// How that changes per radian of sideslip, because behind the back edge the wake
    /// drifts to the left. For the strengths in straight flight, which are the same on
    /// both sides: seen in the mirror, the other wake drifts the other way.
    fn drift(&self, p: [f64; 3], blur: f64) -> [f64; 3] {
        const STEP: f64 = 1e-4;
        self.with_image(p, -1.0, |p| {
            let change = |start| {
                let r = sub(p, start);
                let both = sub(leg(r, STEP, blur), leg(r, -STEP, blur));
                scale(both, 0.5 / STEP)
            };
            sub(change(self.leaves[1]), change(self.leaves[0]))
        })
    }

    fn with_image(
        &self,
        p: [f64; 3],
        image: f64,
        effect: impl Fn([f64; 3]) -> [f64; 3],
    ) -> [f64; 3] {
        let mut sum = effect(p);
        if self.surface != Surface::Fin {
            let [x, y, z] = effect([p[0], -p[1], p[2]]);
            sum = add(sum, scale([x, -y, z], image));
        }
        scale(sum, 0.25 / PI)
    }
}

/// Like the function of the same name for straight flight, but the vortex runs `drift`
/// radians to the left of straight back.
fn leg(r: [f64; 3], drift: f64, blur: f64) -> [f64; 3] {
    let (sin, cos) = drift.sin_cos();
    let direction = [cos, -sin, 0.0];
    let around = cross(direction, r);
    let away2 = dot(around, around);
    if away2 < 1e-18 {
        return [0.0; 3];
    }
    let strength = (1.0 + dot(direction, r) / length(r)) * blurred_inverse(away2, blur);
    scale(around, strength)
}
