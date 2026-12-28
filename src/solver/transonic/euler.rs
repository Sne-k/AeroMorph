//! Marches air without friction around an airfoil until it stops changing.
//!
//! The cell-centred scheme of Jameson, Schmidt and Turkel: each cell keeps count of
//! the mass, momentum and energy crossing its four sides. A little artificial
//! smoothing keeps the sums steady, and more of it is added at shock waves. Coarser
//! copies of the grid (multigrid) carry changes across the flow quickly.
//!
//! Units: the density and the speed of sound far away are 1, and so is the chord.

use std::ops::Range;

use super::grid::Grid;
use crate::geometry::Point;

pub const GAMMA: f64 = 1.4; // air

/// Mass, momentum in x and y, and energy, for each unit of area.
pub type State = [f64; 4];

/// Strength of the smoothing at shocks, and of the background smoothing.
const SHOCK_SMOOTHING: f64 = 0.5;
const BACKGROUND_SMOOTHING: f64 = 1.0 / 32.0;

/// Five steps, with the smoothing worked out afresh in three of them.
const STAGES: [f64; 5] = [1.0 / 4.0, 1.0 / 6.0, 3.0 / 8.0, 1.0 / 2.0, 1.0];
const FRESH: [f64; 5] = [1.0, 0.0, 0.56, 0.0, 0.44];
/// Step size compared with the time sound needs to cross a cell, with and without
/// averaging changes over neighbouring cells.
const STEP: f64 = 6.0;
const PLAIN_STEP: f64 = 3.0;

/// Empty cells kept around the edge of each array.
const MARGIN: usize = 2;

/// The undisturbed air, and the swirl that a lifting wing causes far away.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Far {
    pub mach: f64,
    pub alpha: f64,
    /// Lift coefficient used for the swirl.
    pub lift: f64,
}

impl Far {
    pub fn enthalpy(&self) -> f64 {
        1.0 / (GAMMA - 1.0) + 0.5 * self.mach * self.mach
    }

    pub fn state(&self) -> State {
        let (sin, cos) = self.alpha.sin_cos();
        self.with_velocity(self.mach * cos, self.mach * sin)
    }

    /// The air with this velocity, if nothing but a smooth change of speed happened
    /// to it.
    fn with_velocity(&self, u: f64, v: f64) -> State {
        let sound2 = (GAMMA - 1.0) * (self.enthalpy() - 0.5 * (u * u + v * v));
        let density = sound2.powf(1.0 / (GAMMA - 1.0));
        let pressure = density * sound2 / GAMMA;
        full(density, u, v, pressure)
    }

    /// Undisturbed air plus the swirl of a vortex at the quarter chord, squeezed the
    /// way compressible air squeezes it.
    fn at(&self, place: Point) -> State {
        let (dx, dy) = (place.x - 0.25, place.y);
        let (sin, cos) = self.alpha.sin_cos();
        let across = (dy * cos - dx * sin) * self.mach;
        let distance2 = dx * dx + dy * dy;
        let squeeze = (1.0 - self.mach * self.mach).sqrt();
        let swirl = 0.5 * self.lift * self.mach * squeeze
            / (2.0 * std::f64::consts::PI * (distance2 - across * across));
        self.with_velocity(self.mach * cos + swirl * dy, self.mach * sin - swirl * dx)
    }
}

fn full(density: f64, u: f64, v: f64, pressure: f64) -> State {
    let energy = pressure / (GAMMA - 1.0) + 0.5 * density * (u * u + v * v);
    [density, density * u, density * v, energy]
}

pub fn pressure(w: &State) -> f64 {
    (GAMMA - 1.0) * (w[3] - 0.5 * (w[1] * w[1] + w[2] * w[2]) / w[0])
}

/// The air in a cell in the form the sums need.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Air {
    /// Like [`State`], but with the total enthalpy in place of the energy.
    /// Smoothing that instead leaves the total enthalpy alone in steady flow.
    carried: State,
    pub velocity: [f64; 2],
    pub pressure: f64,
}

impl Air {
    fn new(w: &State) -> Self {
        let pressure = pressure(w);
        Self {
            carried: [w[0], w[1], w[2], w[3] + pressure],
            velocity: [w[1] / w[0], w[2] / w[0]],
            pressure,
        }
    }

    pub fn density(&self) -> f64 {
        self.carried[0]
    }

    pub fn sound(&self) -> f64 {
        (GAMMA * self.pressure / self.density()).sqrt()
    }

    pub fn mach(&self) -> f64 {
        self.velocity[0].hypot(self.velocity[1]) / self.sound()
    }

    pub fn enthalpy(&self) -> f64 {
        self.carried[3] / self.density()
    }

    /// 1 in undisturbed air. Only shocks should raise it.
    pub fn entropy(&self) -> f64 {
        GAMMA * self.pressure / self.density().powf(GAMMA)
    }

    /// Continues a trend from `next` through `self`. A slope of 1 is a straight line.
    fn beyond(&self, next: &Self, slope: f64) -> Self {
        let line = |near: f64, next: f64| near + slope * (near - next);
        Self {
            carried: std::array::from_fn(|k| line(self.carried[k], next.carried[k])),
            velocity: self.velocity,
            pressure: line(self.pressure, next.pressure),
        }
    }

    /// What this air carries across a side.
    #[inline(always)]
    fn across(&self, side: Point) -> State {
        let volume = self.velocity[0] * side.x + self.velocity[1] * side.y;
        [
            volume * self.carried[0],
            volume * self.carried[1] + self.pressure * side.x,
            volume * self.carried[2] + self.pressure * side.y,
            volume * self.carried[3],
        ]
    }
}

/// How a grid is used.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Role {
    /// Gives the answer, so it smooths as little as possible.
    Answer,
    /// Gives the first guess for a finer grid, so it need not be as sharp.
    Guess,
    /// Only speeds up a finer grid, with simple smoothing of this strength.
    Helper(f64),
}

/// One grid with the flow on it. Cell arrays include a margin; see [`Level::cell`].
#[derive(Debug, Clone)]
pub struct Level {
    pub around: usize,
    pub outward: usize,
    role: Role,
    area: Vec<f64>,
    /// Sides between a cell and the one before it, going around: length times the
    /// direction it faces.
    spoke: Vec<Point>,
    /// Sides between a cell and the one inside it.
    ring: Vec<Point>,
    /// Middles of the outermost sides.
    edge: Vec<Point>,
    state: Vec<State>,
    air: Vec<Air>,
    /// What a coarse grid must add to agree with the finer one.
    forcing: Vec<State>,
    /// What still flows out of each cell on balance.
    residual: Vec<State>,
    smoothing: Vec<State>,
    start: Vec<State>,
    step: Vec<f64>,
    /// How fast waves cross each cell, around and outwards.
    wave: Vec<[f64; 2]>,
    /// How sharply the pressure bends, around and outwards.
    bend: Vec<[f64; 2]>,
    around_lines: Vec<Elimination>,
    outward_lines: Vec<Elimination>,
}

/// Elimination factors for averaging changes along a line of cells.
#[derive(Debug, Clone, Copy, Default)]
struct Elimination {
    /// How strongly the cell is averaged with its neighbours.
    spread: f64,
    inverse: f64,
    factor: f64,
    /// Correction for joining the ends of a line that goes all the way around.
    join: f64,
}

impl Level {
    pub fn new(grid: &Grid, role: Role, start: State) -> Self {
        let (around, outward) = (grid.around, grid.outward);
        let cells = (around + 2 * MARGIN) * (outward + 2 * MARGIN);
        let mut level = Self {
            around,
            outward,
            role,
            area: vec![1.0; cells],
            spoke: Vec::with_capacity((around + 1) * outward),
            ring: Vec::with_capacity(around * (outward + 1)),
            edge: Vec::with_capacity(around),
            state: vec![start; cells],
            air: vec![Air::new(&start); cells],
            forcing: vec![[0.0; 4]; cells],
            residual: vec![[0.0; 4]; cells],
            smoothing: vec![[0.0; 4]; cells],
            start: vec![[0.0; 4]; cells],
            step: vec![0.0; cells],
            wave: vec![[0.0; 2]; cells],
            bend: vec![[0.0; 2]; cells],
            around_lines: vec![Elimination::default(); around * outward],
            outward_lines: vec![Elimination::default(); around * outward],
        };
        for j in 0..outward {
            for i in 0..around {
                let c = level.cell(i, j);
                level.area[c] = grid.area(i, j);
            }
            for i in 0..=around {
                let (a, b) = (grid.point(i, j), grid.point(i, j + 1));
                level.spoke.push(Point {
                    x: b.y - a.y,
                    y: a.x - b.x,
                });
            }
        }
        for j in 0..=outward {
            for i in 0..around {
                let (a, b) = (grid.point(i, j), grid.point(i + 1, j));
                level.ring.push(Point {
                    x: a.y - b.y,
                    y: b.x - a.x,
                });
                if j == outward {
                    level.edge.push(Point {
                        x: 0.5 * (a.x + b.x),
                        y: 0.5 * (a.y + b.y),
                    });
                }
            }
        }
        level
    }

    fn width(&self) -> usize {
        self.around + 2 * MARGIN
    }

    fn cell(&self, i: usize, j: usize) -> usize {
        (j + MARGIN) * self.width() + i + MARGIN
    }

    /// The cells of ring `j`, without the margin.
    fn row(&self, j: usize) -> Range<usize> {
        let first = self.cell(0, j);
        first..first + self.around
    }

    pub fn air(&self, i: usize, j: usize) -> &Air {
        &self.air[self.cell(i, j)]
    }

    /// The state of every cell, to begin another run from.
    pub fn states(&self) -> &[State] {
        &self.state
    }

    /// Takes over the state of every cell from a run on the same grid.
    pub fn restore(&mut self, states: &[State]) {
        self.state.copy_from_slice(states);
        self.refresh();
    }

    /// Starts this grid from the flow found on the next coarser one.
    pub fn begin_from(&mut self, coarse: &Self) {
        for j in 0..self.outward {
            for i in 0..self.around {
                let c = self.cell(i, j);
                self.state[c] = coarse.state[coarse.cell(i / 2, j / 2)];
            }
        }
        self.refresh();
    }

    /// False once any cell has lost its air or its pressure.
    fn is_physical(&self) -> bool {
        (0..self.outward).all(|j| {
            self.state[self.row(j)]
                .iter()
                .all(|w| w.iter().all(|v| v.is_finite()) && w[0] > 0.0 && pressure(w) > 0.0)
        })
    }

    /// Brings `air` up to date, and fills the margin so that every cell has neighbours.
    fn refresh(&mut self) {
        let (ni, nj, width) = (self.around, self.outward, self.width());
        for j in 0..nj {
            let row = self.row(j);
            for (air, w) in self.air[row.clone()].iter_mut().zip(&self.state[row]) {
                *air = Air::new(w);
            }
        }
        // A straight line keeps the smoothing from acting on the flow along the wall.
        // While the flow is still settling, a flat one is safer.
        let slope = if self.role == Role::Answer { 1.0 } else { 0.0 };
        for i in 0..ni {
            let (first, last) = (self.cell(i, 0), self.cell(i, nj - 1));
            self.air[first - width] = self.air[first].beyond(&self.air[first + width], slope);
            self.air[last + width] = self.air[last].beyond(&self.air[last - width], slope);
        }
        for row in MARGIN - 1..=nj + MARGIN {
            let first = row * width + MARGIN;
            for k in 0..MARGIN {
                self.air[first - 1 - k] = self.air[first + ni - 1 - k];
                self.air[first + ni + k] = self.air[first + k];
            }
        }
    }

    /// Pressure on the airfoil at the middle of each side.
    fn wall_pressure(&self, i: usize) -> f64 {
        let c = self.cell(i, 0);
        1.5 * self.air[c].pressure - 0.5 * self.air[c + self.width()].pressure
    }

    /// What crosses the outer edge, from the waves that travel in and out through it.
    fn outer_flux(&self, i: usize, far: &Far) -> State {
        let side = self.ring[self.outward * self.around + i];
        let length = side.x.hypot(side.y);
        let (nx, ny) = (side.x / length, side.y / length);
        let split = |air: &Air| {
            let [u, v] = air.velocity;
            (u * nx + v * ny, v * nx - u * ny, air.sound(), air.entropy())
        };
        let (out_in, along_in, sound_in, entropy_in) = split(self.air(i, self.outward - 1));
        let (out_far, along_far, sound_far, entropy_far) = split(&Air::new(&far.at(self.edge[i])));
        let k = 2.0 / (GAMMA - 1.0);
        let (leaving, arriving) = (out_in + k * sound_in, out_far - k * sound_far);
        let out = 0.5 * (leaving + arriving);
        let (along, entropy) = if out > 0.0 {
            (along_in, entropy_in)
        } else {
            (along_far, entropy_far)
        };
        let sound2 = ((leaving - arriving) / (2.0 * k)).powi(2);
        let density = (sound2 / entropy).powf(1.0 / (GAMMA - 1.0));
        let (u, v) = (out * nx - along * ny, out * ny + along * nx);
        Air::new(&full(density, u, v, density * sound2 / GAMMA)).across(side)
    }

    /// Adds up what flows out of every cell.
    fn balance(&mut self, far: &Far) {
        let (ni, nj, width) = (self.around, self.outward, self.width());
        for j in 0..nj {
            let row = self.row(j);
            let air = &self.air[row.start - 1..=row.end];
            let sides = &self.spoke[j * (ni + 1)..(j + 1) * (ni + 1)];
            let mut before = mean_flux(&air[0], &air[1], sides[0]);
            for ((out, pair), &side) in self.residual[row]
                .iter_mut()
                .zip(air[1..].windows(2))
                .zip(&sides[1..])
            {
                let after = mean_flux(&pair[0], &pair[1], side);
                *out = std::array::from_fn(|k| after[k] - before[k]);
                before = after;
            }
        }
        for i in 0..ni {
            let (side, p) = (self.ring[i], self.wall_pressure(i));
            let c = self.cell(i, 0);
            self.residual[c][1] -= p * side.x;
            self.residual[c][2] -= p * side.y;
            let flux = self.outer_flux(i, far);
            let c = self.cell(i, nj - 1);
            add(&mut self.residual[c], &flux, 1.0);
        }
        for j in 1..nj {
            let row = self.row(j);
            let (inner, outer) = self.residual.split_at_mut(row.start);
            let below = row.start - width..row.end - width;
            for (((inner, outer), (a, b)), &side) in inner[below.clone()]
                .iter_mut()
                .zip(&mut outer[..ni])
                .zip(self.air[below].iter().zip(&self.air[row]))
                .zip(&self.ring[j * ni..(j + 1) * ni])
            {
                let flux = mean_flux(a, b, side);
                add(inner, &flux, 1.0);
                add(outer, &flux, -1.0);
            }
        }
    }

    /// Works out how fast waves cross each cell, and from that the time step.
    fn time_steps(&mut self) {
        let (ni, nj) = (self.around, self.outward);
        for j in 0..nj {
            for i in 0..ni {
                let c = self.cell(i, j);
                let air = &self.air[c];
                let ([u, v], sound) = (air.velocity, air.sound());
                let speed = |a: Point, b: Point| {
                    let (x, y) = (0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
                    (u * x + v * y).abs() + sound * (x * x + y * y).sqrt()
                };
                let (s, r) = (j * (ni + 1) + i, j * ni + i);
                let wave = [
                    speed(self.spoke[s], self.spoke[s + 1]),
                    speed(self.ring[r], self.ring[r + ni]),
                ];
                let sum = wave[0] + wave[1];
                self.wave[c] = wave;
                self.step[c] = STEP / sum;
                let [around, outward] = wave.map(|own| {
                    let excess = STEP / PLAIN_STEP * 2.0 * own / sum;
                    (0.25 * (excess * excess - 1.0)).max(0.0)
                });
                self.around_lines[r].spread = around;
                self.outward_lines[r].spread = outward;
            }
            let row = self.row(j);
            self.wave[row.start - 1] = self.wave[row.end - 1];
            self.wave[row.end] = self.wave[row.start];
            eliminate_loop(&mut self.around_lines[j * ni..(j + 1) * ni]);
        }
        for j in 0..nj {
            for i in 0..ni {
                let before = if j == 0 {
                    Elimination::default()
                } else {
                    self.outward_lines[(j - 1) * ni + i]
                };
                let line = &mut self.outward_lines[j * ni + i];
                let ends = f64::from(u8::from(j > 0) + u8::from(j + 1 < nj));
                line.factor = -before.spread * before.inverse;
                line.inverse = 1.0 / (1.0 + line.spread * (ends + line.factor));
            }
        }
    }

    /// Adds `share` of a fresh smoothing to what is left of the old one.
    fn smooth(&mut self, share: f64) {
        let (nj, width) = (self.outward, self.width());
        for j in 0..nj {
            let row = self.row(j);
            for old in &mut self.smoothing[row.clone()] {
                *old = old.map(|v| v * (1.0 - share));
            }
            // Pressure that bends sharply from cell to cell gives a shock away.
            for c in row.clone() {
                let p = |c: usize| self.air[c].pressure;
                let bend = |gap: usize| {
                    let (sides, middle) = (p(c - gap) + p(c + gap), 2.0 * p(c));
                    (sides - middle).abs() / (sides + middle)
                };
                self.bend[c] = [bend(1), bend(width)];
            }
            self.bend[row.start - 1] = self.bend[row.end - 1];
            self.bend[row.end] = self.bend[row.start];
        }
        for j in 0..nj {
            let row = self.row(j);
            let mut before = self.smoothing_between(row.start, 1, 0);
            for c in row {
                let after = self.smoothing_between(c + 1, 1, 0);
                for k in 0..4 {
                    self.smoothing[c][k] += share * (after[k] - before[k]);
                }
                before = after;
            }
        }
        for j in 1..nj {
            for c in self.row(j) {
                let between = self.smoothing_between(c, width, 1);
                add(&mut self.smoothing[c - width], &between, share);
                add(&mut self.smoothing[c], &between, -share);
            }
        }
    }

    /// The smoothing between a cell and the one `gap` before it.
    #[inline(always)]
    fn smoothing_between(&self, c: usize, gap: usize, way: usize) -> State {
        let wave = 0.5 * (self.wave[c - gap][way] + self.wave[c][way]);
        let (before, own) = (&self.air[c - gap].carried, &self.air[c].carried);
        if let Role::Helper(strength) = self.role {
            return std::array::from_fn(|k| strength * wave * (own[k] - before[k]));
        }
        let (first, last) = (&self.air[c - 2 * gap].carried, &self.air[c + gap].carried);
        let shock = SHOCK_SMOOTHING * self.bend[c - gap][way].max(self.bend[c][way]);
        let background = (BACKGROUND_SMOOTHING - shock).max(0.0);
        std::array::from_fn(|k| {
            let jump = own[k] - before[k];
            wave * (shock * jump - background * (last[k] - first[k] - 3.0 * jump))
        })
    }

    /// Works out `residual`, with `share` of the smoothing done afresh.
    fn evaluate(&mut self, far: &Far, share: f64) {
        self.refresh();
        self.balance(far);
        if share > 0.0 {
            self.smooth(share);
        }
        for j in 0..self.outward {
            let row = self.row(j);
            for ((sum, forcing), smoothing) in self.residual[row.clone()]
                .iter_mut()
                .zip(&self.forcing[row.clone()])
                .zip(&self.smoothing[row])
            {
                for k in 0..4 {
                    sum[k] += forcing[k] - smoothing[k];
                }
            }
        }
    }

    /// One time step in five stages.
    fn march(&mut self, far: &Far) {
        self.refresh();
        self.time_steps();
        self.start.copy_from_slice(&self.state);
        for (stage, share) in STAGES.into_iter().zip(FRESH) {
            self.evaluate(far, share);
            self.average_changes();
            for j in 0..self.outward {
                let row = self.row(j);
                for ((new, old), change) in self.state[row.clone()]
                    .iter_mut()
                    .zip(&self.start[row.clone()])
                    .zip(&self.residual[row])
                {
                    *new = std::array::from_fn(|k| old[k] - stage * change[k]);
                }
            }
        }
    }

    /// Turns `residual` into changes, each spread over neighbouring cells. That
    /// allows a larger time step.
    fn average_changes(&mut self) {
        let (ni, nj, width) = (self.around, self.outward, self.width());
        for j in 0..nj {
            let row = self.row(j);
            let line = &self.around_lines[j * ni..(j + 1) * ni];
            let changes = &mut self.residual[row.clone()];
            let mut before = [0.0; 4];
            for ((change, e), step) in changes.iter_mut().zip(line).zip(&self.step[row]) {
                before =
                    std::array::from_fn(|k| (change[k] * step + e.spread * before[k]) * e.inverse);
                *change = before;
            }
            let mut after = [0.0; 4];
            let mut factor = 0.0;
            for (change, e) in changes.iter_mut().zip(line).rev() {
                add(change, &after, -factor);
                (after, factor) = (*change, e.factor);
            }
            let (first, last) = (changes[0], changes[ni - 1]);
            // The first cell also neighbours the last. See `eliminate_loop`.
            let share = line[0].spread / (1.0 + 2.0 * line[0].spread);
            let ends: State = std::array::from_fn(|k| first[k] + share * last[k]);
            for (change, e) in changes.iter_mut().zip(line) {
                add(change, &ends, -e.join);
            }
        }
        for j in 1..=nj {
            let row = self.row(j - 1);
            let (inner, outer) = self.residual.split_at_mut(row.start);
            let line = &self.outward_lines[(j - 1) * ni..j * ni];
            if j == 1 {
                for (change, e) in outer[..ni].iter_mut().zip(line) {
                    *change = change.map(|v| v * e.inverse);
                }
            } else {
                let before = &inner[row.start - width..row.end - width];
                for ((change, before), e) in outer[..ni].iter_mut().zip(before).zip(line) {
                    for k in 0..4 {
                        change[k] = (change[k] + e.spread * before[k]) * e.inverse;
                    }
                }
            }
        }
        for j in (0..nj - 1).rev() {
            let row = self.row(j);
            let (inner, outer) = self.residual.split_at_mut(row.end);
            let after = &outer[width - ni..width];
            let line = &self.outward_lines[(j + 1) * ni..(j + 2) * ni];
            for ((change, after), e) in inner[row].iter_mut().zip(after).zip(line) {
                add(change, after, -e.factor);
            }
        }
    }

    /// Hands the flow and what is still out of balance to a coarser grid.
    fn hand_down(&self, coarse: &mut Self, far: &Far) {
        let width = self.width();
        coarse.forcing.fill([0.0; 4]);
        let mut wanted = vec![[0.0; 4]; coarse.state.len()];
        for j in 0..coarse.outward {
            for i in 0..coarse.around {
                let c = self.cell(2 * i, 2 * j);
                let parts = [c, c + 1, c + width, c + width + 1];
                let whole: f64 = parts.iter().map(|&part| self.area[part]).sum();
                let up = coarse.cell(i, j);
                coarse.state[up] = [0.0; 4];
                for part in parts {
                    let share = self.area[part] / whole;
                    add(&mut coarse.state[up], &self.state[part], share);
                    add(&mut wanted[up], &self.residual[part], 1.0);
                }
            }
        }
        coarse.refresh();
        coarse.time_steps();
        coarse.evaluate(far, 1.0);
        for ((forcing, wanted), own) in coarse.forcing.iter_mut().zip(&wanted).zip(&coarse.residual)
        {
            *forcing = std::array::from_fn(|k| wanted[k] - own[k]);
        }
    }

    /// Adds the change found on a coarser grid, blended between its cells.
    fn take_up(&mut self, coarse: &Self, before: &[State]) {
        let (ni, nj) = (coarse.around, coarse.outward);
        let change = |i: usize, j: usize| -> State {
            let c = coarse.cell(i, j);
            std::array::from_fn(|k| coarse.state[c][k] - before[c][k])
        };
        for j in 0..self.outward {
            let near_j = j / 2;
            let next_j = if j % 2 == 0 {
                near_j.saturating_sub(1)
            } else {
                (near_j + 1).min(nj - 1)
            };
            for i in 0..self.around {
                let near_i = i / 2;
                let next_i = if i % 2 == 0 {
                    (near_i + ni - 1) % ni
                } else {
                    (near_i + 1) % ni
                };
                let (a, b) = (change(near_i, near_j), change(next_i, near_j));
                let (d, e) = (change(near_i, next_j), change(next_i, next_j));
                let c = self.cell(i, j);
                let old = self.state[c];
                let (least_density, least_pressure) = (0.3 * old[0], 0.3 * pressure(&old));
                // Never let a change remove most of the air or its pressure.
                let mut size = 1.0;
                for _ in 0..8 {
                    let new: State = std::array::from_fn(|k| {
                        old[k] + size * (9.0 * a[k] + 3.0 * (b[k] + d[k]) + e[k]) / 16.0
                    });
                    if new[0] > least_density && pressure(&new) > least_pressure {
                        self.state[c] = new;
                        break;
                    }
                    size *= 0.5;
                }
            }
        }
    }

    /// Mass out of balance in all cells together, as a share of the mass that flows
    /// through an area as tall as the chord.
    fn imbalance(&self, far: &Far) -> f64 {
        let sum: f64 = (0..self.outward)
            .flat_map(|j| &self.residual[self.row(j)])
            .map(|r| r[0].abs())
            .sum();
        sum / far.mach
    }

    /// Lift and drag coefficients from the pressure on the airfoil.
    fn forces(&self, far: &Far) -> (f64, f64) {
        let (mut x, mut y) = (0.0, 0.0);
        for (i, side) in self.ring[..self.around].iter().enumerate() {
            let cp = self.wall_cp(i, far);
            x -= cp * side.x;
            y -= cp * side.y;
        }
        let (sin, cos) = far.alpha.sin_cos();
        (y * cos - x * sin, x * cos + y * sin)
    }

    /// Pressure coefficient on the airfoil at the middle of each side.
    pub fn wall_cp(&self, i: usize, far: &Far) -> f64 {
        (self.wall_pressure(i) - 1.0 / GAMMA) / (0.5 * far.mach * far.mach)
    }
}

/// Prepares to average along a line whose ends meet: it is solved as an open line,
/// followed by a correction for joining the ends (Sherman and Morrison's formula).
fn eliminate_loop(line: &mut [Elimination]) {
    let last = line.len() - 1;
    let (first_spread, last_spread) = (line[0].spread, line[last].spread);
    let gamma = 1.0 + 2.0 * first_spread;
    let mut before = Elimination::default();
    for (i, e) in line.iter_mut().enumerate() {
        let mut middle = 1.0 + 2.0 * e.spread;
        let mut source = 0.0;
        if i == 0 {
            middle += gamma;
            source = -gamma;
        } else if i == last {
            middle += last_spread * first_spread / gamma;
            source = -last_spread;
        }
        e.factor = -before.spread * before.inverse;
        e.inverse = 1.0 / (middle + e.spread * e.factor);
        e.join = (source + e.spread * before.join) * e.inverse;
        before = *e;
    }
    for i in (0..last).rev() {
        line[i].join -= line[i + 1].factor * line[i + 1].join;
    }
    let scale = 1.0 + line[0].join + first_spread / gamma * line[last].join;
    for e in line {
        e.join /= scale;
    }
}

#[inline(always)]
fn add(sum: &mut State, change: &State, share: f64) {
    for (sum, change) in sum.iter_mut().zip(change) {
        *sum += share * change;
    }
}

#[inline(always)]
fn mean_flux(a: &Air, b: &Air, side: Point) -> State {
    let (a, b) = (a.across(side), b.across(side));
    std::array::from_fn(|k| 0.5 * (a[k] + b[k]))
}

/// One multigrid cycle: a step on this grid, then help from the coarser ones, then
/// another step to smooth over the joins. Returns the mass out of balance at its start.
fn cycle(levels: &mut [Level], far: &Far) -> f64 {
    let Some((fine, rest)) = levels.split_first_mut() else {
        return 0.0;
    };
    fine.march(far);
    let Some(coarse) = rest.first_mut() else {
        return 0.0;
    };
    fine.evaluate(far, 1.0);
    let imbalance = fine.imbalance(far);
    fine.hand_down(coarse, far);
    let before = coarse.state.clone();
    cycle(rest, far);
    fine.take_up(&rest[0], &before);
    fine.march(far);
    imbalance
}

/// How a run went after a cycle.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Progress {
    pub cl: f64,
    pub cd: f64,
    /// Mass out of balance. 0 when the flow has settled completely.
    pub imbalance: f64,
}

/// Runs one cycle on `levels`, finest first, and measures the result. `None` if the
/// flow broke down.
pub fn advance(levels: &mut [Level], far: &mut Far) -> Option<Progress> {
    let imbalance = cycle(levels, far);
    let fine = &mut levels[0];
    if !fine.is_physical() {
        return None;
    }
    fine.refresh();
    let (cl, cd) = fine.forces(far);
    far.lift = cl;
    (cl.is_finite() && cd.is_finite() && imbalance.is_finite()).then_some(Progress {
        cl,
        cd,
        imbalance,
    })
}

#[cfg(test)]
mod tests {
    use super::super::grid::Size;
    use super::*;
    use crate::geometry::Naca4;

    #[test]
    fn undisturbed_air_stays_undisturbed() {
        let size = Size {
            around: 64,
            outward: 24,
            radius: 50.0,
        };
        let grid = Grid::new(&Naca4::from_code("4412").unwrap(), size).unwrap();
        let far = Far {
            mach: 0.8,
            alpha: 0.05,
            lift: 0.0,
        };
        let mut level = Level::new(&grid, Role::Answer, far.state());
        level.time_steps();
        level.evaluate(&far, 1.0);
        // The airfoil itself is in the way of the innermost cells.
        for j in 1..size.outward {
            for r in &level.residual[level.row(j)] {
                assert!(r.iter().all(|v| v.abs() < 1e-13), "ring {j}: {r:?}");
            }
        }
    }
}
