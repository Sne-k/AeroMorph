//! Wraps an airfoil in rings of small cells.
//!
//! The airfoil is bent into a circle by two maps that keep right angles: a
//! Karman-Trefftz map, which opens out the sharp trailing edge, and Theodorsen's
//! method, which rounds off what is left. A plain grid of circles and spokes
//! around that circle is then bent back. Its lines still cross at right angles,
//! and it is finest at the nose and the trailing edge, where the flow needs it.

use std::f64::consts::PI;
use std::ops::{Add, Div, Mul, Sub};

use crate::geometry::{Naca4, Point};

/// Points used to describe each surface while rounding it off.
const TABLE_PER_SIDE: usize = 4000;
/// Points around the circle for Theodorsen's method.
const SAMPLES: usize = 512;

/// The size of a grid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Size {
    /// Cells around the airfoil. Half of them lie on each surface.
    pub around: usize,
    /// Cells from the surface to the outer edge.
    pub outward: usize,
    /// Roughly how far away the outer edge is, in chords.
    pub radius: f64,
}

/// Corner points of the cells, ring by ring from the airfoil outwards. Each ring
/// runs from the trailing edge along the lower surface to the nose and back along
/// the upper one, and ends where it began.
#[derive(Debug, Clone, PartialEq)]
pub struct Grid {
    pub around: usize,
    pub outward: usize,
    pub points: Vec<Point>,
}

impl Grid {
    /// `None` if the shape cannot be wrapped without folding cells over.
    pub fn new(shape: &Naca4, size: Size) -> Option<Self> {
        let round = Rounded::new(shape)?;
        let Size {
            around, outward, ..
        } = size;

        // A gentle shift of the spokes puts one exactly on the nose.
        let shift = 0.5 * (round.nose + PI);
        let spokes: Vec<f64> = (0..around)
            .map(|i| 2.0 * PI * i as f64 / around as f64)
            .map(|t| -t + shift * (1.0 - t.cos()))
            .collect();

        // Cells start out square and stretch outwards. The circle is about a
        // quarter as wide as the airfoil is long.
        let depth = (4.0 * size.radius).ln();
        let growth = stretch(2.0 * PI * outward as f64 / (around as f64 * depth));
        let mut points = Vec::with_capacity((around + 1) * (outward + 1));
        for j in 0..=outward {
            let share = j as f64 / outward as f64;
            let ring = (depth * (growth * share).sinh() / growth.sinh()).exp();
            for (i, &spoke) in spokes.iter().enumerate() {
                points.push(match (j, i) {
                    (0, 0) => Point { x: 1.0, y: 0.0 },
                    (0, _) if 2 * i == around => Point { x: 0.0, y: 0.0 },
                    (0, _) => round.on_surface(spoke),
                    _ => round.outside(ring, spoke),
                });
            }
            points.push(points[j * (around + 1)]);
        }
        let grid = Self {
            around,
            outward,
            points,
        };
        let sound = grid
            .points
            .iter()
            .all(|p| p.x.is_finite() && p.y.is_finite())
            && (0..outward).all(|j| (0..around).all(|i| grid.area(i, j) > 0.0));
        sound.then_some(grid)
    }

    pub fn point(&self, i: usize, j: usize) -> Point {
        self.points[j * (self.around + 1) + i]
    }

    pub fn area(&self, i: usize, j: usize) -> f64 {
        let (a, b) = (self.point(i, j), self.point(i + 1, j + 1));
        let (c, d) = (self.point(i + 1, j), self.point(i, j + 1));
        0.5 * ((b.x - a.x) * (d.y - c.y) - (b.y - a.y) * (d.x - c.x))
    }

    /// The same grid with every second line left out.
    pub fn coarser(&self) -> Self {
        let (around, outward) = (self.around / 2, self.outward / 2);
        let points = (0..=outward)
            .flat_map(|j| (0..=around).map(move |i| (2 * i, 2 * j)))
            .map(|(i, j)| self.point(i, j))
            .collect();
        Self {
            around,
            outward,
            points,
        }
    }
}

/// Finds the `b` for which `sinh(b x) / sinh(b)` starts with this slope.
fn stretch(slope: f64) -> f64 {
    let (mut low, mut high) = (1e-6, 20.0);
    for _ in 0..60 {
        let b: f64 = 0.5 * (low + high);
        if b / b.sinh() > slope {
            low = b;
        } else {
            high = b;
        }
    }
    0.5 * (low + high)
}

/// The airfoil together with the map that turns it into a circle.
struct Rounded<'a> {
    shape: &'a Naca4,
    /// The point inside the nose that the Karman-Trefftz map is built around.
    focus: Complex,
    /// How much that map bends the trailing edge.
    power: f64,
    /// The middle of the nearly round shape it gives.
    centre: Complex,
    /// Direction from `centre`, and logarithm of the distance, for points along the
    /// surface. The direction falls steadily.
    table: Vec<(f64, f64)>,
    /// Theodorsen's series, in powers of one over the distance.
    series: Vec<Complex>,
    /// Where the nose ends up on the circle.
    nose: f64,
}

impl<'a> Rounded<'a> {
    fn new(shape: &'a Naca4) -> Option<Self> {
        let last = 2 * TABLE_PER_SIDE;
        let outline: Vec<Complex> = (0..=last).map(|k| surface(shape, k as f64)).collect();
        let edge = Complex(1.0, 0.0);

        // The nose radius of a NACA four-digit shape. The focus is half of it deep.
        let radius = 1.1019 * shape.thickness.powi(2);
        let tilt = shape.camber_slope(0.0).atan();
        let focus = Complex::polar(0.5 * radius, tilt);
        let below = edge - outline[1];
        let above = edge - outline[last - 1];
        let wedge = (above.angle() - below.angle()).abs();
        let power = 2.0 - wedge / PI;

        // Following the angles along the outline keeps the map from jumping where
        // the angle passes half a turn.
        let inner = &outline[1..last];
        let seen_from = |from: Complex| unwrapped(inner.iter().map(|&z| (z - from).angle()));
        let (from_edge, from_focus) = (seen_from(edge), seen_from(focus));
        let turn = |k: usize| from_edge[k] - from_focus[k];
        let at_nose = turn(TABLE_PER_SIDE - 1);
        let whole = (at_nose / (2.0 * PI)).round() * 2.0 * PI;
        let mut nearly_round = vec![edge];
        for (k, &z) in inner.iter().enumerate() {
            let size = (z - edge).size() / (z - focus).size();
            let v = Complex::polar(size.powf(1.0 / power), (turn(k) - whole) / power);
            nearly_round.push((edge + v) / (edge - v));
        }
        nearly_round.push(edge);

        let centre = middle(&nearly_round);
        let angles = unwrapped(nearly_round.iter().map(|&z| (z - centre).angle()));
        let table: Vec<(f64, f64)> = angles
            .into_iter()
            .zip(&nearly_round)
            .map(|(angle, &z)| (angle, (z - centre).size().ln()))
            .collect();
        if !table.windows(2).all(|pair| pair[1].0 < pair[0].0) {
            return None;
        }

        let mut rounded = Self {
            shape,
            focus,
            power,
            centre,
            table,
            series: Vec::new(),
            nose: 0.0,
        };
        rounded.theodorsen()?;
        rounded.nose = bisect(-2.0 * PI, 0.0, |spoke| {
            rounded.along(rounded.direction(spoke)) > TABLE_PER_SIDE as f64
        });
        Some(rounded)
    }

    /// Finds the series that turns the nearly round shape into a circle, with the
    /// trailing edge at angle 0.
    fn theodorsen(&mut self) -> Option<()> {
        let modes = SAMPLES / 2;
        let waves: Vec<Complex> = (0..SAMPLES)
            .map(|k| Complex::polar(1.0, 2.0 * PI * k as f64 / SAMPLES as f64))
            .collect();
        let edge = self.table[0].0;
        let mut offset = vec![edge; SAMPLES];
        for _ in 0..200 {
            let logs: Vec<f64> = (0..SAMPLES)
                .map(|k| self.log_distance(2.0 * PI * k as f64 / SAMPLES as f64 + offset[k]))
                .collect();
            self.series = (0..modes)
                .map(|n| {
                    let sum = (0..SAMPLES).fold(Complex(0.0, 0.0), |sum, k| {
                        sum + waves[n * k % SAMPLES].scale(logs[k])
                    });
                    sum.scale(if n == 0 { 1.0 } else { 2.0 } / SAMPLES as f64)
                })
                .collect();
            // The constant part of the turn puts the trailing edge at angle 0.
            let turned: f64 = self.series[1..].iter().map(|c| c.1).sum();
            self.series[0].1 = edge - turned;

            let mut change: f64 = 0.0;
            for (k, offset) in offset.iter_mut().enumerate() {
                let next = (0..modes)
                    .map(|n| {
                        let wave = waves[n * k % SAMPLES];
                        self.series[n].1 * wave.0 - self.series[n].0 * wave.1
                    })
                    .sum::<f64>();
                change = change.max((next - *offset).abs());
                *offset += 0.7 * (next - *offset);
            }
            if change < 1e-10 {
                return Some(());
            }
        }
        None
    }

    /// Direction from the centre, on the nearly round shape, for a point on the circle.
    fn direction(&self, spoke: f64) -> f64 {
        spoke + self.sum(1.0, spoke).1
    }

    fn sum(&self, ring: f64, spoke: f64) -> Complex {
        let step = Complex::polar(1.0 / ring, -spoke);
        self.series
            .iter()
            .rev()
            .fold(Complex(0.0, 0.0), |sum, &term| sum * step + term)
    }

    /// Where on the table a direction lies, as a fractional index.
    fn along(&self, direction: f64) -> f64 {
        let turn = 2.0 * PI;
        let start = self.table[0].0;
        let direction = start - (start - direction).rem_euclid(turn);
        let after = self
            .table
            .partition_point(|entry| entry.0 > direction)
            .clamp(1, self.table.len() - 1);
        let (a, b) = (self.table[after - 1].0, self.table[after].0);
        (after - 1) as f64 + ((a - direction) / (a - b)).clamp(0.0, 1.0)
    }

    fn log_distance(&self, direction: f64) -> f64 {
        let along = self.along(direction);
        let k = (along as usize).min(self.table.len() - 2);
        let (a, b) = (self.table[k].1, self.table[k + 1].1);
        a + (b - a) * (along - k as f64)
    }

    fn on_surface(&self, spoke: f64) -> Point {
        let Complex(x, y) = surface(self.shape, self.along(self.direction(spoke)));
        Point { x, y }
    }

    fn outside(&self, ring: f64, spoke: f64) -> Point {
        let Complex(log, turn) = self.sum(ring, spoke);
        let one = Complex(1.0, 0.0);
        let near = self.centre + Complex::polar(ring * log.exp(), spoke + turn);
        let ratio = (near - one) / (near + one);
        let v = Complex::polar(ratio.size().powf(self.power), ratio.angle() * self.power);
        let Complex(x, y) = (one - v * self.focus) / (one - v);
        Point { x, y }
    }
}

/// The surface at a fractional table index, from the trailing edge along the lower
/// side. Steps are finest at the nose and the trailing edge.
fn surface(shape: &Naca4, index: f64) -> Complex {
    let t = PI * index / TABLE_PER_SIDE as f64;
    let side = if index < TABLE_PER_SIDE as f64 {
        -1.0
    } else {
        1.0
    };
    let Point { x, y } = shape.surface(0.5 * (1.0 + t.cos()), side);
    Complex(x, y)
}

/// Adds or removes whole turns so that no angle jumps by more than half a turn.
fn unwrapped(angles: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut last = None;
    angles
        .map(|angle| {
            let near = last.unwrap_or(angle);
            let angle = angle - ((angle - near) / (2.0 * PI)).round() * 2.0 * PI;
            last = Some(angle);
            angle
        })
        .collect()
}

/// The middle of the area inside a closed outline.
fn middle(outline: &[Complex]) -> Complex {
    let (mut area, mut sum) = (0.0, Complex(0.0, 0.0));
    for ends in outline.windows(2) {
        let cross = ends[0].0 * ends[1].1 - ends[0].1 * ends[1].0;
        area += 0.5 * cross;
        sum = sum + (ends[0] + ends[1]).scale(cross / 6.0);
    }
    sum.scale(1.0 / area)
}

/// Finds where `is_low` changes from true to false between `low` and `high`.
fn bisect(mut low: f64, mut high: f64, is_low: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if is_low(middle) {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Complex(f64, f64);

impl Complex {
    fn polar(size: f64, angle: f64) -> Self {
        Self(size * angle.cos(), size * angle.sin())
    }
    fn size(self) -> f64 {
        self.0.hypot(self.1)
    }
    fn angle(self) -> f64 {
        self.1.atan2(self.0)
    }
    fn scale(self, by: f64) -> Self {
        Self(self.0 * by, self.1 * by)
    }
}

impl Add for Complex {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self(self.0 + o.0, self.1 + o.1)
    }
}

impl Sub for Complex {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self(self.0 - o.0, self.1 - o.1)
    }
}

impl Mul for Complex {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
}

impl Div for Complex {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        (self * Self(o.0, -o.1)).scale(1.0 / (o.0 * o.0 + o.1 * o.1))
    }
}
