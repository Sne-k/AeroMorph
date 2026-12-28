//! Wing cross-sections (airfoils).

use std::f64::consts::PI;
use std::fmt;

/// A point in the airfoil's own frame: the leading edge is at (0, 0)
/// and the trailing edge at (1, 0).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

/// Any wing shape AeroMorph knows.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Airfoil {
    /// Round at the front.
    Naca(Naca4),
    /// Sharp at the front.
    Diamond(Diamond),
}

impl Airfoil {
    /// The outline, in the order described at [`Naca4::outline`].
    pub fn outline(&self) -> Vec<Point> {
        match self {
            Self::Naca(shape) => shape.outline(100),
            Self::Diamond(shape) => shape.outline(),
        }
    }
}

impl fmt::Display for Airfoil {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Naca(shape) => shape.fmt(f),
            Self::Diamond(shape) => shape.fmt(f),
        }
    }
}

/// A symmetric diamond, thickest halfway along.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Diamond {
    /// As a fraction of the chord.
    pub thickness: f64,
}

impl Diamond {
    pub fn new(thickness: f64) -> Result<Self, String> {
        if !(0.01..=0.3).contains(&thickness) {
            return Err(format!(
                "a diamond's thickness must be from 0.01 to 0.3 of its length, not {thickness}; for example, 0.1 is 10%"
            ));
        }
        Ok(Self { thickness })
    }

    /// The angle between each face and the chord, in radians.
    pub fn face_angle(&self) -> f64 {
        self.thickness.atan()
    }

    fn outline(&self) -> Vec<Point> {
        let half = 0.5 * self.thickness;
        [
            (1.0, 0.0),
            (0.5, -half),
            (0.0, 0.0),
            (0.5, half),
            (1.0, 0.0),
        ]
        .map(|(x, y)| Point { x, y })
        .to_vec()
    }
}

impl fmt::Display for Diamond {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let percent = (self.thickness * 10_000.0).round() / 100.0;
        write!(f, "{percent}% diamond")
    }
}

/// A NACA four-digit airfoil. All values are fractions of the chord.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Naca4 {
    /// How far the centre line bows upwards.
    pub camber: f64,
    /// Where along the chord it bows the most.
    pub camber_position: f64,
    pub thickness: f64,
}

impl Naca4 {
    /// Reads a code such as `"0012"`, or explains what is wrong with it.
    pub fn from_code(code: &str) -> Result<Self, String> {
        let digits: Option<Vec<u32>> = code.chars().map(|c| c.to_digit(10)).collect();
        let Some([m, p, t1, t2]) = digits.as_deref() else {
            return Err("a NACA code needs exactly four digits, such as \"0012\"".to_string());
        };
        let thickness = t1 * 10 + t2;
        if !(5..=30).contains(&thickness) {
            return Err(format!(
                "a thickness of {thickness}% is outside the 5% to 30% this solver supports (the last two digits)"
            ));
        }
        if *m > 0 && *p == 0 {
            return Err(
                "a curved shape needs a second digit from 1 to 9, such as \"2412\"".to_string(),
            );
        }
        Ok(Self {
            camber: f64::from(*m) / 100.0,
            camber_position: f64::from(*p) / 10.0,
            thickness: f64::from(thickness) / 100.0,
        })
    }

    /// The outline as `2 * per_side + 1` points. It runs from the trailing edge
    /// along the lower surface to the leading edge, then back along the upper one.
    /// Points crowd together at both ends, where the pressure changes fastest.
    pub fn outline(&self, per_side: usize) -> Vec<Point> {
        let station = |i: usize| 0.5 * (1.0 - (PI * i as f64 / per_side as f64).cos());
        let lower = (0..=per_side).rev().map(|i| self.surface(station(i), -1.0));
        let upper = (1..=per_side).map(|i| self.surface(station(i), 1.0));
        lower.chain(upper).collect()
    }

    /// How steeply the centre line rises at `x`.
    pub fn camber_slope(&self, x: f64) -> f64 {
        self.centre_line(x).1
    }

    /// Height and slope of the centre line at `x`.
    fn centre_line(&self, x: f64) -> (f64, f64) {
        let (m, p) = (self.camber, self.camber_position);
        if m == 0.0 {
            (0.0, 0.0)
        } else if x < p {
            (
                m / p.powi(2) * (2.0 * p * x - x * x),
                2.0 * m / p.powi(2) * (p - x),
            )
        } else {
            let scale = m / (1.0 - p).powi(2);
            (
                scale * (1.0 - 2.0 * p + 2.0 * p * x - x * x),
                2.0 * scale * (p - x),
            )
        }
    }

    /// The point of the lower (`side` -1) or upper (`side` 1) surface that belongs to
    /// `x` on the centre line.
    pub(crate) fn surface(&self, x: f64, side: f64) -> Point {
        // The last coefficient is the variant that closes the trailing edge to a point.
        let half_thickness = 5.0
            * self.thickness
            * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x.powi(2) + 0.2843 * x.powi(3)
                - 0.1036 * x.powi(4));
        let (centre, slope) = self.centre_line(x);
        let angle = slope.atan();
        Point {
            x: x - side * half_thickness * angle.sin(),
            y: centre + side * half_thickness * angle.cos(),
        }
    }
}

impl fmt::Display for Naca4 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (m, p, t) = (
            self.camber * 100.0,
            self.camber_position * 10.0,
            self.thickness * 100.0,
        );
        write!(f, "NACA {m:.0}{p:.0}{t:02.0}")
    }
}
