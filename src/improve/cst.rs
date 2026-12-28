//! Airfoils described by 14 numbers, and the limits that keep an improved one sensible.
//!
//! The class-shape transformation (Kulfan, 2008) writes each surface as a round-nosed
//! base curve times a smooth sum of seven weights. The smoothness limits follow
//! Xoptfoil2's "auto_curvature", as in the research this module comes from.

use std::f64::consts::PI;

use crate::geometry::Point;

/// Heights are not compared ahead of this, where the surface is nearly vertical.
const NOSE: f64 = 0.01;
/// Weights per surface.
const N: usize = 7;
/// Seven weights for the upper surface, then seven for the lower one.
pub const SIZE: usize = 2 * N;
pub type Weights = [f64; SIZE];

/// Factors that turn a surface's weights into its height at `x`.
fn basis(x: f64) -> [f64; N] {
    let class = x.sqrt() * (1.0 - x);
    bernstein::<N>(x).map(|b| class * b)
}

/// The Bernstein polynomials of degree `M - 1`.
fn bernstein<const M: usize>(x: f64) -> [f64; M] {
    let mut row = [0.0; M];
    let mut choose = 1.0;
    let degree = M - 1;
    for (i, value) in row.iter_mut().enumerate() {
        *value = choose * x.powi(i as i32) * (1.0 - x).powi((degree - i) as i32);
        choose *= (degree - i) as f64 / (i + 1) as f64;
    }
    row
}

fn dot<const M: usize>(a: &[f64; M], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// The weights closest to an outline that runs from the back along the lower surface
/// to the front and returns along the upper one, and the largest miss in height.
pub fn fit(outline: &[Point]) -> Option<(Weights, f64)> {
    // The front is at the origin, though curved noses can reach slightly ahead of it.
    let far = |i: usize| outline[i].x.hypot(outline[i].y);
    let front = (0..outline.len())
        .min_by(|&a, &b| far(a).total_cmp(&far(b)))
        .unwrap_or(0);
    let mut weights = [0.0; SIZE];
    let mut miss: f64 = 0.0;
    for (part, points) in weights
        .chunks_mut(N)
        .zip([&outline[front..], &outline[..=front]])
    {
        // Least squares: set the slope of the squared miss to zero.
        let mut matrix = vec![vec![0.0; N]; N];
        let mut rhs = vec![[0.0; 2]; N];
        let rows = || points.iter().map(|p| (basis(p.x.clamp(0.0, 1.0)), p.y));
        for (row, y) in rows() {
            for i in 0..N {
                for j in 0..N {
                    matrix[i][j] += row[i] * row[j];
                }
                rhs[i][0] += row[i] * y;
            }
        }
        let solution = crate::solver::panel::solve_linear(matrix, rhs)?;
        for (weight, [value, _]) in part.iter_mut().zip(solution) {
            *weight = value;
        }
        for ((row, y), p) in rows().zip(points) {
            if p.x >= NOSE {
                miss = miss.max((dot(&row, part) - y).abs());
            }
        }
    }
    Some((weights, miss))
}

/// The same layout and spacing as [`crate::geometry::Naca4::outline`].
pub fn outline(weights: &Weights, per_side: usize) -> Vec<Point> {
    let (upper, lower) = weights.split_at(N);
    let station = |i: usize| 0.5 * (1.0 - (PI * i as f64 / per_side as f64).cos());
    let point = |i: usize, side: &[f64]| Point {
        x: station(i),
        y: dot(&basis(station(i)), side),
    };
    let lower = (0..=per_side).rev().map(|i| point(i, lower));
    let upper = (1..=per_side).map(|i| point(i, upper));
    lower.chain(upper).collect()
}

/// Everything the shape is multiplied by at one place, worked out once.
struct Station {
    /// Height, and the parts of its slope and bend.
    heights: [f64; N],
    shape: [f64; N],
    shape1: [f64; N - 1],
    shape2: [f64; N - 2],
    class: [f64; 3],
}

impl Station {
    fn new(x: f64) -> Self {
        let root = x.sqrt();
        let n = (N - 1) as f64;
        Self {
            heights: basis(x),
            shape: bernstein(x),
            shape1: bernstein(x).map(|b: f64| n * b),
            shape2: bernstein(x).map(|b: f64| n * (n - 1.0) * b),
            class: [
                root * (1.0 - x),
                0.5 / root - 1.5 * root,
                -0.25 / (x * root) - 0.75 / root,
            ],
        }
    }

    /// Positive where the surface bulges outwards. `side` is 1 on top and -1 below.
    fn curvature(&self, w: &[f64], side: f64) -> f64 {
        let first: [f64; N - 1] = std::array::from_fn(|i| w[i + 1] - w[i]);
        let second: [f64; N - 2] = std::array::from_fn(|i| first[i + 1] - first[i]);
        let s = dot(&self.shape, w);
        let s1 = dot(&self.shape1, &first);
        let s2 = dot(&self.shape2, &second);
        let [c, c1, c2] = self.class;
        let slope = c1 * s + c * s1;
        let bend = c2 * s + 2.0 * c1 * s1 + c * s2;
        -side * bend / (1.0 + slope * slope).powf(1.5)
    }
}

/// Weaker bends than this do not count as curving either way.
const BEND_THRESHOLD: f64 = 0.01;
const BACK_TOLERANCE: f64 = 0.05;
/// The airflow calculation breaks down on back edges sharper than this. The research
/// did not need such a limit, since XFOIL copes with them.
const MIN_WEDGE: f64 = 0.05;

/// What an improved shape must keep from the original.
pub struct Limits {
    thickness: (f64, f64),
    /// How quickly the back edge thickens.
    wedge: f64,
    /// For the upper and the lower surface.
    reversals: [usize; 2],
    back_bend: [f64; 2],
    along: Vec<Station>,
    behind_nose: Vec<Station>,
}

impl Limits {
    pub fn new(original: &Weights) -> Self {
        let along: Vec<Station> = (1..100)
            .map(|i| Station::new(0.5 * (1.0 - (PI * f64::from(i) / 100.0).cos())))
            .collect();
        let behind_nose: Vec<Station> = (0..=225)
            .map(|i| Station::new(0.1 + 0.9 * f64::from(i) / 225.0))
            .collect();
        let thickest = thicknesses(&along, original).fold(0.0, f64::max);
        let bends = sides(original).map(|(w, side)| bends(&behind_nose, w, side));
        Self {
            thickness: (thickest - 1e-4, (1.5 * thickest).max(0.25)),
            wedge: wedge(original).min(MIN_WEDGE),
            reversals: bends.each_ref().map(|b| waves(b).len().saturating_sub(1)),
            back_bend: bends
                .each_ref()
                .map(|b| (b[b.len() - 1] * 10.0).round() / 10.0),
            along,
            behind_nose,
        }
    }

    /// How far a shape breaks the limits, which is zero if it does not.
    pub fn violation(&self, weights: &Weights) -> f64 {
        let (mut thickest, mut crossed) = (0.0_f64, 0.0);
        for t in thicknesses(&self.along, weights) {
            thickest = thickest.max(t);
            if t <= 0.0 {
                crossed += 1e-6 - t;
            }
        }
        let (low, high) = self.thickness;
        let mut total = crossed + (low - thickest).max(0.0) + (thickest - high).max(0.0);
        total += (self.wedge - wedge(weights)).max(0.0);
        for (i, (w, side)) in sides(weights).into_iter().enumerate() {
            let bends = bends(&self.behind_nose, w, side);
            // Keep the strongest waves the original also has; the rest are too many.
            let mut waves = waves(&bends);
            waves.sort_by(|a, b| b.total_cmp(a));
            for extra in waves.iter().skip(self.reversals[i] + 1) {
                total += extra - BEND_THRESHOLD + 1e-12;
            }
            let (back, limit) = (bends[bends.len() - 1], self.back_bend[i]);
            total += (back - limit.max(0.0) - BACK_TOLERANCE).max(0.0)
                + (limit.min(0.0) - BACK_TOLERANCE - back).max(0.0);
        }
        total
    }
}

/// The angle at the back edge, in radians for small angles.
fn wedge(weights: &Weights) -> f64 {
    weights[N - 1] - weights[SIZE - 1]
}

fn sides(weights: &Weights) -> [(&[f64], f64); 2] {
    let (upper, lower) = weights.split_at(N);
    [(upper, 1.0), (lower, -1.0)]
}

fn thicknesses<'a>(stations: &'a [Station], w: &'a Weights) -> impl Iterator<Item = f64> + 'a {
    let (upper, lower) = w.split_at(N);
    stations
        .iter()
        .map(move |s| dot(&s.heights, upper) - dot(&s.heights, lower))
}

fn bends(stations: &[Station], w: &[f64], side: f64) -> Vec<f64> {
    stations.iter().map(|s| s.curvature(w, side)).collect()
}

/// The strongest bend of every stretch that keeps curving the same way.
fn waves(bends: &[f64]) -> Vec<f64> {
    let mut waves: Vec<f64> = Vec::new();
    let mut last = 0.0;
    for &bend in bends.iter().filter(|b| b.abs() >= BEND_THRESHOLD) {
        match waves.last_mut() {
            Some(peak) if bend * last > 0.0 => *peak = peak.max(bend.abs()),
            _ => waves.push(bend.abs()),
        }
        last = bend;
    }
    waves
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Naca4;

    fn naca(code: &str) -> Weights {
        let outline = Naca4::from_code(code).expect("code").outline(100);
        let (weights, miss) = fit(&outline).expect("fit");
        assert!(miss < 2e-3, "{code} missed by {miss}");
        weights
    }

    #[test]
    fn fits_match_the_research() {
        for known in crate::improve::network::known() {
            let code = known.name.trim_start_matches("NACA ");
            if code.len() == 4 && Naca4::from_code(code).is_ok() {
                for (ours, theirs) in naca(code).iter().zip(known.shape) {
                    assert!((ours - theirs).abs() < 0.01, "{code}: {ours} {theirs}");
                }
            }
        }
    }

    #[test]
    fn curvature_matches_differences_of_the_outline() {
        let w = naca("2412");
        for x in [0.15, 0.4, 0.8] {
            let y = |x: f64| dot(&basis(x), &w[..N]);
            let h = 1e-4;
            let slope = (y(x + h) - y(x - h)) / (2.0 * h);
            let bend = (y(x + h) - 2.0 * y(x) + y(x - h)) / (h * h);
            let expected = -bend / (1.0 + slope * slope).powf(1.5);
            let got = Station::new(x).curvature(&w[..N], 1.0);
            assert!((got - expected).abs() < 1e-4, "{got} {expected}");
        }
    }

    #[test]
    fn originals_meet_their_own_limits_and_worse_shapes_do_not() {
        for code in ["0012", "2412", "4415", "6409"] {
            let w = naca(code);
            let limits = Limits::new(&w);
            assert_eq!(limits.violation(&w), 0.0, "{code}");
            assert!(limits.violation(&w.map(|v| 0.9 * v)) > 0.0, "thinner");
            let mut wavy = w;
            for (i, v) in wavy[..N].iter_mut().enumerate() {
                *v += if i % 2 == 0 { 0.08 } else { -0.08 };
            }
            assert!(limits.violation(&wavy) > 0.0, "wavy");
        }
    }
}
