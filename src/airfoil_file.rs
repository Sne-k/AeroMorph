//! Airfoils from coordinate files, the small text files that airfoil collections use.
//!
//! Two layouts are common. Selig files go once around the outline, starting at the
//! back. Lednicer files list the upper and then the lower surface, each from the
//! front, usually after a line with the number of points in each.
//!
//! Coordinates are rounded, which leaves tiny bumps that disturb the calculated
//! pressure. So the outline is redrawn as the smoothest curve that stays within the
//! file's own rounding of its points. Larger bumps are kept, and reported.

use std::f64::consts::PI;

use crate::geometry::Point;
use crate::spline::Spline;

const MIN_POINTS: usize = 16;
const MAX_POINTS: usize = 5000;
/// Never move points further than this to smooth them, however coarse the rounding.
const MAX_SMOOTHING: f64 = 3e-4;
/// Limits on the thickest part, as a fraction of the chord.
const THICKNESS: std::ops::RangeInclusive<f64> = 0.03..=0.35;
/// The widest gap at the back that is closed instead of refused.
const MAX_GAP: f64 = 0.03;
/// Gaps wider than this are worth mentioning.
const NOTABLE_GAP: f64 = 0.01;

/// A smooth airfoil with its front at x = 0 and its back closed at (1, 0).
/// It is not rotated, so angles are measured from the file's own horizontal.
#[derive(Debug, Clone)]
pub struct FileAirfoil {
    pub name: String,
    /// Things the user should know about how the file was read.
    pub notes: Vec<String>,
    /// From the back along the lower surface to the front, then along the upper one.
    x: Spline,
    y: Spline,
    /// Where on the splines the front is.
    front: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    Lower,
    Upper,
}

impl FileAirfoil {
    /// Reads the text of a file, or explains what is wrong with it.
    pub fn parse(text: &str) -> Result<Self, String> {
        let raw = read_points(text)?;
        let mut points = single_loop(raw.points)?;
        check_order(&points)?;

        // Fit in units of the chord, so that tolerances mean the same for every file.
        let (low, high) = extent(&points);
        for p in &mut points {
            p.x = (p.x - low) / (high - low);
            p.y /= high - low;
        }
        // Rounding to a unit moves points by 0.29 units on average (root mean square).
        let allowed = (0.29 * raw.rounding / (high - low)).min(MAX_SMOOTHING);
        let places = distances(&points);
        let columns = [
            points.iter().map(|p| p.x).collect(),
            points.iter().map(|p| p.y).collect(),
        ];
        let [x, y] = Spline::smooth(&places, &columns, allowed);
        let front = lowest_point(&x);

        // Put the front at x = 0 and the middle of the back edge at (1, 0).
        let front_x = x.at(front);
        let (first, last) = (0, points.len() - 1);
        let back_y = 0.5 * (y.values()[first] + y.values()[last]);
        let chord = 0.5 * (x.values()[first] + x.values()[last]) - front_x;
        let mut points: Vec<Point> = x
            .values()
            .iter()
            .zip(y.values())
            .map(|(x, y)| Point {
                x: (x - front_x) / chord,
                y: (y - back_y) / chord,
            })
            .collect();

        let mut notes = Vec::new();
        let (back_low, back_high) = (points[first], points[last]);
        let gap = (back_high.x - back_low.x).hypot(back_high.y - back_low.y);
        if gap > MAX_GAP {
            return Err(format!(
                "the back edge is open by {:.1}% of the chord, and at most {:.0}% can be closed; the file may be missing points",
                gap * 100.0,
                MAX_GAP * 100.0
            ));
        }
        if gap > NOTABLE_GAP {
            notes.push(format!(
                "The blunt back edge ({:.1}% of the chord) was closed to a point.",
                gap * 100.0
            ));
        }
        // The fourth power leaves the front half alone. It is also how the
        // closed version of the NACA shapes differs from the open one.
        for (p, place) in points.iter_mut().zip(&places) {
            let back = if *place < front { back_low } else { back_high };
            let weight = p.x.max(0.0).powi(4);
            p.x += weight * (1.0 - back.x);
            p.y -= weight * back.y;
        }

        let mut airfoil = Self {
            name: raw.name,
            notes,
            x: Spline::through(&places, points.iter().map(|p| p.x).collect()),
            y: Spline::through(&places, points.iter().map(|p| p.y).collect()),
            front,
        };
        airfoil.check_shape()?;
        if airfoil.is_bumpy() {
            airfoil.notes.push(
                "The outline in this file is bumpy, so expect jagged pressure and less reliable drag."
                    .to_string(),
            );
        }
        Ok(airfoil)
    }

    /// The same layout and spacing as [`crate::geometry::Naca4::outline`].
    pub fn outline(&self, per_side: usize) -> Vec<Point> {
        let station = |i: usize| 0.5 * (1.0 - (PI * i as f64 / per_side as f64).cos());
        let lower = (0..=per_side)
            .rev()
            .map(|i| self.surface(station(i), Side::Lower));
        let upper = (1..=per_side).map(|i| self.surface(station(i), Side::Upper));
        lower.chain(upper).collect()
    }

    /// How steeply the centre line rises at `x`.
    pub fn camber_slope(&self, x: f64) -> f64 {
        // Wide enough to average out small bumps.
        let (a, b) = ((x - 0.02).max(0.0), (x + 0.02).min(1.0));
        let centre = |x| 0.5 * (self.surface(x, Side::Lower).y + self.surface(x, Side::Upper).y);
        (centre(b) - centre(a)) / (b - a)
    }

    pub fn thickness(&self) -> f64 {
        (1..100)
            .map(|i| self.thickness_at(f64::from(i) / 100.0))
            .fold(0.0, f64::max)
    }

    fn thickness_at(&self, x: f64) -> f64 {
        self.surface(x, Side::Upper).y - self.surface(x, Side::Lower).y
    }

    fn surface(&self, x: f64, side: Side) -> Point {
        let mut near_front = self.front;
        let mut near_back = match side {
            Side::Lower => 0.0,
            Side::Upper => self.x.end(),
        };
        if x >= 1.0 {
            near_front = near_back;
        } else if x <= 0.0 {
            near_back = near_front;
        }
        for _ in 0..50 {
            let middle = 0.5 * (near_front + near_back);
            if self.x.at(middle) < x {
                near_front = middle;
            } else {
                near_back = middle;
            }
        }
        let place = 0.5 * (near_front + near_back);
        Point {
            x: self.x.at(place),
            y: self.y.at(place),
        }
    }

    fn check_shape(&self) -> Result<(), String> {
        if let Some(percent) = (1..100).find(|&i| self.thickness_at(f64::from(i) / 100.0) <= 0.0) {
            return Err(format!(
                "the upper and lower surfaces cross about {percent}% of the way back"
            ));
        }
        let thickness = self.thickness();
        if !THICKNESS.contains(&thickness) {
            return Err(format!(
                "this shape is {:.1}% thick, and the solver supports {:.0}% to {:.0}%",
                thickness * 100.0,
                THICKNESS.start() * 100.0,
                THICKNESS.end() * 100.0
            ));
        }
        Ok(())
    }

    /// Whether either surface keeps switching between curving in and out, or between
    /// curving more and less. Real designs do so a few times at most.
    fn is_bumpy(&self) -> bool {
        [Side::Lower, Side::Upper].into_iter().any(|side| {
            // Wide enough not to notice leftover rounding.
            let mut switches = 0;
            let mut last = 0.0;
            for bend in self.bends(side, 0.03) {
                // Weaker bends than this do not matter.
                if bend.abs() > 0.2 {
                    if bend * last < 0.0 {
                        switches += 1;
                    }
                    last = bend;
                }
            }
            // Close enough to see bumps from one point of the file to the next.
            switches > 3 || swings(&self.bends(side, 0.015), 0.8) > 6
        })
    }

    /// How strongly a surface curves at places along the chord, measured over `step`.
    fn bends(&self, side: Side, step: f64) -> Vec<f64> {
        let y = |x: f64| self.surface(x, side).y;
        (20..=180)
            .map(|i| f64::from(i) / 200.0)
            .map(|x| (y(x + step) - 2.0 * y(x) + y(x - step)) / (step * step))
            .collect()
    }
}

/// How often the values turn round, between rising and falling, by at least `clear`.
fn swings(values: &[f64], clear: f64) -> usize {
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut rising = None;
    let mut count = 0;
    for &value in values {
        low = low.min(value);
        high = high.max(value);
        let turned = if rising != Some(true) && value - low >= clear {
            Some(true)
        } else if rising != Some(false) && high - value >= clear {
            Some(false)
        } else {
            continue;
        };
        count += usize::from(rising.is_some());
        rising = turned;
        (low, high) = (value, value);
    }
    count
}

struct RawFile {
    name: String,
    points: Vec<Point>,
    /// One unit of the last decimal place used.
    rounding: f64,
}

fn read_points(text: &str) -> Result<RawFile, String> {
    let mut name = String::new();
    let mut points = Vec::new();
    let mut rounding = f64::INFINITY;
    for (i, line) in text.trim_start_matches('\u{feff}').lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let words: Vec<&str> = line
            .split(|c: char| c.is_whitespace() || c == ',' || c == ';')
            .filter(|word| !word.is_empty())
            .collect();
        let numbers: Vec<f64> = words
            .iter()
            .filter_map(|word| word.parse().ok())
            .filter(|number: &f64| number.is_finite())
            .collect();
        if words.len() == 2 && numbers.len() == 2 {
            points.push(Point {
                x: numbers[0],
                y: numbers[1],
            });
            rounding = words.iter().map(|w| last_place(w)).fold(rounding, f64::min);
        } else if points.is_empty() {
            // Titles come before the first point; the first line is the name.
            if name.is_empty() {
                name = clean_name(line);
            }
        } else {
            return Err(format!("line {} is not a pair of numbers", i + 1));
        }
        if points.len() > MAX_POINTS {
            return Err(format!("the file has more than {MAX_POINTS} points"));
        }
    }

    // A Lednicer file starts with how many points each surface has.
    let is_count = |v: f64| v >= 2.0 && v.fract() == 0.0;
    if let Some((counts, rest)) = points.split_first()
        && is_count(counts.x)
        && is_count(counts.y)
        && rest.iter().all(|p| p.x.abs() < 2.0)
    {
        let expected = counts.x + counts.y;
        if expected != rest.len() as f64 {
            return Err(format!(
                "the file says it has {expected} points but contains {}",
                rest.len()
            ));
        }
        points.remove(0);
    }
    if points.is_empty() {
        return Err("this does not look like an airfoil file: no coordinates were found".into());
    }
    if points.len() < MIN_POINTS {
        return Err(format!(
            "the file has only {} points, and at least {MIN_POINTS} are needed",
            points.len()
        ));
    }
    if name.is_empty() {
        name = "Unnamed airfoil".to_string();
    }
    Ok(RawFile {
        name,
        points,
        rounding,
    })
}

/// One unit of the last digit written, so 0.01 for `1.25` and 0.001 for `1.25e-1`.
fn last_place(word: &str) -> f64 {
    let (digits, exponent) = word.split_once(['e', 'E']).unwrap_or((word, "0"));
    let decimals = digits.split_once('.').map_or(0, |(_, after)| after.len());
    let exponent: f64 = exponent.parse().unwrap_or(0.0);
    10f64.powf(exponent - decimals as f64)
}

/// Keeps only characters that are safe to show anywhere.
fn clean_name(line: &str) -> String {
    let kept: String = line
        .chars()
        .filter(|c| c.is_alphanumeric() || " -_.,()/+%#".contains(*c))
        .take(40)
        .collect();
    kept.trim().to_string()
}

/// Rearranges the points to run from the back along the lower surface to the front,
/// and return along the upper one.
fn single_loop(mut points: Vec<Point>) -> Result<Vec<Point>, String> {
    let (low, high) = extent(&points);
    let chord = high - low;
    if chord <= 0.0 {
        return Err("all points are at the same position".to_string());
    }
    if points[0].x < low + 0.5 * chord {
        // Two surfaces, each from the front: turn the first one round.
        let second = points
            .windows(2)
            .position(|pair| pair[0].x - pair[1].x > 0.5 * chord)
            .ok_or("the points must start at the back edge, or list the two surfaces one after the other")?;
        points[..=second].reverse();
    }
    points.dedup_by(|a, b| (a.x - b.x).hypot(a.y - b.y) < 1e-6 * chord);
    if points.len() < MIN_POINTS {
        return Err(format!(
            "the file has only {} different points, and at least {MIN_POINTS} are needed",
            points.len()
        ));
    }
    let twice_area: f64 = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(a, b)| a.x * b.y - b.x * a.y)
        .sum();
    if twice_area > 0.0 {
        points.reverse();
    }
    Ok(points)
}

/// Each surface must run steadily between the back and the front.
fn check_order(points: &[Point]) -> Result<(), String> {
    let (low, high) = extent(points);
    let chord = high - low;
    let front = (0..points.len())
        .min_by(|&a, &b| points[a].x.total_cmp(&points[b].x))
        .unwrap_or(0);
    if front < 4 || points.len() - front < 5 {
        return Err("one of the surfaces has too few points".to_string());
    }
    let steps = points.windows(2).enumerate();
    for (i, pair) in steps {
        let forwards = if i < front {
            pair[0].x - pair[1].x
        } else {
            pair[1].x - pair[0].x
        };
        if forwards < -0.01 * chord {
            return Err(format!(
                "the points double back about {:.0}% of the way along; only single airfoils with their points in order are supported",
                (pair[0].x - low) / chord * 100.0
            ));
        }
    }
    let (first, last) = (points[0], points[points.len() - 1]);
    if first.x.min(last.x) < high - 0.05 * chord {
        return Err("one surface stops before the back edge".to_string());
    }
    let rise = 0.5 * (first.y + last.y) - points[front].y;
    if rise.abs() > 0.2 * chord {
        return Err("this airfoil is tilted by more than 11 degrees in the file".to_string());
    }
    Ok(())
}

fn extent(points: &[Point]) -> (f64, f64) {
    points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), p| {
            (low.min(p.x), high.max(p.x))
        })
}

/// How far along the outline each point is.
fn distances(points: &[Point]) -> Vec<f64> {
    let mut total = 0.0;
    let steps = points.windows(2).map(|pair| {
        total += (pair[1].x - pair[0].x).hypot(pair[1].y - pair[0].y);
        total
    });
    std::iter::once(0.0).chain(steps).collect()
}

/// Where the curve reaches its smallest value, searching around the smallest point.
fn lowest_point(x: &Spline) -> f64 {
    let (places, values) = (x.places(), x.values());
    let lowest = (0..values.len())
        .min_by(|&a, &b| values[a].total_cmp(&values[b]))
        .unwrap_or(0);
    let mut low = places[lowest.saturating_sub(1)];
    let mut high = places[(lowest + 1).min(places.len() - 1)];
    for _ in 0..80 {
        let third = (high - low) / 3.0;
        if x.at(low + third) < x.at(high - third) {
            high -= third;
        } else {
            low += third;
        }
    }
    0.5 * (low + high)
}
