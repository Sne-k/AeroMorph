//! Friction drag of a subsonic airfoil, from the thin layer of slowed air on its skin.
//!
//! The panel method gives the air speed just outside that layer. From the point where
//! the air splits, the layer is followed along each surface: first smooth (Thwaites),
//! then turbulent (Head) once Michel's rule says it has tripped or the smooth layer
//! lifts off. Squire and Young's formula turns its thickness at the back into drag.
//!
//! The layer does not push back on the outer flow, so lift is still frictionless, and
//! nothing can be said once the turbulent layer lifts off well before the back.

use super::panel::Wing;
use crate::geometry::Point;

/// The outer flow stops dead at the very back, which the real one does not,
/// so the layer is followed only this far along the chord.
const LAST_X: f64 = 0.97;
/// Lift-off behind this point barely changes the drag.
const HARMLESS_SEPARATION_X: f64 = 0.9;
/// The shape factor at which a turbulent layer lifts off.
const SEPARATED_H: f64 = 2.4;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Friction {
    /// `None` if the air lifts off the wing too early for a sensible answer.
    pub cd: Option<f64>,
    pub upper: Side,
    pub lower: Side,
}

/// Positions are fractions of the chord from the front.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Side {
    /// Where the layer turns turbulent; 1 if it never does.
    pub transition: f64,
    /// Where the turbulent layer lifts off, if it does.
    pub separation: Option<f64>,
    drag: f64,
}

impl Side {
    /// This side's share of the drag coefficient.
    pub fn drag(&self) -> f64 {
        self.drag
    }
}

/// One place on the surface: distance along the skin from where the air splits,
/// position along the chord, and air speed there.
#[derive(Debug, Clone, Copy)]
pub struct Station {
    pub s: f64,
    pub x: f64,
    pub speed: f64,
}

pub fn analyze(wing: &Wing, alpha: f64, reynolds: f64) -> Friction {
    analyze_tripped(wing, alpha, reynolds, None)
}

/// Like [`analyze`], but the layer turns turbulent at `trip` at the latest, as a
/// fraction of the chord. Dirt, rain and rivets do this to real wings.
pub fn analyze_tripped(wing: &Wing, alpha: f64, reynolds: f64, trip: Option<f64>) -> Friction {
    let speeds = wing.surface_speeds(alpha);
    let (upper, lower) = stations(wing.outline(), &speeds);
    let (upper, lower) = (
        follow_tripped(&upper, reynolds, trip),
        follow_tripped(&lower, reynolds, trip),
    );
    let lifts_off = |side: &Side| side.separation.is_some_and(|x| x < HARMLESS_SEPARATION_X);
    Friction {
        cd: (!lifts_off(&upper) && !lifts_off(&lower)).then_some(upper.drag + lower.drag),
        upper,
        lower,
    }
}

/// Splits the surface where the air does, and measures each side from there.
fn stations(outline: &[Point], speeds: &[f64]) -> (Vec<Station>, Vec<Station>) {
    let mut travelled = 0.0;
    let places: Vec<Station> = outline
        .windows(2)
        .zip(speeds)
        .map(|(ends, &speed)| {
            let length = (ends[1].x - ends[0].x).hypot(ends[1].y - ends[0].y);
            travelled += length;
            Station {
                s: travelled - 0.5 * length,
                x: 0.5 * (ends[0].x + ends[1].x),
                speed,
            }
        })
        .collect();
    // Speeds count along the outline, so they turn positive where the air splits.
    let split = (1..places.len() - 1)
        .find(|&i| places[i].speed > 0.0)
        .unwrap_or(places.len() / 2);
    let (before, after) = (places[split - 1], places[split]);
    let origin = before.s - before.speed * (after.s - before.s) / (after.speed - before.speed);
    let from_split = |p: &Station| Station {
        s: (p.s - origin).abs(),
        x: p.x,
        speed: p.speed.abs(),
    };
    (
        places[split..].iter().map(from_split).collect(),
        places[..split].iter().rev().map(from_split).collect(),
    )
}

/// Follows the layer along one surface. Speeds are relative to the oncoming air
/// and lengths to the chord.
pub fn follow(stations: &[Station], reynolds: f64) -> Side {
    follow_tripped(stations, reynolds, None)
}

fn follow_tripped(stations: &[Station], reynolds: f64, trip: Option<f64>) -> Side {
    // Going round the nose, x can fall before it rises, so look from the back.
    let end = stations
        .iter()
        .rposition(|p| p.x <= LAST_X)
        .map_or(stations.len(), |i| i + 1);
    let stations = &stations[..end];
    let gradient = |i: usize| {
        let (a, b) = (i.saturating_sub(1), (i + 1).min(stations.len() - 1));
        (stations[b].speed - stations[a].speed) / (stations[b].s - stations[a].s)
    };

    // Smooth part. Up to the first station the speed grows evenly from zero.
    let mut sum = stations[0].speed.powi(5) * stations[0].s / 6.0;
    let mut theta = 0.0;
    let mut shape = 2.6;
    // How close the layer is to turning turbulent: it does when this reaches zero.
    let (mut margin, mut start) = (-1.0, None);
    for (i, p) in stations.iter().enumerate() {
        if i > 0 {
            let q = stations[i - 1];
            sum += 0.5 * (p.speed.powi(5) + q.speed.powi(5)) * (p.s - q.s);
        }
        let theta_before = theta;
        theta = (0.45 * sum / reynolds / p.speed.powi(6)).sqrt();
        let steepness = theta * theta * reynolds * gradient(i);
        let lambda = steepness.clamp(-0.09, 0.25);
        shape = if lambda >= 0.0 {
            2.61 - 3.75 * lambda + 5.24 * lambda * lambda
        } else {
            2.088 + 0.0731 / (0.14 + lambda)
        };
        let along = reynolds * p.speed * p.s;
        let across = reynolds * p.speed * theta;
        let limit = 1.174 * (1.0 + 22_400.0 / along) * along.powf(0.46);
        let margin_before = margin;
        margin = (across / limit).max(steepness / -0.09) - 1.0;
        // Going round the nose does not count; the layer has to be heading back.
        if let Some(trip) = trip
            && i > 0
            && p.x > stations[i - 1].x
        {
            margin = margin.max(p.x / trip - 1.0);
        }
        if margin >= 0.0 {
            // Placing the change between stations keeps the drag from jumping
            // as the angle varies.
            let q = stations[i.saturating_sub(1)];
            let part = -margin_before / (margin - margin_before);
            let between = |a: f64, b: f64| a + part * (b - a);
            theta = between(if i == 0 { theta } else { theta_before }, theta);
            let place = Station {
                s: between(q.s, p.s),
                x: between(q.x, p.x),
                speed: between(q.speed, p.speed),
            };
            start = Some((place, i));
            break;
        }
    }
    let last = stations[stations.len() - 1];
    let Some((place, next)) = start else {
        return Side {
            transition: 1.0,
            separation: None,
            drag: squire_young(theta, shape, last.speed),
        };
    };

    // Turbulent part.
    let transition = place.x;
    shape = 1.4;
    let mut entrained = theta * entrainment_shape(shape) * place.speed;
    let mut a = place;
    for &b in &stations[next..] {
        const STEPS: usize = 8;
        if b.s - a.s < 1e-12 {
            continue;
        }
        let step = (b.s - a.s) / STEPS as f64;
        let slope = (b.speed - a.speed) / (b.s - a.s);
        let rates = |theta: f64, entrained: f64, speed: f64| {
            let h1 = entrained / (theta * speed);
            let h = shape_from_entrainment(h1)?;
            let skin = 0.246 * 10f64.powf(-0.678 * h) * (reynolds * speed * theta).powf(-0.268);
            Some((
                0.5 * skin - (h + 2.0) * theta / speed * slope,
                speed * 0.0306 * (h1 - 3.0).powf(-0.6169),
                h,
            ))
        };
        for k in 0..STEPS {
            let at = |part: f64| a.speed + slope * step * (k as f64 + part);
            let next = rates(theta, entrained, at(0.0)).and_then(|(t0, e0, _)| {
                let (t1, e1, _) = rates(theta + step * t0, entrained + step * e0, at(1.0))?;
                let theta = theta + 0.5 * step * (t0 + t1);
                let entrained = entrained + 0.5 * step * (e0 + e1);
                let (_, _, h) = rates(theta, entrained, at(1.0))?;
                Some((theta, entrained, h))
            });
            match next {
                Some((t, e, h)) if h < SEPARATED_H => (theta, entrained, shape) = (t, e, h),
                _ => {
                    return Side {
                        transition,
                        separation: Some(a.x),
                        drag: squire_young(theta, shape, a.speed),
                    };
                }
            }
        }
        a = b;
    }
    Side {
        transition,
        separation: None,
        drag: squire_young(theta, shape, last.speed),
    }
}

fn squire_young(theta: f64, shape: f64, speed: f64) -> f64 {
    2.0 * theta * speed.powf(0.5 * (shape.min(SEPARATED_H) + 5.0))
}

/// Head's second shape factor, which says how fast the layer swallows outer air.
fn entrainment_shape(h: f64) -> f64 {
    if h <= 1.6 {
        3.3 + 0.8234 * (h - 1.1).powf(-1.287)
    } else {
        3.3 + 1.5501 * (h - 0.6778).powf(-3.064)
    }
}

/// The reverse of [`entrainment_shape`]. `None` once the layer has lifted off.
fn shape_from_entrainment(h1: f64) -> Option<f64> {
    if h1.is_nan() || h1 <= 3.32 {
        None
    } else if h1 < entrainment_shape(1.6) {
        Some(0.6778 + ((h1 - 3.3) / 1.5501).powf(-1.0 / 3.064))
    } else {
        Some(1.1 + ((h1 - 3.3) / 0.8234).powf(-1.0 / 1.287))
    }
}
