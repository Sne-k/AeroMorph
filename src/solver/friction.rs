//! Friction drag of a subsonic airfoil, from the thin layer of slowed air on its skin.
//!
//! The panel method gives the air speed just outside that layer. From the point where
//! the air splits, the layer is followed along each surface: first smooth (Thwaites),
//! then turbulent (Head) once Michel's rule says it has tripped or the smooth layer
//! lifts off. On small, slow wings it lifts off over a bubble first, see `bubble`.
//! Squire and Young's formula turns its thickness at the back into drag.
//!
//! The layer also pushes the outer flow off the skin, more on top than below, as if the
//! wing were bent a little flatter. [`analyze_coupled`] works out the lift that costs.
//! Nothing can be said once the turbulent layer lifts off well before the back, or if
//! the smooth one does and never settles again.

use super::bubble;
use super::panel::{BENDS, Wing, bend_places};
use crate::geometry::Point;

/// The outer flow stops dead at the very back, which the real one does not,
/// so the layer is followed only this far along the chord.
const LAST_X: f64 = 0.97;
/// Lift-off behind this point barely changes the drag.
const HARMLESS_SEPARATION_X: f64 = 0.9;
/// The same at low Reynolds numbers. The thick layer there softens the rise in pressure,
/// which this method does not see, so real layers hold on longer than it says.
const HARMLESS_SLOW_SEPARATION_X: f64 = 0.8;
/// A smooth layer that lifts off behind the first and never settles again does little harm
/// if the air above it is not much faster at the back than it would be otherwise.
/// In other cases the drag comes out much too low.
const HARMLESS_OPEN_BUBBLE_X: f64 = 0.6;
const HARMLESS_OPEN_BUBBLE_SPEED: f64 = 1.12;
/// The shape factor at which a turbulent layer lifts off.
const SEPARATED_H: f64 = 2.4;

/// How much of the slowed air's thickness bends the flow, and how fast the slow wake
/// thickens behind a layer about to lift off. Both were set by comparing lift with
/// XFOIL for half of 30 airfoils and their improved versions, and hold for the rest.
const BENDING: f64 = 0.5;
const WAKE_GROWTH: f64 = 0.1;
/// The steepest bend the method is trusted with.
const MAX_BEND: f64 = 0.3;
const ROUNDS: usize = 40;
/// A wing that loses more lift than this is stalling, whatever the layer says.
const MAX_LOSS: f64 = 0.4;

#[derive(Debug, Clone, PartialEq)]
pub struct Friction {
    /// `None` if the air lifts off the wing too early for a sensible answer.
    pub cd: Option<f64>,
    /// The same, but also given where the smooth layer lifts off and never settles again.
    /// It is often a quarter too low there, or more.
    pub rough_cd: Option<f64>,
    /// Lift coefficient if air could not be compressed.
    pub cl: f64,
    pub upper: Side,
    pub lower: Side,
}

/// Positions are fractions of the chord from the front.
#[derive(Debug, Clone, PartialEq)]
pub struct Side {
    /// Where the layer turns turbulent; 1 if it never does.
    pub transition: f64,
    /// Where the turbulent layer lifts off, if it does.
    pub separation: Option<f64>,
    /// Where the smooth layer lifts off, if it never settles again and that does harm.
    pub open_bubble: Option<f64>,
    drag: f64,
    /// Position, and how far the slowed air pushes the outer flow off the surface,
    /// up to where the layer lifts off.
    displacement: Vec<[f64; 2]>,
    /// The shape factor where the layer was last followed.
    last_shape: f64,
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
    let still = [0.0; BENDS];
    let (upper, lower, cl) = layers(wing, alpha, reynolds, None, &still, true);
    Friction::new(upper, lower, cl, reynolds)
}

/// Like [`analyze`], but includes the lift lost to the slowed air. With `trip`, the layer
/// turns turbulent there at the latest, as a fraction of the chord. Dirt, rain and rivets
/// do this to real wings.
pub fn analyze_coupled(wing: &Wing, alpha: f64, reynolds: f64, trip: Option<f64>) -> Friction {
    let surfaces = Surfaces::new(wing.outline());
    let mut bends = [0.0; BENDS];
    let (mut upper, mut lower, mut cl) = layers(wing, alpha, reynolds, trip, &bends, false);
    // The layer bends the flow and the flow shapes the layer, so go back and forth
    // until they agree, in smaller steps if they take long.
    for round in 0..ROUNDS {
        let step = if round < 12 { 0.5 } else { 0.15 };
        let above = push(&surfaces.upper, &upper);
        let below = push(&surfaces.lower, &lower);
        for (i, bend) in bends.iter_mut().enumerate() {
            let target = (BENDING * (above[i] - below[i])).clamp(-MAX_BEND, MAX_BEND);
            *bend += step * (target - *bend);
        }
        let next = layers(wing, alpha, reynolds, trip, &bends, false);
        if !(next.2.is_finite() && (next.0.drag + next.1.drag).is_finite()) {
            // Keep the last sensible answer, but do not vouch for its drag.
            let mut result = Friction::new(upper, lower, cl, reynolds);
            (result.cd, result.rough_cd) = (None, None);
            return result;
        }
        let change = (next.2 - cl).abs();
        (upper, lower, cl) = next;
        if round >= 3 && change < 1e-3 {
            break;
        }
    }
    // Bubbles add drag. They are left out above, because how a bubble pushes the flow away
    // is only roughly known, and counting it made lift worse against wind tunnels.
    let (upper, lower, cl) = layers(wing, alpha, reynolds, trip, &bends, true);
    let mut result = Friction::new(upper, lower, cl, reynolds);
    if (wing.solve_incompressible(alpha).cl - cl).abs() > MAX_LOSS {
        (result.cd, result.rough_cd) = (None, None);
    }
    result
}

/// The layers on both surfaces and the lift, with the flow bent by this much.
fn layers(
    wing: &Wing,
    alpha: f64,
    reynolds: f64,
    trip: Option<f64>,
    bends: &[f64; BENDS],
    bubbles: bool,
) -> (Side, Side, f64) {
    let (speeds, cl) = wing.bent(alpha, bends);
    let (upper, lower) = stations(wing.outline(), &speeds);
    (
        follow_tripped(&upper, reynolds, trip, bubbles),
        follow_tripped(&lower, reynolds, trip, bubbles),
        cl,
    )
}

impl Friction {
    fn new(upper: Side, lower: Side, cl: f64, reynolds: f64) -> Self {
        let harmless = HARMLESS_SEPARATION_X
            + bubble::weight(reynolds) * (HARMLESS_SLOW_SEPARATION_X - HARMLESS_SEPARATION_X);
        let sides = [&upper, &lower];
        let stalls = sides
            .iter()
            .any(|side| side.separation.is_some_and(|x| x < harmless));
        let open = sides.iter().any(|side| side.open_bubble.is_some());
        let rough_cd = (!stalls).then_some(upper.drag + lower.drag);
        Self {
            cl,
            cd: rough_cd.filter(|_| !open),
            rough_cd,
            upper,
            lower,
        }
    }

    /// The surface where the smooth layer lifts off without settling again, and where.
    pub fn open_bubble(&self) -> Option<(&'static str, f64)> {
        let on = |name, side: &Side| side.open_bubble.map(|x| (name, x));
        on("upper", &self.upper).or_else(|| on("lower", &self.lower))
    }
}

/// Both surfaces from front to back, as position and height counted outwards.
struct Surfaces {
    upper: Vec<[f64; 2]>,
    lower: Vec<[f64; 2]>,
}

impl Surfaces {
    fn new(outline: &[Point]) -> Self {
        let middle = outline.len() / 2;
        Self {
            upper: outline[middle..].iter().map(|p| [p.x, p.y]).collect(),
            lower: outline[..=middle]
                .iter()
                .rev()
                .map(|p| [p.x, -p.y])
                .collect(),
        }
    }
}

/// The value at `x` on a line through points that run from front to back.
fn interpolate(line: &[[f64; 2]], x: f64) -> f64 {
    let after = line.iter().position(|p| p[0] >= x);
    match after {
        None => line[line.len() - 1][1],
        Some(0) => line[0][1],
        Some(i) => {
            let ([x0, y0], [x1, y1]) = (line[i - 1], line[i]);
            y0 + (y1 - y0) * (x - x0) / (x1 - x0)
        }
    }
}

/// How steeply the slowed air pushes the outer flow away from one surface, at each
/// place where the flow can be bent.
fn push(surface: &[[f64; 2]], side: &Side) -> [f64; BENDS] {
    let Some(&[last_x, last]) = side.displacement.last() else {
        return [0.0; BENDS];
    };
    let height = |x: f64| interpolate(surface, x);
    let slope = (height(last_x) - height(last_x - 0.01)) / 0.01;
    let near_lift_off = ((side.last_shape - 1.4) / (SEPARATED_H - 1.4)).clamp(0.0, 1.0);
    let thickness = |x: f64| {
        if x <= last_x {
            return interpolate(&side.displacement, x);
        }
        // The outer flow carries on in a straight line instead of following the skin.
        let ahead = x - last_x;
        let gap = (height(last_x) + slope * ahead - height(x)).max(0.0);
        last + gap + WAKE_GROWTH * near_lift_off * ahead
    };
    let places = bend_places();
    std::array::from_fn(|i| {
        let before = if i == 0 { 0.0 } else { places[i - 1] };
        let from = 0.5 * (before + places[i]);
        let to = places
            .get(i + 1)
            .map_or(1.0, |next| 0.5 * (places[i] + next));
        (thickness(to) - thickness(from)) / (to - from)
    })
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
    follow_tripped(stations, reynolds, None, true)
}

fn follow_tripped(stations: &[Station], reynolds: f64, trip: Option<f64>, bubbles: bool) -> Side {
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
    // How far ripples have grown, and whether the layer lifts off before they break up.
    let (mut ripples, mut lifts_off) = (0.0, false);
    let mut displacement = Vec::with_capacity(stations.len());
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
        lifts_off = steepness / -0.09 >= across / limit;
        // Going round the nose does not count; the layer has to be heading back.
        if let Some(trip) = trip
            && i > 0
            && p.x > stations[i - 1].x
        {
            lifts_off &= margin >= p.x / trip - 1.0;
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
        if i > 0 {
            ripples += bubble::ripple_growth(shape, across) * (p.s - stations[i - 1].s) / theta;
        }
        displacement.push([p.x, theta * shape]);
    }
    let last = stations[stations.len() - 1];
    let Some((mut place, mut next)) = start else {
        return Side {
            transition: 1.0,
            separation: None,
            open_bubble: None,
            drag: squire_young(theta, shape, last.speed),
            displacement,
            last_shape: shape,
        };
    };

    let mut transition = place.x;
    shape = 1.4;
    if bubbles && lifts_off && bubble::weight(reynolds) > 0.0 {
        let bubble = bubble::follow(
            &stations[next..],
            place,
            theta,
            ripples,
            reynolds,
            trip,
            &mut displacement,
        );
        (transition, theta, shape) = (bubble.transition, bubble.theta, bubble.shape);
        let Some((end, after)) = bubble.end else {
            let harmful = place.x < HARMLESS_OPEN_BUBBLE_X
                || bubble.speed > HARMLESS_OPEN_BUBBLE_SPEED * last.speed;
            return Side {
                transition,
                separation: None,
                open_bubble: harmful.then_some(place.x),
                // Squire and Young again, for the large shape factor of a lifted layer.
                drag: 2.0 * theta * bubble.speed.powf(0.5 * (shape + 5.0)),
                displacement,
                last_shape: shape,
            };
        };
        (place, next) = (end, next + after);
    }

    // Turbulent part.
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
                        open_bubble: None,
                        drag: squire_young(theta, shape, a.speed),
                        displacement,
                        last_shape: shape,
                    };
                }
            }
        }
        displacement.push([b.x, theta * shape]);
        a = b;
    }
    Side {
        transition,
        separation: None,
        open_bubble: None,
        drag: squire_young(theta, shape, last.speed),
        displacement,
        last_shape: shape,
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
