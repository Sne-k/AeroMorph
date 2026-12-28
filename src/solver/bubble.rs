//! What happens when the smooth layer of slowed air lifts off a small, slow wing.
//!
//! Smooth air cannot follow a surface far against rising pressure. It lifts off and
//! glides over a pocket of nearly still air. Ripples grow in it until it breaks up into
//! turbulence, which mixes in fast air from outside. If that happens soon enough, the
//! layer settles on the surface again and closes the pocket: a separation bubble.
//! The mixing thickens the layer, and that is the extra drag of small wings.
//!
//! The outer flow does not dip into the pocket, so here the pocket's height is given and
//! the air speed above it follows from the momentum and energy of the layer. The bubble
//! is closed where that speed has dropped to the one without a bubble, or where the layer
//! has the shape of one that lies on the surface. The formulas for
//! energy, mixing and ripples are those of Drela and Giles (1987).

use super::friction::Station;

/// Below this Reynolds number bubbles count fully, and above the other one not at all:
/// they are short there, and the rest of the method was matched to XFOIL without them.
const FULL_BELOW: f64 = 5e5;
const NONE_ABOVE: f64 = 1e6;

/// How steeply the smooth layer leaves the surface, times its Reynolds number, and the
/// shape factor with which it settles again. Both were set by comparison with XFOIL
/// for nine airfoils. The drag depends little on either.
const LIFTING: f64 = 8.0;
const SETTLED_SHAPE: f64 = 1.8;
/// Ripples have become turbulence once they have grown by this power of e.
const BREAK_UP: f64 = 9.0;
/// A turbulent layer with a shape factor below the first lies on the surface, even if the
/// outer air is still faster than without a bubble, by up to the second.
const LYING_SHAPE: f64 = 3.0;
const ALMOST_SETTLED: f64 = 1.05;
/// The shape factor of a smooth layer about to lift off, and limits on what follows.
const LIFTING_SHAPE: f64 = 3.55;
const SHAPES: std::ops::RangeInclusive<f64> = 1.3..=30.0;

pub(super) struct Bubble {
    /// Where the lifted layer turns turbulent; 1 if it never does.
    pub transition: f64,
    /// The layer's thickness and shape where the bubble closes, or else at the back.
    pub theta: f64,
    pub shape: f64,
    /// Air speed outside the layer there.
    pub speed: f64,
    /// Where the bubble closes, and the first station after that. `None` if it never does.
    pub end: Option<(Station, usize)>,
}

/// How much bubbles count, from 0 to 1.
pub(super) fn weight(reynolds: f64) -> f64 {
    ((NONE_ABOVE / reynolds).ln() / (NONE_ABOVE / FULL_BELOW).ln()).clamp(0.0, 1.0)
}

/// Follows the layer from where it lifts off. `ripples` is how far they have grown by
/// then, and `trip` is where they break up at the latest. Adds what it finds at each
/// station to `displacement`.
pub(super) fn follow(
    stations: &[Station],
    start: Station,
    theta: f64,
    ripples: f64,
    reynolds: f64,
    trip: Option<f64>,
    displacement: &mut Vec<[f64; 2]>,
) -> Bubble {
    let weight = weight(reynolds);
    let (mut theta, mut ripples, mut speed) = (theta, ripples, start.speed);
    // How far the layer pushes the outer flow away.
    let mut height = LIFTING_SHAPE * theta;
    let mut transition = None;
    let mut a = start;
    for (i, &b) in stations.iter().enumerate() {
        // Short steps where the layer is thin, because it changes quickly there.
        let steps = ((b.s - a.s) / theta).ceil().clamp(4.0, 64.0);
        let step = (b.s - a.s) / steps;
        for k in 1..=steps as usize {
            let between = |a: f64, b: f64| a + (b - a) * k as f64 / steps;
            let here = Station {
                s: between(a.s, b.s),
                x: between(a.x, b.x),
                speed: between(a.speed, b.speed),
            };
            let across = reynolds * speed * theta;
            let shape = height / theta;
            let (rise, mixing, bend) = if transition.is_some() {
                let energy = |h| turbulent_energy(h, across);
                (0.0, turbulent_mixing(shape), sensitivity(energy, shape))
            } else {
                let rise = LIFTING / across * step;
                (rise, 0.2 / across, sensitivity(smooth_energy, shape))
            };
            // Momentum and energy together give the relative change in speed.
            let change = (bend * rise / height - mixing * step / theta)
                / (shape - 1.0 - bend * (shape + 2.0));
            theta *= (-(shape + 2.0) * change).exp();
            speed *= change.exp();
            height = (height + rise).clamp(SHAPES.start() * theta, SHAPES.end() * theta);

            if transition.is_none() {
                ripples += ripple_growth(shape, across) * step / theta;
                if ripples >= BREAK_UP * weight || trip.is_some_and(|trip| here.x >= trip) {
                    transition = Some(here.x);
                }
            }
            if let Some(transition) = transition
                && (speed <= here.speed
                    || height / theta <= LYING_SHAPE && speed <= ALMOST_SETTLED * here.speed)
            {
                // What is left of the drop in speed, all at once.
                theta *= (speed / here.speed).max(1.0).powf(height / theta + 2.0);
                let settled = 1.4 + weight * (SETTLED_SHAPE - 1.4);
                return Bubble {
                    transition,
                    theta,
                    shape: (height / theta).min(settled),
                    speed: here.speed,
                    end: Some((here, i)),
                };
            }
        }
        displacement.push([b.x, height]);
        a = b;
    }
    Bubble {
        transition: transition.unwrap_or(1.0),
        theta,
        shape: height / theta,
        speed,
        end: None,
    }
}

/// How fast ripples grow in a smooth layer, as a power of e for each layer thickness
/// travelled. `across` is the Reynolds number of that thickness.
pub(super) fn ripple_growth(shape: f64, across: f64) -> f64 {
    let excess = 1.0 / (shape - 1.0);
    let begin = (1.415 * excess - 0.489) * (20.0 * excess - 12.9).tanh() + 3.295 * excess + 0.44;
    if across.log10() < begin {
        return 0.0;
    }
    let steepness = 2.4 * shape - 3.7 + 2.5 * (1.5 * shape - 4.65).tanh();
    let per_across = 0.01 * (steepness * steepness + 0.25).sqrt();
    let l = (6.54 * shape - 14.07) / (shape * shape);
    let m = (0.058 * (shape - 4.0).powi(2) * excess - 0.068) / l;
    per_across * 0.5 * (m + 1.0) * l
}

/// The energy shape factor of a smooth layer that has lifted off or is about to.
fn smooth_energy(shape: f64) -> f64 {
    let bend = if shape < 4.35 { 0.076 } else { 0.015 };
    1.528 + bend * (shape - 4.35).powi(2) / shape
}

/// The energy shape factor of a turbulent layer.
fn turbulent_energy(shape: f64, across: f64) -> f64 {
    let lifts = if across > 400.0 {
        3.0 + 400.0 / across
    } else {
        4.0
    };
    let across = across.max(200.0);
    let least = 1.505 + 4.0 / across;
    if shape < lifts {
        least + (0.165 - 1.6 / across.sqrt()) * (lifts - shape).powf(1.6) / shape
    } else {
        let log = across.ln();
        least
            + (shape - lifts).powi(2)
                * (0.04 / shape + 0.007 * log / (shape - lifts + 4.0 / log).powi(2))
    }
}

/// Energy lost to turbulent mixing away from the surface, as a share of the layer's.
fn turbulent_mixing(shape: f64) -> f64 {
    0.03 * ((shape - 1.0) / shape).powi(3)
}

/// The relative change in energy for a relative change in shape.
fn sensitivity(energy: impl Fn(f64) -> f64, shape: f64) -> f64 {
    const NUDGE: f64 = 1e-3;
    (energy(shape * (1.0 + NUDGE)) / energy(shape)).ln() / NUDGE
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Along a flat plate, the method of growing ripples is known to put the change to
    /// turbulence at a Reynolds number of about three million for a power of 9.
    #[test]
    fn ripples_break_up_at_the_right_place_on_a_flat_plate() {
        let (mut ripples, mut along) = (0.0, 1e4);
        while ripples < BREAK_UP {
            let step = 1e3;
            // Lengths in units where the Reynolds number is the distance.
            let theta = 0.664 * f64::sqrt(along);
            ripples += ripple_growth(2.59, theta) * step / theta;
            along += step;
        }
        assert!((2.5e6..3.5e6).contains(&along), "{along}");
    }

    #[test]
    fn bubbles_fade_out_before_a_million() {
        assert_eq!(weight(2e5), 1.0);
        assert!((0.1..0.9).contains(&weight(7e5)));
        assert_eq!(weight(1e6), 0.0);
        assert_eq!(weight(3e7), 0.0);
    }
}
