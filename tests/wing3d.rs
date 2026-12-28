//! Checks the 3D wing solver against theory for simple wings.

use std::f64::consts::PI;

use aeromorph::geometry::Naca4;
use aeromorph::solver::wing3d::{Planform, PreparedWing, Tail, WingSolution};

fn prepare(planform: Planform, code: &str) -> PreparedWing {
    let airfoil = Naca4::from_code(code).expect("valid code");
    PreparedWing::new(planform, |x| airfoil.camber_slope(x)).expect("should solve")
}

/// A straight wing with a chord of 1 metre at the middle.
fn planform(aspect_ratio: f64, taper: f64) -> Planform {
    Planform {
        span: aspect_ratio * 0.5 * (1.0 + taper),
        root_chord: 1.0,
        tip_chord: taper,
        sweep: 0.0,
        dihedral: 0.0,
        twist: 0.0,
    }
}

fn solve(planform: Planform, degrees: f64) -> WingSolution {
    prepare(planform, "0012").solve(degrees.to_radians())
}

fn lift_slope(planform: Planform) -> f64 {
    solve(planform, 1.0).cl / 1f64.to_radians()
}

/// 1 is the best a flat wing can do.
fn efficiency(planform: Planform) -> f64 {
    let s = solve(planform, 4.0);
    s.cl * s.cl / (PI * planform.aspect_ratio() * s.induced_cd)
}

#[track_caller]
fn assert_within(actual: f64, expected: f64, share: f64) {
    assert!(
        (actual / expected - 1.0).abs() < share,
        "got {actual}, expected {expected}"
    );
}

#[test]
fn very_long_wings_behave_like_their_airfoil() {
    assert_within(lift_slope(planform(200.0, 1.0)), 2.0 * PI, 0.03);
}

/// Jones's theory for very stubby wings.
#[test]
fn very_stubby_wings_match_slender_wing_theory() {
    assert_within(lift_slope(planform(0.5, 1.0)), 0.5 * PI * 0.5, 0.03);
}

/// Expected values come from a separate lifting-line calculation, which
/// leaves out the front-to-back spread of lift and so differs by a few percent.
#[test]
fn ordinary_wings_are_close_to_lifting_line_theory() {
    for (aspect_ratio, taper, slope, best) in [
        (6.0, 1.0, 4.530, 0.954),
        (8.0, 0.4, 4.979, 0.987),
        (20.0, 1.0, 5.544, 0.861),
    ] {
        let wing = planform(aspect_ratio, taper);
        assert_within(lift_slope(wing), slope, 0.08);
        assert_within(efficiency(wing), best, 0.06);
    }
}

#[test]
fn no_flat_wing_beats_the_ideal() {
    for aspect_ratio in [1.0, 3.0, 8.0, 15.0] {
        for taper in [0.1, 0.4, 0.7, 1.0] {
            let e = efficiency(planform(aspect_ratio, taper));
            assert!((0.8..1.0001).contains(&e), "{aspect_ratio} {taper}: {e}");
        }
    }
}

#[test]
fn neutral_point_is_near_a_quarter_of_the_chord() {
    let wing = prepare(planform(20.0, 1.0), "0012");
    assert_within(wing.neutral_point(), 0.25, 0.03);
}

#[test]
fn shape_changes_have_the_right_effect() {
    let plain = planform(8.0, 1.0);
    let lift = |wing| solve(wing, 4.0).cl;
    assert_eq!(solve(plain, 0.0).cl, 0.0);
    let curved = prepare(plain, "2412").solve(4f64.to_radians()).cl;
    assert!(curved > lift(plain));
    assert!(
        lift(Planform {
            twist: -0.05,
            ..plain
        }) < lift(plain)
    );
    assert!(
        lift(Planform {
            sweep: 0.6,
            ..plain
        }) < lift(plain)
    );
    assert!(
        lift(Planform {
            dihedral: 0.3,
            ..plain
        }) < lift(plain)
    );
}

fn with_tail(wing: Planform, code: &str, tail: Tail) -> PreparedWing {
    let airfoil = Naca4::from_code(code).expect("valid code");
    PreparedWing::with_tail(wing, |x| airfoil.camber_slope(x), tail, |_| 0.0).expect("should solve")
}

/// A tail with a third of the wing's size, level with it.
fn tail(back: f64) -> Tail {
    let mut planform = planform(4.0, 1.0);
    planform.span /= 2.0;
    planform.root_chord /= 2.0;
    planform.tip_chord /= 2.0;
    Tail {
        planform,
        back,
        height: 0.0,
        incidence: 0.0,
    }
}

/// Thin airfoil theory, integrated here for the centre line of a NACA 2412.
#[test]
fn curved_airfoil_tips_nose_down_as_theory_says() {
    let airfoil = Naca4::from_code("2412").expect("valid code");
    let steps = 20_000;
    let theory: f64 = (0..steps)
        .map(|i| PI * (f64::from(i) + 0.5) / f64::from(steps))
        .map(|t| airfoil.camber_slope(0.5 * (1.0 - t.cos())) * ((2.0 * t).cos() - t.cos()))
        .sum::<f64>()
        * 0.5
        * PI
        / f64::from(steps);
    let wing = prepare(planform(200.0, 1.0), "2412");
    // About the quarter chord, the moment is the same at any angle.
    for degrees in [0.0f64, 4.0] {
        assert_within(wing.moment(degrees.to_radians(), 0.25), theory, 0.06);
    }
}

#[test]
fn a_tail_far_from_the_wing_works_alone() {
    let wing = planform(8.0, 0.4);
    let mut far = tail(500.0);
    far.height = 500.0;
    let both = with_tail(wing, "0012", far).solve(0.05);
    let alone = prepare(wing, "0012").solve(0.05);
    let share = far.planform.area() / wing.area();
    let small = prepare(far.planform, "0012").solve(0.05);
    assert_within(both.cl, alone.cl + share * small.cl, 1e-3);
    assert_within(
        both.induced_cd,
        alone.induced_cd + share * small.induced_cd,
        1e-2,
    );
}

/// Every drop in lift along the wing leaves a vortex behind. Far back, the one at a
/// distance y from the middle and its mirror image push the air there down at
/// drop / (pi y), which can be added up by hand.
#[test]
fn the_wing_pushes_air_down_onto_the_tail() {
    let wing = planform(8.0, 0.4);
    let mut small = tail(400.0);
    small.planform.span = 0.6;
    small.planform.root_chord = 0.15;
    small.planform.tip_chord = 0.15;
    let alpha = 0.05;
    let solution = with_tail(wing, "0012", small).solve(alpha);
    let alone = prepare(small.planform, "0012").solve(alpha);
    let lift = |s: &[aeromorph::solver::wing3d::Strip]| -> f64 {
        s.iter()
            .map(|s| s.cl * s.chord * (s.edges[1] - s.edges[0]))
            .sum()
    };
    let felt = alpha * lift(&solution.tail_strips) / lift(&alone.strips);
    let load: Vec<f64> = solution
        .strips
        .iter()
        .map(|s| 0.5 * s.cl * s.chord)
        .collect();
    let outside = load.iter().skip(1).chain(&[0.0]);
    let theory: f64 = solution
        .strips
        .iter()
        .zip(load.iter().zip(outside))
        .map(|(strip, (here, next))| (here - next) / (PI * strip.edges[1]))
        .sum();
    assert_within(alpha - felt, theory, 0.04);
}

/// A tail in the wing's wake must not depend on how it lines up with the grid.
#[test]
fn small_changes_to_the_tail_have_small_effects() {
    let neutral = |span: f64, height: f64| {
        let mut tail = tail(4.0);
        tail.planform.span = span;
        tail.height = height;
        with_tail(planform(8.0, 0.4), "2412", tail).neutral_point()
    };
    let points: Vec<f64> = (0..12)
        .map(|i| neutral(1.8 + 0.02 * f64::from(i), 0.0))
        .collect();
    let steps: Vec<f64> = points.windows(2).map(|p| p[1] - p[0]).collect();
    let average = steps.iter().sum::<f64>() / steps.len() as f64;
    for step in steps {
        assert_within(step, average, 0.25);
    }
    assert_within(neutral(2.0, 0.01), neutral(2.0, 0.0), 0.01);
}

#[test]
fn balance_and_stability_agree() {
    let mut tail = tail(3.0);
    tail.incidence = -0.02;
    let plane = with_tail(planform(8.0, 0.4), "2412", tail);
    let neutral = plane.neutral_point();
    assert!(neutral > prepare(planform(8.0, 0.4), "2412").neutral_point() + 0.1);
    // About the neutral point the moment does not change with the angle.
    let change = |back| plane.moment(0.02, back) - plane.moment(0.0, back);
    assert!(change(neutral).abs() < 0.02 * change(neutral - 0.1).abs());
    assert!(change(neutral - 0.1) < 0.0 && change(neutral + 0.1) > 0.0);

    let back = neutral - 0.1;
    let angle = plane.balanced_angle(back).expect("balances");
    assert!(plane.moment(angle, back).abs() < 1e-9);
    assert!(plane.solve(angle).cl > 0.0);
    // Pointing the tail further down raises the nose.
    tail.incidence = -0.025;
    let raised = with_tail(planform(8.0, 0.4), "2412", tail);
    assert!(raised.balanced_angle(back).expect("balances") > angle);
}
