//! Checks the 3D wing solver against theory for simple wings.

use std::f64::consts::PI;

use aeromorph::geometry::Naca4;
use aeromorph::solver::wing3d::{Planform, PreparedWing, WingSolution};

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
