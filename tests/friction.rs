//! Checks the friction estimate against exact and measured values.

use aeromorph::geometry::Naca4;
use aeromorph::solver::friction::{Friction, Station, analyze, analyze_coupled, follow};
use aeromorph::solver::panel::prepare;

fn run(code: &str, degrees: f64, reynolds: f64) -> Friction {
    let shape = Naca4::from_code(code).expect("valid code");
    let wing = prepare(&shape).expect("should solve");
    analyze(&wing, degrees.to_radians(), reynolds)
}

fn cd(code: &str, degrees: f64, reynolds: f64) -> f64 {
    run(code, degrees, reynolds).cd.expect("has drag")
}

/// Smooth air along a flat plate has an exact answer, found by Blasius.
#[test]
fn flat_plate_matches_the_exact_solution() {
    let plate: Vec<Station> = (1..=400)
        .map(|i| f64::from(i) / 400.0)
        .map(|s| Station {
            s,
            x: 0.9 * s,
            speed: 1.0,
        })
        .collect();
    let side = follow(&plate, 1e5);
    assert_eq!(side.transition, 1.0);
    let exact = 1.328 / 1e5f64.sqrt();
    assert!(
        (side.drag() / exact - 1.0).abs() < 0.015,
        "{} against {exact}",
        side.drag()
    );
}

/// Wind tunnel tests of a smooth NACA 0012 give about 0.0058
/// at a Reynolds number of six million.
#[test]
fn naca_0012_drag_is_close_to_measurements() {
    let cd = cd("0012", 0.0, 6e6);
    assert!((0.0052..0.0064).contains(&cd), "{cd}");
}

#[test]
fn symmetric_airfoil_has_symmetric_drag() {
    let (up, down) = (cd("0012", 4.0, 3e6), cd("0012", -4.0, 3e6));
    assert!((up / down - 1.0).abs() < 1e-3, "{up} against {down}");
}

#[test]
fn drag_grows_with_angle_and_falls_with_reynolds() {
    assert!(cd("0012", 8.0, 3e6) > cd("0012", 0.0, 3e6));
    assert!(cd("0012", 0.0, 1e6) > cd("0012", 0.0, 6e6));
}

#[test]
fn drag_is_withheld_near_stall() {
    let result = run("0012", 16.0, 1e6);
    assert_eq!(result.cd, None);
    assert!(result.upper.separation.is_some_and(|x| x < 0.9));
}

/// Every allowed shape and Reynolds number gives sensible drag or none at all.
#[test]
fn whole_input_range_is_safe() {
    for code in ["0005", "0030", "2412", "4415", "9130", "9930", "1905"] {
        let shape = Naca4::from_code(code).expect("valid code");
        let wing = prepare(&shape).expect("should solve");
        for reynolds in [4e4, 7e4, 2e5, 7e5, 1e6, 3e7] {
            for degrees in -20..=20 {
                let alpha = f64::from(degrees).to_radians();
                if let Some(cd) = analyze(&wing, alpha, reynolds).cd {
                    assert!(
                        (0.001..0.2).contains(&cd),
                        "{code} {degrees} {reynolds}: {cd}"
                    );
                }
            }
        }
    }
}

/// XFOIL's drag for the same lift. None of these airfoils were used to set up the method.
#[test]
fn small_wings_drag_about_as_much_as_xfoil_says() {
    for (code, reynolds, cl, xfoil) in [
        ("4412", 1e5, 0.874, 0.0196),
        ("3412", 1e5, 0.708, 0.0172),
        ("0009", 2e5, 0.367, 0.0089),
        ("1412", 2e5, 0.601, 0.0110),
    ] {
        let wing = prepare(&Naca4::from_code(code).expect("code")).expect("wing");
        let alpha = wing.angle_for_lift(cl).expect("angle");
        let cd = analyze(&wing, alpha, reynolds).cd.expect("has drag");
        assert!(
            (cd / xfoil - 1.0).abs() < 0.12,
            "{code} at {reynolds}: {cd} against {xfoil}"
        );
    }
}

/// The air does not settle again on a slow thick wing, so its drag is not known.
#[test]
fn drag_is_withheld_if_the_air_never_settles() {
    let result = run("0015", 0.0, 7e4);
    assert_eq!(result.cd, None);
    assert!(result.rough_cd.is_some());
    let (side, x) = result.open_bubble().expect("open bubble");
    assert_eq!(side, "upper");
    assert!((0.4..0.7).contains(&x), "{x}");
}

/// Bubbles fade out below a Reynolds number of a million instead of vanishing at once.
#[test]
fn drag_does_not_jump_where_bubbles_stop_counting() {
    for degrees in [0.0, 3.0, 6.0] {
        let (below, above) = (cd("2412", degrees, 9.99e5), cd("2412", degrees, 1e6));
        assert!((below / above - 1.0).abs() < 0.01, "{below} and {above}");
    }
}

#[test]
fn a_tripped_layer_turns_turbulent_early_and_drags_more() {
    let shape = Naca4::from_code("2412").expect("code");
    let wing = prepare(&shape).expect("wing");
    let clean = analyze_coupled(&wing, 0.05, 1e6, None);
    let tripped = analyze_coupled(&wing, 0.05, 1e6, Some(0.05));
    for side in [tripped.upper, tripped.lower] {
        assert!((side.transition - 0.05).abs() < 1e-3, "{side:?}");
    }
    assert!(tripped.cd.expect("drag") > 1.3 * clean.cd.expect("drag"));
}

/// XFOIL's lift for these cases at a Reynolds number of a million, tripped at 5%.
/// Frictionless lift is much too high for the thick curved ones.
#[test]
fn slowed_air_costs_lift() {
    for (code, degrees, xfoil) in [
        ("0012", 4.0, 0.425),
        ("2412", 4.0, 0.623),
        ("4415", 4.0, 0.724),
        ("4418", 6.0, 0.769),
    ] {
        let wing = prepare(&Naca4::from_code(code).expect("code")).expect("wing");
        let alpha = f64::to_radians(degrees);
        let without = wing.solve_incompressible(alpha).cl;
        let with = analyze_coupled(&wing, alpha, 1e6, Some(0.05)).cl;
        assert!(with < without, "{code}: {with} against {without}");
        assert!(
            (with - xfoil).abs() < 0.65 * (without - xfoil).abs(),
            "{code}: {with}, {without} without friction, XFOIL {xfoil}"
        );
    }
}

/// Extreme cases must neither run away nor give broken numbers.
#[test]
fn coupled_lift_stays_sensible() {
    for code in ["0005", "0030", "4415", "9130", "9930"] {
        let wing = prepare(&Naca4::from_code(code).expect("code")).expect("wing");
        for reynolds in [7e4, 2e5, 1e6, 3e7] {
            for degrees in (-20..=20).step_by(2) {
                let alpha = f64::from(degrees).to_radians();
                for trip in [None, Some(0.05)] {
                    let result = analyze_coupled(&wing, alpha, reynolds, trip);
                    let without = wing.solve_incompressible(alpha).cl;
                    let case = format!("{code} {degrees} {reynolds} {trip:?}: {result:?}");
                    assert!(result.cl.abs() < without.abs() + 0.6, "{case}");
                    if let Some(cd) = result.cd {
                        assert!((0.001..0.2).contains(&cd), "{case}");
                        assert!((result.cl - without).abs() <= 0.4, "{case}");
                    }
                }
            }
        }
    }
}
