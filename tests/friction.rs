//! Checks the friction estimate against exact and measured values.

use aeromorph::geometry::Naca4;
use aeromorph::solver::friction::{Friction, Station, analyze, analyze_tripped, follow};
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
        for reynolds in [1e5, 1e6, 3e7] {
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

#[test]
fn a_tripped_layer_turns_turbulent_early_and_drags_more() {
    let shape = Naca4::from_code("2412").expect("code");
    let wing = prepare(&shape).expect("wing");
    let clean = analyze(&wing, 0.05, 1e6);
    let tripped = analyze_tripped(&wing, 0.05, 1e6, Some(0.05));
    for side in [tripped.upper, tripped.lower] {
        assert!((side.transition - 0.05).abs() < 1e-3, "{side:?}");
    }
    assert!(tripped.cd.expect("drag") > 1.3 * clean.cd.expect("drag"));
}
