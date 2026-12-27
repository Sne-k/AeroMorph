//! Checks the supersonic solver against published tables and simpler theory.

use aeromorph::geometry::{Airfoil, Diamond};
use aeromorph::ir::Case;
use aeromorph::solver::shock::Flow;
use aeromorph::solver::{Solution, SolveError, solve};

#[track_caller]
fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "got {actual}, expected {expected} within {tolerance}"
    );
}

fn turn(mach: f64, degrees: f64) -> Result<Flow, SolveError> {
    let pressure = 1.0;
    Flow { mach, pressure }.turn(degrees.to_radians())
}

fn run(thickness: f64, mach: f64, degrees: f64) -> Result<Solution, SolveError> {
    solve(&Case {
        name: "wing".to_string(),
        airfoil: Airfoil::Diamond(Diamond::new(thickness).expect("valid thickness")),
        mach,
        alpha: degrees.to_radians(),
        outputs: Vec::new(),
    })
}

/// Values from the standard tables for air (NACA Report 1135).
#[test]
fn shocks_match_published_tables() {
    for (mach, degrees, pressure, after) in [(2.0, 10.0, 1.707, 1.641), (3.0, 20.0, 3.771, 1.994)] {
        let flow = turn(mach, degrees).expect("attached shock");
        assert_close(flow.pressure, pressure, 0.003);
        assert_close(flow.mach, after, 0.002);
    }
}

/// The tables give 26.38 degrees for Mach 2 and 49.76 for Mach 3,
/// with 0.1278 and 0.02722 of the full pressure left.
#[test]
fn expansion_matches_published_tables() {
    let flow = turn(2.0, -(49.76 - 26.38)).expect("should expand");
    assert_close(flow.mach, 3.0, 0.001);
    assert_close(flow.pressure, 0.02722 / 0.1278, 0.0005);
}

/// The tables give 22.97 degrees as the most a shock can turn Mach 2 air.
#[test]
fn shock_detaches_where_the_tables_say() {
    assert!(turn(2.0, 22.5).is_ok());
    assert_eq!(
        turn(2.0, 23.0),
        Err(SolveError::ShockDetached { mach: 2.0 })
    );
}

#[test]
fn no_turn_changes_nothing() {
    let flow = turn(2.0, 0.0).expect("should pass");
    assert_close(flow.mach, 2.0, 1e-9);
    assert_close(flow.pressure, 1.0, 1e-9);
}

/// For thin wings at small angles the answer approaches Ackeret's simple formulas.
#[test]
fn thin_diamond_approaches_linear_theory() {
    let (thickness, degrees) = (0.01, 0.5f64);
    let alpha = degrees.to_radians();
    let scale = 4.0 / 3.0f64.sqrt(); // sqrt(mach^2 - 1) at mach 2
    let solution = run(thickness, 2.0, degrees).expect("should solve");
    let cd = solution.cd.expect("has shock drag");
    assert_close(solution.cl / (scale * alpha), 1.0, 0.01);
    assert_close(
        cd / (scale * (alpha.powi(2) + thickness.powi(2))),
        1.0,
        0.01,
    );
}

#[test]
fn diamond_behaves_symmetrically() {
    let level = run(0.1, 2.0, 0.0).expect("should solve");
    assert_close(level.cl, 0.0, 1e-9);
    assert!(level.cd.expect("has shock drag") > 0.0);
    let (up, down) = (run(0.1, 2.0, 5.0), run(0.1, 2.0, -5.0));
    let (up, down) = (up.expect("should solve"), down.expect("should solve"));
    assert_close(up.cl, -down.cl, 1e-9);
    assert_close(up.cd.unwrap(), down.cd.unwrap(), 1e-9);
}

#[test]
fn too_slow_or_too_tilted_is_refused() {
    let detached = |mach| Err(SolveError::ShockDetached { mach });
    assert_eq!(run(0.1, 1.1, 5.0), detached(1.1));
    assert_eq!(run(0.1, 2.0, 30.0), detached(2.0));
}

/// Every allowed input gives a finite answer or an explanation, never a crash.
#[test]
fn whole_input_range_is_safe() {
    for thickness in [0.01, 0.1, 0.3] {
        for tenth in 11..=50 {
            for degrees in (-180..=180).step_by(3) {
                if let Ok(s) = run(thickness, f64::from(tenth) / 10.0, f64::from(degrees)) {
                    assert!(s.cl.is_finite() && s.cd.is_some_and(|cd| cd > 0.0));
                }
            }
        }
    }
}
