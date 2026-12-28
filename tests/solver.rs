//! Checks the airflow calculation against answers known by other means.

use std::f64::consts::PI;

use aeromorph::geometry::{Airfoil, Naca4, Point};
use aeromorph::ir::Case;
use aeromorph::solver::panel::{self, Wing};
use aeromorph::solver::{Solution, SolveError, Solver, solve};

#[track_caller]
fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "got {actual}, expected {expected} within {tolerance}"
    );
}

fn case(code: &str, mach: f64, degrees: f64) -> Case {
    Case {
        name: "foil".to_string(),
        airfoil: Airfoil::Naca(Naca4::from_code(code).expect("valid code")),
        mach,
        alpha: degrees.to_radians(),
        outputs: Vec::new(),
    }
}

fn run(code: &str, mach: f64, degrees: f64) -> Solution {
    solve(&case(code, mach, degrees)).expect("should solve")
}

#[test]
fn naca_0012_at_5_degrees_lifts_about_0_6() {
    assert_close(run("0012", 0.1, 5.0).cl, 0.6, 0.015);
}

#[test]
fn symmetric_wing_behaves_symmetrically() {
    assert_close(run("0012", 0.0, 0.0).cl, 0.0, 1e-9);
    assert_close(run("0012", 0.0, 4.0).cl, -run("0012", 0.0, -4.0).cl, 1e-9);
}

#[test]
fn curved_wing_stops_lifting_where_thin_airfoil_theory_says() {
    // The textbook zero-lift angle for the NACA 24xx centre line is -2.08 degrees.
    let (a, b) = (run("2412", 0.0, -3.0).cl, run("2412", 0.0, 0.0).cl);
    assert_close(-3.0 * b / (b - a), -2.08, 0.1);
}

#[test]
fn air_comes_to_rest_at_one_point() {
    let highest = run("0012", 0.0, 5.0)
        .pressure
        .iter()
        .map(|p| p.cp)
        .fold(f64::MIN, f64::max);
    assert_close(highest, 1.0, 0.01);
}

#[test]
fn adding_up_the_pressure_gives_the_same_lift() {
    let case = case("2412", 0.0, 5.0);
    let outline = case.airfoil.outline();
    let solution = solve(&case).expect("should solve");
    let (mut fx, mut fy) = (0.0, 0.0);
    for (ends, point) in outline.windows(2).zip(&solution.pressure) {
        fx += point.cp * (ends[1].y - ends[0].y);
        fy -= point.cp * (ends[1].x - ends[0].x);
    }
    let lift = fy * case.alpha.cos() - fx * case.alpha.sin();
    assert_close(lift.abs(), solution.cl, 0.01);
}

#[test]
fn compressibility_raises_lift() {
    let ratio = run("0012", 0.3, 2.0).cl / run("0012", 0.0, 2.0).cl;
    assert_close(ratio, 1.0 / (1.0f64 - 0.09).sqrt(), 1e-9);
}

#[test]
fn the_panel_method_refuses_locally_supersonic_flow() {
    let shape = Naca4::from_code("0012").expect("valid code");
    let wing = panel::prepare(&shape).expect("should prepare");
    let result = panel::solve(&wing, 0.8, 5.0f64.to_radians());
    assert_eq!(result, Err(SolveError::LocallySupersonic { mach: 0.8 }));
}

/// A Karman-Trefftz airfoil comes from bending a circle, so its flow has an exact formula.
/// Reusing a wing must not change any answer, whatever ran before.
#[test]
fn reused_work_gives_identical_answers() {
    let mut shared = Solver::default();
    for degrees in [-4.0, 0.0, 5.0, 12.0] {
        for (code, mach) in [("0012", 0.1), ("2412", 0.1), ("0012", 0.3)] {
            let case = case(code, mach, degrees);
            let reused = shared.solve(&case.airfoil, case.mach, case.alpha);
            assert_eq!(reused, solve(&case));
        }
    }
    assert_eq!(shared.prepared_shapes(), 2);
}

/// Returns the relative lift error, then the pressure error on each panel as (x, error).
fn compare_with_exact(n: usize) -> (f64, Vec<(f64, f64)>) {
    let k = 2.0 - 10.0 / 180.0; // a 10 degree wedge at the trailing edge
    let centre = C(-0.1, 0.05);
    let radius = C(1.0, 0.0).sub(centre).abs();
    let camber = (centre.1 / radius).asin();
    let alpha = 5.0f64.to_radians();
    let on_circle = |i: f64| {
        let t = -camber - 2.0 * PI * i / n as f64;
        centre.add(C(radius * t.cos(), radius * t.sin()))
    };
    let one = C(1.0, 0.0);
    let bend = |zeta: C| {
        let w = zeta.sub(one).div(zeta.add(one)).pow(k);
        one.add(w).div(one.sub(w)).scale(k)
    };

    // At the trailing edge itself the formula gives exactly k.
    let shape: Vec<C> = (0..=n)
        .map(|i| {
            if i % n == 0 {
                C(k, 0.0)
            } else {
                bend(on_circle(i as f64))
            }
        })
        .collect();
    let front = shape.iter().map(|z| z.0).fold(f64::MAX, f64::min);
    let chord = k - front;
    let outline: Vec<Point> = shape
        .iter()
        .map(|z| Point {
            x: (z.0 - front) / chord,
            y: z.1 / chord,
        })
        .collect();
    let solution = Wing::new(&outline)
        .expect("should solve")
        .solve_incompressible(alpha);

    let exact_cl = 8.0 * PI * radius / chord * (alpha + camber).sin();
    let circulation = 4.0 * PI * radius * (alpha + camber).sin();
    let mut errors = Vec::new();
    // The formula divides by zero at the trailing edge, so skip the panels touching it.
    for (i, point) in solution.pressure.iter().enumerate().take(n - 2).skip(2) {
        let zeta = on_circle(i as f64 + 0.5);
        let from_centre = zeta.sub(centre);
        let speed = C(alpha.cos(), -alpha.sin())
            .sub(
                C(alpha.cos(), alpha.sin())
                    .scale(radius * radius)
                    .div(from_centre.mul(from_centre)),
            )
            .add(C(0.0, circulation / (2.0 * PI)).div(from_centre));
        let ratio = zeta.sub(one).div(zeta.add(one));
        let below = zeta.add(one).mul(one.sub(ratio.pow(k)));
        let stretch = ratio.pow(k - 1.0).scale(4.0 * k * k).div(below.mul(below));
        let exact_cp = 1.0 - (speed.abs() / stretch.abs()).powi(2);
        errors.push((point.x, point.cp - exact_cp));
    }
    (solution.cl / exact_cl - 1.0, errors)
}

#[test]
fn matches_an_exact_solution() {
    let worst = |errors: &[(f64, f64)]| errors.iter().map(|e| e.1.abs()).fold(0.0, f64::max);
    let (_, coarse) = compare_with_exact(100);
    let (lift_error, normal) = compare_with_exact(200); // what `solve` uses
    let mean = normal.iter().map(|e| e.1.abs()).sum::<f64>() / normal.len() as f64;

    assert_close(lift_error, 0.0, 0.001);
    assert_close(mean, 0.0, 0.01);
    // Flat panels blur the curved nose a little, so the largest error is there.
    // It is only a matter of resolution if twice the panels halve it.
    assert_close(worst(&normal), 0.0, 0.07);
    assert_close(worst(&normal) / worst(&coarse), 0.5, 0.1);
}

/// A complex number.
#[derive(Clone, Copy)]
struct C(f64, f64);

impl C {
    fn add(self, o: C) -> C {
        C(self.0 + o.0, self.1 + o.1)
    }
    fn sub(self, o: C) -> C {
        C(self.0 - o.0, self.1 - o.1)
    }
    fn mul(self, o: C) -> C {
        C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn div(self, o: C) -> C {
        self.mul(C(o.0, -o.1)).scale(1.0 / (o.0 * o.0 + o.1 * o.1))
    }
    fn scale(self, s: f64) -> C {
        C(self.0 * s, self.1 * s)
    }
    fn abs(self) -> f64 {
        self.0.hypot(self.1)
    }
    fn pow(self, p: f64) -> C {
        let (r, t) = (self.abs().powf(p), self.1.atan2(self.0) * p);
        C(r * t.cos(), r * t.sin())
    }
}
