//! Checks the solver for partly supersonic air. Most checks use half as fine a grid
//! as real answers do, to save time.

use std::sync::LazyLock;

use aeromorph::geometry::{Airfoil, Naca4};
use aeromorph::solver::transonic::grid::{Grid, Size};
use aeromorph::solver::transonic::{self, Flow, Mesh};
use aeromorph::solver::{Method, SolveError, Solver, panel};

const COARSE: Size = Size {
    around: 128,
    outward: 48,
    radius: 50.0,
};

static MESH: LazyLock<Mesh> =
    LazyLock::new(|| Mesh::new(&naca("0012"), COARSE).expect("should fit a grid"));
/// A strong shock above and a weak one below.
static SHOCKED: LazyLock<Flow> = LazyLock::new(|| flow(0.8, 1.25));

fn naca(code: &str) -> Naca4 {
    Naca4::from_code(code).expect("valid code")
}

fn flow(mach: f64, degrees: f64) -> Flow {
    let [flow, _] = MESH
        .solve(mach, degrees.to_radians())
        .expect("should settle");
    flow
}

#[track_caller]
fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "got {actual}, expected {expected} within {tolerance}"
    );
}

/// Where the pressure on the upper or lower surface rises most steeply.
fn shock_position(flow: &Flow, is_upper: bool) -> f64 {
    let points = flow.pressure(MESH.grid());
    let (lower, upper) = points.split_at(points.len() / 2);
    let mut side = if is_upper { upper } else { lower }.to_vec();
    side.sort_by(|a, b| a.x.total_cmp(&b.x));
    let steepest = side
        .windows(2)
        .filter(|pair| pair[0].x > 0.1 && pair[1].x < 0.98)
        .max_by(|a, b| (a[1].cp - a[0].cp).total_cmp(&(b[1].cp - b[0].cp)))
        .expect("the surface has points");
    0.5 * (steepest[0].x + steepest[1].x)
}

#[test]
fn grids_fit_thin_thick_and_curved_shapes() {
    for code in [
        "0005", "0012", "0030", "2412", "4412", "9530", "9105", "9905",
    ] {
        let grid = Grid::new(&naca(code), COARSE).expect(code);
        let nose = grid.point(COARSE.around / 2, 0);
        assert_eq!((nose.x, nose.y), (0.0, 0.0));
        assert_eq!((grid.point(0, 0).x, grid.point(0, 0).y), (1.0, 0.0));
    }
}

#[test]
fn air_without_shocks_gives_no_drag() {
    let level = flow(0.5, 0.0).progress;
    assert_close(level.cl, 0.0, 1e-6);
    assert_close(level.cd, 0.0, 1e-4);

    let tilted = flow(0.5, 1.25).progress;
    assert_close(tilted.cd, 0.0, 1e-4);
    // An adaptive high-order calculation, arXiv:2007.06840, gives 0.1757. It does not
    // say how far away its outer edge is, which can change this by a few percent.
    assert_close(tilted.cl / 0.1757, 1.0, 0.025);
    // The panel method corrects for compressibility only roughly.
    let wing = panel::prepare(&naca("0012")).expect("should prepare");
    let rough = panel::solve(&wing, 0.5, 1.25f64.to_radians()).expect("should solve");
    assert_close(tilted.cl / rough.cl, 1.0, 0.04);
}

#[test]
fn tilting_the_other_way_mirrors_the_flow() {
    let (up, down) = (&SHOCKED.progress, flow(0.8, -1.25).progress);
    assert_close(up.cl, -down.cl, 1e-9);
    assert_close(up.cd, down.cd, 1e-9);
    let level = flow(0.8, 0.0).progress;
    assert_close(level.cl, 0.0, 1e-6);
}

#[test]
fn the_start_does_not_change_the_answer() {
    let alpha = 1.25f64.to_radians();
    for (mach, degrees) in [(0.8, -1.0), (0.77, 1.25)] {
        let other = flow(mach, degrees);
        let again = MESH.solve_from(&other, 0.8, alpha).expect("should settle");
        assert_close(again.progress.cl, SHOCKED.progress.cl, 1e-4);
        assert_close(again.progress.cd, SHOCKED.progress.cd, 1e-5);
    }
}

#[test]
fn the_distance_to_the_outer_edge_hardly_matters() {
    let near = Size {
        radius: 12.5,
        ..COARSE
    };
    let mesh = Mesh::new(&naca("0012"), near).expect("should fit a grid");
    let [flow, _] = mesh
        .solve(0.8, 1.25f64.to_radians())
        .expect("should settle");
    assert_close(flow.progress.cl, SHOCKED.progress.cl, 0.002);
    assert_close(flow.progress.cd, SHOCKED.progress.cd, 0.0003);
}

#[test]
fn total_enthalpy_is_constant_and_only_shocks_raise_entropy() {
    let expected = 2.5 + 0.5 * 0.8 * 0.8;
    let nose = COARSE.around / 2;
    for j in 0..COARSE.outward {
        for i in 0..COARSE.around {
            let air = SHOCKED.air(i, j);
            assert_close(air.enthalpy() / expected, 1.0, 5e-4);
            // Nothing on the front half has passed through a shock.
            if (nose - 24..nose + 24).contains(&i) {
                assert_close(air.entropy(), 1.0, 0.005);
            }
        }
    }
    let behind = SHOCKED.air(COARSE.around - 6, 0).entropy();
    assert_close(behind, 1.015, 0.004);
}

#[test]
fn the_jump_in_the_shock_matches_the_exact_relations() {
    let nose = COARSE.around / 2;
    let row: Vec<_> = (nose..COARSE.around).map(|i| SHOCKED.air(i, 0)).collect();
    let steepest = (1..row.len() - 2)
        .max_by(|&a, &b| {
            let rise = |k: usize| row[k + 1].pressure - row[k].pressure;
            rise(a).total_cmp(&rise(b))
        })
        .expect("the row has cells");
    let ahead = row[steepest - 3..=steepest]
        .iter()
        .min_by(|a, b| a.pressure.total_cmp(&b.pressure))
        .expect("not empty");
    let behind = row[steepest + 1..steepest + 4]
        .iter()
        .max_by(|a, b| a.pressure.total_cmp(&b.pressure))
        .expect("not empty");
    // Normal shock relations for air. The shock meets the surface at a right angle.
    let m2 = ahead.mach().powi(2);
    let pressure = 1.0 + 2.8 / 2.4 * (m2 - 1.0);
    let density = 2.4 * m2 / (2.0 + 0.4 * m2);
    assert!(
        m2 > 1.8,
        "the air ahead of the shock is at mach {}",
        m2.sqrt()
    );
    assert_close(behind.pressure / ahead.pressure / pressure, 1.0, 0.02);
    assert_close(behind.density() / ahead.density() / density, 1.0, 0.02);
}

#[test]
fn shocks_stand_where_a_published_calculation_has_them() {
    // Section 5.3.3 of arXiv:2009.07096 takes x = 0.925 to 0.945 on the upper side and
    // 0.535 to 0.555 on the lower one as the places around the shocks.
    let flow = flow(0.85, 2.0);
    assert_close(shock_position(&flow, true), 0.935, 0.015);
    assert_close(shock_position(&flow, false), 0.545, 0.025);
}

#[test]
fn the_standard_test_case_agrees_with_published_results() {
    let airfoil = Airfoil::Naca(naca("0012"));
    let solution = Solver::default()
        .solve(&airfoil, 0.8, 1.25f64.to_radians())
        .expect("should solve");
    assert_eq!(solution.method, Method::Transonic);
    assert_eq!(solution.pressure.len(), transonic::SIZE.around);
    // Table 4 of arXiv:2612.12354 lists seven results with a lift of 0.328 to 0.365
    // and a drag of 0.0220 to 0.0255.
    assert_close(solution.cl, 0.3465, 0.0185);
    assert_close(solution.cd.expect("has drag"), 0.02375, 0.00175);
}

#[test]
fn several_angles_at_once_give_the_same_answers() {
    let airfoil = Airfoil::Naca(naca("0009"));
    // The panel method, the transonic solver, and out of range.
    let alphas = [0.0f64, 4.0, 6.0].map(f64::to_radians);
    let mut solver = Solver::default();
    let together = solver.solve_all(&airfoil, 0.6, &alphas);
    for (result, alpha) in together.iter().zip(alphas) {
        assert_eq!(*result, Solver::default().solve(&airfoil, 0.6, alpha));
    }
    let methods: Vec<_> = together
        .iter()
        .map(|r| r.as_ref().map(|s| s.method).ok())
        .collect();
    assert_eq!(
        methods,
        [Some(Method::Panel), Some(Method::Transonic), None]
    );
}

#[test]
fn answers_that_depend_on_the_grid_are_refused() {
    let result = transonic::solve(&MESH, 0.8, 4.0f64.to_radians());
    assert_eq!(result, Err(SolveError::TooCoarse { mach: 0.8 }));
}

#[test]
fn unchecked_speeds_angles_and_shapes_are_refused() {
    let airfoil = Airfoil::Naca(naca("0012"));
    for (mach, degrees) in [(0.9, 0.0), (0.99, 1.0), (0.8, 5.0), (0.45, 9.0)] {
        assert_eq!(
            Solver::default().solve(&airfoil, mach, f64::to_radians(degrees)),
            Err(SolveError::OutsideTransonicRange { mach })
        );
    }
    for code in ["0024", "6412"] {
        assert_eq!(
            Solver::default().solve(&Airfoil::Naca(naca(code)), 0.8, 0.0),
            Err(SolveError::OutsideTransonicRange { mach: 0.8 })
        );
    }
}
