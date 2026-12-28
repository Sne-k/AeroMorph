//! Checks that shapes loaded from files behave like the shapes they describe.

use std::f64::consts::PI;
use std::fmt::Write;

use aeromorph::airfoil_file::FileAirfoil;
use aeromorph::geometry::{Naca4, Point};
use aeromorph::solver::PressurePoint;
use aeromorph::solver::friction::analyze;
use aeromorph::solver::panel::{PANELS_PER_SIDE, Wing, prepare};

fn naca(code: &str) -> Naca4 {
    Naca4::from_code(code).expect("valid code")
}

/// The usual layout: a title, then the upper surface from the back, then the lower one.
fn selig(points: &[Point], decimals: usize) -> String {
    let mut text = "TEST SHAPE\n".to_string();
    for p in points.iter().rev() {
        writeln!(text, " {:.decimals$}  {:.decimals$}", p.x, p.y).expect("writes");
    }
    text
}

fn load(text: &str) -> FileAirfoil {
    FileAirfoil::parse(text).expect("should load")
}

fn wing(shape: &FileAirfoil) -> Wing {
    Wing::new(&shape.outline(PANELS_PER_SIDE)).expect("should solve")
}

/// The largest difference between two sets of (x, value) pairs in outline order,
/// away from the nose and the very back.
fn largest_gap(actual: &[(f64, f64)], expected: &[(f64, f64)]) -> f64 {
    let half = expected.len() / 2;
    let gap = |i: usize| {
        let (x, value) = actual[i];
        let side = if i < half {
            &expected[..half]
        } else {
            &expected[half..]
        };
        let ends = side
            .windows(2)
            .find(|e| (e[0].0 - x) * (e[1].0 - x) <= 0.0)
            .expect("x is on the airfoil");
        let part = (x - ends[0].0) / (ends[1].0 - ends[0].0);
        (value - ends[0].1 - part * (ends[1].1 - ends[0].1)).abs()
    };
    (0..actual.len())
        .filter(|&i| (0.02..0.98).contains(&actual[i].0))
        .map(gap)
        .fold(0.0, f64::max)
}

/// The largest differences in lift, pressure and share of drag between a file and its code.
fn differences(code: &str, per_side: usize, decimals: usize) -> [f64; 3] {
    let shape = naca(code);
    let expected = prepare(&shape).expect("should solve");
    let actual = wing(&load(&selig(&shape.outline(per_side), decimals)));
    let mut worst = [0.0f64; 3];
    for degrees in [-2.0f64, 0.0, 4.0, 8.0] {
        let alpha = degrees.to_radians();
        let (a, b) = (
            actual.solve_incompressible(alpha),
            expected.solve_incompressible(alpha),
        );
        worst[0] = worst[0].max((a.cl - b.cl).abs());
        // Panels sit at slightly different places, so compare at the same position.
        let values = |points: &[PressurePoint]| -> Vec<(f64, f64)> {
            points.iter().map(|p| (p.x, p.cp)).collect()
        };
        worst[1] = worst[1].max(largest_gap(&values(&a.pressure), &values(&b.pressure)));
        let drag = |wing| analyze(wing, alpha, 1e6).cd.expect("has drag");
        worst[2] = worst[2].max((drag(&actual) / drag(&expected) - 1.0).abs());
    }
    worst
}

#[test]
fn files_match_their_naca_codes() {
    for code in ["0012", "2412", "4415", "0006"] {
        for (per_side, decimals) in [(80, 6), (60, 5), (30, 5), (30, 4)] {
            let [lift, pressure, drag] = differences(code, per_side, decimals);
            // Coarse rounding shows most at the sharp nose of the thinnest shape.
            let limit = if decimals >= 5 { 0.04 } else { 0.08 };
            println!("{code} {per_side} {decimals}: {lift:.5} {pressure:.4} {drag:.4}");
            assert!(
                pressure < limit,
                "{code} {per_side} {decimals}: pressure {pressure}"
            );
            assert!(lift < 0.005, "{code} {per_side} {decimals}: lift {lift}");
            // The worst case is the 4415, whose curve changes abruptly 40% along. That
            // can shift where the air turns turbulent.
            assert!(drag < 0.07, "{code} {per_side} {decimals}: drag {drag}");
        }
    }
}

/// Smoothing must help, or it is not worth having.
#[test]
fn smoothing_hides_rounding() {
    let shape = naca("2412");
    let exact = shape.outline(PANELS_PER_SIDE);
    let text = selig(&shape.outline(60), 4);
    let smooth = load(&text).outline(PANELS_PER_SIDE);
    let jaggedness = |points: &[Point]| -> f64 {
        points[110..190]
            .windows(3)
            .map(|p| {
                let slope = |a: Point, b: Point| (b.y - a.y) / (b.x - a.x);
                (slope(p[1], p[2]) - slope(p[0], p[1])).abs()
            })
            .sum()
    };
    assert!(jaggedness(&smooth) < 1.3 * jaggedness(&exact));
    let values =
        |points: &[Point]| -> Vec<(f64, f64)> { points.iter().map(|p| (p.x, p.y)).collect() };
    let gap = largest_gap(&values(&smooth), &values(&exact));
    // Two units of the last decimal in the file.
    assert!(gap < 2e-4, "moved by {gap}");
}

/// A Joukowski airfoil has an exact answer, and is shaped nothing like a NACA code.
/// Its back edge is infinitely thin, which costs the panel method itself 2 to 3%.
#[test]
fn joukowski_airfoil_matches_the_exact_lift() {
    let centre = (-0.1f64, 0.1f64);
    let radius = (1.0 - centre.0).hypot(centre.1);
    let start = (-centre.1).atan2(1.0 - centre.0);
    let points: Vec<Point> = (0..=140)
        .map(|i| start - 2.0 * PI * f64::from(i) / 140.0)
        .map(|angle| {
            let (x, y) = (
                centre.0 + radius * angle.cos(),
                centre.1 + radius * angle.sin(),
            );
            let size2 = x * x + y * y;
            Point {
                x: x + x / size2,
                y: y - y / size2,
            }
        })
        .collect();
    let front = points.iter().map(|p| p.x).fold(f64::INFINITY, f64::min);
    let wing = wing(&load(&selig(&points, 6)));
    for degrees in [0.0f64, 5.0] {
        let alpha = degrees.to_radians();
        let exact = 8.0 * PI * radius / (2.0 - front) * (alpha - start).sin();
        let cl = wing.solve_incompressible(alpha).cl;
        assert!((cl / exact - 1.0).abs() < 0.03, "{cl} against {exact}");
    }
}

fn lift(text: &str) -> f64 {
    wing(&load(text)).solve_incompressible(0.05).cl
}

#[test]
fn every_common_layout_gives_the_same_answer() {
    let points = naca("2412").outline(40);
    let (lower, upper) = points.split_at(40);
    let usual = selig(&points, 6);
    let expected = lift(&usual);

    let mut reversed = String::new();
    for p in &points {
        writeln!(reversed, "{:.6},{:.6}", p.x, p.y).expect("writes");
    }
    let mut surfaces = String::new();
    for p in upper {
        writeln!(surfaces, "{:.6} {:.6}", p.x, p.y).expect("writes");
    }
    surfaces.push('\n');
    for p in std::iter::once(&points[40]).chain(lower.iter().rev()) {
        writeln!(surfaces, "{:.6} {:.6}", p.x, p.y).expect("writes");
    }
    let mut percent = "In percent\n".to_string();
    for p in points.iter().rev() {
        writeln!(percent, "{:.4}\t{:.4}", p.x * 100.0, p.y * 100.0).expect("writes");
    }
    let mut scientific = "Powers of ten\n".to_string();
    for p in points.iter().rev() {
        writeln!(scientific, "{:.6e} {:.6e}", p.x, p.y).expect("writes");
    }
    for (name, text) in [
        ("lower first, commas, no title", reversed),
        ("Lednicer", format!("NAME\n 41. 41.\n\n{surfaces}")),
        ("Lednicer without counts", format!("NAME\n{surfaces}")),
        ("percent", percent),
        ("scientific", scientific),
        ("Windows line ends", usual.replace('\n', "\r\n")),
    ] {
        let lift = lift(&text);
        assert!((lift - expected).abs() < 1e-3, "{name}: {lift} {expected}");
    }
}

/// Most published NACA files use the original formula, which leaves the back slightly open.
#[test]
fn a_blunt_back_is_closed() {
    let open = |extra: f64| {
        let mut points = naca("0012").outline(40);
        for (i, p) in points.iter_mut().enumerate() {
            p.y += if i < 40 { -extra } else { extra } * p.x.powi(4);
        }
        selig(&points, 6)
    };
    let shape = load(&open(0.00126));
    assert!(shape.notes.is_empty());
    let outline = shape.outline(50);
    assert!((outline[0].y - outline[100].y).abs() < 1e-9);
    assert!((lift(&open(0.00126)) - lift(&open(0.0))).abs() < 1e-3);

    assert!(load(&open(0.008)).notes[0].contains("blunt back edge"));
    let error = FileAirfoil::parse(&open(0.03)).expect_err("too open");
    assert!(error.contains("back edge is open"), "{error}");
}

#[test]
fn bumpy_files_are_reported_and_clean_ones_are_not() {
    let mut points = naca("2412").outline(50);
    assert!(load(&selig(&points, 5)).notes.is_empty());
    assert!(load(&selig(&points, 4)).notes.is_empty());
    for (i, p) in points.iter_mut().enumerate() {
        p.y += 0.001 * [0.0, 1.0, 0.3, -1.0, -0.4][i % 5] * p.x * (1.0 - p.x) * 4.0;
    }
    assert!(load(&selig(&points, 5)).notes[0].contains("bumpy"));
}

#[test]
fn names_are_safe_to_show() {
    let text = selig(&naca("0012").outline(30), 5);
    assert_eq!(load(&text).name, "TEST SHAPE");
    let unsafe_name = text.replace("TEST SHAPE", "<img src=x onerror=\"a\\b\"> E387 (7%)");
    assert_eq!(load(&unsafe_name).name, "img srcx onerrorab E387 (7%)");
    let untitled = text.replace("TEST SHAPE\n", "");
    assert_eq!(load(&untitled).name, "Unnamed airfoil");
}

#[test]
fn broken_files_are_explained() {
    let points = naca("2412").outline(30);
    let good = selig(&points, 5);
    let lines: Vec<&str> = good.lines().collect();
    let with_line = |at: usize, line: &str| {
        let mut lines = lines.clone();
        lines[at] = line;
        lines.join("\n")
    };
    let crossed: Vec<Point> = points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let push = 0.08 * (PI * p.x).sin().powi(8);
            let y = p.y + if i < 30 { push } else { -push };
            Point { x: p.x, y }
        })
        .collect();
    let scaled = |by: f64| {
        let points: Vec<Point> = points
            .iter()
            .map(|p| Point {
                x: p.x,
                y: p.y * by,
            })
            .collect();
        selig(&points, 5)
    };
    for (text, message) in [
        (String::new(), "no coordinates"),
        ("Dear diary,\nnothing here".into(), "no coordinates"),
        (lines[..10].join("\n"), "only 9 points"),
        (lines[..40].join("\n"), "too few points|stops before"),
        (with_line(12, "0.5 abc"), "line 13 is not a pair"),
        (with_line(12, "0.5 NaN"), "line 13 is not a pair"),
        (with_line(12, "0.05 0.03"), "double back"),
        (
            good.replace("TEST SHAPE", "X\n 40. 40."),
            "says it has 80 points but contains 61",
        ),
        ("1.0 0.0\n".repeat(30), "same position"),
        (selig(&crossed, 5), "surfaces cross"),
        (scaled(0.1), "1.2% thick"),
        (scaled(4.0), "48.0% thick"),
        ("1.0 0.0\n0.0 0.0\n".repeat(3000), "more than 5000"),
    ] {
        let error = FileAirfoil::parse(&text).expect_err(message);
        assert!(
            message.split('|').any(|m| error.contains(m)),
            "{message}: {error}"
        );
    }
}

/// Damaged files may be refused, but must never crash the reader.
#[test]
fn damaged_files_never_crash() {
    let good = selig(&naca("2412").outline(20), 4);
    let mut random = 12345u64;
    let mut next = |limit: usize| {
        random = random
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        (random >> 33) as usize % limit
    };
    for _ in 0..1500 {
        let mut text = good.clone().into_bytes();
        for _ in 0..=next(4) {
            if text.is_empty() {
                break;
            }
            let at = next(text.len());
            match next(3) {
                0 => text[at] = b"0123456789.-e \n"[next(15)],
                1 => drop(text.drain(at..(at + next(60)).min(text.len()))),
                _ => text.truncate(at.max(1)),
            }
        }
        let text = String::from_utf8(text).expect("ASCII");
        if let Ok(shape) = FileAirfoil::parse(&text) {
            let finite = |p: &Point| p.x.is_finite() && p.y.is_finite();
            assert!(shape.outline(20).iter().all(finite), "{text}");
        }
    }
}

/// Some published outlines zigzag slightly around a surface that always curves the
/// same way, which still makes the pressure jagged.
#[test]
fn a_slight_zigzag_is_reported() {
    let mut points = naca("4412").outline(30);
    for (i, p) in points.iter_mut().enumerate() {
        if (0.03..0.97).contains(&p.x) {
            p.y += if i % 2 == 0 { 0.0003 } else { -0.0003 };
        }
    }
    assert!(load(&selig(&points, 5)).notes[0].contains("bumpy"));
}
