//! Programs that are written correctly but may not make physical sense.

use aeromorph::ir::Quantity;
use aeromorph::sema::{Analysis, Diagnostic, analyze};
use aeromorph::syntax::parse;

fn check(source: &str) -> Result<Analysis, Diagnostic> {
    analyze(&parse(source).expect("should parse"))
}

/// Asserts that `source` is rejected at the text `at`, with `message` in the error.
#[track_caller]
fn rejects(source: &str, at: &str, message: &str) {
    let error = check(source).expect_err("should be rejected");
    assert!(
        source[error.span.start..].starts_with(at),
        "wrong place: {error:?}"
    );
    assert!(
        error.message.contains(message),
        "wrong message: {}",
        error.message
    );
}

fn with_flow(flow: &str) -> String {
    format!("let foil = naca(\"0012\") solve foil at {{ {flow} }} output CL")
}

#[test]
fn the_demo_becomes_one_case() {
    let analysis = check(include_str!("../demo.aero")).expect("should be accepted");
    assert!(analysis.warnings.is_empty());
    let [case] = analysis.cases.as_slice() else {
        panic!("expected one case")
    };
    assert_eq!(case.airfoil.to_string(), "NACA 0012");
    assert_eq!(case.mach, 0.1);
    assert!((case.alpha.to_degrees() - 5.0).abs() < 1e-12);
    assert_eq!(case.outputs, [Quantity::Cl, Quantity::Cp]);
}

#[test]
fn radians_work_too() {
    let analysis = check(&with_flow("mach: 0, alpha: 0.1rad")).expect("should be accepted");
    assert_eq!(analysis.cases[0].alpha, 0.1);
}

#[test]
fn impossible_flow_is_rejected() {
    rejects(&with_flow("mach: -3, alpha: 5deg"), "-3", "negative");
    rejects(&with_flow("mach: 1, alpha: 5deg"), "1", "speed of sound");
    rejects(&with_flow("mach: 9, alpha: 5deg"), "9", "above mach 5");
    rejects(
        &with_flow("mach: 0.1deg, alpha: 5deg"),
        "0.1deg",
        "without a unit",
    );
    rejects(&with_flow("mach: 0.1, alpha: 5"), "5", "unit");
    rejects(&with_flow("mach: 0.1, alpha: 45deg"), "45deg", "stalled");
    rejects(
        &with_flow("mach: 0.1, alpha: 5deg, reynolds: -1"),
        "-1",
        "above 0",
    );
}

#[test]
fn missing_repeated_and_unknown_settings_are_rejected() {
    rejects(&with_flow("alpha: 5deg"), "solve", "`mach`");
    rejects(&with_flow("mach: 0.1"), "solve", "`alpha`");
    rejects(&with_flow("mach: 0.1, mach: 0.2"), "mach: 0.2", "twice");
    rejects(&with_flow("speed: 1"), "speed", "unknown setting");
}

#[test]
fn bad_wing_shapes_are_rejected() {
    rejects("let f = naca(\"12\")", "\"12\"", "four digits");
    rejects("let f = naca(\"00x2\")", "\"00x2\"", "four digits");
    rejects("let f = naca(\"0000\")", "\"0000\"", "thickness");
    rejects("let f = naca(\"2012\")", "\"2012\"", "second digit");
    rejects("let f = naca(12)", "naca", "in quotes");
    rejects("let f = wing(\"0012\")", "wing", "unknown wing shape");
    rejects("let f = 5", "5", "wing shape");
}

#[test]
fn statements_must_fit_together() {
    rejects(
        "solve foil at { mach: 0.1, alpha: 5deg }",
        "foil",
        "not defined",
    );
    rejects(
        "let f = naca(\"0012\") let f = naca(\"0015\")",
        "f = naca(\"0015\")",
        "already defined",
    );
    rejects("output CL", "output", "needs a `solve`");
    rejects(
        "let f = naca(\"0012\") solve f at { mach: 0.1, alpha: 5deg }",
        "solve",
        "nothing is asked",
    );
}

#[test]
fn unavailable_outputs_are_rejected() {
    let start = "let f = naca(\"0012\") solve f at { mach: 0.1, alpha: 5deg } output ";
    rejects(&format!("{start}CL, CD"), "CD", "friction");
    rejects(&format!("{start}LIFT"), "LIFT", "unknown output");
}

#[test]
fn doubtful_settings_only_warn() {
    let analysis = check(&with_flow("mach: 0.1, alpha: 12deg, reynolds: 1000000"))
        .expect("should be accepted");
    let messages: Vec<&str> = analysis
        .warnings
        .iter()
        .map(|w| w.message.as_str())
        .collect();
    assert_eq!(messages.len(), 2);
    assert!(messages[0].contains("stall"));
    assert!(messages[1].contains("no effect"));
}

#[test]
fn round_noses_are_rejected_at_supersonic_speed() {
    rejects(
        "let f = naca(\"0012\") solve f at { mach: 2, alpha: 5deg } output CL",
        "f at",
        "round nose",
    );
}

#[test]
fn diamonds_are_supersonic_only() {
    let analysis = check(include_str!("../supersonic.aero")).expect("should be accepted");
    assert!(analysis.warnings.is_empty());
    assert_eq!(analysis.cases[0].airfoil.to_string(), "10% diamond");
    assert_eq!(
        analysis.cases[0].outputs,
        [Quantity::Cl, Quantity::Cd, Quantity::Cp]
    );
    rejects(
        "let f = diamond(0.1) solve f at { mach: 0.5, alpha: 5deg } output CL",
        "f at",
        "sharp corners",
    );
}

#[test]
fn bad_diamonds_are_rejected() {
    rejects("let f = diamond(10)", "10", "0.1 is 10%");
    rejects("let f = diamond(-0.1)", "-0.1", "0.1 is 10%");
    rejects("let f = diamond(\"0012\")", "diamond", "plain number");
    rejects("let f = diamond(0.1, 0.2)", "diamond", "plain number");
}
