//! Programs that are written correctly but may not make physical sense.

use aeromorph::ir::{Case, Quantity, Run, Sweep};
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

fn single(analysis: &Analysis) -> &Case {
    match &analysis.runs[0] {
        Run::Single(case) => case,
        other => panic!("expected a single case, got {other:?}"),
    }
}

fn sweeps(source: &str) -> Vec<Sweep> {
    let runs = check(source).expect("should be accepted").runs;
    runs.into_iter()
        .filter_map(|run| match run {
            Run::Sweep(sweep) => Some(sweep),
            Run::Single(_) => None,
        })
        .collect()
}

/// A sweep over `range` with `body` inside, for a wing called `f`.
fn sweep(range: &str, body: &str) -> String {
    format!("let f = naca(\"0012\") sweep a in {range} {{ {body} }}")
}

const BODY: &str = "solve f at { mach: 0.1, alpha: a } output CL";

fn with_flow(flow: &str) -> String {
    format!("let foil = naca(\"0012\") solve foil at {{ {flow} }} output CL")
}

#[test]
fn the_demo_becomes_one_case() {
    let analysis = check(include_str!("../demo.aero")).expect("should be accepted");
    assert!(analysis.warnings.is_empty());
    let [Run::Single(case)] = analysis.runs.as_slice() else {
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
    assert_eq!(single(&analysis).alpha, 0.1);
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
    rejects(&format!("{start}CL, CD"), "CD", "shock waves");
    let fast = "let f = naca(\"0012\") solve f at { mach: 0.8, alpha: 1deg } output CD";
    assert_eq!(single(&check(fast).unwrap()).outputs, [Quantity::Cd]);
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
    assert_eq!(single(&analysis).airfoil.to_string(), "10% diamond");
    assert_eq!(
        single(&analysis).outputs,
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

#[test]
fn a_sweep_covers_every_angle_including_the_end() {
    let found = sweeps(include_str!("../sweep.aero"));
    assert_eq!(found.len(), 1);
    let degrees: Vec<f64> = found[0].alphas.iter().map(|a| a.to_degrees()).collect();
    assert_eq!(degrees.len(), 15);
    for (i, angle) in degrees.iter().enumerate() {
        assert!(
            (angle - (i as f64 - 4.0)).abs() < 1e-9,
            "angle {i} is {angle}"
        );
    }
    assert_eq!(found[0].wings.len(), 1);
    assert_eq!(found[0].wings[0].outputs, [Quantity::Cl]);
}

#[test]
fn steps_that_miss_the_end_stop_before_it() {
    let found = sweeps(&sweep("0deg..5deg step 2deg", BODY));
    assert_eq!(found[0].alphas.len(), 3);
    // 0.1 has no exact binary form, so naive adding would lose or gain an angle.
    let found = sweeps(&sweep("0deg..1deg step 0.1deg", BODY));
    assert_eq!(found[0].alphas.len(), 11);
}

#[test]
fn wings_in_one_sweep_stay_together_and_in_order() {
    let source = "let f = naca(\"0012\") let g = naca(\"2412\")
        solve f at { mach: 0.1, alpha: 5deg } output CL
        sweep a in 0deg..12deg step 1deg {
            solve f at { mach: 0.1, alpha: a } output CL
            solve g at { mach: 0.1, alpha: a } output CL
        }
        solve g at { mach: 0.1, alpha: 5deg } output CL";
    let analysis = check(source).expect("should be accepted");
    assert!(matches!(
        analysis.runs.as_slice(),
        [Run::Single(_), Run::Sweep(_), Run::Single(_)]
    ));
    let names: Vec<String> = sweeps(source)[0]
        .wings
        .iter()
        .map(|wing| format!("{} {}", wing.name, wing.airfoil))
        .collect();
    assert_eq!(names, ["f NACA 0012", "g NACA 2412"]);
    assert_eq!(
        analysis.warnings.len(),
        1,
        "one stall warning, not one per solve"
    );
}

#[test]
fn bad_ranges_are_rejected() {
    rejects(&sweep("0..5deg step 1deg", BODY), "0..", "unit");
    rejects(&sweep("0deg..5deg step 1", BODY), "1 {", "unit");
    rejects(&sweep("0deg..5deg step 0deg", BODY), "0deg {", "above 0");
    rejects(&sweep("0deg..5deg step -1deg", BODY), "-1deg", "above 0");
    rejects(
        &sweep("5deg..0deg step 1deg", BODY),
        "0deg",
        "above its start",
    );
    rejects(&sweep("0deg..5deg step 9deg", BODY), "9deg", "larger than");
    rejects(
        &sweep("0deg..5deg step 0.001deg", BODY),
        "0.001deg",
        "more than 1000",
    );
    rejects(
        &sweep("0deg..30deg step 1deg", BODY),
        "0deg..30deg",
        "stalled",
    );
}

#[test]
fn sweeps_must_make_sense() {
    let range = "0deg..5deg step 1deg";
    let fixed = "solve f at { mach: 0.1, alpha: 5deg } output CL";
    rejects(&sweep(range, fixed), "solve", "does not use `a`");
    rejects(&sweep(range, ""), "a in", "needs a `solve`");
    rejects(
        &sweep(range, "solve f at { mach: 0.1, alpha: a }"),
        "solve",
        "nothing is asked",
    );
    rejects(
        &sweep(range, "solve f at { mach: 0.1, alpha: b } output CL"),
        "b }",
        "not an angle",
    );
    rejects(
        &sweep(range, "solve f at { mach: a, alpha: a } output CL"),
        "a, alpha",
        "plain number",
    );
    rejects(&sweep(range, &format!("{BODY}, CP")), "CP", "separate plot");
    rejects(&sweep(range, &format!("{BODY}, CD")), "CD", "shock waves");
    rejects(
        &sweep(
            range,
            "let g = naca(\"0012\") solve g at { mach: 0.1, alpha: a } output CL",
        ),
        "g = ",
        "before the sweep",
    );
    rejects(
        &sweep(range, &format!("{BODY} sweep b in {range} {{ {BODY} }}")),
        "b in",
        "another sweep",
    );
    rejects(
        &format!("{} output CL", sweep(range, BODY)),
        "output CL",
        "inside the same sweep",
    );
    rejects(&with_flow("mach: 0.1, alpha: a"), "a }", "not an angle");
    rejects(
        &format!("let a = naca(\"0012\") sweep a in {range} {{ {BODY} }}"),
        "a in",
        "already defined",
    );
}

#[test]
fn a_sweep_holds_at_most_eight_wings() {
    let range = "0deg..5deg step 1deg";
    assert!(check(&sweep(range, &format!("{BODY} ").repeat(8))).is_ok());
    rejects(
        &sweep(range, &format!("{BODY} ").repeat(9)),
        "solve",
        "at most 8 wings",
    );
}
