//! Second: cargo test --test parser

use aeromorph::syntax::ast::{Expr, ExprKind, Stmt, StmtKind};
use aeromorph::syntax::{Span, parse};

const DEMO: &str = r#"let foil = naca("0012")
solve foil at { mach: 0.1, alpha: 5deg }
output CL, CP
"#;

fn statements(source: &str) -> Vec<Stmt> {
    parse(source).expect("should parse").statements
}

/// Parses `let x = <text>` and returns the expression.
fn expr(text: &str) -> Expr {
    let mut statements = statements(&format!("let x = {text}"));
    assert_eq!(statements.len(), 1);
    match statements.remove(0).kind {
        StmtKind::Let { value, .. } => value,
        other => panic!("expected a let, got {other:?}"),
    }
}

fn text(source: &str, span: Span) -> &str {
    &source[span.start..span.end]
}

fn number(value: f64, unit: Option<&str>) -> ExprKind {
    ExprKind::Number {
        value,
        unit: unit.map(str::to_string),
    }
}

#[test]
fn t01_empty_program() {
    assert_eq!(statements(""), vec![]);
}

#[test]
fn t02_output_with_one_name() {
    match &statements("output CL")[0].kind {
        StmtKind::Output { names } => {
            assert_eq!(names.len(), 1);
            assert_eq!(names[0].name, "CL");
        }
        other => panic!("expected an output, got {other:?}"),
    }
}

#[test]
fn t03_output_with_several_names() {
    match &statements("output CL, CD, CP")[0].kind {
        StmtKind::Output { names } => {
            let names: Vec<&str> = names.iter().map(|n| n.name.as_str()).collect();
            assert_eq!(names, vec!["CL", "CD", "CP"]);
        }
        other => panic!("expected an output, got {other:?}"),
    }
}

#[test]
fn t04_let_with_a_number() {
    match &statements("let x = 0.1")[0].kind {
        StmtKind::Let { name, value } => {
            assert_eq!(name.name, "x");
            assert_eq!(value.kind, number(0.1, None));
        }
        other => panic!("expected a let, got {other:?}"),
    }
}

#[test]
fn t05_units_are_kept_as_written() {
    assert_eq!(expr("5deg").kind, number(5.0, Some("deg")));
}

#[test]
fn t06_minus_is_folded_into_the_number() {
    assert_eq!(expr("-4deg").kind, number(-4.0, Some("deg")));
}

#[test]
fn t07_strings() {
    assert_eq!(expr("\"0012\"").kind, ExprKind::Str("0012".to_string()));
}

#[test]
fn t08_calls() {
    match expr("diamond(0.1, 5deg, 2)").kind {
        ExprKind::Call { callee, args } => {
            assert_eq!(callee.name, "diamond");
            let args: Vec<ExprKind> = args.into_iter().map(|a| a.kind).collect();
            assert_eq!(
                args,
                vec![
                    number(0.1, None),
                    number(5.0, Some("deg")),
                    number(2.0, None)
                ]
            );
        }
        other => panic!("expected a call, got {other:?}"),
    }
}

#[test]
fn t09_calls_can_be_empty_or_nested() {
    match expr("outer(inner())").kind {
        ExprKind::Call { args, .. } => match &args[0].kind {
            ExprKind::Call { callee, args } => {
                assert_eq!(callee.name, "inner");
                assert!(args.is_empty());
            }
            other => panic!("expected a nested call, got {other:?}"),
        },
        other => panic!("expected a call, got {other:?}"),
    }
}

#[test]
fn t10_solve_keeps_its_conditions_in_order() {
    match &statements("solve foil at { mach: 0.1, alpha: 5deg, reynolds: 1000000 }")[0].kind {
        StmtKind::Solve { target, conditions } => {
            assert_eq!(target.name, "foil");
            assert_eq!(conditions.len(), 3);
            assert_eq!(conditions[0].name.name, "mach");
            assert_eq!(conditions[0].value.kind, number(0.1, None));
            assert_eq!(conditions[1].name.name, "alpha");
            assert_eq!(conditions[1].value.kind, number(5.0, Some("deg")));
            assert_eq!(conditions[2].name.name, "reynolds");
            assert_eq!(conditions[2].value.kind, number(1000000.0, None));
        }
        other => panic!("expected a solve, got {other:?}"),
    }
}

#[test]
fn t11_solve_can_have_no_conditions() {
    match &statements("solve foil at {}")[0].kind {
        StmtKind::Solve { conditions, .. } => assert!(conditions.is_empty()),
        other => panic!("expected a solve, got {other:?}"),
    }
}

#[test]
fn t12_physically_impossible_values_still_parse() {
    assert!(parse("solve foil at { mach: -3 }").is_ok());
}

#[test]
fn t13_the_demo_program() {
    let statements = statements(DEMO);
    assert_eq!(statements.len(), 3);
    assert!(matches!(statements[0].kind, StmtKind::Let { .. }));
    assert!(matches!(statements[1].kind, StmtKind::Solve { .. }));
    assert!(matches!(statements[2].kind, StmtKind::Output { .. }));
}

#[test]
fn t14_windows_line_endings_make_no_difference() {
    assert_eq!(statements(&DEMO.replace('\n', "\r\n")).len(), 3);
}

#[test]
fn t15_statement_spans() {
    let texts: Vec<&str> = statements(DEMO)
        .iter()
        .map(|s| text(DEMO, s.span))
        .collect();
    assert_eq!(
        texts,
        vec![
            "let foil = naca(\"0012\")",
            "solve foil at { mach: 0.1, alpha: 5deg }",
            "output CL, CP",
        ]
    );
}

#[test]
fn t16_expression_spans() {
    // The extra spaces belong to no expression.
    let source = "let x = f( -4deg ) ";
    match &statements(source)[0].kind {
        StmtKind::Let { value, .. } => {
            assert_eq!(text(source, value.span), "f( -4deg )");
            match &value.kind {
                ExprKind::Call { callee, args } => {
                    assert_eq!(text(source, callee.span), "f");
                    assert_eq!(text(source, args[0].span), "-4deg");
                }
                other => panic!("expected a call, got {other:?}"),
            }
        }
        other => panic!("expected a let, got {other:?}"),
    }
}

#[test]
fn t17_names_as_values() {
    assert_eq!(expr("alpha").kind, ExprKind::Name("alpha".to_string()));
}

#[test]
fn t18_sweeps() {
    let source =
        "sweep a in -4deg..10deg step 1deg { solve f at { alpha: a } output CL } output CD";
    let statements = statements(source);
    assert_eq!(statements.len(), 2);
    match &statements[0].kind {
        StmtKind::Sweep {
            variable,
            start,
            end,
            step,
            body,
        } => {
            assert_eq!(variable.name, "a");
            assert_eq!(start.kind, number(-4.0, Some("deg")));
            assert_eq!(end.kind, number(10.0, Some("deg")));
            assert_eq!(step.kind, number(1.0, Some("deg")));
            assert_eq!(body.len(), 2);
        }
        other => panic!("expected a sweep, got {other:?}"),
    }
    assert!(text(source, statements[0].span).ends_with("output CL }"));
}
