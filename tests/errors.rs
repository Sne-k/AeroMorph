//! Last: cargo test --test errors

use aeromorph::syntax::SyntaxErrorKind::*;
use aeromorph::syntax::{SyntaxError, TokenKind, line_col, parse, tokenize};

/// Parses bad source and returns the error with its line and column.
fn fail(source: &str) -> (SyntaxError, (usize, usize)) {
    let error = parse(source).expect_err("should not parse");
    let position = line_col(source, error.span.start);
    (error, position)
}

/// Checks for an `UnexpectedToken` and returns the token found and its position.
fn unexpected_token(source: &str) -> (TokenKind, (usize, usize)) {
    let (error, position) = fail(source);
    match error.kind {
        UnexpectedToken { found, .. } => (found, position),
        other => panic!("expected UnexpectedToken, got {other:?}"),
    }
}

#[test]
fn t01_line_col_counts_from_one() {
    assert_eq!(line_col("ab\ncd", 0), (1, 1));
    assert_eq!(line_col("ab\ncd", 1), (1, 2));
    assert_eq!(line_col("ab\ncd", 3), (2, 1));
    assert_eq!(line_col("ab\ncd", 5), (2, 3));
}

#[test]
fn t02_line_col_counts_characters_not_bytes() {
    // `α` is two bytes, so `b` is at byte 2 but column 2.
    assert_eq!(line_col("αb", 2), (1, 2));
}

#[test]
fn t03_unknown_character() {
    let error = tokenize("CL @").expect_err("should not tokenize");
    assert_eq!(error.kind, UnexpectedChar('@'));
    assert_eq!((error.span.start, error.span.end), (3, 4));
}

#[test]
fn t04_unknown_non_ascii_character() {
    let error = tokenize("α: 5deg").expect_err("should not tokenize");
    assert_eq!(error.kind, UnexpectedChar('α'));
    assert_eq!((error.span.start, error.span.end), (0, 2));
}

#[test]
fn t05_unterminated_string_at_end_of_file() {
    let (error, position) = fail("let foil = naca(\"0012");
    assert_eq!(error.kind, UnterminatedString);
    assert_eq!(position, (1, 17));
}

#[test]
fn t06_strings_cannot_cross_lines() {
    let (error, position) = fail("let foil = naca(\"0012)\noutput \"CL\"");
    assert_eq!(error.kind, UnterminatedString);
    assert_eq!(position, (1, 17));
}

#[test]
fn t07_missing_closing_brace() {
    let source = "let foil = naca(\"0012\")\nsolve foil at { mach: 0.1\noutput CL";
    assert_eq!(unexpected_token(source), (TokenKind::Output, (3, 1)));
}

#[test]
fn t08_missing_closing_brace_at_end_of_file() {
    assert_eq!(
        unexpected_token("solve foil at { mach: 0.1"),
        (TokenKind::Eof, (1, 26))
    );
}

#[test]
fn t09_missing_name() {
    assert_eq!(unexpected_token("let = 5"), (TokenKind::Equals, (1, 5)));
}

#[test]
fn t10_missing_value() {
    assert_eq!(unexpected_token("let x ="), (TokenKind::Eof, (1, 8)));
}

#[test]
fn t11_missing_colon() {
    let (found, position) = unexpected_token("solve foil at { mach 0.1 }");
    assert_eq!(
        found,
        TokenKind::Number {
            value: 0.1,
            unit: None
        }
    );
    assert_eq!(position, (1, 22));
}

#[test]
fn t12_minus_needs_a_number() {
    assert_eq!(
        unexpected_token("let x = -\"a\""),
        (TokenKind::Str("a".to_string()), (1, 10))
    );
}

#[test]
fn t13_statements_start_with_a_keyword() {
    assert_eq!(
        unexpected_token("foil"),
        (TokenKind::Ident("foil".to_string()), (1, 1))
    );
}

#[test]
fn t14_output_needs_a_name_after_a_comma() {
    assert_eq!(unexpected_token("output CL,"), (TokenKind::Eof, (1, 11)));
}

#[test]
fn t15_missing_equals() {
    assert_eq!(
        unexpected_token("let x 5"),
        (
            TokenKind::Number {
                value: 5.0,
                unit: None
            },
            (1, 7)
        )
    );
}

#[test]
fn t16_missing_at() {
    assert_eq!(
        unexpected_token("solve foil { mach: 1 }"),
        (TokenKind::LBrace, (1, 12))
    );
}

#[test]
fn t17_missing_opening_brace() {
    assert_eq!(
        unexpected_token("solve foil at mach: 1 }"),
        (TokenKind::Ident("mach".to_string()), (1, 15))
    );
}

#[test]
fn t18_missing_opening_paren() {
    assert_eq!(
        unexpected_token("let x = f 5)"),
        (
            TokenKind::Number {
                value: 5.0,
                unit: None
            },
            (1, 11)
        )
    );
}

#[test]
fn t19_missing_closing_paren() {
    assert_eq!(unexpected_token("let x = f(5"), (TokenKind::Eof, (1, 12)));
}

#[test]
fn t20_broken_sweeps() {
    let number = |value| TokenKind::Number { value, unit: None };
    assert_eq!(
        unexpected_token("sweep a 1..2 step 1 {}"),
        (number(1.0), (1, 9))
    );
    assert_eq!(
        unexpected_token("sweep a in 1 2 step 1 {}"),
        (number(2.0), (1, 14))
    );
    assert_eq!(
        unexpected_token("sweep a in 1..2 {}"),
        (TokenKind::LBrace, (1, 17))
    );
    assert_eq!(
        unexpected_token("sweep a in 1..2 step 1 { output CL"),
        (TokenKind::Eof, (1, 35))
    );
}
