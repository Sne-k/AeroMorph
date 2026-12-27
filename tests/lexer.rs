//! Start here: cargo test --test lexer

use aeromorph::syntax::TokenKind::*;
use aeromorph::syntax::{Span, TokenKind, tokenize};

fn kinds(source: &str) -> Vec<TokenKind> {
    let tokens = tokenize(source).expect("should tokenize");
    tokens.into_iter().map(|token| token.kind).collect()
}

fn ident(name: &str) -> TokenKind {
    Ident(name.to_string())
}

fn number(value: f64) -> TokenKind {
    Number { value, unit: None }
}

fn with_unit(value: f64, unit: &str) -> TokenKind {
    Number {
        value,
        unit: Some(unit.to_string()),
    }
}

#[test]
fn t01_empty_source_is_just_eof() {
    assert_eq!(kinds(""), vec![Eof]);
}

#[test]
fn t02_whitespace_is_skipped() {
    assert_eq!(kinds("  \t\r\n  "), vec![Eof]);
}

#[test]
fn t03_punctuation() {
    assert_eq!(
        kinds("= - , : ( ) { }"),
        vec![
            Equals, Minus, Comma, Colon, LParen, RParen, LBrace, RBrace, Eof
        ]
    );
}

#[test]
fn t04_names() {
    assert_eq!(
        kinds("foil CL my_foil2 _x"),
        vec![
            ident("foil"),
            ident("CL"),
            ident("my_foil2"),
            ident("_x"),
            Eof
        ]
    );
}

#[test]
fn t05_keywords() {
    assert_eq!(
        kinds("let solve at output"),
        vec![Let, Solve, At, Output, Eof]
    );
}

#[test]
fn t06_names_can_start_with_a_keyword() {
    assert_eq!(
        kinds("letter attack"),
        vec![ident("letter"), ident("attack"), Eof]
    );
}

#[test]
fn t07_numbers() {
    assert_eq!(
        kinds("5 0.1 1000000"),
        vec![number(5.0), number(0.1), number(1000000.0), Eof]
    );
}

#[test]
fn t08_numbers_with_units() {
    assert_eq!(
        kinds("5deg 2.5m"),
        vec![with_unit(5.0, "deg"), with_unit(2.5, "m"), Eof]
    );
}

#[test]
fn t09_a_space_separates_number_and_name() {
    assert_eq!(kinds("5 deg"), vec![number(5.0), ident("deg"), Eof]);
}

#[test]
fn t10_minus_is_its_own_token() {
    assert_eq!(kinds("-3"), vec![Minus, number(3.0), Eof]);
}

#[test]
fn t11_strings() {
    assert_eq!(
        kinds(r#""0012" """#),
        vec![Str("0012".to_string()), Str(String::new()), Eof]
    );
}

#[test]
fn t12_strings_can_hold_non_ascii_text() {
    assert_eq!(
        kinds("\"α\" CL"),
        vec![Str("α".to_string()), ident("CL"), Eof]
    );
}

#[test]
fn t13_tokens_need_no_spaces_between_them() {
    assert_eq!(
        kinds("{mach:0.1}"),
        vec![LBrace, ident("mach"), Colon, number(0.1), RBrace, Eof]
    );
}

#[test]
fn t14_spans_cover_the_source_text() {
    let source = "let foil = naca(\"0012\")\r\noutput 5deg";
    let tokens = tokenize(source).expect("should tokenize");
    let texts: Vec<&str> = tokens
        .iter()
        .map(|t| &source[t.span.start..t.span.end])
        .collect();
    assert_eq!(
        texts,
        vec![
            "let", "foil", "=", "naca", "(", "\"0012\"", ")", "output", "5deg", ""
        ]
    );
}

#[test]
fn t15_eof_sits_at_the_end_of_the_source() {
    let tokens = tokenize("CL  ").expect("should tokenize");
    assert_eq!(
        tokens.last().expect("should have tokens").span,
        Span::new(4, 4)
    );
}

#[test]
fn t16_ranges() {
    assert_eq!(
        kinds("sweep a in -4deg..10deg step 0.5deg"),
        vec![
            Sweep,
            ident("a"),
            In,
            Minus,
            with_unit(4.0, "deg"),
            DotDot,
            with_unit(10.0, "deg"),
            Step,
            with_unit(0.5, "deg"),
            Eof
        ]
    );
    assert_eq!(kinds("1..2"), vec![number(1.0), DotDot, number(2.0), Eof]);
}
