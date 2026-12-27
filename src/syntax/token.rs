use std::fmt;

use super::span::Span;

#[derive(Debug, Clone, PartialEq)]
pub struct Token {
    pub kind: TokenKind,
    pub span: Span,
}

#[derive(Debug, Clone, PartialEq)]
pub enum TokenKind {
    // Keywords
    Let,
    Solve,
    At,
    Output,
    Sweep,
    In,
    Step,

    /// A name such as `foil` or `CL`.
    Ident(String),
    /// A number with an optional unit attached, such as `0.1` or `5deg`.
    /// The unit is kept as written. Checking it is a later stage's job.
    Number {
        value: f64,
        unit: Option<String>,
    },
    /// The text between the quotes, without the quotes.
    Str(String),

    // Punctuation
    Equals,
    Minus,
    Comma,
    Colon,
    LParen,
    RParen,
    LBrace,
    RBrace,
    /// `..`, between the ends of a range.
    DotDot,

    /// Always the last token. Its span is empty and sits at the end of the source.
    Eof,
}

/// How a token is described in error messages.
impl fmt::Display for TokenKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            TokenKind::Let => write!(f, "`let`"),
            TokenKind::Solve => write!(f, "`solve`"),
            TokenKind::At => write!(f, "`at`"),
            TokenKind::Output => write!(f, "`output`"),
            TokenKind::Sweep => write!(f, "`sweep`"),
            TokenKind::In => write!(f, "`in`"),
            TokenKind::Step => write!(f, "`step`"),
            TokenKind::DotDot => write!(f, "`..`"),
            TokenKind::Ident(name) => write!(f, "the name `{name}`"),
            TokenKind::Number { value, unit } => {
                let unit = unit.as_deref().unwrap_or("");
                write!(f, "the number `{value}{unit}`")
            }
            TokenKind::Str(text) => write!(f, "the text \"{text}\""),
            TokenKind::Equals => write!(f, "`=`"),
            TokenKind::Minus => write!(f, "`-`"),
            TokenKind::Comma => write!(f, "`,`"),
            TokenKind::Colon => write!(f, "`:`"),
            TokenKind::LParen => write!(f, "`(`"),
            TokenKind::RParen => write!(f, "`)`"),
            TokenKind::LBrace => write!(f, "`{{`"),
            TokenKind::RBrace => write!(f, "`}}`"),
            TokenKind::Eof => write!(f, "the end of the file"),
        }
    }
}
