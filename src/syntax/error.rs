use std::fmt;

use super::span::Span;
use super::token::TokenKind;

#[derive(Debug, Clone, PartialEq)]
pub struct SyntaxError {
    pub kind: SyntaxErrorKind,
    pub span: Span,
}

#[derive(Debug, Clone, PartialEq)]
pub enum SyntaxErrorKind {
    /// The span covers the character.
    UnexpectedChar(char),
    /// The span starts at the opening quote.
    UnterminatedString,
    /// The span is that of the token that was found.
    /// `expected` is for people to read, such as "a name" or "`}`".
    UnexpectedToken { expected: String, found: TokenKind },
}

impl fmt::Display for SyntaxError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.kind {
            SyntaxErrorKind::UnexpectedChar(c) => write!(f, "unexpected character {c:?}"),
            SyntaxErrorKind::UnterminatedString => write!(f, "this string is never closed"),
            SyntaxErrorKind::UnexpectedToken { expected, found } => {
                write!(f, "expected {expected}, found {found}")
            }
        }
    }
}

impl std::error::Error for SyntaxError {}
