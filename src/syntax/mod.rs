//! Turns AeroLang source text into a syntax tree.

pub mod ast;
pub mod error;
pub mod lexer;
pub mod parser;
pub mod span;
pub mod token;

pub use error::{SyntaxError, SyntaxErrorKind};
pub use lexer::tokenize;
pub use parser::parse;
pub use span::{Span, line_col};
pub use token::{Token, TokenKind};
