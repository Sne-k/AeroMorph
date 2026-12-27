use super::error::{SyntaxError, SyntaxErrorKind};
use super::span::Span;
use super::token::{Token, TokenKind};

/// Splits source text into tokens, ending with `TokenKind::Eof`.
///
/// - Spaces, tabs, `\n` and `\r` separate tokens and are otherwise ignored.
/// - Names start with an ASCII letter or `_`, then may also contain digits.
/// - Numbers are digits with an optional decimal part: `5` or `0.1`.
/// - A unit is the letters directly after a number: `5deg` is one token,
///   `5 deg` is two.
/// - Strings have no escapes and must close on the line they start on.
/// - Stops at the first error.
pub fn tokenize(source: &str) -> Result<Vec<Token>, SyntaxError> {
    let mut lexer = Lexer { source, pos: 0 };
    let mut tokens = Vec::new();
    loop {
        let token = lexer.next_token()?;
        let finished = token.kind == TokenKind::Eof;
        tokens.push(token);
        if finished {
            return Ok(tokens);
        }
    }
}

/// Reads the source from left to right. `pos` is the byte offset reached so far.
struct Lexer<'a> {
    source: &'a str,
    pos: usize,
}

impl Lexer<'_> {
    fn next_token(&mut self) -> Result<Token, SyntaxError> {
        self.skip_while(|c| matches!(c, ' ' | '\t' | '\r' | '\n'));

        let start = self.pos;
        let Some(first) = self.peek() else {
            return Ok(self.token(TokenKind::Eof, start));
        };
        self.pos += first.len_utf8();

        let kind = match first {
            '=' => TokenKind::Equals,
            '-' => TokenKind::Minus,
            ',' => TokenKind::Comma,
            ':' => TokenKind::Colon,
            '(' => TokenKind::LParen,
            ')' => TokenKind::RParen,
            '{' => TokenKind::LBrace,
            '}' => TokenKind::RBrace,
            '.' if self.peek() == Some('.') => {
                self.pos += 1; // the second dot
                TokenKind::DotDot
            }
            '"' => self.string(start)?,
            c if c.is_ascii_digit() => self.number(start),
            c if c.is_ascii_alphabetic() || c == '_' => self.word(start),
            other => return Err(self.error(SyntaxErrorKind::UnexpectedChar(other), start)),
        };
        Ok(self.token(kind, start))
    }

    /// Reads the rest of a string whose opening quote is at `start`.
    fn string(&mut self, start: usize) -> Result<TokenKind, SyntaxError> {
        let text_start = self.pos;
        self.skip_while(|c| c != '"' && c != '\n');
        let text = self.source[text_start..self.pos].to_string();

        if self.peek() != Some('"') {
            return Err(self.error(SyntaxErrorKind::UnterminatedString, start));
        }
        self.pos += 1; // the closing quote
        Ok(TokenKind::Str(text))
    }

    /// Reads the rest of a number that begins at `start`, and its unit if it has one.
    fn number(&mut self, start: usize) -> TokenKind {
        self.skip_while(|c| c.is_ascii_digit());

        // A dot only belongs to the number if a digit follows it.
        let mut upcoming = self.source[self.pos..].chars();
        if upcoming.next() == Some('.') && upcoming.next().is_some_and(|c| c.is_ascii_digit()) {
            self.pos += 1; // the dot
            self.skip_while(|c| c.is_ascii_digit());
        }
        let value = self.source[start..self.pos]
            .parse()
            .expect("digits with an optional decimal part are a valid number");

        let unit_start = self.pos;
        self.skip_while(|c| c.is_ascii_alphabetic());
        let unit = &self.source[unit_start..self.pos];
        let unit = (!unit.is_empty()).then(|| unit.to_string());

        TokenKind::Number { value, unit }
    }

    /// Reads the rest of a word that begins at `start`: a keyword or a name.
    fn word(&mut self, start: usize) -> TokenKind {
        self.skip_while(|c| c.is_ascii_alphanumeric() || c == '_');
        match &self.source[start..self.pos] {
            "let" => TokenKind::Let,
            "solve" => TokenKind::Solve,
            "at" => TokenKind::At,
            "output" => TokenKind::Output,
            "sweep" => TokenKind::Sweep,
            "in" => TokenKind::In,
            "step" => TokenKind::Step,
            name => TokenKind::Ident(name.to_string()),
        }
    }

    /// The next character, without moving past it.
    fn peek(&self) -> Option<char> {
        self.source[self.pos..].chars().next()
    }

    fn skip_while(&mut self, matches: impl Fn(char) -> bool) {
        while let Some(c) = self.peek().filter(|&c| matches(c)) {
            self.pos += c.len_utf8();
        }
    }

    fn token(&self, kind: TokenKind, start: usize) -> Token {
        let span = Span::new(start, self.pos);
        Token { kind, span }
    }

    fn error(&self, kind: SyntaxErrorKind, start: usize) -> SyntaxError {
        let span = Span::new(start, self.pos);
        SyntaxError { kind, span }
    }
}
