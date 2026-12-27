use super::ast::{Expr, ExprKind, Field, Ident, Program, Stmt, StmtKind};
use super::error::{SyntaxError, SyntaxErrorKind};
use super::lexer::tokenize;
use super::span::Span;
use super::token::{Token, TokenKind};

/// Parses a whole AeroLang program, stopping at the first error.
///
/// ```text
/// program   = statement* EOF
/// statement = let | solve | output | sweep
/// let       = "let" NAME "=" expr
/// solve     = "solve" NAME "at" "{" (field ("," field)*)? "}"
/// output    = "output" NAME ("," NAME)*
/// sweep     = "sweep" NAME "in" expr ".." expr "step" expr "{" statement* "}"
/// field     = NAME ":" expr
/// expr      = "-"? NUMBER | STRING | NAME | NAME "(" (expr ("," expr)*)? ")"
/// ```
///
/// Only the grammar is checked here. Unknown names, odd units and
/// impossible values such as `mach: -3` all parse.
pub fn parse(source: &str) -> Result<Program, SyntaxError> {
    let mut parser = Parser {
        tokens: tokenize(source)?,
        pos: 0,
    };
    let mut statements = Vec::new();
    while parser.peek().kind != TokenKind::Eof {
        statements.push(parser.statement()?);
    }
    Ok(Program { statements })
}

/// Walks through the tokens. `pos` is the index of the next one to read.
struct Parser {
    tokens: Vec<Token>,
    pos: usize,
}

impl Parser {
    // One method per grammar rule.

    fn statement(&mut self) -> Result<Stmt, SyntaxError> {
        let start = self.peek().span.start;
        let kind = match self.peek().kind {
            TokenKind::Let => self.let_statement()?,
            TokenKind::Solve => self.solve_statement()?,
            TokenKind::Output => self.output_statement()?,
            TokenKind::Sweep => self.sweep_statement()?,
            _ => return Err(self.unexpected("`let`, `solve`, `output` or `sweep`")),
        };
        let span = self.span_from(start);
        Ok(Stmt { kind, span })
    }

    fn let_statement(&mut self) -> Result<StmtKind, SyntaxError> {
        self.expect(TokenKind::Let, "`let`")?;
        let name = self.name()?;
        self.expect(TokenKind::Equals, "`=`")?;
        let value = self.expr()?;
        Ok(StmtKind::Let { name, value })
    }

    fn solve_statement(&mut self) -> Result<StmtKind, SyntaxError> {
        self.expect(TokenKind::Solve, "`solve`")?;
        let target = self.name()?;
        self.expect(TokenKind::At, "`at`")?;
        self.expect(TokenKind::LBrace, "`{`")?;
        let mut conditions = Vec::new();
        if self.peek().kind != TokenKind::RBrace {
            conditions = self.comma_separated(Self::field)?;
        }
        self.expect(TokenKind::RBrace, "`,` or `}`")?;
        Ok(StmtKind::Solve { target, conditions })
    }

    fn output_statement(&mut self) -> Result<StmtKind, SyntaxError> {
        self.expect(TokenKind::Output, "`output`")?;
        let names = self.comma_separated(Self::name)?;
        Ok(StmtKind::Output { names })
    }

    fn sweep_statement(&mut self) -> Result<StmtKind, SyntaxError> {
        self.expect(TokenKind::Sweep, "`sweep`")?;
        let variable = self.name()?;
        self.expect(TokenKind::In, "`in`")?;
        let start = self.expr()?;
        self.expect(TokenKind::DotDot, "`..`")?;
        let end = self.expr()?;
        self.expect(TokenKind::Step, "`step`")?;
        let step = self.expr()?;
        self.expect(TokenKind::LBrace, "`{`")?;
        let mut body = Vec::new();
        while !matches!(self.peek().kind, TokenKind::RBrace | TokenKind::Eof) {
            body.push(self.statement()?);
        }
        self.expect(TokenKind::RBrace, "`}`")?;
        Ok(StmtKind::Sweep {
            variable,
            start,
            end,
            step,
            body,
        })
    }

    fn field(&mut self) -> Result<Field, SyntaxError> {
        let name = self.name()?;
        self.expect(TokenKind::Colon, "`:`")?;
        let value = self.expr()?;
        Ok(Field { name, value })
    }

    fn expr(&mut self) -> Result<Expr, SyntaxError> {
        let start = self.peek().span.start;
        let kind = match self.peek().kind.clone() {
            TokenKind::Minus => {
                self.advance();
                let TokenKind::Number { value, unit } = self.peek().kind.clone() else {
                    return Err(self.unexpected("a number"));
                };
                self.advance();
                ExprKind::Number {
                    value: -value,
                    unit,
                }
            }
            TokenKind::Number { value, unit } => {
                self.advance();
                ExprKind::Number { value, unit }
            }
            TokenKind::Str(text) => {
                self.advance();
                ExprKind::Str(text)
            }
            TokenKind::Ident(_) => self.name_or_call()?,
            _ => return Err(self.unexpected("a value")),
        };
        let span = self.span_from(start);
        Ok(Expr { kind, span })
    }

    fn name_or_call(&mut self) -> Result<ExprKind, SyntaxError> {
        let callee = self.name()?;
        if self.peek().kind != TokenKind::LParen {
            return Ok(ExprKind::Name(callee.name));
        }
        self.expect(TokenKind::LParen, "`(`")?;
        let mut args = Vec::new();
        if self.peek().kind != TokenKind::RParen {
            args = self.comma_separated(Self::expr)?;
        }
        self.expect(TokenKind::RParen, "`,` or `)`")?;
        Ok(ExprKind::Call { callee, args })
    }

    fn name(&mut self) -> Result<Ident, SyntaxError> {
        let Token { kind, span } = self.peek().clone();
        let TokenKind::Ident(name) = kind else {
            return Err(self.unexpected("a name"));
        };
        self.advance();
        Ok(Ident { name, span })
    }

    // Helpers.

    /// Parses one or more items with commas between them.
    fn comma_separated<T>(
        &mut self,
        item: fn(&mut Self) -> Result<T, SyntaxError>,
    ) -> Result<Vec<T>, SyntaxError> {
        let mut items = vec![item(self)?];
        while self.peek().kind == TokenKind::Comma {
            self.advance();
            items.push(item(self)?);
        }
        Ok(items)
    }

    /// The next token, without moving past it.
    fn peek(&self) -> &Token {
        &self.tokens[self.pos]
    }

    /// Moves to the next token, but never past the final `Eof`.
    fn advance(&mut self) {
        if self.peek().kind != TokenKind::Eof {
            self.pos += 1;
        }
    }

    /// Moves past the next token if it is `kind`, and fails otherwise.
    fn expect(&mut self, kind: TokenKind, description: &str) -> Result<(), SyntaxError> {
        if self.peek().kind != kind {
            return Err(self.unexpected(description));
        }
        self.advance();
        Ok(())
    }

    fn unexpected(&self, expected: &str) -> SyntaxError {
        let token = self.peek();
        SyntaxError {
            kind: SyntaxErrorKind::UnexpectedToken {
                expected: expected.to_string(),
                found: token.kind.clone(),
            },
            span: token.span,
        }
    }

    /// From `start` to the end of the last token read.
    fn span_from(&self, start: usize) -> Span {
        Span::new(start, self.tokens[self.pos - 1].span.end)
    }
}
