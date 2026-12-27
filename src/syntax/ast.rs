use super::span::Span;

#[derive(Debug, Clone, PartialEq)]
pub struct Program {
    pub statements: Vec<Stmt>,
}

/// Its span runs from the start of its first token to the end of its last.
#[derive(Debug, Clone, PartialEq)]
pub struct Stmt {
    pub kind: StmtKind,
    pub span: Span,
}

#[derive(Debug, Clone, PartialEq)]
pub enum StmtKind {
    /// `let foil = naca("0012")`
    Let { name: Ident, value: Expr },
    /// `solve foil at { mach: 0.1, alpha: 5deg }`
    Solve {
        target: Ident,
        conditions: Vec<Field>,
    },
    /// `output CL, CP`
    Output { names: Vec<Ident> },
    /// `sweep a in -4deg..10deg step 1deg { ... }`
    Sweep {
        variable: Ident,
        start: Expr,
        end: Expr,
        step: Expr,
        body: Vec<Stmt>,
    },
}

/// One `name: value` entry between the braces of a `solve`.
#[derive(Debug, Clone, PartialEq)]
pub struct Field {
    pub name: Ident,
    pub value: Expr,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Ident {
    pub name: String,
    pub span: Span,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Expr {
    pub kind: ExprKind,
    pub span: Span,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ExprKind {
    /// `0.1`, `5deg` or `-3`. A leading minus is folded into `value`,
    /// and the span includes it.
    Number { value: f64, unit: Option<String> },
    /// `"0012"`
    Str(String),
    /// The name of something defined earlier, such as a sweep variable.
    Name(String),
    /// `naca("0012")`
    Call { callee: Ident, args: Vec<Expr> },
}
