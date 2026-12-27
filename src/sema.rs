//! Semantic analysis: checks that a program makes physical sense and
//! turns it into cases that are ready to solve.

use std::collections::HashMap;
use std::fmt;

use crate::geometry::Naca4;
use crate::ir::{Case, Quantity};
use crate::syntax::Span;
use crate::syntax::ast::{Expr, ExprKind, Field, Ident, Program, StmtKind};

/// Something to tell the user about a place in their file.
#[derive(Debug, Clone, PartialEq)]
pub struct Diagnostic {
    pub message: String,
    pub span: Span,
}

impl fmt::Display for Diagnostic {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for Diagnostic {}

#[derive(Debug, Clone, PartialEq)]
pub struct Analysis {
    pub cases: Vec<Case>,
    /// Things worth knowing that do not stop the run.
    pub warnings: Vec<Diagnostic>,
}

/// Beyond this angle a real wing starts to stall, which the solver cannot see.
const STALL_WARNING_DEG: f64 = 10.0;
const MAX_ALPHA_DEG: f64 = 20.0;

/// Checks a program, stopping at the first error.
pub fn analyze(program: &Program) -> Result<Analysis, Diagnostic> {
    let mut airfoils: HashMap<&str, Naca4> = HashMap::new();
    let mut cases: Vec<(Case, Span)> = Vec::new();
    let mut warnings = Vec::new();

    for statement in &program.statements {
        match &statement.kind {
            StmtKind::Let { name, value } => {
                if airfoils.insert(&name.name, airfoil(value)?).is_some() {
                    return fail(format!("`{}` is already defined", name.name), name.span);
                }
            }
            StmtKind::Solve { target, conditions } => {
                let Some(&airfoil) = airfoils.get(target.name.as_str()) else {
                    return fail(
                        format!(
                            "`{}` is not defined; add a line such as: let {0} = naca(\"0012\")",
                            target.name
                        ),
                        target.span,
                    );
                };
                let (mach, alpha) = flow(conditions, statement.span, &mut warnings)?;
                let name = target.name.clone();
                cases.push((
                    Case {
                        name,
                        airfoil,
                        mach,
                        alpha,
                        outputs: Vec::new(),
                    },
                    statement.span,
                ));
            }
            StmtKind::Output { names } => {
                let Some((case, _)) = cases.last_mut() else {
                    return fail("`output` needs a `solve` line before it", statement.span);
                };
                for name in names {
                    let quantity = quantity(name)?;
                    if !case.outputs.contains(&quantity) {
                        case.outputs.push(quantity);
                    }
                }
            }
        }
    }

    if let Some((_, span)) = cases.iter().find(|(case, _)| case.outputs.is_empty()) {
        return fail(
            "nothing is asked of this `solve`; add a line after it such as: output CL, CP",
            *span,
        );
    }
    let cases = cases.into_iter().map(|(case, _)| case).collect();
    Ok(Analysis { cases, warnings })
}

fn fail<T>(message: impl Into<String>, span: Span) -> Result<T, Diagnostic> {
    Err(Diagnostic {
        message: message.into(),
        span,
    })
}

fn airfoil(value: &Expr) -> Result<Naca4, Diagnostic> {
    let ExprKind::Call { callee, args } = &value.kind else {
        return fail("expected a wing shape, such as naca(\"0012\")", value.span);
    };
    if callee.name != "naca" {
        return fail(
            format!(
                "unknown wing shape `{}`; only `naca` is available",
                callee.name
            ),
            callee.span,
        );
    }
    let [
        Expr {
            kind: ExprKind::Str(code),
            span,
        },
    ] = args.as_slice()
    else {
        return fail(
            "`naca` takes one code in quotes, such as naca(\"0012\")",
            value.span,
        );
    };
    Naca4::from_code(code).or_else(|message| fail(message, *span))
}

/// Returns the Mach number and the angle of attack in radians.
fn flow(
    conditions: &[Field],
    solve: Span,
    warnings: &mut Vec<Diagnostic>,
) -> Result<(f64, f64), Diagnostic> {
    let (mut mach, mut alpha) = (None, None);
    for (i, field) in conditions.iter().enumerate() {
        let name = field.name.name.as_str();
        if conditions[..i]
            .iter()
            .any(|earlier| earlier.name.name == name)
        {
            return fail(format!("`{name}` is given twice"), field.name.span);
        }
        match name {
            "mach" => mach = Some(mach_number(&field.value)?),
            "alpha" => alpha = Some(angle(&field.value, warnings)?),
            "reynolds" => {
                if plain_number(&field.value, name)? <= 0.0 {
                    return fail("`reynolds` must be above 0", field.value.span);
                }
                warnings.push(Diagnostic {
                    message: "`reynolds` has no effect, because this solver ignores friction"
                        .to_string(),
                    span: field.name.span,
                });
            }
            _ => {
                return fail(
                    format!("unknown setting `{name}`; use `mach` and `alpha`"),
                    field.name.span,
                );
            }
        }
    }
    match (mach, alpha) {
        (Some(mach), Some(alpha)) => Ok((mach, alpha)),
        (None, _) => fail(
            "this `solve` needs a `mach` setting, such as mach: 0.1",
            solve,
        ),
        (_, None) => fail(
            "this `solve` needs an `alpha` setting, such as alpha: 5deg",
            solve,
        ),
    }
}

fn plain_number(value: &Expr, name: &str) -> Result<f64, Diagnostic> {
    match &value.kind {
        ExprKind::Number { value, unit: None } => Ok(*value),
        _ => fail(
            format!("`{name}` must be a plain number without a unit"),
            value.span,
        ),
    }
}

fn mach_number(value: &Expr) -> Result<f64, Diagnostic> {
    let mach = plain_number(value, "mach")?;
    if mach < 0.0 {
        return fail("`mach` cannot be negative", value.span);
    }
    if mach >= 1.0 {
        return fail(
            "this solver only works below the speed of sound (mach below 1)",
            value.span,
        );
    }
    Ok(mach)
}

fn angle(value: &Expr, warnings: &mut Vec<Diagnostic>) -> Result<f64, Diagnostic> {
    let radians = match &value.kind {
        ExprKind::Number {
            value,
            unit: Some(unit),
        } if unit == "deg" => value.to_radians(),
        ExprKind::Number {
            value,
            unit: Some(unit),
        } if unit == "rad" => *value,
        _ => {
            return fail(
                "`alpha` must be a number with a unit: 5deg or 0.1rad",
                value.span,
            );
        }
    };
    let degrees = radians.to_degrees().abs();
    if degrees > MAX_ALPHA_DEG {
        return fail(
            format!(
                "`alpha` is beyond {MAX_ALPHA_DEG} degrees, where a real wing has stalled and this solver is meaningless"
            ),
            value.span,
        );
    }
    if degrees > STALL_WARNING_DEG {
        warnings.push(Diagnostic {
            message: "a real wing may stall at this angle; this solver cannot see that, so the lift may be too high".to_string(),
            span: value.span,
        });
    }
    Ok(radians)
}

fn quantity(name: &Ident) -> Result<Quantity, Diagnostic> {
    match name.name.as_str() {
        "CL" => Ok(Quantity::Cl),
        "CP" => Ok(Quantity::Cp),
        "CD" => fail(
            "`CD` (drag) is not available, because this solver ignores friction and would always say about 0",
            name.span,
        ),
        other => fail(
            format!("unknown output `{other}`; use `CL` or `CP`"),
            name.span,
        ),
    }
}
