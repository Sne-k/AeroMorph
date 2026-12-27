//! Semantic analysis: checks that a program makes physical sense and
//! turns it into cases that are ready to solve.

use std::collections::HashMap;
use std::fmt;

use crate::geometry::{Airfoil, Diamond, Naca4};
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
const MAX_MACH: f64 = 5.0;

/// Checks a program, stopping at the first error.
pub fn analyze(program: &Program) -> Result<Analysis, Diagnostic> {
    let mut airfoils: HashMap<&str, Airfoil> = HashMap::new();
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
                check_shape_suits_speed(&airfoil, mach, target)?;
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
                    let quantity = quantity(name, case.mach)?;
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

fn airfoil(value: &Expr) -> Result<Airfoil, Diagnostic> {
    let ExprKind::Call { callee, args } = &value.kind else {
        return fail(
            "expected a wing shape, such as naca(\"0012\") or diamond(0.1)",
            value.span,
        );
    };
    match (callee.name.as_str(), args.as_slice()) {
        (
            "naca",
            [
                Expr {
                    kind: ExprKind::Str(code),
                    span,
                },
            ],
        ) => Naca4::from_code(code)
            .map(Airfoil::Naca)
            .or_else(|message| fail(message, *span)),
        ("naca", _) => fail(
            "`naca` takes one code in quotes, such as naca(\"0012\")",
            value.span,
        ),
        (
            "diamond",
            [
                Expr {
                    kind: ExprKind::Number { value, unit: None },
                    span,
                },
            ],
        ) => Diamond::new(*value)
            .map(Airfoil::Diamond)
            .or_else(|message| fail(message, *span)),
        ("diamond", _) => fail(
            "`diamond` takes its thickness as one plain number, such as diamond(0.1) for 10%",
            value.span,
        ),
        (other, _) => fail(
            format!("unknown wing shape `{other}`; use `naca` or `diamond`"),
            callee.span,
        ),
    }
}

/// Checks that some solver can handle this shape at this speed.
fn check_shape_suits_speed(airfoil: &Airfoil, mach: f64, target: &Ident) -> Result<(), Diagnostic> {
    match airfoil {
        Airfoil::Naca(_) if mach > 1.0 => fail(
            format!(
                "{airfoil} has a round nose, so at mach {mach} its shock wave stands off in front of the wing; the supersonic solver needs the shock attached to a sharp nose, such as diamond(0.1)"
            ),
            target.span,
        ),
        Airfoil::Diamond(_) if mach < 1.0 => fail(
            format!(
                "the subsonic solver cannot handle a {airfoil}, because slow air breaks away at its sharp corners; use a `naca` shape, or a mach above 1"
            ),
            target.span,
        ),
        _ => Ok(()),
    }
}

/// Returns the Mach number and the angle of attack in radians.
fn flow(
    conditions: &[Field],
    solve: Span,
    warnings: &mut Vec<Diagnostic>,
) -> Result<(f64, f64), Diagnostic> {
    let (mut mach, mut alpha) = (None, None);
    let mut reynolds = None;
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
            "alpha" => alpha = Some((angle(&field.value)?, field.value.span)),
            "reynolds" => {
                if plain_number(&field.value, name)? <= 0.0 {
                    return fail("`reynolds` must be above 0", field.value.span);
                }
                reynolds = Some(field.name.span);
            }
            _ => {
                return fail(
                    format!("unknown setting `{name}`; use `mach` and `alpha`"),
                    field.name.span,
                );
            }
        }
    }
    let (mach, alpha) = match (mach, alpha) {
        (Some(mach), Some((alpha, span))) => {
            // Supersonic wings do not stall this way. Their limit is the shock
            // coming off the nose, which the solver itself detects.
            if mach < 1.0 {
                check_stall(alpha, span, warnings)?;
            }
            (mach, alpha)
        }
        (None, _) => {
            return fail(
                "this `solve` needs a `mach` setting, such as mach: 0.1",
                solve,
            );
        }
        (_, None) => {
            return fail(
                "this `solve` needs an `alpha` setting, such as alpha: 5deg",
                solve,
            );
        }
    };
    if let Some(span) = reynolds {
        warnings.push(Diagnostic {
            message: "`reynolds` has no effect, because the solvers ignore friction".to_string(),
            span,
        });
    }
    Ok((mach, alpha))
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
    if mach > MAX_MACH {
        return fail(
            format!(
                "above mach {MAX_MACH} air gets hot enough to behave differently, which is not supported"
            ),
            value.span,
        );
    }
    if mach == 1.0 {
        return fail(
            "no solver works at exactly the speed of sound; use a mach below or above 1",
            value.span,
        );
    }
    Ok(mach)
}

fn angle(value: &Expr) -> Result<f64, Diagnostic> {
    match &value.kind {
        ExprKind::Number {
            value,
            unit: Some(unit),
        } if unit == "deg" => Ok(value.to_radians()),
        ExprKind::Number {
            value,
            unit: Some(unit),
        } if unit == "rad" => Ok(*value),
        _ => fail(
            "`alpha` must be a number with a unit: 5deg or 0.1rad",
            value.span,
        ),
    }
}

fn check_stall(radians: f64, span: Span, warnings: &mut Vec<Diagnostic>) -> Result<(), Diagnostic> {
    let degrees = radians.to_degrees().abs();
    if degrees > MAX_ALPHA_DEG {
        return fail(
            format!(
                "`alpha` is beyond {MAX_ALPHA_DEG} degrees, where a real wing has stalled and this solver is meaningless"
            ),
            span,
        );
    }
    if degrees > STALL_WARNING_DEG {
        warnings.push(Diagnostic {
            message: "a real wing may stall at this angle; this solver cannot see that, so the lift may be too high".to_string(),
            span,
        });
    }
    Ok(())
}

fn quantity(name: &Ident, mach: f64) -> Result<Quantity, Diagnostic> {
    match name.name.as_str() {
        "CL" => Ok(Quantity::Cl),
        "CP" => Ok(Quantity::Cp),
        "CD" if mach > 1.0 => Ok(Quantity::Cd),
        "CD" => fail(
            "`CD` (drag) is not available below mach 1, because the subsonic solver ignores friction and would always say about 0",
            name.span,
        ),
        other => fail(
            format!("unknown output `{other}`; use `CL`, `CD` or `CP`"),
            name.span,
        ),
    }
}
