//! Semantic analysis: checks that a program makes physical sense and
//! turns it into cases that are ready to solve.

use std::collections::HashMap;
use std::fmt;

use crate::geometry::{Airfoil, Diamond, Naca4};
use crate::ir::{Case, Quantity, Run, Sweep, SweptWing};
use crate::solver::transonic;
use crate::syntax::Span;
use crate::syntax::ast::{Expr, ExprKind, Field, Ident, Program, Stmt, StmtKind};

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
    pub runs: Vec<Run>,
    /// Things worth knowing that do not stop the run.
    pub warnings: Vec<Diagnostic>,
}

/// Beyond this angle a real wing starts to stall, which the solver cannot see.
const STALL_WARNING_DEG: f64 = 10.0;
const MAX_ALPHA_DEG: f64 = 20.0;
const MAX_MACH: f64 = 5.0;
const MAX_SWEEP_ANGLES: usize = 1000;
/// As many as the chart has clearly different colours for.
const MAX_SWEEP_WINGS: usize = 8;

/// Checks a program, stopping at the first error.
pub fn analyze(program: &Program) -> Result<Analysis, Diagnostic> {
    let mut analyzer = Analyzer::default();
    analyzer.block(&program.statements, None)?;
    Ok(Analysis {
        runs: analyzer.runs,
        warnings: analyzer.warnings,
    })
}

/// The variable of the sweep being checked, with the angles it takes.
struct Range<'a> {
    variable: &'a str,
    alphas: Vec<f64>,
    span: Span,
}

/// A `solve` line whose outputs are still being collected.
struct Solve {
    wing: SweptWing,
    alpha: Alpha,
    span: Span,
}

#[derive(Default)]
struct Analyzer<'a> {
    airfoils: HashMap<&'a str, Airfoil>,
    /// The wings of the sweep being checked.
    swept: Vec<SweptWing>,
    runs: Vec<Run>,
    warnings: Vec<Diagnostic>,
}

impl<'a> Analyzer<'a> {
    /// Checks the whole program, or the inside of a sweep if `range` is given.
    fn block(&mut self, statements: &'a [Stmt], range: Option<&Range>) -> Result<(), Diagnostic> {
        // The `solve` that the next `output` belongs to.
        let mut open: Option<Solve> = None;
        for statement in statements {
            match &statement.kind {
                StmtKind::Output { names } => {
                    let Some(solve) = &mut open else {
                        return fail(
                            "`output` needs a `solve` line before it, inside the same sweep if there is one",
                            statement.span,
                        );
                    };
                    add_outputs(solve, names)?;
                }
                StmtKind::Solve { target, conditions } => {
                    let solve = self.solve(target, conditions, statement.span, range)?;
                    self.finish(open.replace(solve))?;
                }
                StmtKind::Let { name, .. } if range.is_some() => {
                    return fail(
                        "define wing shapes before the sweep, not inside it",
                        name.span,
                    );
                }
                StmtKind::Let { name, value } => {
                    if self.airfoils.insert(&name.name, airfoil(value)?).is_some() {
                        return fail(format!("`{}` is already defined", name.name), name.span);
                    }
                }
                StmtKind::Sweep { variable, .. } if range.is_some() => {
                    return fail("a sweep cannot contain another sweep", variable.span);
                }
                StmtKind::Sweep {
                    variable,
                    start,
                    end,
                    step,
                    body,
                } => {
                    self.finish(open.take())?;
                    if self.airfoils.contains_key(variable.name.as_str()) {
                        return fail(
                            format!("`{}` is already defined", variable.name),
                            variable.span,
                        );
                    }
                    let mut solves = body
                        .iter()
                        .filter(|s| matches!(s.kind, StmtKind::Solve { .. }));
                    if let Some(extra) = solves.clone().nth(MAX_SWEEP_WINGS) {
                        return fail(
                            format!(
                                "a sweep can compare at most {MAX_SWEEP_WINGS} wings; put the rest in another sweep"
                            ),
                            extra.span,
                        );
                    }
                    if solves.next().is_none() {
                        return fail("this sweep needs a `solve` line inside it", variable.span);
                    }
                    let range = angle_range(&variable.name, start, end, step)?;
                    self.block(body, Some(&range))?;
                    self.runs.push(Run::Sweep(Sweep {
                        alphas: range.alphas,
                        wings: std::mem::take(&mut self.swept),
                    }));
                }
            }
        }
        self.finish(open)
    }

    fn solve(
        &mut self,
        target: &Ident,
        conditions: &[Field],
        span: Span,
        range: Option<&Range>,
    ) -> Result<Solve, Diagnostic> {
        let Some(&airfoil) = self.airfoils.get(target.name.as_str()) else {
            return fail(
                format!(
                    "`{}` is not defined; add a line such as: let {0} = naca(\"0012\")",
                    target.name
                ),
                target.span,
            );
        };
        let (mach, alpha) = flow(conditions, span, range, &mut self.warnings)?;
        check_shape_suits_speed(&airfoil, mach, target)?;
        if let (Alpha::Fixed(_), Some(range)) = (&alpha, range) {
            return fail(
                format!(
                    "this `solve` does not use `{0}`, so every run would be the same; write alpha: {0}",
                    range.variable
                ),
                span,
            );
        }
        let wing = SweptWing {
            name: target.name.clone(),
            airfoil,
            mach,
            outputs: Vec::new(),
        };
        Ok(Solve { wing, alpha, span })
    }

    /// Accepts a `solve` once all its outputs are known.
    fn finish(&mut self, solve: Option<Solve>) -> Result<(), Diagnostic> {
        let Some(Solve { wing, alpha, span }) = solve else {
            return Ok(());
        };
        if wing.outputs.is_empty() {
            return fail(
                "nothing is asked of this `solve`; add a line after it such as: output CL",
                span,
            );
        }
        match alpha {
            Alpha::Swept => self.swept.push(wing),
            Alpha::Fixed(alpha) => self.runs.push(Run::Single(Case {
                name: wing.name,
                airfoil: wing.airfoil,
                mach: wing.mach,
                alpha,
                outputs: wing.outputs,
            })),
        }
        Ok(())
    }
}

fn add_outputs(solve: &mut Solve, names: &[Ident]) -> Result<(), Diagnostic> {
    let outputs = &mut solve.wing.outputs;
    for name in names {
        let quantity = quantity(name, solve.wing.mach)?;
        if quantity == Quantity::Cp && matches!(solve.alpha, Alpha::Swept) {
            return fail(
                "`CP` would draw a separate plot for every angle; ask for it in a `solve` outside the sweep",
                name.span,
            );
        }
        if !outputs.contains(&quantity) {
            outputs.push(quantity);
        }
    }
    Ok(())
}

/// Works out every angle in a sweep. The end is included if a step lands on it.
fn angle_range<'a>(
    variable: &'a str,
    start: &Expr,
    end: &Expr,
    step: &Expr,
) -> Result<Range<'a>, Diagnostic> {
    let low = angle(start, "the start of a sweep")?;
    let high = angle(end, "the end of a sweep")?;
    let size = angle(step, "the step of a sweep")?;
    if size <= 0.0 {
        return fail("the step of a sweep must be above 0", step.span);
    }
    if high <= low {
        return fail("the end of a sweep must be above its start", end.span);
    }
    // The small extra keeps rounding from losing the last angle.
    let steps = ((high - low) / size + 1e-9).floor();
    if steps < 1.0 {
        return fail("this step is larger than the whole sweep", step.span);
    }
    if steps >= MAX_SWEEP_ANGLES as f64 {
        return fail(
            format!("this sweep has more than {MAX_SWEEP_ANGLES} angles; use a larger step"),
            step.span,
        );
    }
    let alphas = (0..=steps as usize)
        .map(|i| low + i as f64 * size)
        .map(|alpha| if alpha.abs() < 1e-12 { 0.0 } else { alpha })
        .collect();
    Ok(Range {
        variable,
        alphas,
        span: Span::new(start.span.start, end.span.end),
    })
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

/// The angle of attack of a `solve`.
enum Alpha {
    /// In radians.
    Fixed(f64),
    /// Every angle of the sweep it is in.
    Swept,
}

/// Returns the Mach number and the angle of attack.
fn flow(
    conditions: &[Field],
    solve: Span,
    range: Option<&Range>,
    warnings: &mut Vec<Diagnostic>,
) -> Result<(f64, Alpha), Diagnostic> {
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
            "alpha" => {
                alpha = Some(match (&field.value.kind, range) {
                    (ExprKind::Name(name), Some(range)) if name == range.variable => {
                        (Alpha::Swept, range.span)
                    }
                    (ExprKind::Name(name), _) => {
                        return fail(format!("`{name}` is not an angle"), field.value.span);
                    }
                    _ => {
                        let alpha = angle(&field.value, "`alpha`")?;
                        (Alpha::Fixed(alpha), field.value.span)
                    }
                });
            }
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
                let steepest = match &alpha {
                    Alpha::Fixed(alpha) => alpha.abs(),
                    Alpha::Swept => range
                        .into_iter()
                        .flat_map(|range| &range.alphas)
                        .fold(0.0, |most: f64, alpha| most.max(alpha.abs())),
                };
                check_stall(steepest, span, warnings)?;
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

fn angle(value: &Expr, what: &str) -> Result<f64, Diagnostic> {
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
            format!("{what} must be a number with a unit, such as 5deg or 0.1rad"),
            value.span,
        ),
    }
}

fn check_stall(radians: f64, span: Span, warnings: &mut Vec<Diagnostic>) -> Result<(), Diagnostic> {
    // Rounded so that adding up the steps of a sweep cannot overshoot a limit.
    let degrees = (radians.to_degrees().abs() * 1e6).round() / 1e6;
    if degrees > MAX_ALPHA_DEG {
        return fail(
            format!(
                "`alpha` is beyond {MAX_ALPHA_DEG} degrees, where a real wing has stalled and this solver is meaningless"
            ),
            span,
        );
    }
    if degrees > STALL_WARNING_DEG {
        let warning = Diagnostic {
            message: "a real wing may stall at this angle; this solver cannot see that, so the lift may be too high".to_string(),
            span,
        };
        // Several `solve` lines in one sweep share the same range.
        if !warnings.contains(&warning) {
            warnings.push(warning);
        }
    }
    Ok(())
}

fn quantity(name: &Ident, mach: f64) -> Result<Quantity, Diagnostic> {
    match name.name.as_str() {
        "CL" => Ok(Quantity::Cl),
        "CP" => Ok(Quantity::Cp),
        "CD" if mach >= *transonic::MACH.start() => Ok(Quantity::Cd),
        "CD" => fail(
            format!(
                "`CD` (drag) is not available below mach {}, because only drag from shock waves is calculated and air this slow has none",
                transonic::MACH.start()
            ),
            name.span,
        ),
        other => fail(
            format!("unknown output `{other}`; use `CL`, `CD` or `CP`"),
            name.span,
        ),
    }
}
