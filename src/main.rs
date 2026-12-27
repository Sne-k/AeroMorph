use std::path::Path;
use std::process::ExitCode;

use aeromorph::ir::{Case, Quantity};
use aeromorph::plot::pressure_svg;
use aeromorph::sema::analyze;
use aeromorph::solver::solve;
use aeromorph::syntax::{Span, line_col, parse};

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>()
        .as_slice()
    {
        ["run", path] => run(path),
        ["parse", path] => print_tree(path),
        _ => {
            eprintln!("usage: aeromorph run <file.aero>     calculate and plot");
            eprintln!("       aeromorph parse <file.aero>   show how the file is understood");
            return ExitCode::from(2);
        }
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}

fn print_tree(path: &str) -> Result<(), String> {
    let source = read(path)?;
    let program = parse(&source).map_err(|e| locate(path, &source, e.span, "error", &e))?;
    println!("{program:#?}");
    Ok(())
}

fn run(path: &str) -> Result<(), String> {
    let source = read(path)?;
    let program = parse(&source).map_err(|e| locate(path, &source, e.span, "error", &e))?;
    let analysis = analyze(&program).map_err(|e| locate(path, &source, e.span, "error", &e))?;
    for warning in &analysis.warnings {
        eprintln!(
            "{}",
            locate(path, &source, warning.span, "warning", warning)
        );
    }
    for (index, case) in analysis.cases.iter().enumerate() {
        run_case(path, index, case)?;
    }
    Ok(())
}

fn run_case(path: &str, index: usize, case: &Case) -> Result<(), String> {
    let degrees = case.alpha.to_degrees();
    println!(
        "{} ({}) at mach {}, alpha {degrees:.2} deg",
        case.name, case.airfoil, case.mach
    );
    let solution = solve(case).map_err(|e| format!("error: {e}"))?;
    for output in &case.outputs {
        match output {
            Quantity::Cl => println!("  CL = {:.4}", solution.cl),
            Quantity::Cd => {
                if let Some(cd) = solution.cd {
                    println!("  CD = {cd:.4} (from shock waves only; friction is not included)");
                }
            }
            Quantity::Cp => {
                let suffix = if index == 0 {
                    String::new()
                } else {
                    format!("-{}", index + 1)
                };
                let stem = Path::new(path)
                    .file_stem()
                    .unwrap_or_default()
                    .to_string_lossy();
                let file = Path::new(path).with_file_name(format!("{stem}-cp{suffix}.svg"));
                std::fs::write(&file, pressure_svg(case, &solution))
                    .map_err(|e| format!("error: cannot write {}: {e}", file.display()))?;
                println!("  CP plot saved to {}", file.display());
            }
        }
    }
    Ok(())
}

fn read(path: &str) -> Result<String, String> {
    std::fs::read_to_string(path).map_err(|e| format!("error: cannot read {path}: {e}"))
}

fn locate(
    path: &str,
    source: &str,
    span: Span,
    level: &str,
    message: &dyn std::fmt::Display,
) -> String {
    let (line, column) = line_col(source, span.start);
    format!("{path}:{line}:{column}: {level}: {message}")
}
