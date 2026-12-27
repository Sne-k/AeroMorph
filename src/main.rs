use std::path::Path;
use std::process::ExitCode;
use std::time::Instant;

use aeromorph::ir::{Case, Quantity, Run, Sweep};
use aeromorph::plot::{lift_svg, pressure_svg};
use aeromorph::sema::{Analysis, analyze};
use aeromorph::solver::{Solution, SolveError, Solver};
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
        ["time", path] => time(path),
        _ => {
            eprintln!("usage: aeromorph run <file.aero>     calculate and plot");
            eprintln!("       aeromorph parse <file.aero>   show how the file is understood");
            eprintln!("       aeromorph time <file.aero>    measure what reusing work saves");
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
    let mut solver = Solver::default();
    for (index, run) in check(path)?.runs.iter().enumerate() {
        match run {
            Run::Single(case) => run_case(&mut solver, path, index, case)?,
            Run::Sweep(sweep) => run_sweep(&mut solver, path, index, sweep)?,
        }
    }
    Ok(())
}

fn run_case(solver: &mut Solver, path: &str, index: usize, case: &Case) -> Result<(), String> {
    let degrees = case.alpha.to_degrees();
    println!(
        "{} ({}) at mach {}, alpha {degrees:.2} deg",
        case.name, case.airfoil, case.mach
    );
    let solution = solver
        .solve(&case.airfoil, case.mach, case.alpha)
        .map_err(|e| format!("error: {e}"))?;
    for output in &case.outputs {
        match output {
            Quantity::Cl => println!("  CL = {:.4}", solution.cl),
            Quantity::Cd => {
                if let Some(cd) = solution.cd {
                    println!("  CD = {cd:.4} (from shock waves only; friction is not included)");
                }
            }
            Quantity::Cp => {
                let file = save_plot(path, "cp", index, &pressure_svg(case, &solution))?;
                println!("  CP plot saved to {file}");
            }
        }
    }
    Ok(())
}

fn run_sweep(solver: &mut Solver, path: &str, index: usize, sweep: &Sweep) -> Result<(), String> {
    println!(
        "{} ({}) at mach {}, {} angles",
        sweep.name,
        sweep.airfoil,
        sweep.mach,
        sweep.alphas.len()
    );
    let results: Vec<Result<Solution, SolveError>> = sweep
        .alphas
        .iter()
        .map(|&alpha| solver.solve(&sweep.airfoil, sweep.mach, alpha))
        .collect();

    let shows = |quantity| sweep.outputs.contains(&quantity);
    print!("     alpha");
    for (quantity, name) in [(Quantity::Cl, "CL"), (Quantity::Cd, "CD")] {
        if shows(quantity) {
            print!("{name:>10}");
        }
    }
    println!();
    let mut problems: Vec<String> = Vec::new();
    for (alpha, result) in sweep.alphas.iter().zip(&results) {
        print!("{:>10.2}", alpha.to_degrees());
        match result {
            Ok(solution) => {
                if shows(Quantity::Cl) {
                    print!("{:>10.4}", solution.cl);
                }
                if let Some(cd) = solution.cd.filter(|_| shows(Quantity::Cd)) {
                    print!("{cd:>10.4}");
                }
            }
            Err(error) => {
                print!("  no answer");
                let problem = error.to_string();
                if !problems.contains(&problem) {
                    problems.push(problem);
                }
            }
        }
        println!();
    }
    if results.iter().all(Result::is_err) {
        return Err(format!("error: {}", problems.join("; ")));
    }
    for problem in problems {
        println!("  No answer means: {problem}");
    }
    if shows(Quantity::Cd) {
        println!("  CD is from shock waves only; friction is not included");
    }
    if shows(Quantity::Cl) {
        let lift: Vec<Option<f64>> = results
            .iter()
            .map(|r| r.as_ref().ok().map(|solution| solution.cl))
            .collect();
        let file = save_plot(path, "cl", index, &lift_svg(sweep, &lift))?;
        println!("  Lift chart saved to {file}");
    }
    Ok(())
}

/// Solves everything in the file twice over: preparing the wing shape afresh for
/// every angle, then preparing each shape only once.
fn time(path: &str) -> Result<(), String> {
    const REPEATS: usize = 7;
    let mut points = Vec::new();
    for run in check(path)?.runs {
        match run {
            Run::Single(case) => points.push((case.airfoil, case.mach, case.alpha)),
            Run::Sweep(s) => points.extend(s.alphas.iter().map(|&a| (s.airfoil, s.mach, a))),
        }
    }
    let afresh = || -> Vec<_> {
        points
            .iter()
            .map(|(airfoil, mach, alpha)| Solver::default().solve(airfoil, *mach, *alpha))
            .collect()
    };
    let reusing = || -> Vec<_> {
        let mut solver = Solver::default();
        points
            .iter()
            .map(|(airfoil, mach, alpha)| solver.solve(airfoil, *mach, *alpha))
            .collect()
    };

    // Taking turns keeps a passing slowdown of the computer from favouring one side.
    let (mut slow, mut fast) = (Vec::new(), Vec::new());
    for _ in 0..REPEATS {
        let start = Instant::now();
        let expected = afresh();
        slow.push(start.elapsed().as_secs_f64() * 1000.0);
        let start = Instant::now();
        let actual = reusing();
        fast.push(start.elapsed().as_secs_f64() * 1000.0);
        if expected != actual {
            return Err("error: reusing work changed the answers, which is a bug".to_string());
        }
    }
    let middle = |mut times: Vec<f64>| {
        times.sort_by(f64::total_cmp);
        times[REPEATS / 2]
    };
    let (slow, fast) = (middle(slow), middle(fast));
    println!("{} calculations, middle of {REPEATS} tries", points.len());
    println!("  preparing the shape every time: {slow:>9.3} ms");
    println!("  preparing each shape once:      {fast:>9.3} ms");
    println!("  {:.1} times as fast, with identical answers", slow / fast);
    if cfg!(debug_assertions) {
        println!("  For realistic times, use: cargo run --release -- time {path}");
    }
    Ok(())
}

/// Reads and checks a file, printing any warnings.
fn check(path: &str) -> Result<Analysis, String> {
    let source = read(path)?;
    let program = parse(&source).map_err(|e| locate(path, &source, e.span, "error", &e))?;
    let analysis = analyze(&program).map_err(|e| locate(path, &source, e.span, "error", &e))?;
    for warning in &analysis.warnings {
        eprintln!(
            "{}",
            locate(path, &source, warning.span, "warning", warning)
        );
    }
    if analysis.runs.is_empty() {
        return Err(format!(
            "error: {path} has no `solve` line, so there is nothing to do"
        ));
    }
    Ok(analysis)
}

/// Saves a picture next to the source file and returns where it is.
fn save_plot(path: &str, kind: &str, index: usize, svg: &str) -> Result<String, String> {
    let suffix = if index == 0 {
        String::new()
    } else {
        format!("-{}", index + 1)
    };
    let stem = Path::new(path)
        .file_stem()
        .unwrap_or_default()
        .to_string_lossy();
    let file = Path::new(path).with_file_name(format!("{stem}-{kind}{suffix}.svg"));
    std::fs::write(&file, svg)
        .map_err(|e| format!("error: cannot write {}: {e}", file.display()))?;
    Ok(file.display().to_string())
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
