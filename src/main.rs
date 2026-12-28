use std::path::Path;
use std::process::ExitCode;
use std::time::Instant;

use aeromorph::ir::{Case, Quantity, Run, Sweep, SweptWing};
use aeromorph::plot::{LiftLine, lift_svg, pressure_svg};
use aeromorph::sema::{Analysis, analyze};
use aeromorph::solver::{Method, Solution, SolveError, Solver};
use aeromorph::syntax::{Span, line_col, parse};

/// Printed below results with partly supersonic air.
const TRANSONIC_NOTE: &str =
    "  note: part of this air is supersonic. Friction is left out, so a real shock wave would
  be weaker and further forward, and lift lower. Air breaking away behind the shock, and
  the shaking this can cause (buffet), are not calculated. At some speeds, air without
  friction can also settle in more than one way, and only one of them is shown.";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>()
        .as_slice()
    {
        [] | ["app"] => aeromorph::app::run(true),
        ["app", "--no-window"] => aeromorph::app::run(false),
        ["run", path] => run(path),
        ["parse", path] => print_tree(path),
        ["time", path] => time(path),
        _ => {
            eprintln!("usage: aeromorph                     open the app");
            eprintln!("       aeromorph run <file.aero>     calculate and plot");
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
    let method = solution.method;
    for output in &case.outputs {
        match output {
            Quantity::Cl => println!("  CL = {}", rounded(solution.cl, method.lift_decimals())),
            Quantity::Cd => {
                if let Some(cd) = solution.shock_drag() {
                    let cd = rounded(cd, method.drag_decimals());
                    println!("  CD = {cd} (from shock waves only; friction is not included)");
                }
            }
            Quantity::Cp => {
                let file = save_plot(path, "cp", index, &pressure_svg(case, &solution))?;
                println!("  CP plot saved to {file}");
            }
        }
    }
    if method == Method::Transonic {
        println!("{TRANSONIC_NOTE}");
    }
    Ok(())
}

/// Rounding can leave a tiny negative number, which would print as -0.0000.
fn rounded(value: f64, decimals: usize) -> String {
    let scale = 10f64.powi(decimals as i32);
    format!("{:.decimals$}", (value * scale).round() / scale + 0.0)
}

fn run_sweep(solver: &mut Solver, path: &str, index: usize, sweep: &Sweep) -> Result<(), String> {
    println!("sweep over {} angles", sweep.alphas.len());
    let mut results: Vec<Vec<Result<Solution, SolveError>>> = Vec::new();
    for wing in &sweep.wings {
        println!("  {}: {} at mach {}", wing.name, wing.airfoil, wing.mach);
        results.push(solver.solve_all(&wing.airfoil, wing.mach, &sweep.alphas));
    }

    // The same wing may appear at several speeds, so then the speed is part of its name.
    let title = |wing: &SweptWing| {
        let repeats = sweep.wings.iter().filter(|w| w.name == wing.name).count() > 1;
        if repeats {
            format!("{} M{}", wing.name, wing.mach)
        } else {
            wing.name.clone()
        }
    };

    // One column per wing and quantity, each as wide as its heading needs.
    let mut columns = Vec::new();
    for (wing, solved) in sweep.wings.iter().zip(&results) {
        for (quantity, name) in [(Quantity::Cl, "CL"), (Quantity::Cd, "CD")] {
            if wing.outputs.contains(&quantity) {
                let heading = format!("{} {name}", title(wing));
                let width = heading.len().max(8) + 2;
                columns.push((quantity, heading, width, solved));
            }
        }
    }
    print!("     alpha");
    for (_, heading, width, _) in &columns {
        print!("{heading:>width$}");
    }
    println!();
    for (row, alpha) in sweep.alphas.iter().enumerate() {
        print!("{:>10.2}", alpha.to_degrees());
        for (quantity, _, width, solved) in &columns {
            let value = solved[row]
                .as_ref()
                .ok()
                .and_then(|solution| match quantity {
                    Quantity::Cl => Some(rounded(solution.cl, solution.method.lift_decimals())),
                    Quantity::Cd => solution
                        .shock_drag()
                        .map(|cd| rounded(cd, solution.method.drag_decimals())),
                    Quantity::Cp => None,
                });
            match value {
                Some(value) => print!("{value:>width$}"),
                None => print!("{:>width$}", "-"),
            }
        }
        println!();
    }

    let mut problems: Vec<String> = Vec::new();
    for (wing, solved) in sweep.wings.iter().zip(&results) {
        for error in solved.iter().filter_map(|result| result.as_ref().err()) {
            let problem = format!("no answer for {} where it says -: {error}", title(wing));
            if !problems.contains(&problem) {
                problems.push(problem);
            }
        }
    }
    if results.iter().flatten().all(Result::is_err) {
        return Err(format!("error: {}", problems.join("\nerror: ")));
    }
    for problem in problems {
        println!("  {problem}");
    }
    if columns
        .iter()
        .any(|(quantity, ..)| *quantity == Quantity::Cd)
    {
        println!("  CD is from shock waves only; friction is not included");
    }
    if results
        .iter()
        .flatten()
        .flatten()
        .any(|solution| solution.method == Method::Transonic)
    {
        println!(
            "  Lift with two decimals comes from the solver for partly supersonic air. It was"
        );
        println!(
            "  up to 16% above the simpler method in tests, so a step between them is not real."
        );
        println!("{TRANSONIC_NOTE}");
    }

    let lines: Vec<LiftLine> = sweep
        .wings
        .iter()
        .zip(&results)
        .filter(|(wing, solved)| {
            wing.outputs.contains(&Quantity::Cl) && solved.iter().any(Result::is_ok)
        })
        .map(|(wing, solved)| LiftLine {
            wing,
            lift: solved
                .iter()
                .map(|result| result.as_ref().ok().map(|solution| solution.cl))
                .collect(),
        })
        .collect();
    if !lines.is_empty() {
        let file = save_plot(path, "cl", index, &lift_svg(&sweep.alphas, &lines))?;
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
            Run::Sweep(sweep) => {
                for wing in &sweep.wings {
                    points.extend(sweep.alphas.iter().map(|&a| (wing.airfoil, wing.mach, a)));
                }
            }
        }
    }
    // These take seconds each, and preparing the shape is a small part of that.
    let mut solver = Solver::default();
    let all = points.len();
    points.retain(|(airfoil, mach, alpha)| !solver.is_partly_supersonic(airfoil, *mach, *alpha));
    if points.len() < all {
        println!(
            "leaving out {} calculations with partly supersonic air",
            all - points.len()
        );
    }
    if points.is_empty() {
        return Err("error: that leaves nothing to measure".to_string());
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
