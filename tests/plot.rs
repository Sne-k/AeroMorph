//! Checks what the lift chart contains. How it looks still needs a person.

use aeromorph::geometry::{Airfoil, Naca4};
use aeromorph::ir::SweptWing;
use aeromorph::plot::{LiftLine, lift_svg};

fn wing(name: &str, mach: f64) -> SweptWing {
    SweptWing {
        name: name.to_string(),
        airfoil: Airfoil::Naca(Naca4::from_code("0012").expect("valid code")),
        mach,
        outputs: Vec::new(),
    }
}

fn chart(wings: &[(SweptWing, [Option<f64>; 3])]) -> String {
    let lines: Vec<LiftLine> = wings
        .iter()
        .map(|(wing, lift)| LiftLine {
            wing,
            lift: lift.to_vec(),
        })
        .collect();
    lift_svg(&[0.0, 0.1, 0.2], &lines)
}

const RISING: [Option<f64>; 3] = [Some(0.0), Some(0.5), Some(1.0)];

#[test]
fn one_wing_needs_no_legend() {
    let svg = chart(&[(wing("foil", 0.1), RISING)]);
    assert!(svg.contains("Lift of NACA 0012 at different angles"));
    assert_eq!(svg.matches("<path").count(), 1);
    assert!(!svg.contains("foil"));
}

#[test]
fn compared_wings_share_a_chart_in_different_colours() {
    let svg = chart(&[(wing("first", 0.1), RISING), (wing("second", 0.1), RISING)]);
    assert!(svg.contains("Lift of 2 wings compared"));
    assert_eq!(svg.matches("<path").count(), 2);
    assert!(svg.contains("first (NACA 0012)") && svg.contains("second (NACA 0012)"));
    assert!(svg.contains("#257de0") && svg.contains("#f47230"));
}

#[test]
fn speeds_are_named_only_when_they_differ() {
    let same = chart(&[(wing("a", 0.1), RISING), (wing("b", 0.1), RISING)]);
    assert!(same.contains("Mach 0.1.") && !same.contains("a M0.1"));
    let mixed = chart(&[(wing("a", 0.1), RISING), (wing("a", 0.3), RISING)]);
    assert!(mixed.contains("a M0.1") && mixed.contains("a M0.3"));
    assert!(!mixed.contains("Mach 0.1."));
}

#[test]
fn missing_answers_leave_a_gap() {
    let svg = chart(&[(wing("foil", 0.1), [Some(0.0), None, Some(1.0)])]);
    assert_eq!(svg.matches("<path").count(), 2);
    assert_eq!(svg.matches("<circle").count(), 2);
}
