//! Draws the pressure around a wing as an SVG picture.

use std::fmt::Write;

use crate::geometry::Point;
use crate::ir::Case;
use crate::solver::{PressurePoint, Solution};

const WIDTH: f64 = 760.0;
const LEFT: f64 = 76.0;
const RIGHT: f64 = 730.0;
const TOP: f64 = 116.0;
const BOTTOM: f64 = 440.0;

const UPPER: &str = "#257de0";
const LOWER: &str = "#f47230";
const INK: &str = "#191919";
const MUTED: &str = "#666666";
const GRID: &str = "#e6e6e6";

/// Low pressure is drawn at the top, as is usual for wings, so the
/// upper surface of a lifting wing appears above the lower one.
pub fn pressure_svg(case: &Case, solution: &Solution) -> String {
    let (lower, upper) = solution.pressure.split_at(solution.pressure.len() / 2);
    let outline = case.airfoil.outline();

    let values = || solution.pressure.iter().map(|p| p.cp);
    let step = tick_step(values().fold(f64::MIN, f64::max) - values().fold(f64::MAX, f64::min));
    let first = (values().fold(f64::MAX, f64::min) / step).floor() as i32;
    let last = (values().fold(f64::MIN, f64::max) / step).ceil() as i32;
    let (low, high) = (f64::from(first) * step, f64::from(last) * step);
    let px = |x: f64| LEFT + x * (RIGHT - LEFT);
    let py = |cp: f64| TOP + (cp - low) / (high - low) * (BOTTOM - TOP);

    // The wing is drawn to scale under the chart, sharing its horizontal axis.
    let highest = outline.iter().map(|p| p.y).fold(f64::MIN, f64::max);
    let lowest = outline.iter().map(|p| p.y).fold(f64::MAX, f64::min);
    let wing_y = BOTTOM + 72.0 + highest * (RIGHT - LEFT);
    let height = wing_y - lowest * (RIGHT - LEFT) + 24.0;

    let drag = solution
        .cd
        .map_or(String::new(), |cd| format!(", shock drag {cd:.3}"));

    let mut svg = String::new();
    let mut add = |line: String| {
        svg.push_str(&line);
        svg.push('\n');
    };
    add(format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {height:.0}" width="{WIDTH}" height="{height:.0}" font-family="system-ui, Segoe UI, sans-serif" font-size="13">"#
    ));
    add(r##"<rect width="100%" height="100%" fill="#ffffff"/>"##.to_string());
    add(format!(
        r#"<text x="{LEFT}" y="32" font-size="18" font-weight="600" fill="{INK}">Pressure around {}</text>"#,
        case.airfoil
    ));
    add(format!(
        r#"<text x="{LEFT}" y="54" fill="{MUTED}">Mach {}, angle of attack {}°, lift coefficient {:.3}{drag}. Higher on the chart means lower pressure.</text>"#,
        case.mach,
        tidy(case.alpha.to_degrees()),
        solution.cl
    ));
    for (x, color, label) in [
        (LEFT, UPPER, "Upper surface"),
        (LEFT + 130.0, LOWER, "Lower surface"),
    ] {
        add(format!(
            r#"<line x1="{x}" x2="{}" y1="80" y2="80" stroke="{color}" stroke-width="2"/><text x="{}" y="84.5" fill="{INK}">{label}</text>"#,
            x + 18.0,
            x + 25.0
        ));
    }

    for tick in first..=last {
        let y = py(f64::from(tick) * step);
        let color = if tick == 0 { "#a8a8a8" } else { GRID };
        add(format!(
            r#"<line x1="{LEFT}" x2="{RIGHT}" y1="{y:.1}" y2="{y:.1}" stroke="{color}"/><text x="{}" y="{:.1}" text-anchor="end" fill="{MUTED}">{}</text>"#,
            LEFT - 10.0,
            y + 4.5,
            tidy(f64::from(tick) * step)
        ));
    }
    for fifth in 0..=5 {
        add(format!(
            r#"<text x="{:.1}" y="{}" text-anchor="middle" fill="{MUTED}">{}%</text>"#,
            px(f64::from(fifth) / 5.0),
            BOTTOM + 20.0,
            fifth * 20
        ));
    }
    let middle = (TOP + BOTTOM) / 2.0;
    add(format!(
        r#"<text transform="translate(22 {middle}) rotate(-90)" text-anchor="middle" fill="{MUTED}">Pressure coefficient (CP)</text>"#
    ));
    add(format!(
        r#"<text x="{}" y="{}" text-anchor="middle" fill="{MUTED}">Distance from the front of the wing</text>"#,
        (LEFT + RIGHT) / 2.0,
        BOTTOM + 42.0
    ));

    let curve = |points: &[PressurePoint]| path(points.iter().map(|p| (px(p.x), py(p.cp))));
    let shape = |points: &[Point]| {
        path(
            points
                .iter()
                .map(|p| (px(p.x), wing_y - p.y * (RIGHT - LEFT))),
        )
    };
    let nose = outline.len() / 2;
    for (d, color) in [
        (curve(lower), LOWER),
        (curve(upper), UPPER),
        (shape(&outline[..=nose]), LOWER),
        (shape(&outline[nose..]), UPPER),
    ] {
        add(format!(
            r#"<path d="{d}" fill="none" stroke="{color}" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>"#
        ));
    }

    // Name each curve directly: one label above the pair, one below it.
    // The white edge keeps grid lines from running through the words.
    let (upper_cp, lower_cp) = (cp_near(upper, 0.3), cp_near(lower, 0.3));
    let above = upper_cp <= lower_cp;
    for (cp, label, is_above) in [(upper_cp, "Upper", above), (lower_cp, "Lower", !above)] {
        let y = py(cp) + if is_above { -12.0 } else { 22.0 };
        add(format!(
            r#"<text x="{:.1}" y="{y:.1}" fill="{INK}" stroke="white" stroke-width="5" stroke-linejoin="round" paint-order="stroke">{label}</text>"#,
            px(0.3)
        ));
    }
    add("</svg>".to_string());
    svg
}

fn path(points: impl Iterator<Item = (f64, f64)>) -> String {
    let mut d = String::new();
    for (i, (x, y)) in points.enumerate() {
        let command = if i == 0 { 'M' } else { 'L' };
        write!(d, "{command}{x:.2} {y:.2}").expect("writing to a String cannot fail");
    }
    d
}

fn cp_near(points: &[PressurePoint], x: f64) -> f64 {
    points
        .iter()
        .min_by(|a, b| (a.x - x).abs().total_cmp(&(b.x - x).abs()))
        .map_or(0.0, |p| p.cp)
}

/// A round step that splits `range` into at most eight parts.
fn tick_step(range: f64) -> f64 {
    let mut scale = 0.1;
    loop {
        for step in [scale, 2.0 * scale, 5.0 * scale] {
            if range / step <= 8.0 {
                return step;
            }
        }
        scale *= 10.0;
    }
}

/// Rounds away floating-point noise: `5` rather than `5.000000001`.
fn tidy(value: f64) -> f64 {
    let rounded = (value * 1000.0).round() / 1000.0;
    if rounded == 0.0 { 0.0 } else { rounded }
}
