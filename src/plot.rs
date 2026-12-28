//! Draws results as SVG pictures.

use std::fmt::Write;

use crate::geometry::Point;
use crate::ir::{Case, SweptWing};
use crate::solver::{PressurePoint, Solution};

const WIDTH: f64 = 760.0;
const LEFT: f64 = 76.0;
const RIGHT: f64 = 730.0;
const TOP: f64 = 116.0;
const BOTTOM: f64 = 440.0;

const UPPER: &str = "#257de0";
const LOWER: &str = "#f47230";
/// Colours for compared wings. The order keeps neighbours easy to tell apart,
/// also for colour-blind readers.
const WINGS: [&str; 8] = [
    "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647",
];
const INK: &str = "#191919";
const MUTED: &str = "#666666";
const GRID: &str = "#e6e6e6";
const ZERO: &str = "#a8a8a8";

/// Low pressure is drawn at the top, as is usual for wings, so the
/// upper surface of a lifting wing appears above the lower one.
pub fn pressure_svg(case: &Case, solution: &Solution) -> String {
    let (lower, upper) = solution.pressure.split_at(solution.pressure.len() / 2);
    let outline = case.airfoil.outline();

    let axis = Axis::fit(solution.pressure.iter().map(|p| p.cp));
    let px = |x: f64| LEFT + x * (RIGHT - LEFT);
    let py = |cp: f64| TOP + axis.fraction(cp) * (BOTTOM - TOP);

    // The wing is drawn to scale under the chart, sharing its horizontal axis.
    let highest = outline.iter().map(|p| p.y).fold(f64::MIN, f64::max);
    let lowest = outline.iter().map(|p| p.y).fold(f64::MAX, f64::min);
    let wing_y = BOTTOM + 72.0 + highest * (RIGHT - LEFT);
    let height = wing_y - lowest * (RIGHT - LEFT) + 24.0;

    let drag = solution
        .cd
        .map_or(String::new(), |cd| format!(", shock drag {cd:.3}"));

    let mut svg = header(
        height,
        &format!("Pressure around {}", case.airfoil),
        &format!(
            "Mach {}, angle of attack {}°, lift coefficient {:.*}{drag}. Higher on the chart means lower pressure.",
            case.mach,
            tidy(case.alpha.to_degrees()),
            solution.method.lift_decimals().min(3),
            solution.cl
        ),
    );
    svg.push_str(&rows(&axis, RIGHT, py));
    svg.push_str(&axis_names(
        "Distance from the front of the wing",
        "Pressure coefficient (CP)",
        RIGHT,
    ));
    let mut add = |line: String| {
        svg.push_str(&line);
        svg.push('\n');
    };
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

    for fifth in 0..=5 {
        add(format!(
            r#"<text x="{:.1}" y="{}" text-anchor="middle" fill="{MUTED}">{}%</text>"#,
            px(f64::from(fifth) / 5.0),
            BOTTOM + 20.0,
            fifth * 20
        ));
    }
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

/// One wing on a lift chart. `lift` has one value per angle of the sweep,
/// or `None` where there is no answer, which leaves a gap in the line.
pub struct LiftLine<'a> {
    pub wing: &'a SweptWing,
    pub lift: Vec<Option<f64>>,
}

/// How lift changes with angle, for one wing or several together.
/// `alphas` are the angles in radians.
pub fn lift_svg(alphas: &[f64], lines: &[LiftLine]) -> String {
    let degrees: Vec<f64> = alphas.iter().map(|a| a.to_degrees()).collect();
    let (first, last) = (degrees[0], degrees[degrees.len() - 1]);
    let axis = Axis::fit(
        lines
            .iter()
            .flat_map(|line| line.lift.iter().flatten().copied()),
    );
    let compares = lines.len() > 1;
    // Compared wings are named at the end of their lines, which needs room.
    let right = if compares { RIGHT - 110.0 } else { RIGHT };
    let px = |angle: f64| LEFT + (angle - first) / (last - first) * (right - LEFT);
    let py = |cl: f64| BOTTOM - axis.fraction(cl) * (BOTTOM - TOP);

    let one_speed = lines
        .iter()
        .all(|line| line.wing.mach == lines[0].wing.mach);
    let label = |wing: &SweptWing, longest: usize| {
        let mut name: String = wing.name.chars().take(longest).collect();
        if name.len() < wing.name.len() {
            name.push('…');
        }
        if !one_speed {
            write!(name, " M{}", wing.mach).expect("writing to a String cannot fail");
        }
        name
    };

    // The legend wraps onto as many rows as it needs, pushing the chart down.
    let mut legend = String::new();
    let (mut x, mut row) = (LEFT, 0.0);
    for (line, color) in lines.iter().zip(WINGS).filter(|_| compares) {
        let text = format!("{} ({})", label(line.wing, 24), line.wing.airfoil);
        let width = 45.0 + 7.5 * text.chars().count() as f64;
        if x > LEFT && x + width > RIGHT {
            (x, row) = (LEFT, row + 1.0);
        }
        let y = 80.0 + 20.0 * row;
        writeln!(
            legend,
            r#"<line x1="{x:.1}" x2="{:.1}" y1="{y}" y2="{y}" stroke="{color}" stroke-width="2"/><text x="{:.1}" y="{}" fill="{INK}">{text}</text>"#,
            x + 18.0,
            x + 25.0,
            y + 4.5
        )
        .expect("writing to a String cannot fail");
        x += width;
    }
    let shift = 20.0 * row;

    // Many dots would merge into a thick line, so only short sweeps get them.
    let dots = degrees.len() <= 60;
    let title = if compares {
        format!("Lift of {} wings compared", lines.len())
    } else {
        format!("Lift of {} at different angles", lines[0].wing.airfoil)
    };
    let mut notes = Vec::new();
    if one_speed {
        notes.push(format!("Mach {}.", lines[0].wing.mach));
    }
    if dots {
        notes.push("Each dot is one calculated angle.".to_string());
    }
    let mut svg = header(BOTTOM + 66.0 + shift, &title, &notes.join(" "));
    svg.push_str(&legend);
    writeln!(svg, r#"<g transform="translate(0 {shift})">"#)
        .expect("writing to a String cannot fail");
    svg.push_str(&rows(&axis, right, py));
    svg.push_str(&axis_names(
        "Angle of attack",
        "Lift coefficient (CL)",
        right,
    ));
    let mut add = |line: String| {
        svg.push_str(&line);
        svg.push('\n');
    };

    let step = tick_step(last - first);
    for tick in (first / step - 1e-9).ceil() as i32..=(last / step + 1e-9).floor() as i32 {
        let angle = f64::from(tick) * step;
        let x = px(angle);
        let color = if tick == 0 { ZERO } else { GRID };
        add(format!(
            r#"<line x1="{x:.1}" x2="{x:.1}" y1="{TOP}" y2="{BOTTOM}" stroke="{color}"/><text x="{x:.1}" y="{}" text-anchor="middle" fill="{MUTED}">{}°</text>"#,
            BOTTOM + 20.0,
            tidy(angle)
        ));
    }

    let mut ends = Vec::new();
    for (line, color) in lines.iter().zip(WINGS) {
        let points: Vec<Option<(f64, f64)>> = degrees
            .iter()
            .zip(&line.lift)
            .map(|(&angle, cl)| cl.map(|cl| (px(angle), py(cl))))
            .collect();
        for part in points
            .split(Option::is_none)
            .filter(|part| !part.is_empty())
        {
            let d = path(part.iter().flatten().copied());
            add(format!(
                r#"<path d="{d}" fill="none" stroke="{color}" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>"#
            ));
        }
        if dots {
            for (x, y) in points.iter().flatten() {
                add(format!(
                    r#"<circle cx="{x:.1}" cy="{y:.1}" r="4" fill="{color}" stroke="white" stroke-width="1.5"/>"#
                ));
            }
        }
        if let Some(&(x, y)) = points.iter().flatten().last() {
            ends.push((x, y, label(line.wing, 12)));
        }
    }
    if compares {
        for (x, y, name) in spread(ends) {
            add(format!(
                r#"<text x="{:.1}" y="{:.1}" fill="{INK}" stroke="white" stroke-width="5" stroke-linejoin="round" paint-order="stroke">{name}</text>"#,
                x + 10.0,
                y + 4.5
            ));
        }
    }
    add("</g>\n</svg>".to_string());
    svg
}

/// Moves labels up or down just enough that none overlap.
fn spread(mut labels: Vec<(f64, f64, String)>) -> Vec<(f64, f64, String)> {
    const GAP: f64 = 16.0;
    labels.sort_by(|a, b| a.1.total_cmp(&b.1));
    for i in 1..labels.len() {
        labels[i].1 = labels[i].1.max(labels[i - 1].1 + GAP);
    }
    // If that pushed any below the chart, stack them back up from its bottom edge.
    let mut lowest = BOTTOM;
    for label in labels.iter_mut().rev() {
        label.1 = label.1.min(lowest);
        lowest = label.1 - GAP;
    }
    labels
}

/// A vertical scale whose ends and grid lines are round numbers.
struct Axis {
    step: f64,
    first: i32,
    last: i32,
}

impl Axis {
    fn fit(values: impl Iterator<Item = f64>) -> Self {
        let (low, high) = values.fold((f64::MAX, f64::MIN), |(low, high), v| {
            (low.min(v), high.max(v))
        });
        let step = tick_step(high - low);
        let first = (low / step).floor() as i32;
        let last = ((high / step).ceil() as i32).max(first + 1);
        Self { step, first, last }
    }

    /// Where `value` lies between the lowest (0) and highest (1) grid line.
    fn fraction(&self, value: f64) -> f64 {
        (value / self.step - f64::from(self.first)) / f64::from(self.last - self.first)
    }
}

fn header(height: f64, title: &str, subtitle: &str) -> String {
    format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {height:.0}" width="{WIDTH}" height="{height:.0}" font-family="system-ui, Segoe UI, sans-serif" font-size="13">
<rect width="100%" height="100%" fill="#ffffff"/>
<text x="{LEFT}" y="32" font-size="18" font-weight="600" fill="{INK}">{title}</text>
<text x="{LEFT}" y="54" fill="{MUTED}">{subtitle}</text>
"##
    )
}

/// The horizontal grid lines and their labels.
fn rows(axis: &Axis, right: f64, py: impl Fn(f64) -> f64) -> String {
    (axis.first..=axis.last)
        .map(|tick| {
            let value = f64::from(tick) * axis.step;
            let y = py(value);
            let color = if tick == 0 { ZERO } else { GRID };
            format!(
                "<line x1=\"{LEFT}\" x2=\"{right}\" y1=\"{y:.1}\" y2=\"{y:.1}\" stroke=\"{color}\"/><text x=\"{}\" y=\"{:.1}\" text-anchor=\"end\" fill=\"{MUTED}\">{}</text>\n",
                LEFT - 10.0,
                y + 4.5,
                tidy(value)
            )
        })
        .collect()
}

fn axis_names(across: &str, up: &str, right: f64) -> String {
    format!(
        "<text transform=\"translate(22 {}) rotate(-90)\" text-anchor=\"middle\" fill=\"{MUTED}\">{up}</text>\n<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" fill=\"{MUTED}\">{across}</text>\n",
        (TOP + BOTTOM) / 2.0,
        (LEFT + right) / 2.0,
        BOTTOM + 42.0
    )
}

/// A round step that splits `range` into at most eight parts.
fn tick_step(range: f64) -> f64 {
    let mut scale = 0.001;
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
