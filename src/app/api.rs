//! The questions the page can ask, answered as JSON.

use crate::airfoil_file::FileAirfoil;
use crate::geometry::{Naca4, Point};
use crate::solver::friction::{self, Friction};
use crate::solver::panel::{self, PANELS_PER_SIDE};
use crate::solver::wing3d::{Planform, PreparedWing, WingSolution};

/// Air at sea level on a standard day.
const DENSITY: f64 = 1.225; // kg/m3
const VISCOSITY: f64 = 1.461e-5; // m2/s, kinematic
const GRAVITY: f64 = 9.807; // m/s2

const REYNOLDS: std::ops::RangeInclusive<f64> = 1e5..=3e7;

/// An airfoil the page asked about.
enum Shape {
    Naca(Naca4),
    File(FileAirfoil),
}

impl Shape {
    fn outline(&self, per_side: usize) -> Vec<Point> {
        match self {
            Self::Naca(shape) => shape.outline(per_side),
            Self::File(shape) => shape.outline(per_side),
        }
    }

    fn camber_slope(&self, x: f64) -> f64 {
        match self {
            Self::Naca(shape) => shape.camber_slope(x),
            Self::File(shape) => shape.camber_slope(x),
        }
    }

    fn name(&self) -> String {
        match self {
            Self::Naca(shape) => shape.to_string(),
            Self::File(shape) => shape.name.clone(),
        }
    }

    /// Anything the user should know about how a file was read.
    fn note(&self) -> Option<String> {
        match self {
            Self::File(shape) if !shape.notes.is_empty() => Some(shape.notes.join(" ")),
            _ => None,
        }
    }

    fn prepare(&self) -> Result<panel::Wing, String> {
        panel::Wing::new(&self.outline(PANELS_PER_SIDE)).map_err(|e| e.to_string())
    }
}

struct Query<'a>(&'a str);

impl Query<'_> {
    fn text(&self, name: &str) -> Result<&str, String> {
        self.0
            .split('&')
            .filter_map(|pair| pair.split_once('='))
            .find(|(key, _)| *key == name)
            .map(|(_, value)| value)
            .ok_or_else(|| format!("{name} is missing"))
    }

    /// A number between `low` and `high`; `label` is what the page calls it.
    fn number(&self, name: &str, label: &str, low: f64, high: f64) -> Result<f64, String> {
        let value: f64 = self
            .text(name)?
            .parse()
            .map_err(|_| format!("{label} must be a number"))?;
        if (low..=high).contains(&value) {
            Ok(value)
        } else {
            Err(format!("{label} must be from {low} to {high}"))
        }
    }

    /// The shape in `file`, the text of an airfoil file, or the NACA code if it is empty.
    fn shape(&self, file: &str) -> Result<Shape, String> {
        if file.is_empty() {
            Naca4::from_code(self.text("code")?).map(Shape::Naca)
        } else {
            FileAirfoil::parse(file).map(Shape::File)
        }
    }

    fn alpha(&self) -> Result<f64, String> {
        self.number("alpha", "Angle", -20.0, 20.0)
    }
}

/// Works out one entry for each angle a polar covers, in degrees, as a JSON list.
/// The angles are shared between processor cores, since a whole wing is slow otherwise.
fn polar(entry: impl Fn(f64) -> String + Sync) -> String {
    let angles: Vec<f64> = (-10..=32).map(|half| f64::from(half) * 0.5).collect();
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get().min(8));
    let entry = &entry;
    let parts: Vec<String> = std::thread::scope(|scope| {
        let running: Vec<_> = angles
            .chunks(angles.len().div_ceil(workers))
            .map(|chunk| scope.spawn(move || chunk.iter().map(|&a| entry(a)).collect::<Vec<_>>()))
            .collect();
        running
            .into_iter()
            .flat_map(|worker| worker.join().expect("an angle should not crash"))
            .collect()
    });
    list(parts.into_iter())
}

pub fn airfoil(query: &str, file: &str) -> Result<String, String> {
    let query = Query(query);
    let shape = query.shape(file)?;
    let reynolds = query.number("re", "Reynolds number", *REYNOLDS.start(), *REYNOLDS.end())?;
    let mach = query.number("mach", "Mach", 0.0, 0.6)?;
    let alpha = query.alpha()?;
    let wing = shape.prepare()?;

    // Lift, drag and, where something is missing, why.
    let solve = |degrees: f64| {
        let alpha = degrees.to_radians();
        let friction = friction::analyze(&wing, alpha, reynolds);
        let solution = panel::solve(&wing, mach, alpha);
        let note = match &solution {
            Err(e) => Some(e.to_string()),
            Ok(_) if friction.cd.is_none() => Some(lift_off_note(&friction)),
            Ok(_) => None,
        };
        (solution.ok(), friction, note)
    };

    let polar = polar(|degrees| {
        let (solution, friction, _) = solve(degrees);
        let cl = solution.as_ref().map(|s| s.cl);
        let cd = friction.cd.filter(|_| cl.is_some());
        format!("[{degrees},{},{}]", number(cl), number(cd))
    });
    let (solution, friction, note) = solve(alpha);
    let pressure = solution.as_ref().map_or(&[][..], |s| &s.pressure[..]);
    let outline = shape.outline(60);
    Ok(format!(
        r#"{{"name":"{}","outline":{},"pressure":{},"cl":{},"cd":{},"upperTransition":{},"lowerTransition":{},"note":{},"shapeNote":{},"polar":{polar}}}"#,
        shape.name(),
        list(outline.iter().map(|p| format!("[{:.5},{:.5}]", p.x, p.y))),
        list(pressure.iter().map(|p| format!("[{:.5},{:.4}]", p.x, p.cp))),
        number(solution.as_ref().map(|s| s.cl)),
        number(friction.cd.filter(|_| solution.is_some())),
        number(Some(friction.upper.transition)),
        number(Some(friction.lower.transition)),
        text(note.as_deref()),
        text(shape.note().as_deref()),
    ))
}

fn lift_off_note(friction: &Friction) -> String {
    let (side, x) = match (friction.upper.separation, friction.lower.separation) {
        (Some(upper), Some(lower)) if lower < upper => ("lower", lower),
        (Some(upper), _) => ("upper", upper),
        (None, lower) => ("lower", lower.unwrap_or(1.0)),
    };
    format!(
        "The air lifts off the {side} surface {:.0}% of the way back, so the wing is close to stalling. There is no reliable drag here, and the real lift is lower than shown.",
        x * 100.0
    )
}

pub fn wing(query: &str, file: &str) -> Result<String, String> {
    let query = Query(query);
    let shape = query.shape(file)?;
    let planform = Planform {
        span: query.number("span", "Span", 0.2, 100.0)?,
        root_chord: query.number("root", "Root chord", 0.05, 20.0)?,
        tip_chord: query.number("tip", "Tip chord", 0.02, 20.0)?,
        sweep: query.number("sweep", "Sweep", -45.0, 60.0)?.to_radians(),
        dihedral: query
            .number("dihedral", "Dihedral", -20.0, 30.0)?
            .to_radians(),
        twist: query
            .number("twist", "Tip twist", -15.0, 15.0)?
            .to_radians(),
    };
    if planform.aspect_ratio() < 1.0 {
        return Err("This wing is wider front to back than side to side. Increase the span or shorten the chords.".to_string());
    }
    // Above this, air compresses enough to matter, which the 3D method ignores.
    let speed = query.number("speed", "Speed", 1.0, 100.0)?;
    let alpha = query.alpha()?;
    let smallest = planform.root_chord.min(planform.tip_chord);
    let reynolds = |chord: f64| speed * chord / VISCOSITY;
    if reynolds(smallest) < *REYNOLDS.start() {
        return Err(format!(
            "This wing is too small or slow for the friction estimate. Use a speed of at least {:.0} m/s, or chords of at least {:.2} m.",
            (REYNOLDS.start() * VISCOSITY / smallest).ceil(),
            (REYNOLDS.start() * VISCOSITY / speed * 100.0).ceil() / 100.0
        ));
    }
    let largest = planform.root_chord.max(planform.tip_chord);
    if reynolds(largest) > *REYNOLDS.end() {
        return Err("This wing is too large and fast for the friction estimate. Reduce the speed or the chords.".to_string());
    }

    let section = shape.prepare()?;
    let wing = PreparedWing::new(planform, |x| shape.camber_slope(x))
        .ok_or("This wing shape could not be solved.")?;
    // Friction of each strip, from the airfoil at the angle that gives the same lift.
    let friction_cd = |solution: &WingSolution| -> Option<f64> {
        let mut total = 0.0;
        for strip in &solution.strips {
            let alpha = section.angle_for_lift(strip.cl)?;
            let friction = friction::analyze(&section, alpha, reynolds(strip.chord));
            total += friction.cd? * strip.chord * (strip.edges[1] - strip.edges[0]);
        }
        Some(2.0 * total / planform.area())
    };

    let polar = polar(|degrees| {
        let solution = wing.solve(degrees.to_radians());
        let friction = friction_cd(&solution);
        format!(
            "[{degrees},{:.5},{},{:.6}]",
            solution.cl,
            number(friction.map(|cd| cd + solution.induced_cd)),
            solution.induced_cd
        )
    });
    let solution = wing.solve(alpha.to_radians());
    let friction = friction_cd(&solution);
    let note = friction.is_none().then_some(
        "Part of the wing is close to stalling here. There is no reliable drag, and the real lift is lower than shown.",
    );
    let newtons = 0.5 * DENSITY * speed * speed * planform.area() * solution.cl;
    Ok(format!(
        r#"{{"name":"{}","outline":{},"area":{:.4},"aspectRatio":{:.3},"meanChord":{:.4},"neutralPoint":{:.4},"reynolds":{:.0},"cl":{:.5},"inducedCd":{:.6},"frictionCd":{},"newtons":{newtons:.3},"kilograms":{:.3},"note":{},"shapeNote":{},"strips":{},"polar":{polar}}}"#,
        shape.name(),
        list(
            shape
                .outline(16)
                .iter()
                .map(|p| format!("[{:.5},{:.5}]", p.x, p.y))
        ),
        planform.area(),
        planform.aspect_ratio(),
        planform.mean_chord(),
        wing.neutral_point(),
        reynolds(planform.mean_chord()),
        solution.cl,
        solution.induced_cd,
        number(friction),
        newtons / GRAVITY,
        text(note),
        text(shape.note().as_deref()),
        list(solution.strips.iter().map(|s| format!(
            "[{:.5},{:.5},{:.5},{:.5}]",
            s.edges[0], s.edges[1], s.chord, s.cl
        ))),
    ))
}

fn list(items: impl Iterator<Item = String>) -> String {
    format!("[{}]", items.collect::<Vec<_>>().join(","))
}

fn number(value: Option<f64>) -> String {
    value
        .filter(|v| v.is_finite())
        .map_or("null".to_string(), |v| format!("{v:.6}"))
}

/// Only for our own messages and cleaned names, which contain nothing that needs escaping.
fn text(value: Option<&str>) -> String {
    value.map_or("null".to_string(), |v| format!("\"{v}\""))
}

#[cfg(test)]
mod tests {
    use super::*;

    const WING: &str =
        "code=2412&span=10&root=1.5&tip=1&sweep=5&dihedral=3&twist=-2&speed=50&alpha=4";

    fn field(json: &str, name: &str) -> f64 {
        let start = json.find(&format!("\"{name}\":")).expect("field") + name.len() + 3;
        let rest = &json[start..];
        let end = rest.find([',', '}']).expect("end of field");
        rest[..end].parse().expect("a number")
    }

    #[test]
    fn airfoil_answers_with_lift_and_drag() {
        let json = airfoil("code=0012&re=6000000&mach=0&alpha=0", "").expect("should work");
        assert!(field(&json, "cl").abs() < 1e-6);
        assert!((0.0052..0.0065).contains(&field(&json, "cd")));
    }

    #[test]
    fn wing_lift_in_newtons_matches_its_coefficient() {
        let json = wing(WING, "").expect("should work");
        assert!((field(&json, "area") - 12.5).abs() < 1e-9);
        let expected = 0.5 * DENSITY * 2500.0 * 12.5 * field(&json, "cl");
        assert!((field(&json, "newtons") / expected - 1.0).abs() < 1e-4);
    }

    #[test]
    fn bad_input_is_explained() {
        for (query, message) in [
            ("code=12&re=1e6&mach=0&alpha=0", "four digits"),
            (
                "code=0012&re=10&mach=0&alpha=0",
                "Reynolds number must be from",
            ),
            ("code=0012&re=1e6&mach=NaN&alpha=0", "Mach must be from"),
            ("code=0012&re=1e6&mach=x&alpha=0", "Mach must be a number"),
            ("code=0012&re=1e6&mach=0", "alpha is missing"),
        ] {
            let error = airfoil(query, "").expect_err("should be refused");
            assert!(error.contains(message), "{error}");
        }
        let slow = wing(&WING.replace("speed=50", "speed=1"), "").expect_err("too slow");
        assert!(slow.contains("too small or slow"));
        let stubby = wing(&WING.replace("span=10", "span=1"), "").expect_err("too stubby");
        assert!(stubby.contains("wider front to back"));
    }
}
