//! The questions the page can ask, answered as JSON.

use crate::airfoil_file::FileAirfoil;
use crate::geometry::{Naca4, Point};
use crate::improve;
use crate::solver::friction::{self, Friction};
use crate::solver::panel::{self, PANELS_PER_SIDE};
use crate::solver::wing3d::{
    self, Fin, Planform, PreparedWing, Section, Sections, Strip, Tail, WingSolution,
};
use std::f64::consts::PI;

/// Air at sea level on a standard day.
const DENSITY: f64 = 1.225; // kg/m3
const VISCOSITY: f64 = 1.461e-5; // m2/s, kinematic
const GRAVITY: f64 = 9.807; // m/s2

const REYNOLDS: std::ops::RangeInclusive<f64> = 7e4..=3e7;
/// Small parts of a plane, such as the tail of a model, may be slower than that.
const SLOWEST: f64 = 4e4;
/// Drag is rough on slow parts, and where air lifts off without settling again. Against
/// wind tunnels it is about a quarter too low there on average, and less than half of the
/// real drag at worst. So only this share of the area of wing, tail and fin may be like that.
const MAX_ROUGH_AREA: f64 = 0.2;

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

/// Ready-made planes, in the same format the page saves.
const EXAMPLES: [&str; 3] = [
    include_str!("../../planes/trainer.json"),
    include_str!("../../planes/glider.json"),
    include_str!("../../planes/model.json"),
];

pub fn examples() -> String {
    list(EXAMPLES.iter().map(|plane| plane.to_string()))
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
        let friction = friction::analyze_coupled(&wing, alpha, reynolds, None);
        let mut solution = panel::solve(&wing, mach, alpha);
        if let Ok(solution) = &mut solution {
            // The slowed air costs some lift. Air compressing raises it as in `solve`.
            solution.cl = friction.cl / (1.0 - mach * mach).sqrt();
        }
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

/// Improving again counts up instead of piling up the word.
fn improved_name(name: &str) -> String {
    match name.rsplit_once(" improved") {
        Some((start, "")) => format!("{start} improved 2"),
        Some((start, count)) if count.trim().parse::<u32>().is_ok() => {
            format!(
                "{start} improved {}",
                count.trim().parse::<u32>().unwrap_or(1).saturating_add(1)
            )
        }
        _ => {
            // Airfoil files keep 40 characters of a name.
            let short: String = name.chars().take(28).collect();
            format!("{} improved", short.trim_end())
        }
    }
}

/// A better version of an airfoil, as the text of an airfoil file, with what changed.
pub fn improved(query: &str, file: &str) -> Result<String, String> {
    let shape = Query(query).shape(file)?;
    let result = improve::improve(&shape.outline(PANELS_PER_SIDE))?;
    let name = improved_name(&shape.name());
    let mut coordinates = improve::cst::outline(&result.weights, PANELS_PER_SIDE);
    coordinates.reverse();
    let lines: String = coordinates
        .iter()
        .map(|p| format!("\\n{:.6} {:.6}", p.x, p.y))
        .collect();
    // For morphing: each point's position, original height and new height, and the
    // ratings along the way.
    let original = improve::cst::outline(&result.original, PANELS_PER_SIDE);
    let skin = list(
        original
            .iter()
            .rev()
            .zip(&coordinates)
            .map(|(a, b)| format!("[{:.6},{:.6},{:.6}]", a.x, a.y, b.y)),
    );
    let path = list(
        improve::morph(&result.original, &result.weights)
            .iter()
            .map(|r| match r {
                Some(r) => format!("[{:.2},{:.2},{:.4}]", r.smooth, r.disturbed, r.moment),
                None => "null".to_string(),
            }),
    );
    let rating = |r: &improve::rating::Rating, expected: f64| {
        format!(
            r#"{{"smooth":{:.2},"disturbed":{:.2},"score":{:.2},"moment":{:.4},"expected":{expected:.2}}}"#,
            r.smooth,
            r.disturbed,
            r.score(),
            r.moment,
        )
    };
    Ok(format!(
        r#"{{"name":"{name}","from":"{}","before":{},"after":{},"nearest":"{}","distance":{:.2},"limit":{:.2},"doubtful":{},"skin":{skin},"path":{path},"file":"{name}{lines}\n"}}"#,
        shape.name(),
        rating(&result.before, result.expected_before),
        rating(&result.after, result.expected_after),
        result.nearest,
        result.distance,
        improve::network::MAX_DISTANCE,
        result.doubtful,
    ))
}

fn lift_off_note(friction: &Friction) -> String {
    if let Some((side, x)) = friction.open_bubble() {
        return format!(
            "The air lifts off the {side} surface {:.0}% of the way back and does not settle on it again, which small, slow wings are prone to. There is no reliable drag here. Real drag is high, and the real lift is lower than shown.",
            x * 100.0
        );
    }
    let (side, x) = match (friction.upper.separation, friction.lower.separation) {
        (Some(upper), Some(lower)) if lower < upper => ("lower", lower),
        (Some(upper), _) => ("upper", upper),
        (None, Some(lower)) => ("lower", lower),
        (None, None) => {
            return "The slowed air costs this wing so much lift here that it is close to stalling. There is no reliable drag, and the real lift may be lower than shown.".to_string();
        }
    };
    format!(
        "The air lifts off the {side} surface {:.0}% of the way back, so the wing is close to stalling. There is no reliable drag here, and the real lift is lower than shown.",
        x * 100.0
    )
}

/// Above this, air compresses enough to matter, which the 3D method ignores.
const MAX_SPEED: f64 = 100.0; // m/s

/// A wing, with a tail and fin if there are any, and everything needed to find its friction.
/// An airfoil of a plane, and the zero-lift angle of a thin sheet with its camber.
struct Airfoil {
    section: panel::Wing,
    thin_zero: f64,
}

impl Airfoil {
    fn new(section: panel::Wing, camber_slope: impl Fn(f64) -> f64) -> Self {
        let thin_zero = -wing3d::thin_lift(camber_slope, 0.0) / (2.0 * PI);
        Self { section, thin_zero }
    }

    /// How its lift, including what slowed air costs, compares with the thin sheet's.
    /// `degrees` are angles above the one without lift.
    fn real_lift(&self, reynolds: f64, degrees: [f64; 4]) -> Section {
        let reynolds = reynolds.clamp(*REYNOLDS.start(), *REYNOLDS.end());
        let pairs = degrees.map(|degrees| {
            let above = degrees.to_radians();
            let alpha = self.thin_zero + above;
            let real = friction::analyze_coupled(&self.section, alpha, reynolds, None).cl;
            [2.0 * PI * above, real]
        });
        let fit = Section::fitted(&pairs);
        // Far off, something went wrong, and a thin sheet is the better guess.
        if (0.6..1.2).contains(&fit.slope) && fit.extra.abs() < 0.2 {
            fit
        } else {
            Section::THIN
        }
    }
}

struct Airfoils {
    wing: Airfoil,
    tail: Option<Airfoil>,
    fin: Option<Airfoil>,
}

/// A plane at one speed, which decides how much lift its airfoils lose to slowed air.
struct Plane<'a> {
    prepared: PreparedWing,
    airfoils: &'a Airfoils,
}

impl<'a> Plane<'a> {
    fn new(thin: &PreparedWing, airfoils: &'a Airfoils, speed: f64) -> Option<Self> {
        // Wings mostly push up. Tails and fins push either way.
        const WING_ANGLES: [f64; 4] = [0.0, 2.5, 5.0, 7.5];
        const TAIL_ANGLES: [f64; 4] = [-5.0, -2.5, 2.5, 5.0];
        let at = |chord: f64| speed * chord / VISCOSITY;
        let tail = airfoils.tail.as_ref().zip(thin.tail);
        let fin = airfoils.fin.as_ref().zip(thin.fin);
        let sections = Sections {
            wing: airfoils
                .wing
                .real_lift(at(thin.planform.mean_chord()), WING_ANGLES),
            tail: tail.map_or(Section::THIN, |(airfoil, tail)| {
                airfoil.real_lift(at(tail.planform.mean_chord()), TAIL_ANGLES)
            }),
            fin: fin.map_or(Section::THIN, |(airfoil, fin)| {
                airfoil.real_lift(at(fin.area() / fin.height), TAIL_ANGLES)
            }),
        };
        Some(Self {
            prepared: thin.with_sections(sections)?,
            airfoils,
        })
    }

    /// The same plane at the speed at which it flies by itself, if it does.
    fn at_steady_speed(&self, thin: &PreparedWing, back: f64, mass: f64) -> Option<Self> {
        // The airfoils depend on the speed and the speed a little on the airfoils.
        let first = Self::new(thin, self.airfoils, self.steady_speed(back, mass).ok()?.1)?;
        let speed = first.steady_speed(back, mass).ok()?.1;
        Self::new(thin, self.airfoils, speed)
    }

    /// Friction of every strip, from the airfoil at the angle that gives the same lift.
    /// The error says why there is no sensible answer.
    fn friction_cd(&self, solution: &WingSolution, speed: f64) -> Result<f64, &'static str> {
        const STALLING: &str = "Part of the wing or tail is close to stalling here. There is no reliable drag, and the real lift is lower than shown.";
        const LIFTED_OFF: &str = "There is no reliable drag here. At this low speed the air lifts off part of the wing or tail and does not settle on it again. Real drag is high, and the real lift is lower than shown. More speed, a longer chord or another airfoil may help.";
        self.check_size(solution, speed)?;
        let (mut area, mut rough_area) = (0.0, 0.0);
        // `sides` is 2 for a wing or tail, whose strips cover one half, and 1 for a fin.
        let mut sum = |section: &panel::Wing, strips: &[Strip], sides: f64| {
            let mut total = 0.0;
            for strip in strips {
                let reynolds = speed * strip.chord / VISCOSITY;
                let alpha = section.angle_for_lift(strip.cl).ok_or(STALLING)?;
                let friction = friction::analyze(section, alpha, reynolds);
                let strip_area = sides * strip.chord * (strip.edges[1] - strip.edges[0]);
                area += strip_area;
                if friction.cd.is_none() || reynolds < *REYNOLDS.start() {
                    rough_area += strip_area;
                }
                total += friction.rough_cd.ok_or(STALLING)? * strip_area;
            }
            Ok(total)
        };
        let mut total = sum(&self.airfoils.wing.section, &solution.strips, 2.0)?;
        if let Some(airfoil) = &self.airfoils.tail {
            total += sum(&airfoil.section, &solution.tail_strips, 2.0)?;
        }
        if let Some(airfoil) = &self.airfoils.fin {
            total += sum(&airfoil.section, &self.prepared.fin_strips(), 1.0)?;
        }
        if rough_area > MAX_ROUGH_AREA * area {
            return Err(LIFTED_OFF);
        }
        Ok(total / self.prepared.planform.area())
    }

    /// What a slip to the side does, as JSON, about the balance point `back`: at the
    /// balanced angle if there is one, or else at `chosen`.
    fn sideways(&self, back: f64, chosen: f64, is_steady: bool) -> Option<String> {
        let balanced = self.prepared.balanced_angle(back).filter(|_| is_steady);
        let alpha = balanced.unwrap_or(chosen);
        let result = self.prepared.sideways(alpha, back)?;
        let total = result.total();
        Some(format!(
            r#"{{"alpha":{:.3},"steady":{},"yaw":{:.5},"roll":{:.5},"sideForce":{:.5},"finYaw":{:.5}}}"#,
            alpha.to_degrees(),
            balanced.is_some(),
            total.yaw,
            total.roll,
            total.side_force,
            result.fin.yaw,
        ))
    }

    /// Whether the friction estimate holds for a plane of this size at this speed.
    fn check_size(&self, solution: &WingSolution, speed: f64) -> Result<(), &'static str> {
        let (mut area, mut slow_area, mut slowest) = (0.0, 0.0, f64::INFINITY);
        let halves = solution.strips.iter().chain(&solution.tail_strips);
        let fin = self.prepared.fin_strips();
        for (strip, sides) in halves.map(|s| (s, 2.0)).chain(fin.iter().map(|s| (s, 1.0))) {
            let reynolds = speed * strip.chord / VISCOSITY;
            if reynolds > *REYNOLDS.end() {
                return Err(
                    "There is no drag here, because the plane is too large and fast for the friction estimate.",
                );
            }
            let strip_area = sides * strip.chord * (strip.edges[1] - strip.edges[0]);
            area += strip_area;
            if reynolds < *REYNOLDS.start() {
                slow_area += strip_area;
            }
            slowest = slowest.min(reynolds);
        }
        if slowest < SLOWEST || slow_area > MAX_ROUGH_AREA * area {
            return Err(
                "There is no drag here, because part of the plane is too small or slow for the friction estimate.",
            );
        }
        Ok(())
    }

    /// The angle and speed at which the plane flies by itself, or why it cannot.
    /// `back` is the balance point, in metres behind the front of the wing.
    fn steady_speed(&self, back: f64, mass: f64) -> Result<(f64, f64), &'static str> {
        if back >= self.prepared.neutral_point() {
            return Err(
                "This plane is unstable: a small bump would make it pitch further and further. Move the balance point forward, or use a tail that is bigger or further back.",
            );
        }
        const NO_BALANCE: &str = "This plane is stable, but no angle within reach both balances it and holds it up. Changing the tail angle is the usual cure: more negative raises the nose, less negative lowers it.";
        let alpha = self.prepared.balanced_angle(back).ok_or(NO_BALANCE)?;
        let cl = self.prepared.solve(alpha).cl;
        if cl < 0.02 {
            return Err(NO_BALANCE);
        }
        let pressure = mass * GRAVITY / (self.prepared.planform.area() * cl);
        Ok((alpha, (2.0 * pressure / DENSITY).sqrt()))
    }

    /// How the plane flies by itself, as JSON, or why it cannot.
    fn steady_flight(&self, back: f64, mass: f64) -> Result<String, &'static str> {
        let (alpha, speed) = self.steady_speed(back, mass)?;
        let solution = self.prepared.solve(alpha);
        let friction = self.friction_cd(&solution, speed);
        let cd = friction.ok().map(|cd| cd + solution.induced_cd);
        let note = friction.err().or((speed > MAX_SPEED)
            .then_some("This is fast enough for air to compress, which the calculation ignores."));
        Ok(format!(
            r#"{{"alpha":{:.3},"speed":{speed:.3},"cl":{:.5},"cd":{},"sink":{},"note":{}}}"#,
            alpha.to_degrees(),
            solution.cl,
            number(cd),
            number(cd.map(|cd| speed * cd / solution.cl)),
            text(note),
        ))
    }
}

/// Reads the tail and its airfoil, if the page asks for one, and checks that it fits.
fn read_tail(query: &Query, wing: &Planform) -> Result<Option<(Tail, Naca4)>, String> {
    if query.text("tail").is_err() {
        return Ok(None);
    }
    let code = query.text("tcode")?;
    let shape = Naca4::from_code(code).map_err(|e| format!("Tail airfoil: {e}"))?;
    let tail = Tail {
        planform: Planform {
            span: query.number("tspan", "Tail span", 0.05, 50.0)?,
            root_chord: query.number("troot", "Tail root chord", 0.02, 10.0)?,
            tip_chord: query.number("ttip", "Tail tip chord", 0.02, 10.0)?,
            sweep: query
                .number("tsweep", "Tail sweep", -45.0, 60.0)?
                .to_radians(),
            dihedral: 0.0,
            twist: 0.0,
        },
        back: query.number("tback", "Tail distance", 0.05, 100.0)?,
        height: query.number("theight", "Tail height", -10.0, 10.0)?,
        incidence: query
            .number("tangle", "Tail angle", -15.0, 15.0)?
            .to_radians(),
    };
    if tail.planform.aspect_ratio() < 1.0 {
        return Err("The tail is wider front to back than side to side. Increase its span or shorten its chords.".to_string());
    }
    // Edges are straight, so checking both ends of the shared part is enough.
    let shared = 0.5 * wing.span.min(tail.planform.span);
    for y in [0.0, shared] {
        let front_of_tail = tail.back + tail.planform.point(0.0, y)[0];
        if front_of_tail < wing.point(1.0, y)[0] {
            return Err(
                "The tail overlaps the wing or is ahead of it. Move it further back.".to_string(),
            );
        }
    }
    Ok(Some((tail, shape)))
}

/// Reads the fin and its airfoil, if the page asks for one, and checks that it fits.
fn read_fin(query: &Query, wing: &Planform) -> Result<Option<(Fin, Naca4)>, String> {
    if query.text("fin").is_err() {
        return Ok(None);
    }
    let code = query.text("fcode")?;
    let shape = Naca4::from_code(code).map_err(|e| format!("Fin airfoil: {e}"))?;
    if !code.starts_with("00") {
        return Err(
            "Fin airfoil: a fin needs the same shape on both sides, so its code must start with 00, such as 0009."
                .to_string(),
        );
    }
    let fin = Fin {
        height: query.number("fheight", "Fin height", 0.05, 20.0)?,
        root_chord: query.number("froot", "Fin root chord", 0.02, 10.0)?,
        tip_chord: query.number("ftip", "Fin tip chord", 0.02, 10.0)?,
        sweep: query
            .number("fsweep", "Fin sweep", -45.0, 60.0)?
            .to_radians(),
        back: query.number("fback", "Fin distance", 0.05, 100.0)?,
        base: query.number("fbase", "Fin bottom", -10.0, 10.0)?,
    };
    if fin.aspect_ratio() < 0.3 {
        return Err(
            "The fin is too low for its length. Increase its height or shorten its chords."
                .to_string(),
        );
    }
    let front = fin.point(0.0, 0.0)[0].min(fin.point(0.0, fin.height)[0]);
    if front < wing.root_chord {
        return Err(
            "The fin overlaps the wing or is ahead of it. Move it further back.".to_string(),
        );
    }
    Ok(Some((fin, shape)))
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
    let tail = read_tail(&query, &planform)?;
    let fin = read_fin(&query, &planform)?;
    let balance = query.number("cg", "Balance point", -20.0, 100.0)?;
    let mass = query.number("mass", "Weight", 0.01, 500_000.0)?;
    let speed = query.number("speed", "Speed", 1.0, MAX_SPEED)?;
    let alpha = query.alpha()?;

    let slope = |x| shape.camber_slope(x);
    let mut prepared = match &tail {
        Some((tail, airfoil)) => {
            PreparedWing::with_tail(planform, slope, *tail, |x| airfoil.camber_slope(x))
        }
        None => PreparedWing::new(planform, slope),
    }
    .ok_or("This shape could not be solved.")?;
    let airfoil = |airfoil: &Naca4| {
        let section = panel::prepare(airfoil).map_err(|e| e.to_string())?;
        Ok::<_, String>(Airfoil::new(section, |x| airfoil.camber_slope(x)))
    };
    if let Some((fin, _)) = &fin {
        prepared = prepared.with_fin(*fin);
    }
    let airfoils = Airfoils {
        wing: Airfoil::new(shape.prepare()?, slope),
        tail: tail.as_ref().map(|(_, a)| airfoil(a)).transpose()?,
        fin: fin.as_ref().map(|(_, a)| airfoil(a)).transpose()?,
    };
    let plane = Plane::new(&prepared, &airfoils, speed).ok_or("This shape could not be solved.")?;
    let by_itself = plane.at_steady_speed(&prepared, balance, mass);

    let polar = polar(|degrees| {
        let alpha = degrees.to_radians();
        let solution = plane.prepared.solve(alpha);
        let friction = plane.friction_cd(&solution, speed).ok();
        format!(
            "[{degrees},{:.5},{},{:.6},{:.5}]",
            solution.cl,
            number(friction.map(|cd| cd + solution.induced_cd)),
            solution.induced_cd,
            plane.prepared.moment(alpha, balance),
        )
    });
    let solution = plane.prepared.solve(alpha.to_radians());
    let friction = plane.friction_cd(&solution, speed);
    let by_itself = by_itself.as_ref().unwrap_or(&plane);
    let steady = by_itself.steady_flight(balance, mass);
    let sideways = by_itself.sideways(balance, alpha.to_radians(), steady.is_ok());
    let neutral = by_itself.prepared.neutral_point();
    let newtons = 0.5 * DENSITY * speed * speed * planform.area() * solution.cl;
    let points =
        |outline: &[Point]| list(outline.iter().map(|p| format!("[{:.5},{:.5}]", p.x, p.y)));
    let strips = |strips: &[Strip]| {
        list(strips.iter().map(|s| {
            format!(
                "[{:.5},{:.5},{:.5},{:.5}]",
                s.edges[0], s.edges[1], s.chord, s.cl
            )
        }))
    };
    Ok(format!(
        r#"{{"name":"{}","outline":{},"tailOutline":{},"finOutline":{},"area":{:.4},"aspectRatio":{:.3},"meanChord":{:.4},"neutralPoint":{neutral:.4},"margin":{:.5},"steady":{},"steadyProblem":{},"sideways":{},"moment":{:.5},"reynolds":{:.0},"cl":{:.5},"inducedCd":{:.6},"frictionCd":{},"newtons":{newtons:.3},"kilograms":{:.3},"note":{},"shapeNote":{},"strips":{},"tailStrips":{},"finStrips":{},"polar":{polar}}}"#,
        shape.name(),
        points(&shape.outline(16)),
        points(&tail.map_or(Vec::new(), |(_, airfoil)| airfoil.outline(16))),
        points(&fin.map_or(Vec::new(), |(_, airfoil)| airfoil.outline(16))),
        planform.area(),
        planform.aspect_ratio(),
        planform.mean_chord(),
        (neutral - balance) / planform.mean_chord(),
        steady.as_deref().unwrap_or("null"),
        text(steady.as_ref().err().copied()),
        sideways.as_deref().unwrap_or("null"),
        plane.prepared.moment(alpha.to_radians(), balance),
        speed * planform.mean_chord() / VISCOSITY,
        solution.cl,
        solution.induced_cd,
        number(friction.ok()),
        newtons / GRAVITY,
        text(friction.err()),
        text(shape.note().as_deref()),
        strips(&solution.strips),
        strips(&solution.tail_strips),
        strips(&plane.prepared.fin_strips()),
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

    const WING: &str = "code=2412&span=10&root=1.5&tip=1&sweep=5&dihedral=3&twist=-2&speed=50&alpha=4&cg=0.3&mass=600";
    const TAIL: &str =
        "&tail=on&tcode=0009&tspan=3&troot=0.9&ttip=0.6&tsweep=5&tback=5&theight=0.3&tangle=-2";

    const FIN: &str = "&fin=on&fcode=0009&fheight=1.3&froot=1&ftip=0.6&fsweep=25&fback=5&fbase=0.3";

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
        let too_close = format!("{WING}{TAIL}").replace("tback=5", "tback=1");
        let error = wing(&too_close, "").expect_err("overlaps");
        assert!(error.contains("overlaps the wing"), "{error}");
        for (from, to, message) in [
            ("fback=5", "fback=1", "The fin overlaps the wing"),
            ("fcode=0009", "fcode=2412", "must start with 00"),
            ("fheight=1.3", "fheight=0.1", "too low for its length"),
            ("&ftip=0.6", "", "ftip is missing"),
        ] {
            let query = format!("{WING}{FIN}").replace(from, to);
            let error = wing(&query, "").expect_err("should be refused");
            assert!(error.contains(message), "{error}");
        }
        let stubby = wing(&WING.replace("span=10", "span=1"), "").expect_err("too stubby");
        assert!(stubby.contains("wider front to back"));
    }

    #[test]
    fn slow_planes_have_no_drag_but_keep_their_stability() {
        let json = wing(
            &WING
                .replace("speed=50", "speed=1")
                .replace("root=1.5&tip=1", "root=0.6&tip=0.4"),
            "",
        )
        .expect("should work");
        assert!(json.contains("too small or slow"));
        assert!(json.contains("\"frictionCd\":null"));
        assert!(field(&json, "margin").is_finite());
    }

    /// A glider of 1.6 m at 10 m/s. Its tail is slower than the usual limit, but small.
    const SMALL_GLIDER: &str = "code=2412&span=1.6&root=0.2&tip=0.15&sweep=2&dihedral=4&twist=-1&speed=10&alpha=4&cg=0.08&mass=0.6&tail=on&tcode=0009&tspan=0.45&troot=0.11&ttip=0.09&tsweep=5&tback=0.7&theight=0.03&tangle=-1.5";

    #[test]
    fn a_small_glider_has_drag_unless_too_much_of_it_is_slow() {
        let json = wing(SMALL_GLIDER, "").expect("should work");
        assert!((0.01..0.04).contains(&field(&json, "frictionCd")), "{json}");
        let narrow = SMALL_GLIDER.replace("root=0.2&tip=0.15", "root=0.12&tip=0.08");
        let json = wing(&narrow, "").expect("should work");
        assert!(json.contains("\"frictionCd\":null"));
    }

    #[test]
    fn air_that_never_settles_is_explained() {
        let json = airfoil("code=0015&re=70000&mach=0&alpha=0", "").expect("should work");
        assert!(json.contains("does not settle on it again"), "{json}");
        assert!(json.contains("\"cd\":null"));
    }

    #[test]
    fn steady_flight_holds_up_the_weight_without_tipping() {
        let query = format!("{WING}{TAIL}").replace("cg=0.3", "cg=0.6");
        let json = wing(&query, "").expect("should work");
        let steady = &json[json.find("\"steady\":").expect("steady")..];
        let (alpha, speed) = (field(steady, "alpha"), field(steady, "speed"));
        let there = query
            .replace("alpha=4", &format!("alpha={alpha}"))
            .replace("speed=50", &format!("speed={speed}"));
        let json = wing(&there, "").expect("should work");
        assert!((field(&json, "kilograms") / 600.0 - 1.0).abs() < 1e-3);
        assert!(field(&json, "moment").abs() < 1e-4);
    }

    #[test]
    fn unstable_planes_are_explained() {
        let json = wing(&WING.replace("cg=0.3", "cg=0.6"), "").expect("should work");
        assert!(field(&json, "margin") < 0.0);
        assert!(json.contains("\"steady\":null"));
        assert!(json.contains("This plane is unstable"));
        // A tail makes the same balance point safe.
        let json = wing(&format!("{WING}{TAIL}").replace("cg=0.3", "cg=0.6"), "").expect("works");
        assert!(field(&json, "margin") > 0.0);
    }

    /// Everything in an answer that a fin may not change.
    fn without_drag(json: &str) -> Vec<f64> {
        let steady = &json[json.find("\"steady\":").expect("steady")..];
        let names = ["cl", "inducedCd", "margin", "neutralPoint", "moment"];
        let mut values: Vec<f64> = names.iter().map(|name| field(json, name)).collect();
        values.extend(["alpha", "speed", "cl"].map(|name| field(steady, name)));
        values
    }

    #[test]
    fn a_fin_adds_yaw_stability_and_only_its_own_friction() {
        let plane = format!("{WING}{TAIL}").replace("cg=0.3", "cg=0.6");
        let bare = wing(&plane, "").expect("should work");
        let finned = wing(&format!("{plane}{FIN}"), "").expect("should work");
        assert!(field(&bare, "yaw") < 0.01);
        assert!(field(&finned, "yaw") > 0.04);
        assert!(field(&bare, "roll") < 0.0 && field(&finned, "roll") < 0.0);
        assert_eq!(field(&bare, "finYaw"), 0.0);
        assert!(bare.contains("\"finStrips\":[]"));
        assert_eq!(without_drag(&bare), without_drag(&finned));

        // Two sides of turbulent and laminar skin, for the size of the fin.
        let added = field(&finned, "frictionCd") - field(&bare, "frictionCd");
        let share = 0.5 * 1.3 * 1.6 / field(&bare, "area");
        assert!((0.004..0.009).contains(&(added / share)), "{added}");
    }

    #[test]
    fn sideways_results_say_which_angle_they_are_for() {
        // Balanced too far back to fly by itself.
        let json = wing(&WING.replace("cg=0.3", "cg=0.6"), "").expect("should work");
        let sideways = &json[json.find("\"sideways\":").expect("sideways")..];
        assert_eq!(field(sideways, "alpha"), 4.0);
        assert!(sideways.contains("\"steady\":false"));
    }

    #[test]
    fn improving_again_counts_up() {
        assert_eq!(improved_name("NACA 2412"), "NACA 2412 improved");
        assert_eq!(improved_name("NACA 2412 improved"), "NACA 2412 improved 2");
        assert_eq!(
            improved_name("NACA 2412 improved 2"),
            "NACA 2412 improved 3"
        );
    }

    #[test]
    fn an_improved_airfoil_works_like_any_other_file() {
        let json = improved("code=2412", "").expect("should work");
        let (_, text) = json.split_once("\"file\":\"").expect("file");
        let text = text.trim_end_matches("\"}").replace("\\n", "\n");
        let drag = |query: &str, file: &str| {
            let json = airfoil(query, file).expect("should work");
            field(&json, "cl") / field(&json, "cd")
        };
        let air = "&re=1000000&mach=0&alpha=5";
        assert!(drag(air, &text) > 1.2 * drag(&format!("code=2412{air}"), ""));
        assert!(json.contains("\"name\":\"NACA 2412 improved\""));
    }

    #[test]
    fn example_planes_fly_well() {
        for plane in EXAMPLES {
            let (_, values) = plane.split_once("\"values\": {").expect("values");
            let (values, _) = values.split_once('}').expect("end of values");
            let query: String = values
                .chars()
                .filter(|c| !c.is_whitespace() && *c != '"')
                .map(|c| match c {
                    ':' => '=',
                    ',' => '&',
                    c => c,
                })
                .collect();
            assert!(plane.contains("\"fin\": true"));
            let json = wing(&format!("tail=on&fin=on&{query}"), "").expect("should work");
            let bare = wing(&format!("tail=on&{query}"), "").expect("should work");
            assert_eq!(without_drag(&json), without_drag(&bare));
            assert!((0.05..0.15).contains(&field(&json, "yaw")), "{plane}");
            assert!((-0.2..-0.03).contains(&field(&json, "roll")), "{plane}");
            assert!((0.05..0.4).contains(&field(&json, "margin")), "{plane}");
            let steady = &json[json.find("\"steady\":").expect("steady")..];
            assert!(field(steady, "cl") / field(steady, "cd") > 15.0, "{plane}");
            // The plane opens close to its steady flight.
            let mass = Query(&query)
                .number("mass", "Weight", 0.0, 1e6)
                .expect("mass");
            assert!(
                (field(&json, "kilograms") / mass - 1.0).abs() < 0.05,
                "{plane}"
            );
        }
    }
}
