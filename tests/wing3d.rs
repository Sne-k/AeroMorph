//! Checks the 3D wing solver against theory for simple wings.

use std::f64::consts::PI;

use aeromorph::geometry::Naca4;
use aeromorph::solver::wing3d::{
    Fin, Planform, PreparedWing, Section, Sections, Sideways, Tail, WingSolution, thin_lift,
};

fn prepare(planform: Planform, code: &str) -> PreparedWing {
    let airfoil = Naca4::from_code(code).expect("valid code");
    PreparedWing::new(planform, |x| airfoil.camber_slope(x)).expect("should solve")
}

/// A straight wing with a chord of 1 metre at the middle.
fn planform(aspect_ratio: f64, taper: f64) -> Planform {
    Planform {
        span: aspect_ratio * 0.5 * (1.0 + taper),
        root_chord: 1.0,
        tip_chord: taper,
        sweep: 0.0,
        dihedral: 0.0,
        twist: 0.0,
    }
}

fn solve(planform: Planform, degrees: f64) -> WingSolution {
    prepare(planform, "0012").solve(degrees.to_radians())
}

fn lift_slope(planform: Planform) -> f64 {
    solve(planform, 1.0).cl / 1f64.to_radians()
}

/// 1 is the best a flat wing can do.
fn efficiency(planform: Planform) -> f64 {
    let s = solve(planform, 4.0);
    s.cl * s.cl / (PI * planform.aspect_ratio() * s.induced_cd)
}

#[track_caller]
fn assert_within(actual: f64, expected: f64, share: f64) {
    assert!(
        (actual / expected - 1.0).abs() < share,
        "got {actual}, expected {expected}"
    );
}

#[test]
fn very_long_wings_behave_like_their_airfoil() {
    assert_within(lift_slope(planform(200.0, 1.0)), 2.0 * PI, 0.03);
}

/// Jones's theory for very stubby wings.
#[test]
fn very_stubby_wings_match_slender_wing_theory() {
    assert_within(lift_slope(planform(0.5, 1.0)), 0.5 * PI * 0.5, 0.03);
}

/// Expected values come from a separate lifting-line calculation, which
/// leaves out the front-to-back spread of lift and so differs by a few percent.
#[test]
fn ordinary_wings_are_close_to_lifting_line_theory() {
    for (aspect_ratio, taper, slope, best) in [
        (6.0, 1.0, 4.530, 0.954),
        (8.0, 0.4, 4.979, 0.987),
        (20.0, 1.0, 5.544, 0.861),
    ] {
        let wing = planform(aspect_ratio, taper);
        assert_within(lift_slope(wing), slope, 0.08);
        assert_within(efficiency(wing), best, 0.06);
    }
}

#[test]
fn no_flat_wing_beats_the_ideal() {
    for aspect_ratio in [1.0, 3.0, 8.0, 15.0] {
        for taper in [0.1, 0.4, 0.7, 1.0] {
            let e = efficiency(planform(aspect_ratio, taper));
            assert!((0.8..1.0001).contains(&e), "{aspect_ratio} {taper}: {e}");
        }
    }
}

#[test]
fn neutral_point_is_near_a_quarter_of_the_chord() {
    let wing = prepare(planform(20.0, 1.0), "0012");
    assert_within(wing.neutral_point(), 0.25, 0.03);
}

#[test]
fn shape_changes_have_the_right_effect() {
    let plain = planform(8.0, 1.0);
    let lift = |wing| solve(wing, 4.0).cl;
    assert_eq!(solve(plain, 0.0).cl, 0.0);
    let curved = prepare(plain, "2412").solve(4f64.to_radians()).cl;
    assert!(curved > lift(plain));
    assert!(
        lift(Planform {
            twist: -0.05,
            ..plain
        }) < lift(plain)
    );
    assert!(
        lift(Planform {
            sweep: 0.6,
            ..plain
        }) < lift(plain)
    );
    assert!(
        lift(Planform {
            dihedral: 0.3,
            ..plain
        }) < lift(plain)
    );
}

fn with_tail(wing: Planform, code: &str, tail: Tail) -> PreparedWing {
    let airfoil = Naca4::from_code(code).expect("valid code");
    PreparedWing::with_tail(wing, |x| airfoil.camber_slope(x), tail, |_| 0.0).expect("should solve")
}

/// A tail with a third of the wing's size, level with it.
fn tail(back: f64) -> Tail {
    let mut planform = planform(4.0, 1.0);
    planform.span /= 2.0;
    planform.root_chord /= 2.0;
    planform.tip_chord /= 2.0;
    Tail {
        planform,
        back,
        height: 0.0,
        incidence: 0.0,
    }
}

/// Thin airfoil theory, integrated here for the centre line of a NACA 2412.
#[test]
fn curved_airfoil_tips_nose_down_as_theory_says() {
    let airfoil = Naca4::from_code("2412").expect("valid code");
    let steps = 20_000;
    let theory: f64 = (0..steps)
        .map(|i| PI * (f64::from(i) + 0.5) / f64::from(steps))
        .map(|t| airfoil.camber_slope(0.5 * (1.0 - t.cos())) * ((2.0 * t).cos() - t.cos()))
        .sum::<f64>()
        * 0.5
        * PI
        / f64::from(steps);
    let wing = prepare(planform(200.0, 1.0), "2412");
    // About the quarter chord, the moment is the same at any angle.
    for degrees in [0.0f64, 4.0] {
        assert_within(wing.moment(degrees.to_radians(), 0.25), theory, 0.06);
    }
}

#[test]
fn a_tail_far_from_the_wing_works_alone() {
    let wing = planform(8.0, 0.4);
    let mut far = tail(500.0);
    far.height = 500.0;
    let both = with_tail(wing, "0012", far).solve(0.05);
    let alone = prepare(wing, "0012").solve(0.05);
    let share = far.planform.area() / wing.area();
    let small = prepare(far.planform, "0012").solve(0.05);
    assert_within(both.cl, alone.cl + share * small.cl, 1e-3);
    assert_within(
        both.induced_cd,
        alone.induced_cd + share * small.induced_cd,
        1e-2,
    );
}

/// Every drop in lift along the wing leaves a vortex behind. Far back, the one at a
/// distance y from the middle and its mirror image push the air there down at
/// drop / (pi y), which can be added up by hand.
#[test]
fn the_wing_pushes_air_down_onto_the_tail() {
    let wing = planform(8.0, 0.4);
    let mut small = tail(400.0);
    small.planform.span = 0.6;
    small.planform.root_chord = 0.15;
    small.planform.tip_chord = 0.15;
    let alpha = 0.05;
    let solution = with_tail(wing, "0012", small).solve(alpha);
    let alone = prepare(small.planform, "0012").solve(alpha);
    let lift = |s: &[aeromorph::solver::wing3d::Strip]| -> f64 {
        s.iter()
            .map(|s| s.cl * s.chord * (s.edges[1] - s.edges[0]))
            .sum()
    };
    let felt = alpha * lift(&solution.tail_strips) / lift(&alone.strips);
    let load: Vec<f64> = solution
        .strips
        .iter()
        .map(|s| 0.5 * s.cl * s.chord)
        .collect();
    let outside = load.iter().skip(1).chain(&[0.0]);
    let theory: f64 = solution
        .strips
        .iter()
        .zip(load.iter().zip(outside))
        .map(|(strip, (here, next))| (here - next) / (PI * strip.edges[1]))
        .sum();
    assert_within(alpha - felt, theory, 0.04);
}

/// A tail in the wing's wake must not depend on how it lines up with the grid.
#[test]
fn small_changes_to_the_tail_have_small_effects() {
    let neutral = |span: f64, height: f64| {
        let mut tail = tail(4.0);
        tail.planform.span = span;
        tail.height = height;
        with_tail(planform(8.0, 0.4), "2412", tail).neutral_point()
    };
    let points: Vec<f64> = (0..12)
        .map(|i| neutral(1.8 + 0.02 * f64::from(i), 0.0))
        .collect();
    let steps: Vec<f64> = points.windows(2).map(|p| p[1] - p[0]).collect();
    let average = steps.iter().sum::<f64>() / steps.len() as f64;
    for step in steps {
        assert_within(step, average, 0.25);
    }
    assert_within(neutral(2.0, 0.01), neutral(2.0, 0.0), 0.01);
}

#[test]
fn balance_and_stability_agree() {
    let mut tail = tail(3.0);
    tail.incidence = -0.02;
    let plane = with_tail(planform(8.0, 0.4), "2412", tail);
    let neutral = plane.neutral_point();
    assert!(neutral > prepare(planform(8.0, 0.4), "2412").neutral_point() + 0.1);
    // About the neutral point the moment does not change with the angle.
    let change = |back| plane.moment(0.02, back) - plane.moment(0.0, back);
    assert!(change(neutral).abs() < 0.02 * change(neutral - 0.1).abs());
    assert!(change(neutral - 0.1) < 0.0 && change(neutral + 0.1) > 0.0);

    let back = neutral - 0.1;
    let angle = plane.balanced_angle(back).expect("balances");
    assert!(plane.moment(angle, back).abs() < 1e-9);
    assert!(plane.solve(angle).cl > 0.0);
    // Pointing the tail further down raises the nose.
    tail.incidence = -0.025;
    let raised = with_tail(planform(8.0, 0.4), "2412", tail);
    assert!(raised.balanced_angle(back).expect("balances") > angle);
}

// ---- slipping sideways. Positive slip: air from the right. Positive side force: to the
// right. Positive roll: right wing down. Positive yaw: nose right, here into the wind.

fn sideways(wing: &PreparedWing, degrees: f64, back: f64) -> Sideways {
    let result = wing.sideways(degrees.to_radians(), back);
    result.expect("should solve")
}

fn fin(back: f64, base: f64) -> Fin {
    Fin {
        height: 1.0,
        root_chord: 0.5,
        tip_chord: 0.5,
        sweep: 0.0,
        back,
        base,
    }
}

/// Lift per radian of a flat rectangular wing by Helmbold's formula.
fn helmbold(aspect_ratio: f64) -> f64 {
    2.0 * PI * aspect_ratio / (2.0 + (aspect_ratio * aspect_ratio + 4.0).sqrt())
}

/// With no body to stand on, both ends of the fin are free, so it acts as a wing with
/// its own height as span, not twice that.
#[test]
fn a_fin_on_its_own_pushes_like_a_small_wing() {
    let wing = planform(8.0, 1.0);
    for height in [0.5, 1.0, 2.0] {
        let far = Fin {
            height,
            ..fin(400.0, 400.0)
        };
        let result = sideways(&prepare(wing, "0012").with_fin(far), 0.0, 0.25);
        let push = -result.fin.side_force * wing.area() / far.area();
        assert_within(push, helmbold(far.aspect_ratio()), 0.08);
        // The same surface lying flat, solved the way wings are in straight flight.
        let flat = Planform {
            span: height,
            root_chord: 0.5,
            tip_chord: 0.5,
            ..wing
        };
        assert_within(push, lift_slope(flat), 0.01);
    }
}

#[test]
fn fin_yaw_and_roll_are_its_push_times_its_distance() {
    let wing = planform(8.0, 1.0);
    let (back, balance) = (6.0, 0.25);
    let plane = prepare(wing, "0012").with_fin(fin(back, 0.0));
    let push = sideways(&plane, 0.0, balance).fin;
    assert!(push.side_force < 0.0 && push.yaw > 0.0 && push.roll < 0.0);
    // The push acts about a quarter of the way back, a little further forward on a low fin.
    let arm = -push.yaw * wing.span / push.side_force;
    assert!((back - balance..back - balance + 0.13).contains(&arm));
    assert_within(arm, back + 0.25 * 0.5 - balance, 0.01);
    let height = push.roll * wing.span / push.side_force;
    assert_within(height, 0.5, 0.05);
    // Moving the balance point back shortens the arm by the same amount.
    let later = sideways(&plane, 0.0, balance + 1.0).fin;
    let lost = (push.yaw - later.yaw) * wing.span;
    assert!((lost + push.side_force).abs() < 1e-9);
}

/// Lifting-line theory for a rectangular wing whose right half meets the air at `angle`
/// and whose left half meets it at the opposite angle. Solved with a sine series.
fn lifting_line_roll(aspect_ratio: f64, angle: f64) -> f64 {
    const TERMS: usize = 60;
    let mu = 2.0 * PI / (4.0 * aspect_ratio);
    let mut rows: Vec<Vec<f64>> = (0..TERMS)
        .map(|i| {
            let theta = (i as f64 + 0.5) * 0.5 * PI / TERMS as f64;
            let term = |k: usize| {
                let n = 2.0 * (k as f64 + 1.0);
                (n * theta).sin() * (mu * n / theta.sin() + 1.0)
            };
            (0..TERMS).map(term).chain([mu * angle]).collect()
        })
        .collect();
    -PI * aspect_ratio * eliminate(&mut rows)[0] / 4.0
}

/// Solves equations whose right-hand sides are the last column.
fn eliminate(rows: &mut [Vec<f64>]) -> Vec<f64> {
    let n = rows.len();
    for col in 0..n {
        let pivot = (col..n)
            .max_by(|&i, &j| rows[i][col].abs().total_cmp(&rows[j][col].abs()))
            .expect("rows left");
        rows.swap(col, pivot);
        let (done, below) = rows.split_at_mut(col + 1);
        for row in below {
            let factor = row[col] / done[col][col];
            for (value, above) in row[col..].iter_mut().zip(&done[col][col..]) {
                *value -= factor * above;
            }
        }
    }
    let mut answer = vec![0.0; n];
    for row in (0..n).rev() {
        let known: f64 = (row + 1..n).map(|k| rows[row][k] * answer[k]).sum();
        answer[row] = (rows[row][n] - known) / rows[row][row];
    }
    answer
}

/// Lifting-line theory leaves out the front-to-back spread of lift. Here each half works
/// like a separate shorter wing, so that matters more than for lift: about 14% for an
/// aspect ratio of 6, shrinking for longer wings.
#[test]
fn dihedral_rolls_the_plane_out_of_a_slip() {
    let dihedral = 0.05;
    let roll = |aspect_ratio: f64| {
        let wing = Planform {
            dihedral,
            ..planform(aspect_ratio, 1.0)
        };
        sideways(&prepare(wing, "0012"), 0.0, 0.25).total().roll
    };
    for (aspect_ratio, share) in [(6.0, 0.15), (10.0, 0.10), (20.0, 0.05)] {
        let theory = lifting_line_roll(aspect_ratio, dihedral);
        assert!(theory < 0.0);
        assert_within(roll(aspect_ratio), theory, share);
        // The long-wing limit is the most that dihedral can do.
        assert!(roll(aspect_ratio) > -2.0 * PI * dihedral / 4.0);
    }
}

/// An estimate after Weissinger for straight, untapered wings: the vortices along the
/// surface give 1.5 / (2 x aspect ratio), and the bent wake takes off 0.05, the correction
/// described in NACA TN 3605. For longer wings the two nearly cancel and agree less well.
#[test]
fn flat_wings_that_lift_also_roll_out_of_a_slip() {
    for aspect_ratio in [2.0, 3.0, 4.0, 6.0] {
        let wing = prepare(planform(aspect_ratio, 1.0), "0012");
        let theory = -1.5 / (2.0 * aspect_ratio) + 0.05;
        let ratio = sideways(&wing, 4.0, 0.25).total().roll / wing.solve(4f64.to_radians()).cl;
        assert_within(ratio, theory, 0.1);
    }
}

/// On a very long swept wing, each half's lift grows with the air speed square to it.
/// It acts about a quarter of the span from the middle.
#[test]
fn sweep_rolls_the_plane_out_of_a_slip() {
    for sweep in [-0.5f64, 0.5] {
        let long = Planform {
            sweep,
            ..planform(100.0, 1.0)
        };
        let wing = prepare(long, "0012");
        let ratio = sideways(&wing, 4.0, 0.0).total().roll / wing.solve(4f64.to_radians()).cl;
        assert_within(ratio, -0.25 * sweep.tan(), 0.05);
    }
}

#[test]
fn a_flat_wing_without_lift_feels_no_slip() {
    let total = sideways(&prepare(planform(6.0, 1.0), "0012"), 0.0, 0.25).total();
    assert!(total.roll.abs() + total.yaw.abs() + total.side_force.abs() < 1e-12);
}

#[test]
fn a_fin_changes_nothing_in_straight_flight() {
    let bare = with_tail(planform(8.0, 0.4), "2412", tail(4.0));
    let finned = bare.clone().with_fin(fin(4.0, 0.0));
    assert_eq!(bare.solve(0.05), finned.solve(0.05));
    assert_eq!(bare.moment(0.05, 0.3), finned.moment(0.05, 0.3));
    assert_eq!(bare.neutral_point(), finned.neutral_point());
}

/// A tail at the foot of the fin keeps air from slipping round its end, which makes the
/// fin work better. Halfway up it does little. Nothing may jump as the tail moves.
#[test]
fn the_tail_helps_the_fin_smoothly() {
    let wing = planform(8.0, 0.4);
    let push = |height: f64| {
        let mut tail = tail(4.0);
        tail.height = height;
        let plane = with_tail(wing, "0012", tail).with_fin(fin(4.0, 0.0));
        -sideways(&plane, 0.0, 0.3).fin.side_force
    };
    let alone = prepare(wing, "0012").with_fin(fin(4.0, 0.0));
    let alone = -sideways(&alone, 0.0, 0.3).fin.side_force;
    let pushes: Vec<f64> = (-4..=12).map(|i| push(0.05 * f64::from(i))).collect();
    for pair in pushes.windows(2) {
        assert_within(pair[1], pair[0], 0.05);
    }
    assert!(push(0.0) > 1.08 * alone && push(0.0) < 1.4 * alone);
    assert_within(push(0.5), alone, 0.03);
}

type Vector = [f64; 3];

fn plus(a: Vector, b: Vector, k: f64) -> Vector {
    [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]]
}

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The air pushed at `p` by a straight vortex of strength 1 from `a` to `b`.
fn vortex(p: Vector, a: Vector, b: Vector) -> Vector {
    let (from_a, from_b, along) = (plus(p, a, -1.0), plus(p, b, -1.0), plus(b, a, -1.0));
    let around = cross(from_a, from_b);
    let size2 = dot(around, around);
    if size2 < 1e-16 {
        return [0.0; 3];
    }
    let k = dot(along, from_a) / dot(from_a, from_a).sqrt()
        - dot(along, from_b) / dot(from_b, from_b).sqrt();
    plus([0.0; 3], around, 0.25 * k / (PI * size2))
}

/// Both halves of a flat, thin wing and a fin, solved in one go in air that really comes
/// from the side. Nothing here assumes that the slip is small or mirrors one half.
/// Gives side force, roll and yaw.
fn whole_plane(wing: &Planform, fin: &Fin, alpha: f64, slip: f64, back: f64) -> Vector {
    const ROWS: usize = 8;
    const FAR: f64 = 1e5;
    let air = [
        alpha.cos() * slip.cos(),
        -slip.sin(),
        alpha.sin() * slip.cos(),
    ];
    // Corners of the path of each vortex, its middle, its checkpoint and what is square
    // to the surface there.
    let mut cells: Vec<([Vector; 6], Vector, Vector, Vector)> = Vec::new();
    let mut add = |point: &dyn Fn(f64, f64) -> Vector, place: &dyn Fn(f64) -> f64, square, i, j| {
        let along = |part: f64| (i as f64 + part) / ROWS as f64;
        let [inner, middle, outer] = [0.0, 0.5, 1.0].map(|part| place(j as f64 + part));
        let (leave_in, leave_out) = (point(1.0, inner), point(1.0, outer));
        let away = [FAR * slip.cos(), -FAR * slip.sin(), 0.0];
        let path = [
            plus(leave_in, away, 1.0),
            leave_in,
            point(along(0.25), inner),
            point(along(0.25), outer),
            leave_out,
            plus(leave_out, away, 1.0),
        ];
        let control = point(along(0.75), middle);
        cells.push((path, point(along(0.25), middle), control, square));
    };
    let wing_point = |along: f64, y: f64| {
        let [x, _, z] = wing.point(along, y.abs());
        [x, y, z]
    };
    let (sin, cos) = wing.dihedral.sin_cos();
    for i in 0..ROWS {
        for j in 0..48 {
            let place = |j: f64| 0.5 * wing.span * (PI * (j - 24.0) / 48.0).sin();
            let side = if j < 24 { -1.0 } else { 1.0 };
            add(&wing_point, &place, [0.0, -side * sin, cos], i, j);
        }
        for j in 0..12 {
            let place = |j: f64| 0.5 * fin.height * (1.0 - (PI * j / 12.0).cos());
            let point = |along: f64, up: f64| fin.point(along, up);
            add(&point, &place, [0.0, -1.0, 0.0], i, j);
        }
    }
    let push = |p: Vector, path: &[Vector; 6]| {
        path.windows(2).fold([0.0; 3], |sum, ends| {
            plus(sum, vortex(p, ends[0], ends[1]), 1.0)
        })
    };
    let mut rows: Vec<Vec<f64>> = cells
        .iter()
        .map(|(_, _, control, square)| {
            let pushes = cells
                .iter()
                .map(|from| dot(push(*control, &from.0), *square));
            pushes.chain([-dot(air, *square)]).collect()
        })
        .collect();
    let strengths = eliminate(&mut rows);
    let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
    let mut load = |at: Vector, by: Vector| {
        force = plus(force, by, 1.0);
        moment = plus(moment, cross(plus(at, [back, 0.0, 0.0], -1.0), by), 1.0);
    };
    for ((path, middle, _, square), strength) in cells.iter().zip(&strengths) {
        let felt = cells
            .iter()
            .zip(&strengths)
            .fold(air, |sum, (from, k)| plus(sum, push(*middle, &from.0), *k));
        let along = plus(path[3], path[2], -1.0);
        load(*middle, plus([0.0; 3], cross(felt, along), *strength));
        for k in [1, 3] {
            let by = strength * dot(cross(air, plus(path[k + 1], path[k], -1.0)), *square);
            let halfway = plus(plus([0.0; 3], path[k], 0.5), path[k + 1], 0.5);
            load(halfway, plus([0.0; 3], *square, by));
        }
    }
    let size = 0.5 * wing.area();
    let (roll, yaw) = (-moment[0], -moment[2]);
    [
        force[1] / size,
        (roll * alpha.cos() + yaw * alpha.sin()) / (size * wing.span),
        (yaw * alpha.cos() - roll * alpha.sin()) / (size * wing.span),
    ]
}

/// Also shows that opposite slips have opposite results, and that no slip has none.
#[test]
fn half_a_plane_gives_the_same_answer_as_a_whole_one() {
    let wing = Planform {
        sweep: 0.35,
        dihedral: 0.06,
        ..planform(6.0, 0.6)
    };
    // High enough for the wing's wake not to touch the fin, since it is not blurred here.
    let fin = Fin {
        sweep: 0.4,
        tip_chord: 0.3,
        ..fin(3.5, 0.8)
    };
    let (alpha, back, slip) = (0.08, 0.6, 0.01);
    let whole = |slip| whole_plane(&wing, &fin, alpha, slip, back);
    let (right, left) = (whole(slip), whole(-slip));
    assert!(whole(0.0).iter().all(|x| x.abs() < 1e-9));
    for (a, b) in right.iter().zip(left) {
        assert!((a + b).abs() < 1e-9, "{a} {b}");
    }
    let half = prepare(wing, "0012").with_fin(fin);
    let half = sideways(&half, alpha.to_degrees(), back).total();
    for (a, b) in right.iter().zip([half.side_force, half.roll, half.yaw]) {
        println!("whole {:.5}, half {b:.5}", a / slip);
        assert_within(b, a / slip, 0.01);
    }
}

#[test]
fn thin_lift_matches_the_solver_for_a_very_long_wing() {
    let airfoil = Naca4::from_code("4412").expect("valid code");
    for degrees in [-2.0, 0.0, 4.0] {
        let alpha = f64::to_radians(degrees);
        let expected = thin_lift(|x| airfoil.camber_slope(x), alpha);
        let actual = prepare(planform(2000.0, 1.0), "4412").solve(alpha).cl;
        assert!((actual - expected).abs() < 0.015, "{actual} {expected}");
    }
}

#[test]
fn strips_lift_like_the_airfoils_they_are_given() {
    let real = Section {
        slope: 0.9,
        extra: 0.05,
    };
    let sections = Sections {
        wing: real,
        ..Sections::THIN
    };
    let alpha = 4f64.to_radians();
    let long = prepare(planform(2000.0, 1.0), "0012");
    let corrected = long.with_sections(sections).expect("should solve");
    assert_within(
        corrected.solve(alpha).cl,
        0.9 * long.solve(alpha).cl + 0.05,
        0.002,
    );

    // On an ordinary wing the wake takes part of the change back: by lifting-line theory,
    // one over the lift slope grows by the same amount for any aspect ratio.
    let short = prepare(planform(8.0, 0.4), "0012");
    let sections = Sections {
        wing: Section { extra: 0.0, ..real },
        ..Sections::THIN
    };
    let slope = |wing: &PreparedWing| wing.solve(0.01).cl / 0.01;
    let corrected = short.with_sections(sections).expect("should solve");
    let expected = 1.0 / slope(&short) + (1.0 / 0.9 - 1.0) / (2.0 * PI);
    assert_within(1.0 / slope(&corrected), expected, 0.005);
}

#[test]
fn a_weaker_fin_airfoil_pushes_less_in_a_slip() {
    let plane = prepare(planform(8.0, 0.6), "0012").with_fin(fin(4.0, 0.0));
    let weaker = Sections {
        fin: Section {
            slope: 0.9,
            extra: 0.0,
        },
        ..Sections::THIN
    };
    let weaker = plane.with_sections(weaker).expect("should solve");
    let push = |plane: &PreparedWing| sideways(plane, 2.0, 0.3).fin.side_force;
    let share = push(&weaker) / push(&plane);
    assert!((0.9..0.98).contains(&share), "{share}");
}

#[test]
fn fitting_finds_the_line() {
    let pairs = [0.0, 0.3, 0.5].map(|thin| [thin, 0.95 * thin + 0.02]);
    let fit = Section::fitted(&pairs);
    assert!((fit.slope - 0.95).abs() < 1e-12 && (fit.extra - 0.02).abs() < 1e-12);
}
