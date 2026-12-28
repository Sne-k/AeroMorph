//! Finds a better version of an airfoil: more lift for its drag, without making it
//! thinner, wavier, or much keener to tip nose-down.
//!
//! The method comes from the airfoil optimisation project
//! (<https://github.com/Sne-k/airfoil-geometry-optimization>). A neural network
//! judges tens of thousands of shapes, and only the most promising are worked out
//! properly. There XFOIL did that; here AeroMorph's own calculation does.

pub mod cst;
pub mod network;
pub mod rating;

use cst::{Limits, SIZE, Weights};
use network::Network;
use rating::Rating;

/// How far any of the shape numbers may move from the original.
const MAX_CHANGE: f64 = 0.08;
/// How much further from zero the moment at zero degrees may get.
const MOMENT_ROOM: f64 = 0.05;
/// A larger miss means the 14 numbers cannot describe the airfoil.
const MAX_MISS: f64 = 0.004;
/// Searches run side by side, each from other random shapes.
const SEARCHES: [u64; 4] = [1, 2, 3, 4];
const POPULATION: usize = 100;
const GENERATIONS: usize = 150;
/// How often the group is noted down for the final choice. The last one alone would
/// be nearly identical shapes.
const NOTED_EVERY: usize = 30;
/// Shapes worked out properly at the end, and how much they must differ.
const CANDIDATES: usize = 20;
const DIFFERENCE: f64 = 0.01;
/// Nine in ten of the best designs for the training airfoils have the network and
/// AeroMorph's own calculation closer together than this.
const USUAL_GAP: f64 = 0.15;

pub struct Improvement {
    /// The original, as the search describes it.
    pub original: Weights,
    pub weights: Weights,
    pub before: Rating,
    pub after: Rating,
    /// What the network expects, which was trained on XFOIL.
    pub expected_before: f64,
    pub expected_after: f64,
    /// The most similar airfoil the network learned from, and how far away it is.
    pub nearest: &'static str,
    pub distance: f64,
    /// Whether the network and AeroMorph's calculation disagree more than usual.
    pub doubtful: bool,
}

/// Improves the airfoil with this outline (see [`cst::fit`] for its layout), or
/// explains why it cannot. The same outline always gives the same answer.
pub fn improve(outline: &[crate::geometry::Point]) -> Result<Improvement, String> {
    const ODD: &str =
        "This shape is too unusual to describe with the 14 numbers the search works with.";
    let (original, miss) = cst::fit(outline).ok_or(ODD)?;
    if miss > MAX_MISS {
        return Err(ODD.to_string());
    }
    let network = Network::load();
    let mut known = network::known();
    let distance = |shape: &Weights| network.distance(shape, &original);
    known.sort_by(|a, b| distance(&a.shape).total_cmp(&distance(&b.shape)));
    let (nearest, distance) = (known[0].name, distance(&known[0].shape));
    if distance > network::MAX_DISTANCE {
        return Err(format!(
            "This airfoil is too different from the 24 the neural network learned from, so its advice could not be trusted. The most similar one is {nearest}, at a distance of {distance:.1}, and the limit is {:.1}.",
            network::MAX_DISTANCE
        ));
    }
    let before = rating::rate(&original).ok_or(
        "The original airfoil could not be worked out, so there is nothing to compare with.",
    )?;

    let task = Task {
        network: &network,
        limits: Limits::new(&original),
        moment: MomentGuide::new(&original, before.moment).ok_or(ODD)?,
        original,
    };
    let starts: Vec<Weights> = known[..3].iter().map(|k| k.best).collect();
    let mut found: Vec<(f64, Weights)> = in_parallel(&SEARCHES, |&seed| task.search(seed, &starts))
        .into_iter()
        .flatten()
        .collect();
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut candidates: Vec<(f64, Weights)> = Vec::new();
    for (expected, shape) in found {
        let differs = |other: &(f64, Weights)| {
            let square: f64 = (0..SIZE).map(|i| (other.1[i] - shape[i]).powi(2)).sum();
            square.sqrt() >= DIFFERENCE
        };
        if candidates.len() < CANDIDATES && candidates.iter().all(differs) {
            candidates.push((expected, shape));
        }
    }

    let ratings = in_parallel(&candidates, |(_, shape)| rating::rate(shape));
    let usable = ratings.iter().flatten().count();
    if usable * 2 < candidates.len() || candidates.is_empty() {
        return Err("The network's suggestions mostly could not be confirmed by AeroMorph's own calculation, so none is shown.".to_string());
    }
    let expected_before = network.predict(&original);
    let both = |expected: f64, rating: &Rating| {
        expected / expected_before + rating.score() / before.score()
    };
    let (expected_after, weights, after) = candidates
        .iter()
        .zip(ratings)
        .filter_map(|((expected, shape), rating)| Some((*expected, *shape, rating?)))
        .filter(|(_, _, rating)| rating.moment.abs() <= task.moment.limit)
        .filter(|(_, _, rating)| rating.score() > 1.01 * before.score())
        // The network only knows the average, which can hide a loss in disturbed air.
        .filter(|(_, _, rating)| rating.disturbed >= before.disturbed)
        // The network and the calculation have different blind spots, so both count.
        .max_by(|a, b| both(a.0, &a.2).total_cmp(&both(b.0, &b.2)))
        .ok_or("The search found no shape that AeroMorph's own calculation rates as better on average without losing out in disturbed air. That does not prove there is none.")?;
    Ok(Improvement {
        original,
        weights,
        before,
        after,
        expected_before,
        expected_after,
        nearest,
        distance,
        doubtful: (expected_after / after.score() - 1.0).abs() > USUAL_GAP,
    })
}

/// The shape `part` of the way from one to another. The 14 numbers scale the surface
/// heights directly, so this moves every point of the skin along a straight line.
pub fn blend(from: &Weights, to: &Weights, part: f64) -> Weights {
    std::array::from_fn(|i| from[i] + part * (to[i] - from[i]))
}

/// Steps from one shape to the other when morphing, not counting the start.
pub const MORPH_STEPS: usize = 20;

/// The ratings of shapes evenly spaced along the way from one to another, both included.
/// `None` where a shape could not be worked out.
pub fn morph(from: &Weights, to: &Weights) -> Vec<Option<Rating>> {
    let steps: Vec<usize> = (0..=MORPH_STEPS).collect();
    in_parallel(&steps, |&i| {
        rating::rate(&blend(from, to, i as f64 / MORPH_STEPS as f64))
    })
}

/// A quick estimate of the moment at zero degrees, which depends almost evenly on
/// each of the shape numbers.
struct MomentGuide {
    base: f64,
    slopes: Weights,
    limit: f64,
}

impl MomentGuide {
    fn new(original: &Weights, base: f64) -> Option<Self> {
        const STEP: f64 = 0.02;
        let mut slopes = [0.0; SIZE];
        for (i, slope) in slopes.iter_mut().enumerate() {
            let mut moved = *original;
            moved[i] += STEP;
            *slope = (rating::moment(&moved)? - base) / STEP;
        }
        Some(Self {
            base,
            slopes,
            limit: base.abs() + MOMENT_ROOM,
        })
    }
}

struct Task<'a> {
    network: &'a Network,
    limits: Limits,
    moment: MomentGuide,
    original: Weights,
}

impl Task<'_> {
    fn violation(&self, shape: &Weights) -> f64 {
        let change: f64 = (0..SIZE)
            .map(|i| self.moment.slopes[i] * (shape[i] - self.original[i]))
            .sum();
        // Stay a little inside, since this is an estimate.
        let moment = (self.moment.base + change).abs() - self.moment.limit + 0.002;
        self.limits.violation(shape) + moment.max(0.0)
    }

    /// How good a shape is. Any that breaks the limits ranks below all that do not.
    fn merit(&self, shape: &Weights) -> f64 {
        let violation = self.violation(shape);
        if violation > 0.0 {
            -violation
        } else {
            self.network.predict(shape).max(0.0)
        }
    }

    fn inside(&self, shape: &Weights) -> Weights {
        std::array::from_fn(|i| {
            let middle = self.original[i];
            shape[i].clamp(middle - MAX_CHANGE, middle + MAX_CHANGE)
        })
    }

    /// Differential evolution: shapes are improved by adding differences between
    /// others, so steps shrink by themselves as the group closes in.
    fn search(&self, seed: u64, starts: &[Weights]) -> Vec<(f64, Weights)> {
        let mut random = Random::new(seed);
        let mut group: Vec<(f64, Weights)> = std::iter::once(self.original)
            .chain(starts.iter().map(|s| self.inside(s)))
            .map(|shape| (self.merit(&shape), shape))
            .collect();
        while group.len() < POPULATION {
            // Almost no random shape is smooth enough, so pull it towards the original.
            let step: Weights = std::array::from_fn(|_| MAX_CHANGE * (2.0 * random.next() - 1.0));
            let shape = (0..8)
                .map(|halvings| 0.5_f64.powi(halvings))
                .map(|size| std::array::from_fn(|i| self.original[i] + size * step[i]))
                .find(|shape| self.violation(shape) == 0.0)
                .unwrap_or(std::array::from_fn(|i| self.original[i] + 0.004 * step[i]));
            group.push((self.merit(&shape), shape));
        }
        let mut found = Vec::new();
        for generation in 1..=GENERATIONS {
            let mut ranked: Vec<usize> = (0..POPULATION).collect();
            ranked.sort_by(|&a, &b| group[b].0.total_cmp(&group[a].0));
            for i in 0..POPULATION {
                let leader = group[ranked[random.below(POPULATION / 10)]].1;
                let (a, b) = (
                    group[random.below(POPULATION)].1,
                    group[random.below(POPULATION)].1,
                );
                let strength = 0.4 + 0.5 * random.next();
                let current = group[i].1;
                let always = random.below(SIZE);
                let mut trial = current;
                for (k, value) in trial.iter_mut().enumerate() {
                    if k == always || random.next() < 0.9 {
                        *value += strength * (leader[k] - current[k] + a[k] - b[k]);
                    }
                }
                let trial = self.inside(&trial);
                let merit = self.merit(&trial);
                if merit >= group[i].0 {
                    group[i] = (merit, trial);
                }
            }
            if generation % NOTED_EVERY == 0 {
                found.extend_from_slice(&group);
            }
        }
        found.retain(|(_, shape)| self.violation(shape) == 0.0);
        found
    }
}

/// A small, repeatable source of random numbers (SplitMix64).
struct Random(u64);

impl Random {
    fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x5851_F42D_4C95_7F2D))
    }

    /// From 0 up to 1.
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    fn below(&mut self, count: usize) -> usize {
        (self.next() * count as f64) as usize
    }
}

/// Does the work for every item on a few processor cores, keeping the order.
fn in_parallel<T: Sync, R: Send>(items: &[T], work: impl Fn(&T) -> R + Sync) -> Vec<R> {
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get().min(8));
    let work = &work;
    std::thread::scope(|scope| {
        let running: Vec<_> = items
            .chunks(items.len().div_ceil(workers).max(1))
            .map(|chunk| scope.spawn(move || chunk.iter().map(work).collect::<Vec<_>>()))
            .collect();
        running
            .into_iter()
            .flat_map(|worker| worker.join().expect("a shape should not crash"))
            .collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::airfoil_file::FileAirfoil;
    use crate::geometry::Naca4;

    fn outline(code: &str) -> Vec<crate::geometry::Point> {
        Naca4::from_code(code).expect("code").outline(100)
    }

    #[test]
    fn network_matches_the_original_program() {
        // Worked out by the Python version of the network, with full precision.
        let network = Network::load();
        for (name, expected) in [("NACA 4412", 104.8475), ("SG6043", 125.9286)] {
            let known = network::known();
            let airfoil = known.iter().find(|k| k.name == name).expect("known");
            let got = network.predict(&airfoil.shape);
            assert!((got - expected).abs() < 1e-3, "{name}: {got}");
        }
    }

    #[test]
    fn improves_within_the_limits_and_repeatably() {
        let result = improve(&outline("2412")).expect("should improve");
        assert!(result.after.score() > 1.15 * result.before.score());
        assert!(result.expected_after > 1.2 * result.expected_before);
        assert!(!result.doubtful);
        let (original, _) = cst::fit(&outline("2412")).expect("fit");
        assert_eq!(Limits::new(&original).violation(&result.weights), 0.0);
        for (a, b) in result.weights.iter().zip(original) {
            assert!((a - b).abs() <= MAX_CHANGE + 1e-12);
        }
        assert!(result.after.moment.abs() <= result.before.moment.abs() + MOMENT_ROOM);
        let again = improve(&outline("2412")).expect("should improve");
        assert_eq!(result.weights, again.weights);
    }

    #[test]
    fn thin_back_edges_do_not_fool_the_search() {
        // The joukowski sample comes to a point even more sharply than most.
        let file = FileAirfoil::parse(include_str!("../../joukowski.dat")).expect("file");
        match improve(&file.outline(100)) {
            Ok(result) => assert!(result.after.moment.abs() < 0.3),
            Err(message) => assert!(message.contains("too "), "{message}"),
        }
    }

    #[test]
    fn unfamiliar_shapes_are_refused() {
        let error = improve(&outline("0030")).err().expect("should be refused");
        assert!(error.contains("too different from the 24"), "{error}");
    }

    /// An earlier version offered this shape. XFOIL has it falling from 65 to 49 in
    /// disturbed air, because the slowed air at the back costs it a lot of lift.
    #[test]
    fn a_loss_in_disturbed_air_is_noticed() {
        let known = network::known();
        let original = known
            .iter()
            .find(|k| k.name.contains("398"))
            .expect("known");
        let offered = [
            0.21937, 0.19898, 0.32617, 0.23543, 0.54038, 0.25063, 0.36941, -0.06572, -0.02968,
            -0.06120, -0.12464, -0.00801, 0.00561, 0.00862,
        ];
        let before = rating::rate(&original.shape).expect("original");
        let after = rating::rate(&offered).expect("offered");
        assert!(after.smooth > before.smooth);
        assert!(after.disturbed < before.disturbed);
        match improve(&cst::outline(&original.shape, 100)) {
            Ok(result) => assert!(result.after.disturbed >= result.before.disturbed),
            Err(message) => assert!(message.contains("disturbed air"), "{message}"),
        }
    }

    #[test]
    fn morphing_starts_and_ends_at_the_two_shapes() {
        let (from, _) = cst::fit(&outline("2412")).expect("fit");
        let (to, _) = cst::fit(&outline("4412")).expect("fit");
        let path = morph(&from, &to);
        assert_eq!(path.len(), MORPH_STEPS + 1);
        for (step, shape) in [(0, &from), (MORPH_STEPS, &to)] {
            let expected = rating::rate(shape).expect("rating");
            let got = path[step].expect("rating");
            assert!((got.smooth - expected.smooth).abs() < 1e-6);
            assert!((got.disturbed - expected.disturbed).abs() < 1e-6);
        }
        // Halfway, every point of the skin is halfway too.
        let halfway = cst::outline(&blend(&from, &to, 0.5), 20);
        let ends = cst::outline(&from, 20)
            .into_iter()
            .zip(cst::outline(&to, 20));
        for (p, (a, b)) in halfway.iter().zip(ends) {
            assert!((p.y - 0.5 * (a.y + b.y)).abs() < 1e-12);
        }
    }
}
