//! The neural network that judges a shape at once, from the airfoil optimisation
//! project (<https://github.com/Sne-k/airfoil-geometry-optimization>).
//!
//! Five small networks learned from 10,341 designs analysed with XFOIL at a Reynolds
//! number of one million. They predict the best lift-to-drag ratio over all angles,
//! averaged over natural flow and flow made turbulent 5% of the way back.

use super::cst::{SIZE, Weights};

const LAYERS: [usize; 5] = [SIZE, 128, 128, 64, 1];
const NETWORKS: usize = 5;
/// The furthest a training airfoil is from its nearest neighbour. Beyond that the
/// networks are guessing.
pub const MAX_DISTANCE: f64 = 5.776;

pub struct Network {
    mean: Weights,
    scale: Weights,
    /// Biases, then one row of weights per input, for each layer of each network.
    numbers: Vec<f32>,
}

/// One of the airfoils the networks learned from.
pub struct Known {
    pub name: &'static str,
    pub shape: Weights,
    /// The best design found for it.
    pub best: Weights,
}

impl Network {
    pub fn load() -> Self {
        let numbers: Vec<f32> = include_bytes!("data/network.bin")
            .chunks_exact(4)
            .map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]]))
            .collect();
        Self {
            mean: std::array::from_fn(|i| numbers[i].into()),
            scale: std::array::from_fn(|i| numbers[SIZE + i].into()),
            numbers: numbers[2 * SIZE..].to_vec(),
        }
    }

    pub fn predict(&self, shape: &Weights) -> f64 {
        let input: Vec<f32> = (0..SIZE)
            .map(|i| ((shape[i] - self.mean[i]) / self.scale[i]) as f32)
            .collect();
        let mut rest = &self.numbers[..];
        let mut total = 0.0;
        for _ in 0..NETWORKS {
            let mut values = input.clone();
            for (layer, &outputs) in LAYERS[1..].iter().enumerate() {
                let (biases, after) = rest.split_at(outputs);
                let (weights, after) = after.split_at(outputs * values.len());
                rest = after;
                let mut sums = biases.to_vec();
                // Row by row of the input, which lets the compiler do several sums at once.
                for (&value, row) in values.iter().zip(weights.chunks_exact(outputs)) {
                    if value != 0.0 {
                        for (sum, weight) in sums.iter_mut().zip(row) {
                            *sum += value * weight;
                        }
                    }
                }
                if layer < LAYERS.len() - 2 {
                    for sum in &mut sums {
                        *sum = sum.max(0.0);
                    }
                }
                values = sums;
            }
            total += f64::from(values[0]);
        }
        total / NETWORKS as f64
    }

    /// How far apart two shapes are, in the units of the trust check.
    pub fn distance(&self, a: &Weights, b: &Weights) -> f64 {
        (0..SIZE)
            .map(|i| ((a[i] - b[i]) / self.scale[i]).powi(2))
            .sum::<f64>()
            .sqrt()
    }
}

/// All training airfoils.
pub fn known() -> Vec<Known> {
    include_str!("data/training.csv")
        .lines()
        .map(|line| {
            let mut words = line.split(',');
            let name = words.next().unwrap_or("");
            let numbers: Vec<f64> = words.filter_map(|w| w.parse().ok()).collect();
            Known {
                name,
                shape: std::array::from_fn(|i| numbers[i]),
                best: std::array::from_fn(|i| numbers[SIZE + i]),
            }
        })
        .collect()
}
