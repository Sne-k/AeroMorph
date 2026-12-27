//! Smooth curves through, or close to, a list of points.

/// A natural cubic spline.
#[derive(Debug, Clone)]
pub struct Spline {
    places: Vec<f64>,
    values: Vec<f64>,
    /// Second derivative at each place.
    bends: Vec<f64>,
}

impl Spline {
    /// The curve that passes exactly through the values. Places must increase,
    /// and there must be at least three.
    pub fn through(places: &[f64], values: Vec<f64>) -> Self {
        Self::fit(places, &values, 0.0)
    }

    /// The smoothest curves whose combined root-mean-square distance from the
    /// points is at most `allowed` (Reinsch's smoothing spline).
    pub fn smooth(places: &[f64], columns: &[Vec<f64>; 2], allowed: f64) -> [Self; 2] {
        let fit = |stiffness: f64| columns.each_ref().map(|c| Self::fit(places, c, stiffness));
        let distance = |curves: &[Self; 2]| {
            let total: f64 = curves
                .iter()
                .zip(columns)
                .flat_map(|(curve, column)| curve.values.iter().zip(column))
                .map(|(a, b)| (a - b).powi(2))
                .sum();
            (total / (2 * places.len()) as f64).sqrt()
        };
        // Stiffer curves stray further, so home in on the stiffest one allowed.
        let (mut low, mut high) = (-60.0, 0.0);
        for _ in 0..40 {
            let middle = 0.5 * (low + high);
            if distance(&fit(f64::exp(middle))) <= allowed {
                low = middle;
            } else {
                high = middle;
            }
        }
        let best = fit(f64::exp(low));
        if distance(&best) <= allowed {
            best
        } else {
            fit(0.0)
        }
    }

    fn fit(places: &[f64], values: &[f64], stiffness: f64) -> Self {
        let n = places.len();
        assert!(n >= 3 && values.len() == n, "a spline needs three points");
        let gaps: Vec<f64> = places.windows(2).map(|p| p[1] - p[0]).collect();
        let inner = n - 2;

        // Each inner place compares the slopes on either side of it.
        let weights = |i: usize| {
            let (a, b) = (1.0 / gaps[i], 1.0 / gaps[i + 1]);
            [a, -a - b, b]
        };
        // A symmetric matrix with two bands beside the diagonal, and the right-hand side.
        let mut bands = vec![[0.0; 3]; inner];
        let mut bends = vec![0.0; inner];
        for i in 0..inner {
            let w = weights(i);
            bands[i][0] =
                (gaps[i] + gaps[i + 1]) / 3.0 + stiffness * w.iter().map(|v| v * v).sum::<f64>();
            if i + 1 < inner {
                let next = weights(i + 1);
                bands[i][1] = gaps[i + 1] / 6.0 + stiffness * (w[1] * next[0] + w[2] * next[1]);
            }
            if i + 2 < inner {
                bands[i][2] = stiffness * w[2] * weights(i + 2)[0];
            }
            bends[i] = (0..3).map(|k| w[k] * values[i + k]).sum();
        }

        // Solve it by elimination, keeping to the bands.
        for i in 0..inner {
            let [diagonal, first, second] = bands[i];
            let factors = [first / diagonal, second / diagonal];
            if i + 1 < inner {
                bands[i + 1][0] -= factors[0] * first;
                bands[i + 1][1] -= factors[0] * second;
                bends[i + 1] -= factors[0] * bends[i];
            }
            if i + 2 < inner {
                bands[i + 2][0] -= factors[1] * second;
                bends[i + 2] -= factors[1] * bends[i];
            }
        }
        for i in (0..inner).rev() {
            let known: f64 = (1..3)
                .filter(|k| i + k < inner)
                .map(|k| bands[i][k] * bends[i + k])
                .sum();
            bends[i] = (bends[i] - known) / bands[i][0];
        }

        let mut values = values.to_vec();
        for (i, bend) in bends.iter().enumerate() {
            for (k, weight) in weights(i).into_iter().enumerate() {
                values[i + k] -= stiffness * weight * bend;
            }
        }
        bends.insert(0, 0.0);
        bends.push(0.0);
        Self {
            places: places.to_vec(),
            values,
            bends,
        }
    }

    pub fn at(&self, place: f64) -> f64 {
        let i = self
            .places
            .partition_point(|&p| p <= place)
            .clamp(1, self.places.len() - 1)
            - 1;
        let gap = self.places[i + 1] - self.places[i];
        let b = (place - self.places[i]) / gap;
        let a = 1.0 - b;
        a * self.values[i]
            + b * self.values[i + 1]
            + ((a.powi(3) - a) * self.bends[i] + (b.powi(3) - b) * self.bends[i + 1]) * gap * gap
                / 6.0
    }

    pub fn places(&self) -> &[f64] {
        &self.places
    }

    pub fn values(&self) -> &[f64] {
        &self.values
    }

    /// The last place.
    pub fn end(&self) -> f64 {
        self.places[self.places.len() - 1]
    }
}
