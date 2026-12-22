/// Centered sums for a two-pass, allocation-free Pearson calculation.
#[derive(Debug, Clone, Copy)]
pub struct Correlation {
    xx: f64,
    yy: f64,
    xy: f64,
}

impl Correlation {
    /// Both f32 and f64 inputs are accumulated in f64.
    pub fn from_slices<T: Copy + Into<f64>>(x: &[T], y: &[T]) -> Option<Self> {
        if x.len() != y.len() || x.is_empty() {
            return None;
        }
        let n = x.len() as f64;
        let mx = x.iter().copied().map(|v| -> f64 { v.into() }).sum::<f64>() / n;
        let my = y.iter().copied().map(|v| -> f64 { v.into() }).sum::<f64>() / n;
        let mut result = Self { xx: 0.0, yy: 0.0, xy: 0.0 };
        for (&a, &b) in x.iter().zip(y) {
            let dx = a.into() - mx;
            let dy = b.into() - my;
            result.xx += dx * dx;
            result.yy += dy * dy;
            result.xy += dx * dy;
        }
        Some(result)
    }

    /// Undefined for zero variance. Non-finite observations propagate NaN.
    pub fn coefficient(&self) -> Option<f64> {
        let denominator = (self.xx * self.yy).sqrt();
        if denominator == 0.0 { None } else { Some(self.xy / denominator) }
    }

    /// Pearson for finite, non-degenerate vectors.
    pub fn pearson<T: Copy + Into<f64>>(x: &[T], y: &[T]) -> Option<f64> {
        Self::from_slices(x, y)?.coefficient().filter(|r| r.is_finite())
    }

    /// Legacy clustering convention: zero for undefined variance or shape.
    /// Non-finite observations still propagate NaN.
    pub fn pearson_or_zero<T: Copy + Into<f64>>(x: &[T], y: &[T]) -> f64 {
        Self::from_slices(x, y).and_then(|s| s.coefficient()).unwrap_or(0.0)
    }
}

/// Online centered covariance and variance, mergeable without storing observations.
#[derive(Debug, Default, Clone, Copy)]
pub struct PearsonAccumulator {
    n: usize,
    mean_x: f64,
    mean_y: f64,
    xx: f64,
    yy: f64,
    xy: f64,
}

impl PearsonAccumulator {
    pub fn push(&mut self, x: f64, y: f64) {
        self.n += 1;
        let dx = x - self.mean_x;
        let dy = y - self.mean_y;
        self.mean_x += dx / self.n as f64;
        self.mean_y += dy / self.n as f64;
        self.xx += dx * (x - self.mean_x);
        self.yy += dy * (y - self.mean_y);
        self.xy += dx * (y - self.mean_y);
    }

    pub fn merge(&mut self, other: &Self) {
        if other.n == 0 { return; }
        if self.n == 0 { *self = *other; return; }
        let n = self.n + other.n;
        let dx = other.mean_x - self.mean_x;
        let dy = other.mean_y - self.mean_y;
        let weight = other.n as f64 / n as f64;
        let cross = self.n as f64 * weight;
        self.xx += other.xx + dx * dx * cross;
        self.yy += other.yy + dy * dy * cross;
        self.xy += other.xy + dx * dy * cross;
        self.mean_x += dx * weight;
        self.mean_y += dy * weight;
        self.n = n;
    }

    pub fn len(&self) -> usize { self.n }
    pub fn is_empty(&self) -> bool { self.n == 0 }

    pub fn pearson(&self) -> Option<f64> {
        if self.n < 2 || self.xx <= 0.0 || self.yy <= 0.0 { return None; }
        Some((self.xy / (self.xx.sqrt() * self.yy.sqrt())).clamp(-1.0, 1.0))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn batch_precision_and_degenerate_inputs() {
        assert_eq!(Correlation::pearson(&[1_f32, 2., 3.], &[3_f32, 2., 1.]), Some(-1.0));
        assert_eq!(Correlation::pearson(&[1., 2., 3.], &[2., 4., 6.]), Some(1.0));
        assert_eq!(Correlation::pearson(&[1., 1.], &[2., 3.]), None);
        assert_eq!(Correlation::pearson(&[1.], &[2., 3.]), None);
        assert_eq!(Correlation::pearson_or_zero(&[] as &[f64], &[]), 0.0);
        assert!(Correlation::pearson_or_zero(&[1., f64::NAN], &[2., 3.]).is_nan());
    }

    #[test]
    fn streaming_and_merge_match_batch_with_large_offset() {
        let x = [1e12, 1e12+1., 1e12+2., 1e12+3.];
        let y = [4., 1., 3., 2.];
        let mut a = PearsonAccumulator::default();
        let mut b = PearsonAccumulator::default();
        let mut all = PearsonAccumulator::default();
        for (i, (&x, &y)) in x.iter().zip(&y).enumerate() {
            all.push(x, y);
            if i < 2 { a.push(x, y); } else { b.push(x, y); }
        }
        a.merge(&b);
        let expected = Correlation::pearson(&x, &y).unwrap();
        assert!((a.pearson().unwrap() - expected).abs() < 1e-12);
        assert!((all.pearson().unwrap() - expected).abs() < 1e-12);
        assert_eq!(a.len(), 4);
        let mut empty = PearsonAccumulator::default();
        assert_eq!(empty.pearson(), None);
        empty.merge(&a);
        assert_eq!(empty.pearson(), a.pearson());
    }
}
