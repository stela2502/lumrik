pub struct MultipleTesting;

impl MultipleTesting {
    /// Benjamini–Hochberg adjusted p-values in original input order.
    /// Expects valid p-values in [0, 1].
    pub fn benjamini_hochberg(p: &[f64]) -> Vec<f64> {
        let m = p.len();
        let mut order: Vec<_> = (0..m).collect();
        order.sort_by(|&a, &b| p[a].total_cmp(&p[b]));
        let mut out = vec![1.0; m];
        let mut prev = 1.0_f64;
        for (rank, &i) in order.iter().enumerate().rev() {
            prev = (p[i] * m as f64 / (rank + 1) as f64).min(prev).min(1.0);
            out[i] = prev;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn order_ties_and_empty() {
        let q = MultipleTesting::benjamini_hochberg(&[0.04, 0.01, 0.04, 0.9]);
        for (a, b) in q.iter().zip([0.04 * 4. / 3., 0.04, 0.04 * 4. / 3., 0.9]) {
            assert!((a - b).abs() < 1e-12);
        }
        assert!(MultipleTesting::benjamini_hochberg(&[]).is_empty());
    }
}
