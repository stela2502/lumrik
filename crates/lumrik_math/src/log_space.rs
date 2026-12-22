pub struct LogSpace;

impl LogSpace {
    /// Stable log(sum(exp(values))). Empty and all-negative-infinity inputs
    /// return negative infinity; a positive-infinity maximum returns infinity.
    pub fn log_sum_exp(values: &[f64]) -> f64 {
        let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if !max.is_finite() { return max; }
        max + values.iter().map(|x| (x - max).exp()).sum::<f64>().ln()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn stable_extremes() {
        assert_eq!(LogSpace::log_sum_exp(&[]), f64::NEG_INFINITY);
        assert_eq!(LogSpace::log_sum_exp(&[f64::NEG_INFINITY]), f64::NEG_INFINITY);
        assert_eq!(LogSpace::log_sum_exp(&[f64::INFINITY, 0.]), f64::INFINITY);
        assert!((LogSpace::log_sum_exp(&[1000., 1000.]) - (1000. + 2_f64.ln())).abs() < 1e-12);
    }
}
