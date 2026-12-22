pub trait Percentage { fn percent_of(self, total: usize) -> f64; }
impl Percentage for usize {
fn percent_of(self, total: usize) -> f64 {
    if total == 0 {
        0.0
    } else {
        self as f64 / total as f64 * 100.0
    }
}
}

#[cfg(test)]
mod tests {
    use super::Percentage;
    #[test]
    fn percentage_handles_empty_denominator() {
        assert_eq!(1usize.percent_of(4), 25.0);
        assert_eq!(0usize.percent_of(0), 0.0);
    }
}
