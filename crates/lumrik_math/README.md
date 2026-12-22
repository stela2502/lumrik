# lumrik_math

Dependency-free numerical and statistical algorithms shared across Lumrik.
Use this crate for correlation, streaming covariance, multiple-testing correction
and calculations in log space without introducing a numerical framework.

## Installation

For a crate inside the Lumrik workspace:

```toml
[dependencies]
lumrik_math = { path = "../lumrik_math" }
```

For an external project using a released Lumrik version:

```toml
[dependencies]
lumrik_math = { git = "https://github.com/stela2502/lumrik", tag = "v1.6.0" }
```

## Pearson correlation

Compare paired observations, for example expression profiles measured across
the same samples. Both `f32` and `f64` slices are supported; calculations use
`f64` internally without allocating intermediate vectors.

```rust
use lumrik_math::Correlation;

let x = [1.0_f32, 2.0, 3.0];
let y = [3.0_f32, 2.0, 1.0];
assert_eq!(Correlation::pearson(&x, &y), Some(-1.0));

let constant = [1.0_f32; 3];
assert_eq!(Correlation::pearson(&x, &constant), None);
```

`pearson` returns `None` for empty or unequal-length slices, zero variance,
or a non-finite computed coefficient. Observations must already be paired
and appropriately preprocessed.

For algorithms that explicitly treat undefined variance or invalid input shape
as zero correlation, use `Correlation::pearson_or_zero(&x, &constant)`.
This legacy fallback does not suppress NaN from non-finite observations.

`Correlation::from_slices` also exposes the intermediate correlation object;
call its `coefficient()` method to obtain the coefficient without the finite
result filter applied by `pearson`.

## Streaming and parallel Pearson correlation

`PearsonAccumulator` collects paired observations one at a time without storing
the original vectors. Independent batches can be accumulated separately and
merged, making it suitable for streaming files or worker-local calculations.

```rust
use lumrik_math::PearsonAccumulator;

let mut first = PearsonAccumulator::default();
first.push(1.0, 2.0);
first.push(2.0, 4.0);

let mut second = PearsonAccumulator::default();
second.push(3.0, 6.0);
second.push(4.0, 8.0);

first.merge(&second);
assert_eq!(first.len(), 4);
assert!((first.pearson().unwrap() - 1.0).abs() < 1e-12);
```

Merge accumulators rather than averaging correlation coefficients: the merge
accounts for differences in batch means and sizes. The accumulator provides
`len()` and `is_empty()` for tracking observations. Supply finite paired
values; the streaming API does not filter non-finite observations. Correlation
is undefined with fewer than two observations or non-positive variance.

## Benjamini–Hochberg multiple-testing correction

Adjust a family of p-values, for example from differential expression tests.
The returned vector preserves the original input order.

```rust
use lumrik_math::MultipleTesting;

let p = [0.04, 0.01, 0.03, 0.20];
let adjusted = MultipleTesting::benjamini_hochberg(&p);
let expected = [0.05333333333333334, 0.04, 0.05333333333333334, 0.20];
for (actual, expected) in adjusted.iter().zip(expected) {
    assert!((actual - expected).abs() < 1e-12);
}
```

Inputs must be finite p-values between zero and one; the method does not
validate them. Empty input returns an empty vector. Sorting requires
O(n log n) time and O(n) auxiliary memory. The consumer defines the testing
family and significance threshold.

## Stable log-sum-exp

Combine log-likelihoods or log-probabilities without directly exponentiating
large values. This is useful in hidden Markov models and likelihood-based
inference.

```rust
use lumrik_math::LogSpace;

let result = LogSpace::log_sum_exp(&[1000.0, 1000.0]);
assert!((result - (1000.0 + 2.0_f64.ln())).abs() < 1e-12);

assert_eq!(LogSpace::log_sum_exp(&[]), f64::NEG_INFINITY);
```

The algorithm subtracts the maximum before exponentiation. Empty input and
all-negative-infinity input return negative infinity; a positive-infinity
maximum returns positive infinity. NaN inputs are not supported as valid data.

## Design and scope

- No external dependencies.
- Batch Pearson and log-sum-exp use linear time and constant auxiliary memory.
- Streaming Pearson uses constant memory, with constant-time updates and merges.
- Biological preprocessing, missing-value handling, ranking (including ranks
  for Spearman correlation), and significance reporting belong to consumers.
- Spearman correlation is not currently exposed as a standalone method.

## Tests

From the Lumrik workspace root:

```bash
cargo test -r -p lumrik_math
```

Unit tests cover positive and negative correlations, degenerate inputs,
streaming merges with large offsets, adjusted p-value ordering and ties,
and extreme log-space values.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p lumrik_math
cargo test -r -p lumrik_math
```

This package is library-only; it does not install a standalone executable.
