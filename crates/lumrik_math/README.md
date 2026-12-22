# lumrik_math

Dependency-free numerical algorithms: allocation-free two-pass Pearson correlation for f32/f64 slices, mergeable online Pearson accumulation, Benjamini–Hochberg adjustment and stable log-sum-exp. Biological preprocessing, ranking and significance reporting remain in consumers. Undefined correlations are represented by `Option<f64>`; clustering can explicitly use the legacy zero fallback.
