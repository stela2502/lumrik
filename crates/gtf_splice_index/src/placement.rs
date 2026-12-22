use serde::{Deserialize, Serialize};

/// Stable integer identifier used by the placement engine.
/// Biological meaning is supplied by the owning index.
pub type PlacementId = usize;

/// Per-chromosome bucket index: bin -> placed model ids.
///
/// This is a pre-filter only: it returns candidate placed model IDs that overlap bins.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChrBuckets {
    pub bin_width: u32,
    pub bins: Vec<Vec<PlacementId>>,
    pub max_end: u32,
}

impl ChrBuckets {
    pub fn new(bin_width: u32) -> Self {
        Self {
            bin_width,
            bins: Vec::new(),
            max_end: 0,
        }
    }

    fn ensure_len_for_end(&mut self, end0: u32) {
        self.max_end = self.max_end.max(end0);

        let need_bins =
            ((self.max_end as u64 + self.bin_width as u64 - 1) / self.bin_width as u64) as usize;
        if self.bins.len() < need_bins {
            self.bins.resize_with(need_bins, Vec::new);
        }
    }

    pub fn add_span(&mut self, model_id: PlacementId, start0: u32, end0: u32) {
        if end0 <= start0 {
            return;
        }

        self.ensure_len_for_end(end0);

        let b0 = (start0 / self.bin_width) as usize;
        let b1 = ((end0.saturating_sub(1)) / self.bin_width) as usize;

        for b in b0..=b1 {
            self.bins[b].push(model_id);
        }
    }

    /// Iterate exact span overlaps, retaining chromosome-local bin IDs.
    /// A placement can occur in multiple bins. Callers choose their own deduplication.
    /// Set `sorted` only after `finalize_by_start`; unsorted buckets are scanned fully.
    pub fn overlapping_placements<'a>(
        &'a self,
        start: u32,
        end: u32,
        span_start: &'a [u32],
        span_end: &'a [u32],
        sorted: bool,
    ) -> impl Iterator<Item = (usize, PlacementId)> + 'a {
        let (first, last) = if start < end && !self.bins.is_empty() {
            ((start / self.bin_width) as usize, ((end - 1) / self.bin_width) as usize)
        } else {
            (0, 0)
        };
        let bins = if start < end && first < self.bins.len() {
            &self.bins[first..=last.min(self.bins.len() - 1)]
        } else {
            &self.bins[0..0]
        };
        bins.iter().enumerate().flat_map(move |(offset, bin)| {
            let cutoff = if sorted {
                bin.partition_point(|&id| span_start[id] < end)
            } else {
                bin.len()
            };
            bin[..cutoff].iter().copied().filter_map(move |id| {
                (span_end[id] > start && (sorted || span_start[id] < end))
                    .then_some((first + offset, id))
            })
        })
    }

    pub fn finalize_by_start(&mut self, span_start: &[u32], span_end: &[u32]) {
        for bin in &mut self.bins {
            // Sort by (start, end, id) to make it deterministic.
            bin.sort_unstable_by(|a, b| {
                let sa = span_start[*a];
                let sb = span_start[*b];
                match sa.cmp(&sb) {
                    std::cmp::Ordering::Equal => {
                        let ea = span_end[*a];
                        let eb = span_end[*b];
                        match ea.cmp(&eb) {
                            std::cmp::Ordering::Equal => a.cmp(b),
                            other => other,
                        }
                    }
                    other => other,
                }
            });

            // Now adjacent duplicates are guaranteed adjacent (because equal ids compare equal)
            bin.dedup();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlapping_placements_preserve_bins_and_half_open_boundaries() {
        let mut chr = ChrBuckets::new(10);
        let starts = [5, 20, 0];
        let ends = [25, 30, 10];
        for id in [1, 0, 2] {
            chr.add_span(id, starts[id], ends[id]);
        }
        let expected = vec![(1, 0), (2, 0), (2, 1)];
        let mut hits: Vec<_> = chr.overlapping_placements(10, 21, &starts, &ends, false).collect();
        hits.sort_unstable();
        assert_eq!(hits, expected);
        chr.finalize_by_start(&starts, &ends);
        assert_eq!(chr.overlapping_placements(10, 21, &starts, &ends, true).collect::<Vec<_>>(), expected);
        assert_eq!(chr.overlapping_placements(10, 10, &starts, &ends, true).count(), 0);
        assert_eq!(chr.overlapping_placements(30, 40, &starts, &ends, true).count(), 0);
        assert_eq!(ChrBuckets::new(10).overlapping_placements(0, 10, &[], &[], true).count(), 0);
    }
}
