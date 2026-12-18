//! Typed evidence merging and a checked, dataset-level erased boundary.
use crate::{CellHash, QuantData, Scdata, UmiEvidence};
use anyhow::{ensure, Result};
use run_stats::RunStats;
use std::any::Any;
use rayon::prelude::*;

pub trait DataCollector: Sized + Send {
    type MergeReport;
    fn merge(&mut self, other: Self) -> Result<Self::MergeReport>;

    /// Collect worker-local evidence and merge in input chunk order.
    fn collect_batch<R: Sync>(
        &mut self, reads: &[R], chunk_size: usize,
        process: impl Fn(&mut Self, &R) -> Result<()> + Sync + Send,
    ) -> Result<Vec<Self::MergeReport>> where Self: Default {
        self.collect_batch_with(reads, chunk_size, Self::default, process)
    }

    fn collect_batch_with<R: Sync>(
        &mut self, reads: &[R], chunk_size: usize,
        init: impl Fn() -> Self + Sync + Send,
        process: impl Fn(&mut Self, &R) -> Result<()> + Sync + Send,
    ) -> Result<Vec<Self::MergeReport>> {
        let partials = Self::collect_partials_with(reads, chunk_size, |_| init(), process);
        partials.into_iter().map(|partial| self.merge(partial?)).collect()
    }

    /// Initialize worker-local state and process each observation in chunk order.
    /// The state may contain multiple collectors with different merge contracts.
    fn collect_partials_with<R: Sync, T: Send>(
        reads: &[R], chunk_size: usize,
        init: impl Fn(usize) -> T + Sync + Send,
        process: impl Fn(&mut T, &R) -> Result<()> + Sync + Send,
    ) -> Vec<Result<T>> {
        Self::map_batches(reads, chunk_size, |chunk| {
            let mut state = init(chunk.len());
            for read in chunk {
                process(&mut state, read)?;
            }
            Ok(state)
        })
    }

    /// Compute independent batches in input order; callers may time merging separately.
    fn map_batches<R: Sync, T: Send>(reads: &[R], chunk_size: usize,
        process: impl Fn(&[R]) -> T + Sync + Send,
    ) -> Vec<T> {
        reads.par_chunks(chunk_size.max(1)).map(process).collect()
    }

}

impl DataCollector for QuantData {
    type MergeReport = RunStats;
    fn merge(&mut self, other: Self) -> Result<RunStats> {
        Ok(QuantData::merge(self, &other))
    }
}

impl<T: UmiEvidence> DataCollector for Scdata<T> {
    type MergeReport = RunStats;
    fn merge(&mut self, other: Self) -> Result<RunStats> {
        Ok(Scdata::merge(self, &other))
    }
}

impl DataCollector for RunStats {
    type MergeReport = ();
    fn merge(&mut self, other: Self) -> Result<()> {
        RunStats::merge(self, &other);
        Ok(())
    }
}

/// The biological operation for two observations of the same cell.
pub trait CellMerge: Send {
    fn merge_cell(&mut self, other: Self, stats: &mut RunStats);
}

impl<T: CellMerge> DataCollector for CellHash<T> {
    type MergeReport = RunStats;
    fn merge(&mut self, other: Self) -> Result<RunStats> {
        Ok(self.par_merge_owned_with_mapping(other, |local, incoming, stats| {
            for (id, value) in incoming {
                match local.entry(id) {
                    std::collections::hash_map::Entry::Occupied(mut entry) => {
                        entry.get_mut().merge_cell(value, stats);
                    }
                    std::collections::hash_map::Entry::Vacant(entry) => {
                        entry.insert(value);
                    }
                }
            }
        }))
    }
}

/// Object-safe adapter. Concrete collectors retain their typed merge implementation.
pub trait ErasedCollector: Send {
    fn as_any(&self) -> &dyn Any;
    fn as_any_mut(&mut self) -> &mut dyn Any;
    fn into_any(self: Box<Self>) -> Box<dyn Any>;
    fn merge_boxed(&mut self, other: Box<dyn ErasedCollector>) -> Result<RunStats>;
}

impl<T: DataCollector<MergeReport = RunStats> + 'static> ErasedCollector for T {
    fn as_any(&self) -> &dyn Any { self }
    fn as_any_mut(&mut self) -> &mut dyn Any { self }
    fn into_any(self: Box<Self>) -> Box<dyn Any> { self }
    fn merge_boxed(&mut self, other: Box<dyn ErasedCollector>) -> Result<RunStats> {
        ensure!(other.as_ref().as_any().is::<T>(), "incompatible collector types");
        let incoming = other.into_any().downcast::<T>()
            .map_err(|_| anyhow::anyhow!("incompatible collector types"))?;
        DataCollector::merge(self, *incoming)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Debug, PartialEq)]
    struct Evidence(Vec<u32>);
    impl CellMerge for Evidence {
        fn merge_cell(&mut self, other: Self, _: &mut RunStats) {
            self.0.extend(other.0);
        }
    }

    #[test]
    fn worker_partials_preserve_order_and_errors() {
        for threads in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            pool.install(|| {
                let partials = RunStats::collect_partials_with(
                    &[1u32, 2, 3, 4, 5], 2,
                    |len| (len, Vec::new()),
                    |state, read| { state.1.push(*read); Ok(()) },
                ).into_iter().collect::<Result<Vec<_>>>().unwrap();
                assert_eq!(partials, vec![(2, vec![1, 2]), (2, vec![3, 4]), (1, vec![5])]);
                let partials = RunStats::collect_partials_with(
                    &[1u32, 2, 3], 1, |_| (), |_, read| {
                        ensure!(*read != 2, "bad observation");
                        Ok(())
                    },
                );
                assert!(partials[0].is_ok());
                assert!(partials[1].is_err());
                assert!(partials[2].is_ok());
            });
        }
    }

    #[test]
    fn heterogeneous_merge_preserves_cell_order() {
        for threads in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            pool.install(|| {
                let mut left = QuantData::empty_collectors();
                let mut right = QuantData::empty_collectors();
                for (bundle, values) in [(&mut left, vec![1, 2]), (&mut right, vec![3, 4])] {
                    let mut cells = CellHash::new();
                    cells.entry_cell(7).or_insert(Evidence(values));
                    bundle.register(0u8, cells).unwrap();
                    bundle.register(1u8, Scdata::<()>::new(1, crate::MatrixValueType::Real)).unwrap();
                }
                right.collector_mut::<CellHash<Evidence>>(&0).unwrap()
                    .entry_cell(1024).or_insert(Evidence(vec![5]));
                left.merge_collectors(right).unwrap();
                let cells = left.collector::<CellHash<Evidence>>(&0).unwrap();
                assert_eq!(cells.get_cell(&7), Some(&Evidence(vec![1, 2, 3, 4])));
                assert_eq!(cells.get_cell(&1024), Some(&Evidence(vec![5])));
                assert!(left.collector::<Scdata>(&0).is_none());
            });
        }
    }

    #[test]
    fn rejects_incompatible_schema_before_merging() {
        let mut left = QuantData::empty_collectors();
        let mut right = QuantData::empty_collectors();
        left.register(0u8, CellHash::<Evidence>::new()).unwrap();
        right.register(0u8, Scdata::<()>::new(1, crate::MatrixValueType::Real)).unwrap();
        assert!(left.merge_collectors(right).is_err());
        assert!(left.collector::<CellHash<Evidence>>(&0).unwrap().cells_are_empty());
        assert!(left.register(0u8, CellHash::<Evidence>::new()).is_err());
    }
}
