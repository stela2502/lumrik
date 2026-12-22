//! Evidence and its independently typed, mutable feature namespace.
use std::collections::HashMap;
use anyhow::Result;
use crate::{DataCollector, Scdata, UmiEvidence};

/// Reconcile incoming IDs into the destination namespace. Missing IDs are
/// rejected features, not identity mappings.
pub trait ReconcileIndex {
    fn reconcile(&mut self, incoming: &Self) -> Result<HashMap<u64, u64>>;
}

/// Merge evidence after reconciling its feature namespace.
pub trait IndexedEvidence {
    type MergeReport;
    fn merge_mapped(&mut self, incoming: Self, mapping: &HashMap<u64, u64>)
        -> Result<Self::MergeReport>;
}

pub struct IndexedData<D, I> {
    pub data: D,
    pub index: I,
}

impl<D, I> IndexedData<D, I> {
    pub fn new(data: D, index: I) -> Self { Self { data, index } }
}

impl<D: IndexedEvidence, I: ReconcileIndex> IndexedData<D, I> {
    /// Return the mapping as well as the report for associated side evidence.
    pub fn merge_with_mapping(&mut self, incoming: Self)
        -> Result<(HashMap<u64, u64>, D::MergeReport)>
    {
        let mapping = self.index.reconcile(&incoming.index)?;
        let report = self.data.merge_mapped(incoming.data, &mapping)?;
        Ok((mapping, report))
    }
}

impl<D: IndexedEvidence + Send, I: ReconcileIndex + Send> DataCollector for IndexedData<D, I> {
    type MergeReport = D::MergeReport;
    fn merge(&mut self, incoming: Self) -> Result<Self::MergeReport> {
        self.merge_with_mapping(incoming).map(|(_, report)| report)
    }
}

impl<T: UmiEvidence> IndexedEvidence for Scdata<T> {
    type MergeReport = ();
    fn merge_mapped(&mut self, mut incoming: Self, mapping: &HashMap<u64, u64>) -> Result<()> {
        let rejected = incoming.observed_feature_ids().iter()
            .filter(|id| !mapping.contains_key(id)).count();
        if rejected != 0 {
            eprintln!("[scdata] WARNING: excluding {rejected} conflicting indexed features from shard");
            incoming.retain_features(&mapping.keys().copied().collect());
        }
        incoming.remap_feature_ids(mapping).map_err(anyhow::Error::msg)?;
        self.merge_single_thread(incoming);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{GeneUmiHash, MatrixValueType};

    struct TestIndex(HashMap<u64, u64>);
    impl ReconcileIndex for TestIndex {
        fn reconcile(&mut self, incoming: &Self) -> Result<HashMap<u64, u64>> {
            Ok(incoming.0.clone())
        }
    }

    #[test]
    fn reconciles_before_merging_and_excludes_rejected_features() {
        let mut left = IndexedData::new(
            Scdata::<()>::new(1, MatrixValueType::Integer), TestIndex(HashMap::new()));
        let mut right = IndexedData::new(
            Scdata::<()>::new(1, MatrixValueType::Integer), TestIndex(HashMap::from([(1, 7)])));
        left.data.try_insert_evidence(&12, GeneUmiHash(7, 8), ());
        right.data.try_insert_evidence(&12, GeneUmiHash(1, 8), ());
        right.data.try_insert_evidence(&12, GeneUmiHash(2, 9), ());
        let (mapping, ()) = left.merge_with_mapping(right).unwrap();
        assert_eq!(mapping, HashMap::from([(1, 7)]));
        assert_eq!(left.data.total_umis(), 1);
        assert_eq!(left.data.observed_feature_ids(), [7].into_iter().collect());
    }
}
