use std::collections::HashSet;

use core::fmt;
use rayon::prelude::*;

use run_stats::RunStats;

use crate::cell_data::CellData;
use crate::cell_data::GeneUmiHash;
use crate::umi_evidence::UmiEvidence;
use crate::{CellHash, FeatureIndex, MatrixValueType};
use sprs::{CsMat, TriMat};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScdataInsertState {
    Inserted,
    Duplicate,
}

impl ScdataInsertState {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Inserted => "inserted",
            Self::Duplicate => "duplicate",
        }
    }
}

/// Sparse single-cell count store.
///
/// Cells are partitioned into 256 buckets by the first packed 4-base byte
/// produced by `IntToDna`. Each bucket stores `CellData` keyed by the full cell id.
pub struct Scdata<T: UmiEvidence = ()> {
    /// Shared 256-bucket cell store.
    pub(crate) data: CellHash<CellData<T>>,

    /// Cached ordered feature ids currently observed in retained cells.
    pub(crate) feature_ids_with_data: Vec<u64>,

    /// Cached number of stored feature entries across all retained cells.
    pub(crate) total_feature_data_entries: usize,

    /// Ordered list of cells that define export column order.
    pub(crate) export_cell_ids: Vec<u64>,

    /// Canonical feature order for materializing the complete matrix.
    /// Populated by importers that know the source matrix dimensions/order.
    matrix_feature_ids: Vec<u64>,

    /// Canonical cell order for materializing the complete matrix.
    /// Populated by importers that know the source matrix dimensions/order.
    matrix_cell_ids: Vec<u64>,

    /// True once export selection/filtering has been evaluated.
    checked: bool,

    /// Preferred thread count for internal parallel helpers.
    pub num_threads: usize,

    /// Numeric matrix value type.
    pub(crate) value_type: MatrixValueType,
}

/// Sparse single-cell UMI count store.
///
/// # Example
///
/// ```no_run
/// use std::collections::HashMap;
/// use std::path::PathBuf;
/// use scdata::{FeatureIndex, GeneUmiHash, MatrixValueType, Scdata, ScdataInsertState};
///
/// struct SimpleIndex {
///     names: Vec<String>,
///     ids: HashMap<String, u64>,
/// }
///
/// impl SimpleIndex {
///     fn new(names: Vec<&str>) -> Self {
///         let names: Vec<String> = names.into_iter().map(|s| s.to_string()).collect();
///         let ids = names
///             .iter()
///             .enumerate()
///             .map(|(i, n)| (n.clone(), i as u64))
///             .collect();
///         Self { names, ids }
///     }
/// }
///
/// impl FeatureIndex for SimpleIndex {
///     fn feature_name(&self, feature_id: u64) -> &str {
///         &self.names[feature_id as usize]
///     }
///
///     fn feature_id(&self, name: &str) -> Option<u64> {
///         self.ids.get(name).copied()
///     }
///
///     fn ordered_feature_ids(&self) -> Vec<u64> {
///         (0..self.names.len() as u64).collect()
///     }
///
///     fn to_10x_feature_line(&self, feature_id: u64) -> String {
///         let name = self.feature_name(feature_id);
///         format!("{name}\t{name}\tGene Expression")
///     }
/// }
///
/// let mut data = Scdata::new(1, MatrixValueType::Integer);
/// let index = SimpleIndex::new(vec!["GeneA", "GeneB"]);
///
/// let gene_a = index.feature_id("GeneA").unwrap();
///
/// assert_eq!(
///     data.try_insert(&1_u64, GeneUmiHash(gene_a, 100), 0.0),
///     ScdataInsertState::Inserted
/// );
/// assert_eq!(
///     data.try_insert(&1_u64, GeneUmiHash(gene_a, 101), 0.0),
///     ScdataInsertState::Inserted
/// );
///
/// data.finalize_for_export(0, &index);
/// let out = PathBuf::from("example_sparse_out");
/// let _ = data.write_sparse(&out, &index);
///
/// assert_eq!(data.passing_cells(), 1);
/// ```
impl Default for Scdata<()> {
    /// Create an integer-valued matrix with one default worker thread.
    fn default() -> Self {
        Self::new(1, MatrixValueType::Integer)
    }
}

impl<T: UmiEvidence> fmt::Display for Scdata<T> {
    /// Print a short structural summary of the current matrix state.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "Scdata Summary")?;
        writeln!(f, "===============")?;
        writeln!(f, "Checked: {}", self.checked)?;
        writeln!(f, "Export Cells: {}", self.export_cell_ids.len())?;
        writeln!(f, "Matrix Value Type: {:?}", self.value_type)?;
        writeln!(
            f,
            "Features with Data: [{} entries]",
            self.feature_ids_with_data.len()
        )?;

        let total_cells: usize = self.data.iter().map(|m| m.len()).sum();
        let non_empty_buckets = self.data.iter().filter(|m| !m.is_empty()).count();

        writeln!(f, "Total Cells: {}", total_cells)?;
        writeln!(f, "Non-empty Buckets: {}", non_empty_buckets)?;
        Ok(())
    }
}

impl Scdata<()> {
    /// Create a new empty sparse matrix store.
    pub fn new(num_threads: usize, value_type: MatrixValueType) -> Self {
        let data = CellHash::<CellData>::new();

        Self {
            data,
            feature_ids_with_data: Vec::new(),
            total_feature_data_entries: 0,
            export_cell_ids: Vec::new(),
            matrix_feature_ids: Vec::new(),
            matrix_cell_ids: Vec::new(),
            checked: false,
            num_threads,
            value_type,
        }
    }
}

impl<T: UmiEvidence> Scdata<T> {
    pub fn n_features(&self) -> usize {
        self.feature_ids_with_data.len()
    }

    /// Construct a matrix with an optional per-UMI evidence payload.
    pub fn new_with_evidence(num_threads: usize, value_type: MatrixValueType) -> Self {
        let data = CellHash::<CellData<T>>::new();
        Self {
            data,
            feature_ids_with_data: Vec::new(),
            total_feature_data_entries: 0,
            export_cell_ids: Vec::new(),
            matrix_feature_ids: Vec::new(),
            matrix_cell_ids: Vec::new(),
            checked: false,
            num_threads,
            value_type,
        }
    }

    /// Materialize all stored counts as an `sprs` feature x cell CSR matrix.
    ///
    /// Imported matrices preserve their source feature and cell order, including
    /// empty rows or columns. For matrices assembled directly in `Scdata`, rows
    /// and columns are ordered by their numeric feature and cell ids.
    pub(crate) fn matrix_axis_ids(&self) -> (Vec<u64>, Vec<u64>) {
        use std::collections::BTreeSet;
        let features = if self.matrix_feature_ids.is_empty() {
            self.values()
                .flat_map(|cell| cell.total_reads.keys().copied())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect()
        } else {
            self.matrix_feature_ids.clone()
        };
        let cells = if self.matrix_cell_ids.is_empty() {
            let mut ids = self.keys();
            ids.sort_unstable();
            ids
        } else {
            self.matrix_cell_ids.clone()
        };
        (features, cells)
    }

    pub fn as_sprs(&self) -> Result<CsMat<f32>, String> {
        use std::collections::{BTreeSet, HashMap};

        let feature_ids = if self.matrix_feature_ids.is_empty() {
            self.values()
                .flat_map(|cell| cell.total_reads.keys().copied())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>()
        } else {
            self.matrix_feature_ids.clone()
        };
        let cell_ids = if self.matrix_cell_ids.is_empty() {
            let mut ids = self.keys();
            ids.sort_unstable();
            ids
        } else {
            self.matrix_cell_ids.clone()
        };

        let feature_rows: HashMap<u64, usize> = feature_ids
            .iter()
            .copied()
            .enumerate()
            .map(|(row, feature_id)| (feature_id, row))
            .collect();

        let mut triplets = TriMat::<f32>::new((feature_ids.len(), cell_ids.len()));
        for (col, cell_id) in cell_ids.iter().enumerate() {
            let Some(cell) = self.get(cell_id) else {
                continue;
            };
            for (feature_id, value) in &cell.total_reads {
                if !Self::is_sparse_export_value(*value) {
                    continue;
                }
                let row = feature_rows.get(feature_id).copied().ok_or_else(|| {
                    format!("feature id {feature_id} is not present in the matrix feature order")
                })?;
                triplets.add_triplet(row, col, *value);
            }
        }

        Ok(triplets.to_csr())
    }

    pub(crate) fn set_matrix_order(&mut self, feature_ids: Vec<u64>, cell_ids: Vec<u64>) {
        self.matrix_feature_ids = feature_ids;
        self.matrix_cell_ids = cell_ids;
    }

    /// Get the current matrix value type, or update it if a new one is provided.
    pub fn value_type(&mut self, value_type: Option<MatrixValueType>) -> &MatrixValueType {
        if let Some(val) = value_type {
            self.value_type = val;
        }
        &self.value_type
    }

    /// Map a cell id to the bucket selected by its first packed 4-base byte.
    #[inline]
    fn to_key(&self, name: &u64) -> usize {
        CellHash::<CellData>::bucket_index(*name)
    }

    /// Invalidate cached export-derived state after matrix mutation.
    fn invalidate_export_cache(&mut self) {
        self.checked = false;
        self.export_cell_ids.clear();
        self.feature_ids_with_data.clear();
        self.total_feature_data_entries = 0;
        self.matrix_feature_ids.clear();
        self.matrix_cell_ids.clear();
    }

    /// Iterate over all currently stored cells across all buckets.
    pub fn values(&self) -> impl Iterator<Item = &CellData<T>> {
        self.data.iter().flat_map(|map| map.values())
    }

    /// Return all currently stored cell ids.
    pub fn keys(&self) -> Vec<u64> {
        self.data
            .iter()
            .flat_map(|map| map.keys())
            .copied()
            .collect()
    }

    /// Check whether no cells are currently stored.
    pub fn is_empty(&self) -> bool {
        self.data.iter().all(|m| m.is_empty())
    }

    /// Return the total number of stored cells.
    pub fn len(&self) -> usize {
        self.data.iter().map(|m| m.len()).sum()
    }

    /// Get read-only access to one cell by id.
    pub fn get(&self, key: &u64) -> Option<&CellData<T>> {
        self.data.get_cell(key)
    }

    /// Rewrite feature IDs in an owned thread-local matrix before merging.
    /// The UMI registry and all per-feature counts are updated together.
    /// The mapping must cover every observed source feature.
    pub fn remap_feature_ids(
        &mut self,
        mapping: &std::collections::HashMap<u64, u64>,
    ) -> Result<(), String> {
        // Validate first: a missing ID must never leave a partially rewritten matrix.
        for cell in self.values() {
            for feature in cell.total_reads.keys() {
                if !mapping.contains_key(feature) {
                    return Err(format!("missing destination feature ID for {feature}"));
                }
            }
            for pair in cell.seen.keys() {
                if !mapping.contains_key(&pair.0) {
                    return Err(format!("missing destination feature ID for {}", pair.0));
                }
            }
            if !cell.multimapper.is_empty() {
                return Err("cannot remap matrix containing multimapper records".into());
            }
        }
        self.invalidate_export_cache();
        for bucket in self.data.iter_mut() {
            for cell in bucket.values_mut() {
                let seen = std::mem::take(&mut cell.seen);
                cell.seen = seen.into_iter().fold(
                    std::collections::HashMap::new(),
                    |mut result, (pair, evidence)| {
                        let new_key = GeneUmiHash(mapping[&pair.0], pair.1);
                        use std::collections::hash_map::Entry;
                        match result.entry(new_key) {
                            Entry::Occupied(mut entry) => entry.get_mut().merge(&evidence),
                            Entry::Vacant(entry) => {
                                entry.insert(evidence);
                            }
                        }
                        result
                    },
                );
                cell.total_reads.clear();
                for pair in cell.seen.keys() {
                    *cell.total_reads.entry(pair.0).or_insert(0.0) += 1.0;
                }
            }
        }
        self.matrix_feature_ids = self
            .matrix_feature_ids
            .iter()
            .map(|id| mapping.get(id).copied().unwrap_or(*id))
            .collect();
        Ok(())
    }

    /// Merge another matrix into this one in parallel, bucket by bucket.
    pub fn merge(&mut self, other: &Scdata<T>) -> RunStats {
        if other.is_empty() {
            return RunStats::new(None, 0.0, 0);
        }

        self.invalidate_export_cache();

        self.data
            .par_merge_with_mapping(&other.data, |self_bucket, other_bucket, local_mapping| {
                for (cell_name, other_cell) in other_bucket {
                    match self_bucket.entry(*cell_name) {
                        std::collections::hash_map::Entry::Occupied(mut entry) => {
                            entry
                                .get_mut()
                                .merge_with_mapping(other_cell, local_mapping);
                        }
                        std::collections::hash_map::Entry::Vacant(entry) => {
                            // No destination cell exists, therefore none of its UMIs
                            // can collide at this merge boundary.
                            local_mapping.ok_reads += other_cell.seen.len();
                            entry.insert(other_cell.clone());
                        }
                    }
                }
            })
    }

    /// Merge another matrix into this one by consuming the source in a single thread.
    pub fn merge_single_thread(&mut self, mut other: Scdata<T>) {
        if other.is_empty() {
            return;
        }

        self.invalidate_export_cache();

        for other_cell in other.data.iter_mut().flat_map(|map| map.values_mut()) {
            let index = self.to_key(&other_cell.name);
            match self.data[index].entry(other_cell.name) {
                std::collections::hash_map::Entry::Occupied(mut entry) => {
                    entry.get_mut().merge(other_cell);
                }
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(std::mem::take(other_cell));
                }
            }
        }
    }

    /// Merge a disjoint numeric evidence layer while preserving accumulated f32 values.
    ///
    /// Unlike `merge`, this does not reconstruct observations as unit counts.
    /// It is therefore suitable for combining independently computed real-valued
    /// matrices such as unique and fractional multimapper evidence.
    pub fn merge_values(&mut self, mut other: Scdata<T>) {
        if other.is_empty() {
            return;
        }

        self.invalidate_export_cache();

        for other_cell in other.data.iter_mut().flat_map(|map| map.values_mut()) {
            let index = self.to_key(&other_cell.name);
            match self.data[index].entry(other_cell.name) {
                std::collections::hash_map::Entry::Occupied(mut entry) => {
                    entry.get_mut().merge_values(std::mem::take(other_cell));
                }
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(std::mem::take(other_cell));
                }
            }
        }
    }

    /// Insert one unique feature/UMI observation for a cell.
    ///
    /// The storage layer reports only what happened. Run-level accounting is
    /// owned by the caller.
    pub fn try_insert(&mut self, name: &u64, data: GeneUmiHash, _value: f32) -> ScdataInsertState {
        let index = self.to_key(name);
        self.invalidate_export_cache();

        let cell_info = self.data[index]
            .entry(*name)
            .or_insert_with(|| CellData::<T>::new_with_evidence(*name));

        if cell_info.add(data) {
            ScdataInsertState::Inserted
        } else {
            ScdataInsertState::Duplicate
        }
    }

    /// Insert a UMI observation with evidence; duplicate keys merge their payload.
    /// Visit raw UMI observations without materializing an expression matrix.
    pub fn for_each_umi(&self, mut visit: impl FnMut(u64, GeneUmiHash, &T)) {
        for bucket in &self.data {
            for (&cell_id, cell) in bucket {
                for (&key, evidence) in &cell.seen {
                    visit(cell_id, key, evidence);
                }
            }
        }
    }

    pub fn try_insert_evidence(
        &mut self,
        name: &u64,
        data: GeneUmiHash,
        evidence: T,
    ) -> ScdataInsertState {
        let index = self.to_key(name);
        self.invalidate_export_cache();
        let cell = self.data[index]
            .entry(*name)
            .or_insert_with(|| CellData::<T>::new_with_evidence(*name));
        if cell.add_evidence(data, evidence) {
            ScdataInsertState::Inserted
        } else {
            ScdataInsertState::Duplicate
        }
    }

    /// Insert or accumulate a numeric value for one feature/UMI observation.
    pub fn try_insert_value(
        &mut self,
        name: &u64,
        data: GeneUmiHash,
        value: f32,
        report: &mut RunStats,
    ) -> bool {
        let index = self.to_key(name);
        self.invalidate_export_cache();

        let cell_info = self.data[index]
            .entry(*name)
            .or_insert_with(|| CellData::<T>::new_with_evidence(*name));

        report.ok_reads += 1;

        cell_info.add_value(data, value)
    }

    pub(crate) fn check_sparse_export_ready(&self) -> Result<(), String> {
        if !self.checked {
            return Err("Sparse export requires finalize_for_export(...) first.".to_string());
        }

        if self.export_cell_ids.is_empty() {
            eprintln!("Sparse export failed: no export cells available.",);
        }

        Ok(())
    }

    /// Return the number of cells currently selected for export.
    pub fn passing_cells(&self) -> usize {
        self.export_cell_ids.len()
    }

    /// Return all currently stored cell ids.
    pub fn cell_ids(&self) -> HashSet<u64> {
        self.data
            .iter()
            .flat_map(|bucket| bucket.keys().copied())
            .collect()
    }

    /// Return the total number of unique feature/UMI observations currently stored.
    ///
    /// Each `CellData::seen` entry represents one unique `(feature_id, UMI)`
    /// molecule within a cell, so this is the UMI total represented by the
    /// current matrix state.
    pub fn total_umis(&self) -> usize {
        self.values().map(|cell| cell.total_umis()).sum()
    }

    /// Return `(cell_id, total_umis)` for every currently stored cell.
    ///
    /// The result is intentionally unfiltered and is suitable for external
    /// cell-calling models such as sc-beacon.
    pub fn cell_umi_counts(&self) -> Vec<(u64, u32)> {
        self.values()
            .map(|cell| (cell.name, cell.total_umis().min(u32::MAX as usize) as u32))
            .collect()
    }

    /// Return the number of cells with at least `min_count` observed UMIs.
    ///
    /// This is non-destructive and is intended for pre-filter cell accounting.
    pub fn cells_with_min_umis(&self, min_count: usize) -> usize {
        self.passing_cell_set_by_umi(min_count).len()
    }

    /// Return the set of cell ids with at least `min_count` UMIs.
    fn passing_cell_set_by_umi(&self, min_count: usize) -> HashSet<u64> {
        let keys = self.keys();
        if keys.is_empty() {
            return HashSet::new();
        }

        let n_threads = self.num_threads.max(1);
        let chunk_size = keys.len() / n_threads + 1;

        let passing: Vec<u64> = keys
            .par_chunks(chunk_size)
            .flat_map(|chunk| {
                let mut keep = Vec::<u64>::with_capacity(chunk.len());
                for key in chunk {
                    if let Some(cell) = self.get(key)
                        && cell.total_umis() >= min_count
                    {
                        keep.push(*key);
                    }
                }
                keep
            })
            .collect();

        passing.into_iter().collect()
    }

    /// MatrixMarket stores only actual data points. Zero and negative values are
    /// absent from the sparse matrix and therefore must never contribute to NNZ.
    #[inline]
    pub(crate) fn is_sparse_export_value(value: f32) -> bool {
        value > 0.0
    }

    /// Rebuild cached export metadata from the currently retained cells.
    ///
    /// Both the feature cache and NNZ count use exactly the same value predicate
    /// as the MatrixMarket writer. Consumers do not need to validate or repair
    /// sparse export metadata themselves.
    fn rebuild_feature_ids_with_data<I: FeatureIndex + ?Sized>(&mut self, index: &I) {
        let allowed: HashSet<u64> = index.ordered_feature_ids().into_iter().collect();

        let (observed_feature_ids, total_entries) = self
            .data
            .par_iter()
            .map(|bucket| {
                let mut local_ids = HashSet::with_capacity(64);
                let mut local_entries = 0usize;

                for cell in bucket.values() {
                    for (feature_id, value) in &cell.total_reads {
                        if Self::is_sparse_export_value(*value) && allowed.contains(feature_id) {
                            local_ids.insert(*feature_id);
                            local_entries += 1;
                        }
                    }
                }

                (local_ids, local_entries)
            })
            .reduce(
                || (HashSet::new(), 0usize),
                |(mut ids_a, n_a), (ids_b, n_b)| {
                    ids_a.extend(ids_b);
                    (ids_a, n_a + n_b)
                },
            );

        let feature_ids_with_data = index
            .ordered_feature_ids()
            .into_iter()
            .filter(|fid| observed_feature_ids.contains(fid))
            .collect();

        self.feature_ids_with_data = feature_ids_with_data;
        self.total_feature_data_entries = total_entries;
    }

    /// Restrict the matrix to a predefined set of cell ids.
    ///
    /// Also establishes deterministic export column order.
    fn restrict_to_cells(&mut self, keep: &HashSet<u64>) {
        self.data.par_iter_mut().for_each(|bucket| {
            bucket.retain(|cell_id, _| keep.contains(cell_id));
        });

        let mut export_cell_ids: Vec<u64> = self
            .data
            .par_iter()
            .flat_map_iter(|bucket| bucket.keys().copied())
            .collect();

        export_cell_ids.par_sort_unstable();

        self.export_cell_ids = export_cell_ids;
    }

    /// Split the dataset by a predefined set of cell IDs.
    ///
    /// Returns `(selected, remaining)`, where `selected` contains
    /// cells present in `keep` and `remaining` contains all other cells.
    ///
    /// Useful for workflows such as ambient-background estimation
    /// where both called cells and non-cell droplets are required.
    pub fn split_by_cells(self, keep: &HashSet<u64>) -> (Self, Self) {
        let mut kept = Self::new_with_evidence(self.num_threads, self.value_type.clone());

        let mut rejected = Self::new_with_evidence(self.num_threads, self.value_type);

        for (bucket_idx, bucket) in self.data.into_iter().enumerate() {
            for (cell_id, cell_data) in bucket {
                if keep.contains(&cell_id) {
                    kept.data[bucket_idx].insert(cell_id, cell_data);
                } else {
                    rejected.data[bucket_idx].insert(cell_id, cell_data);
                }
            }
        }

        (kept, rejected)
    }

    /// Prepare the object for export.
    ///
    /// This applies the UMI cutoff, retains only passing cells,
    /// establishes deterministic export order, rebuilds export caches,
    /// and marks the object as checked.
    pub fn finalize_for_export<I: FeatureIndex + ?Sized>(
        &mut self,
        min_total_umis: usize,
        index: &I,
    ) {
        let keep = self.passing_cell_set_by_umi(min_total_umis);
        self.restrict_to_cells(&keep);
        self.rebuild_feature_ids_with_data(index);
        self.checked = true;
    }

    /// Prepare the object for export.
    ///
    /// Here a given set of cells are marked for export
    pub fn finalize_for_cells<I: FeatureIndex + ?Sized>(&mut self, keep: &HashSet<u64>, index: &I) {
        self.restrict_to_cells(keep);
        self.rebuild_feature_ids_with_data(index);
        self.checked = true;
    }

    /// Return the ordered export cell ids.
    pub fn export_cell_ids(&self) -> &[u64] {
        &self.export_cell_ids
    }

    pub fn observed_feature_ids(&self) -> HashSet<u64> {
        self.data
            .par_iter()
            .map(|bucket| {
                let mut local = HashSet::new();

                for cell_data in bucket.values() {
                    local.extend(cell_data.total_reads.keys().copied());
                }

                local
            })
            .reduce(HashSet::new, |mut a, b| {
                a.extend(b);
                a
            })
    }

    pub fn retain_features(&mut self, keep: &HashSet<u64>) {
        self.data.par_iter_mut().for_each(|bucket| {
            for cell_data in bucket.values_mut() {
                cell_data
                    .total_reads
                    .retain(|feature_id, _| keep.contains(feature_id));

                cell_data
                    .seen
                    .retain(|gene_umi, _| keep.contains(&gene_umi.0));

                cell_data
                    .multimapper
                    .retain(|feature_id, _| keep.contains(feature_id));
            }

            bucket.retain(|_, cell_data| !cell_data.total_reads.is_empty());
        });

        self.checked = false;
        self.feature_ids_with_data.clear();
        self.total_feature_data_entries = 0;
        self.export_cell_ids.clear();
    }

    /// quickly compare two Scdata objects.
    pub fn compare(&self, other: &Self, label: &str) -> Result<(), String> {
        if self.export_cell_ids != other.export_cell_ids {
            return Err(format!("{label}: export cells differ"));
        }

        if self.feature_ids_with_data != other.feature_ids_with_data {
            return Err(format!("{label}: feature ids differ"));
        }

        if self.total_feature_data_entries != other.total_feature_data_entries {
            return Err(format!(
                "{label}: total feature entries differ: left={} right={}",
                self.total_feature_data_entries, other.total_feature_data_entries
            ));
        }

        for bucket_id in 0..self.data.len() {
            let left = &self.data[bucket_id];
            let right = &other.data[bucket_id];

            if left.len() != right.len() {
                return Err(format!(
                    "{label}: bucket {bucket_id} size differs: left={} right={}",
                    left.len(),
                    right.len()
                ));
            }

            for (cell_id, left_cell) in left {
                let Some(right_cell) = right.get(cell_id) else {
                    return Err(format!(
                        "{label}: cell {cell_id} exists on left but not right"
                    ));
                };

                left_cell.compare(right_cell, label, *cell_id)?;
            }

            for cell_id in right.keys() {
                if !left.contains_key(cell_id) {
                    return Err(format!(
                        "{label}: cell {cell_id} exists on right but not left"
                    ));
                }
            }
        }

        Ok(())
    }
}
