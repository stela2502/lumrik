// src/lib.rs

pub mod ambient_rna_detect;
pub mod cell_data;
pub mod cell_hash;
pub mod feature_index;
pub mod mtx;
pub mod quant_data;
pub mod umi_evidence;
pub use umi_evidence::{UmiEvidence, ExonMask, TranscriptUmiEvidence, UmiCoverageRange, SnpUmiEvidence, SnpSupport};
pub mod sparse_matrix;

pub use crate::cell_data::GeneUmiHash;
pub use crate::cell_hash::CellHash;
pub use crate::feature_index::FeatureIndex;
pub use crate::mtx::{
    MexFeature, MexFeatureIndex,
};
pub use crate::sparse_matrix::{MatrixValueType, Scdata, ScdataInsertState};

pub use crate::quant_data::{CellAccounting, QuantData};

pub mod collector;
pub mod indexed_data;
pub use indexed_data::{IndexedData, IndexedEvidence, ReconcileIndex};
pub use collector::{CellMerge, DataCollector, ErasedCollector};
