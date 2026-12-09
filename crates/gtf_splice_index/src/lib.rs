//! gtf_splice_index
//!
//! Pure-Rust, BAM-independent splice matching library.
//! This crate models transcripts/genes and matches spliced reads represented
//! as genomic blocks (0-based, half-open).

pub mod annotation;
pub mod capabilities;
pub mod exon_catalog;
pub mod index;
pub mod model;
pub mod placement;
pub mod transcript_naming;
pub mod types;

pub use index::{
    IdNameKeys, SPLICE_INDEX_FORMAT_VERSION, SpliceFeatureIndex, SpliceIndex, SpliceMatch,
    SpliceMatchMode,
};

pub use annotation::AnnotationBuilder;
pub use capabilities::{Axis, Connected, Connection, CoordinateMapper, Identifiable, Plottable};

pub use types::{RefBlock, SplicedRead, Strand};

pub use model::gene::Gene;
pub use model::transcript::Transcript;
pub use model::types::{GeneId, TranscriptId};

// Re-export shared model matching types at crate root.
pub use model::types::QuantClass;
pub use model::{MatchClass, MatchOptions, OverhangClass, PlacementAudit};

pub use exon_catalog::{ExonMask, GeneExonCatalog, UmiTranscriptMatch};

pub mod transcript_posterior;
pub use transcript_posterior::{
    TranscriptPosterior, TranscriptPrior, posterior_for_partial_observation,
};

pub use transcript_posterior::{
    MoleculeSnpEvidence, TranscriptSnpSupport, posterior_with_snp_evidence,
};
