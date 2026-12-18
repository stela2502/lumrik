#![allow(clippy::too_many_arguments)]
// Core infrastructure
pub mod cli;
pub mod core;
pub mod index;
pub mod results;

// Data structures / IO
pub mod alignment_evidence;
pub mod bed_data;
pub mod data_iter;
pub mod fastq;
pub mod feature_tag_counts;
//pub mod tags;

// Quantification
pub mod compare_report;
pub mod quantification;

// Normalizers
pub mod illumina_normalizer;
pub mod ngs_normalizer;
pub mod ont_normalizer;
pub mod primer_restore;

// Converters / utilities
pub mod multi_subset_bam;
pub mod transcriptome_to_genome;

pub use feature_tag_counts::{AdditionalFeatureSource, FeatureTagCounts};
pub use scdata::QuantData;
pub mod transcript_tags;
pub mod summary_table;

pub mod fragment_processing;
