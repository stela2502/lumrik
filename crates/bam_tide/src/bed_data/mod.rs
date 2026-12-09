// src/bed-data/mod.rs

pub mod core;

pub use core::BedData;
pub use core::Normalize;
pub use core::Value;

/// Variable-length BED intervals, independent of coverage collection.
pub mod reader {
    pub use bed_reader::*;
}
