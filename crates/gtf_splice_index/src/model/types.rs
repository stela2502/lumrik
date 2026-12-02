use std::cmp::Ordering;
use std::fmt;

/// Internal numeric IDs (indexes into Vecs).
pub type GeneId = usize;
pub type TranscriptId = usize;

/// Classification of how a spliced read matches a transcript model.
///
/// Overhangs are *not* part of this enum; they are always reported via `MatchHit`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatchClass {
    /// Read blocks/junctions are fully consistent with the transcript model.
    Compatible,

    /// Read’s splice junction chain exactly equals the transcript’s junction chain.
    ExactJunctionChain,

    /// Read has positive overlap with an annotated intronic interval.
    Intronic,

    /// Read overlaps the transcript span but cannot be explained by this transcript model.
    /// This is deliberately distinct from `Intronic`: failure to fit exons is not
    /// evidence that a read is intronic.
    Incompatible,

    /// Read overlaps transcript span but contains junctions not in the transcript.
    JunctionMismatch,

    /// Read exceeds allowed 5′ or 3′ overhang tolerance.
    OverhangTooLarge,

    /// Read does not overlap transcript span at all.
    NoOverlap,

    /// Strand was incompatible (unless unknown is allowed).
    StrandMismatch,
}

impl fmt::Display for MatchClass {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = match self {
            MatchClass::Compatible => "Compatible",
            MatchClass::ExactJunctionChain => "ExactJunctionChain",
            MatchClass::Intronic => "Intronic",
            MatchClass::Incompatible => "Incompatible",
            MatchClass::JunctionMismatch => "JunctionMismatch",
            MatchClass::OverhangTooLarge => "OverhangTooLarge",
            MatchClass::NoOverlap => "NoOverlap",
            MatchClass::StrandMismatch => "StrandMismatch",
        };
        write!(f, "{s}")
    }
}

/// Quantification destination implied by a splice-model match.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QuantClass {
    Exonic,
    Intronic,
}

impl QuantClass {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Exonic => "exonic",
            Self::Intronic => "intronic",
        }
    }
}

impl MatchClass {
    /// Route this match into a quantification dataset.
    ///
    /// Ranking above 2 is exonic, rank 2 is intronic, and lower-ranked
    /// matches are not quantified.
    pub fn quant_class(self) -> Option<QuantClass> {
        match self.rank() {
            3.. => Some(QuantClass::Exonic),
            2 => Some(QuantClass::Intronic),
            _ => None,
        }
    }
}

impl MatchClass {
    /// Numeric ranking used for choosing the best hit.
    ///
    /// Higher is better.
    ///
    /// Important:
    /// This ranking describes *model compatibility*, not output class.
    /// Do not use `rank()` alone to decide whether a read belongs into the
    /// exonic or intronic matrix.
    ///
    /// Current meaning of the classes:
    ///
    /// - `ExactJunctionChain`
    ///   Read splice junction chain matches the transcript model exactly.
    ///   For best-hit selection this has the same compatibility rank as
    ///   `Compatible`: a shorter transcript must not exclude a longer transcript
    ///   that contains every junction observed in the read. The distinct class
    ///   is retained as useful descriptive evidence (especially for long reads).
    ///
    /// - `Compatible`
    ///   Read is compatible with the model, but does not provide an exact
    ///   junction-chain match. This can include exon-contained reads, but may
    ///   also include reads that are compatible with a gene/transcript region
    ///   without proving a spliced exonic molecule. Treat carefully when routing
    ///   reads into exonic vs intronic output.
    ///
    /// - `JunctionMismatch`
    ///   Read overlaps the model but has a splice junction structure that does
    ///   not match the expected transcript junction chain.
    ///
    /// - `Intronic`
    ///   Read is compatible with an intronic part of the gene/transcript model.
    ///   This should normally be routed to intronic/unspliced output, not exonic
    ///   output.
    ///
    /// - `OverhangTooLarge`
    ///   Read overlaps a model but extends too far beyond allowed transcript
    ///   boundaries.
    ///
    /// - `StrandMismatch`
    ///   Read overlaps but is on an incompatible strand.
    ///
    /// - `NoOverlap`
    ///   No meaningful overlap with the feature model.
    pub fn rank(self) -> u8 {
        match self {
            MatchClass::ExactJunctionChain => 6,
            MatchClass::Compatible => 6,
            MatchClass::JunctionMismatch => 3,
            MatchClass::Intronic => 2,
            MatchClass::Incompatible => 1,
            MatchClass::OverhangTooLarge => 1,
            MatchClass::StrandMismatch => 0,
            MatchClass::NoOverlap => 0,
        }
    }
}

impl Ord for MatchClass {
    fn cmp(&self, other: &Self) -> Ordering {
        self.rank().cmp(&other.rank())
    }
}

impl PartialOrd for MatchClass {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Convenience category for overhang reporting.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OverhangClass {
    None,
    Overhang5p,
    Overhang3p,
    Both,
}

/// Always returned from matching:
/// - `class`: the core classification
/// - `overhang_5p_bp` and `overhang_3p_bp`: always filled (0 means none)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MatchHit {
    pub class: MatchClass,
    pub overhang_5p_bp: u32,
    pub overhang_3p_bp: u32,
}

/// Auditable placement of one genomic read alignment against one transcript.
///
/// This deliberately lives in `gtf_splice_index`: transcript compatibility is
/// a property of annotation geometry, not of a downstream abundance model.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PlacementAudit {
    pub hit: MatchHit,
    pub read_start: u32,
    pub read_end: u32,
    pub transcript_start: u32,
    pub transcript_end: u32,
    pub exonic_bases: u32,
    pub intronic_bases: u32,
    pub read_junctions: Vec<(u32, u32)>,
    pub matched_junctions: usize,
    pub unmatched_junctions: usize,
    /// Spliced-transcript coordinate of the first aligned genomic base when
    /// that base is exonic in this transcript.
    pub transcript_read_start: Option<usize>,
    /// Spliced-transcript coordinate of the last aligned genomic base when
    /// that base is exonic in this transcript.
    pub transcript_read_end: Option<usize>,
}

impl MatchHit {
    pub fn new(class: MatchClass, overhang_5p_bp: u32, overhang_3p_bp: u32) -> Self {
        Self {
            class,
            overhang_5p_bp,
            overhang_3p_bp,
        }
    }

    pub fn overhang_class(&self) -> OverhangClass {
        match (self.overhang_5p_bp > 0, self.overhang_3p_bp > 0) {
            (false, false) => OverhangClass::None,
            (true, false) => OverhangClass::Overhang5p,
            (false, true) => OverhangClass::Overhang3p,
            (true, true) => OverhangClass::Both,
        }
    }
}

/// Options controlling what "match" means.
///
/// IMPORTANT:
/// - Overhangs are always *measured* and returned.
/// - These options only control whether the match is still considered valid
///   when overhangs exist.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MatchOptions {
    /// If true, require read blocks to be on a compatible strand.
    pub require_strand: bool,

    /// If true, require the read to have the exact same splice junction chain as the transcript.
    pub require_exact_junction_chain: bool,

    /// Maximum allowed 5′ overhang (bp). If exceeded -> OverhangTooLarge.
    pub max_5p_overhang_bp: u32,

    /// Maximum allowed 3′ overhang (bp). If exceeded -> OverhangTooLarge.
    pub max_3p_overhang_bp: u32,

    /// allowed sequenceing error gap. If exceed -> JunctionMismatch
    pub allowed_intronic_gap_size: u32,

    /// Maximum deviation at each boundary of an observed read gap.
    pub splice_boundary_tolerance_bp: u32,
}

impl Default for MatchOptions {
    fn default() -> Self {
        Self {
            require_strand: true,
            require_exact_junction_chain: false,
            max_5p_overhang_bp: 100,
            max_3p_overhang_bp: 100,
            allowed_intronic_gap_size: 0,
            splice_boundary_tolerance_bp: 5,
        }
    }
}
