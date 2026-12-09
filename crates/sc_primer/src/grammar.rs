use crate::anchor::AnchorSearch;
use crate::error::{PrimerError, PrimerResult};
use crate::single_cell_systems::*;

use int_to_dna::IntToDna;

const MOLECULE_KEY_BASES: usize = 32;
const UNBARCODED_BASES_PER_MATE: usize = MOLECULE_KEY_BASES / 2;

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Hash, Default, serde::Serialize, serde::Deserialize,
)]
pub enum GrammarType {
    #[default]
    Gex,
    Vdj,
    Other,
}

impl GrammarType {
    pub const fn code(self) -> &'static str {
        match self {
            Self::Gex => "G",
            Self::Vdj => "V",
            Self::Other => "O",
        }
    }

    pub fn from_code(code: &str) -> anyhow::Result<Self> {
        match code {
            "G" | "gex" | "GEX" => Ok(Self::Gex),
            "V" | "vdj" | "VDJ" => Ok(Self::Vdj),
            "O" | "other" | "OTHER" => Ok(Self::Other),
            _ => anyhow::bail!("unknown grammar type '{code}'"),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MoleculeIdentity {
    pub cell_id: u64,
    pub molecule_id: u64,
}

#[derive(Debug, Clone)]
pub struct Grammar {
    pub name: String,
    pub grammar_type: GrammarType,
    pub ops: Vec<GrammarOp>,
    cell_len: usize,
    umi_len: usize,
    system: Option<SingleCellSystem>,
    anchor_search: Option<AnchorSearch>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GrammarOp {
    Fixed { seq: Vec<u8>, mismatches: usize },
    Cell { len: usize },
    Umi { len: usize },
    PolyT { min: usize },
    Insert { seq: Vec<u8>, mismatches: usize },
    Skip { len: usize },
    Search { start: usize, end: usize },

    BdCell { version: BdCellVersion },
    TenxCell { version: TenxVersion },

    Tag { len: usize },
    Feature { len: usize },
}

impl Grammar {
    pub fn new(name: impl Into<String>, ops: Vec<GrammarOp>) -> PrimerResult<Self> {
        Self::new_typed(name, GrammarType::Other, ops)
    }

    pub fn new_typed(
        name: impl Into<String>,
        grammar_type: GrammarType,
        ops: Vec<GrammarOp>,
    ) -> PrimerResult<Self> {
        let mut cell_len = 0usize;
        let mut umi_len = 0usize;
        let mut system: Option<SingleCellSystem> = None;
        let mut anchor_search: Option<AnchorSearch> = None;

        for op in &ops {
            match op {
                GrammarOp::Cell { len } => {
                    cell_len += *len;
                }

                GrammarOp::Umi { len } => {
                    umi_len += *len;
                }

                GrammarOp::BdCell { version } => {
                    cell_len += version.cell_len();
                    umi_len += version.umi_len();

                    system = Some(SingleCellSystem::Rhapsody(match version {
                        BdCellVersion::V1 => RhapsodyWhitelist::bd_v1(),
                        BdCellVersion::V2_96 => RhapsodyWhitelist::bd_v2_96(),
                        BdCellVersion::V2_384 => RhapsodyWhitelist::bd_v2_384(),
                        BdCellVersion::V2_384Vdj => RhapsodyWhitelist::bd_v2_384_vdj(),
                    }));
                }

                GrammarOp::TenxCell { version } => {
                    cell_len += version.cell_len();

                    system = Some(SingleCellSystem::Tenx(TenxWhitelist::lazy_builtin(
                        *version,
                    )));
                }

                GrammarOp::Fixed { seq, mismatches } if anchor_search.is_none() => {
                    anchor_search = AnchorSearch::new(seq, *mismatches);
                }

                _ => {}
            }
        }

        Ok(Self {
            name: name.into(),
            grammar_type,
            ops,
            cell_len,
            umi_len,
            system,
            anchor_search,
        })
    }

    pub fn cell_len(&self) -> usize {
        self.cell_len
    }

    pub fn umi_len(&self) -> usize {
        self.umi_len
    }

    /// True when the grammar contains neither a cell barcode nor a UMI.
    ///
    /// This includes the explicit `NONE` grammar and INSERT-only grammars.
    pub fn is_unbarcoded(&self) -> bool {
        self.cell_len == 0 && self.umi_len == 0
    }

    /// Construct the compact molecule identity dictated by this grammar.
    ///
    /// Barcoded grammars intentionally preserve the existing Lumrik rule:
    /// cell = 2-bit CELL; molecule = UMI followed by enough R2 bases to fill
    /// the 32-base `u64` key.
    ///
    /// Unbarcoded (NONE / INSERT-only) grammars use 16 bases from R1 and 16
    /// bases from R2.  The synthetic cell id is constant so all molecules are
    /// quantified as one sample/cell while the sequence-derived molecule id
    /// provides PCR deduplication.
    /// Build the exact 2-bit molecule identity when all bases contributing to
    /// the key are canonical A/C/G/T. Ambiguous IUPAC bases are normal read
    /// rejection, not a fatal pipeline error. Structural/coordinate failures
    /// are still returned as errors.
    pub fn molecule_identity_if_exact(
        &self,
        cell: Option<&[u8]>,
        umi: Option<&[u8]>,
        r1: &[u8],
        r2: &[u8],
    ) -> PrimerResult<Option<MoleculeIdentity>> {
        let canonical = |seq: &[u8]| {
            seq.iter()
                .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
        };

        if self.is_unbarcoded() {
            if r1.len() < UNBARCODED_BASES_PER_MATE || r2.len() < UNBARCODED_BASES_PER_MATE {
                return self.molecule_identity(cell, umi, r1, r2).map(Some);
            }
            if !canonical(&r1[..UNBARCODED_BASES_PER_MATE])
                || !canonical(&r2[..UNBARCODED_BASES_PER_MATE])
            {
                return Ok(None);
            }
        } else {
            let cell =
                cell.ok_or_else(|| PrimerError::invalid_coordinates("missing CELL sequence"))?;
            let umi =
                umi.ok_or_else(|| PrimerError::invalid_coordinates("missing UMI sequence"))?;
            let remaining = MOLECULE_KEY_BASES.saturating_sub(umi.len());
            if !canonical(cell) || !canonical(umi) || !canonical(&r2[..remaining.min(r2.len())]) {
                return Ok(None);
            }
        }

        self.molecule_identity(cell, umi, r1, r2).map(Some)
    }

    pub fn molecule_identity(
        &self,
        cell: Option<&[u8]>,
        umi: Option<&[u8]>,
        r1: &[u8],
        r2: &[u8],
    ) -> PrimerResult<MoleculeIdentity> {
        if self.is_unbarcoded() {
            if r1.len() < UNBARCODED_BASES_PER_MATE || r2.len() < UNBARCODED_BASES_PER_MATE {
                return Err(PrimerError::invalid_coordinates(format!(
                    "unbarcoded molecule identity requires at least {UNBARCODED_BASES_PER_MATE} bases in both R1 and R2"
                )));
            }

            let mut hard_key = Vec::with_capacity(MOLECULE_KEY_BASES);
            hard_key.extend_from_slice(&r1[..UNBARCODED_BASES_PER_MATE]);
            hard_key.extend_from_slice(&r2[..UNBARCODED_BASES_PER_MATE]);

            return Ok(MoleculeIdentity {
                cell_id: 1,
                molecule_id: Self::encode_molecule_key(&hard_key)?,
            });
        }

        if self.cell_len == 0 || self.umi_len == 0 {
            return Err(PrimerError::invalid_grammar(
                "molecule identity requires both CELL and UMI, or neither",
            ));
        }

        let cell = cell.ok_or_else(|| PrimerError::invalid_coordinates("missing CELL sequence"))?;
        let umi = umi.ok_or_else(|| PrimerError::invalid_coordinates("missing UMI sequence"))?;

        let cell_id = Self::encode_cell_id(cell)?;

        let mut hard_key = Vec::with_capacity(MOLECULE_KEY_BASES);
        hard_key.extend_from_slice(umi);
        let remaining = MOLECULE_KEY_BASES.saturating_sub(umi.len());
        hard_key.extend_from_slice(&r2[..remaining.min(r2.len())]);

        Ok(MoleculeIdentity {
            cell_id,
            molecule_id: Self::encode_molecule_key(&hard_key)?,
        })
    }

    /// Encode a cell barcode using the same numeric ID as molecule identity.
    pub fn encode_cell_id(cell: &[u8]) -> PrimerResult<u64> {
        Self::encode_molecule_key(cell)
    }

    fn encode_molecule_key(seq: &[u8]) -> PrimerResult<u64> {
        if seq.len() > MOLECULE_KEY_BASES {
            return Err(PrimerError::invalid_coordinates(format!(
                "molecule identity sequence exceeds {MOLECULE_KEY_BASES} bases"
            )));
        }
        if let Some((pos, &base)) = seq
            .iter()
            .enumerate()
            .find(|(_, b)| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
        {
            return Err(PrimerError::invalid_coordinates(format!(
                "cannot encode exact molecule identity: non-ACGT base {:?} at position {} in sequence of length {}: {:?}",
                base as char,
                pos,
                seq.len(),
                String::from_utf8_lossy(seq),
            )));
        }

        Ok(IntToDna::new(seq).into_u64())
    }

    pub fn umi_from_u64(&self, id: u64) -> Vec<u8> {
        IntToDna::from_u64(id).to_string(self.umi_len).into_bytes()
    }

    pub fn anchor_search(&self) -> Option<&AnchorSearch> {
        self.anchor_search.as_ref()
    }

    pub fn system(&self) -> Option<SingleCellSystem> {
        self.system.clone()
    }

    pub fn parse(name: impl Into<String>, structure: &str) -> PrimerResult<Self> {
        Self::parse_with_type(name, None, structure)
    }

    pub fn parse_typed(
        name: impl Into<String>,
        grammar_type: GrammarType,
        structure: &str,
    ) -> PrimerResult<Self> {
        Self::parse_with_type(name, Some(grammar_type), structure)
    }

    fn parse_with_type(
        name: impl Into<String>,
        explicit_type: Option<GrammarType>,
        structure: &str,
    ) -> PrimerResult<Self> {
        let name = name.into();
        let mut grammar_type = explicit_type.unwrap_or(GrammarType::Other);
        let mut embedded_type = None;
        let mut saw_none = false;
        let mut ops = Vec::new();

        for raw in structure.split('+') {
            let token = raw.trim();
            if token.is_empty() {
                continue;
            }

            if token.len() >= 5 && token[..5].eq_ignore_ascii_case("TYPE:") {
                let raw_type = &token[5..];
                if embedded_type.is_some() {
                    return Err(PrimerError::invalid_grammar(
                        "grammar contains more than one TYPE declaration",
                    ));
                }

                let parsed = GrammarType::from_code(raw_type)
                    .map_err(|err| PrimerError::invalid_grammar(err.to_string()))?;

                if let Some(expected) = explicit_type {
                    if parsed != expected {
                        return Err(PrimerError::invalid_grammar(format!(
                            "grammar TYPE:{} conflicts with explicitly requested type {}",
                            parsed.code(),
                            expected.code(),
                        )));
                    }
                }

                grammar_type = parsed;
                embedded_type = Some(parsed);
                continue;
            }

            if token.eq_ignore_ascii_case("NONE") {
                if saw_none || !ops.is_empty() {
                    return Err(PrimerError::invalid_grammar(
                        "NONE cannot be combined with sequence operations or repeated",
                    ));
                }
                saw_none = true;
                continue;
            }

            if saw_none {
                return Err(PrimerError::invalid_grammar(
                    "NONE cannot be combined with sequence operations",
                ));
            }

            ops.push(GrammarOp::parse_token(token)?);
        }

        if ops.is_empty() && !saw_none {
            return Err(PrimerError::invalid_grammar("empty grammar"));
        }

        Self::new_typed(name, grammar_type, ops)
    }

    /// Create a full primer prefix from the grammar using an externally supplied
    /// cell sequence/cassette and UMI sequence.
    pub fn synthesize(&self, cell_seq: &[u8], umi_seq: &[u8]) -> PrimerResult<Vec<u8>> {
        let mut seq = Vec::new();

        for op in &self.ops {
            match op {
                GrammarOp::Fixed { seq: fixed, .. } => {
                    seq.extend_from_slice(fixed);
                }

                GrammarOp::Cell { len } => {
                    if cell_seq.len() != *len {
                        return Err(PrimerError::invalid_coordinates(
                            "cell sequence length does not match grammar",
                        ));
                    }
                    seq.extend_from_slice(cell_seq);
                }

                GrammarOp::TenxCell { version } => {
                    if cell_seq.len() != version.cell_len() {
                        return Err(PrimerError::invalid_coordinates(
                            "10x cell sequence length does not match grammar",
                        ));
                    }
                    seq.extend_from_slice(cell_seq);
                }

                GrammarOp::BdCell { version } => {
                    if cell_seq.len() != version.cell_len() {
                        return Err(PrimerError::invalid_coordinates(
                            "BD cell cassette length does not match grammar",
                        ));
                    }
                    if umi_seq.len() != version.umi_len() {
                        return Err(PrimerError::invalid_coordinates(
                            "BD UMI length does not match grammar",
                        ));
                    }

                    seq.extend_from_slice(cell_seq);
                    seq.extend_from_slice(umi_seq);
                }

                GrammarOp::Umi { len } => {
                    if umi_seq.len() != *len {
                        return Err(PrimerError::invalid_coordinates(
                            "UMI length does not match grammar",
                        ));
                    }
                    seq.extend_from_slice(umi_seq);
                }

                GrammarOp::PolyT { min } => {
                    seq.extend(std::iter::repeat_n(b'T', *min));
                }

                GrammarOp::Skip { len } => {
                    seq.extend(std::iter::repeat_n(b'A', *len));
                }

                GrammarOp::Search { .. } => {
                    // Deterministic synthetic placeholder for a flexible search window.
                    // This keeps generated primers reproducible while still reserving
                    // space for grammars that contain SEARCH.
                    seq.extend(std::iter::repeat_n(b'A', 4));
                }

                GrammarOp::Insert {
                    seq: fixed,
                    mismatches: _,
                } => {
                    seq.extend_from_slice(fixed);
                }

                GrammarOp::Tag { len } | GrammarOp::Feature { len } => {
                    seq.extend(std::iter::repeat_n(b'A', *len));
                }
            }
        }

        Ok(seq)
    }
}

impl GrammarOp {
    pub fn parse_token(token: &str) -> PrimerResult<Self> {
        if let Some(rest) = token.strip_prefix("FIXED:") {
            return Self::parse_fixed(rest);
        }
        if let Some(rest) = token.strip_prefix("CELL:") {
            return Self::parse_len(rest).map(|len| Self::Cell { len });
        }
        if let Some(rest) = token.strip_prefix("TENX_CELL:") {
            return TenxVersion::parse(rest).map(|version| Self::TenxCell { version });
        }
        if let Some(rest) = token.strip_prefix("UMI:") {
            return Self::parse_len(rest).map(|len| Self::Umi { len });
        }
        if let Some(rest) = token.strip_prefix("POLYT:") {
            return Self::parse_poly_t(rest);
        }
        if let Some(rest) = token.strip_prefix("INSERT:") {
            return Self::parse_insert(rest);
        }
        if let Some(rest) = token.strip_prefix("SKIP:") {
            return Self::parse_len(rest).map(|len| Self::Skip { len });
        }
        if let Some(rest) = token.strip_prefix("SEARCH:") {
            return Self::parse_search(rest);
        }
        if let Some(rest) = token.strip_prefix("BD_CELL:") {
            return BdCellVersion::parse(rest).map(|version| Self::BdCell { version });
        }
        if let Some(rest) = token.strip_prefix("TAG:") {
            return Self::parse_len(rest).map(|len| Self::Tag { len });
        }
        if let Some(rest) = token.strip_prefix("FEATURE:") {
            return Self::parse_len(rest).map(|len| Self::Feature { len });
        }

        Err(PrimerError::invalid_grammar(format!(
            "unknown token '{token}'"
        )))
    }

    pub fn parse_fixed(rest: &str) -> PrimerResult<Self> {
        let mut fields = rest.split(':');
        let seq = fields.next().unwrap_or_default().as_bytes().to_vec();
        if seq.is_empty() {
            return Err(PrimerError::invalid_grammar("FIXED sequence is empty"));
        }

        let mut mismatches = 0usize;
        for field in fields {
            if let Some(mm) = field.strip_prefix("mm=") {
                mismatches = Self::parse_len(mm)?;
            } else if let Some(mm) = field.strip_prefix("mm") {
                mismatches = Self::parse_len(mm)?;
            } else {
                return Err(PrimerError::invalid_grammar(format!(
                    "unknown FIXED option '{field}'"
                )));
            }
        }

        Ok(Self::Fixed { seq, mismatches })
    }

    pub fn parse_poly_t(rest: &str) -> PrimerResult<Self> {
        if let Some(min) = rest.strip_prefix("min=") {
            return Self::parse_len(min).map(|min| Self::PolyT { min });
        }

        Err(PrimerError::invalid_grammar(format!(
            "bad POLYT token '{rest}'"
        )))
    }

    pub fn parse_search(rest: &str) -> PrimerResult<Self> {
        let Some((start, end)) = rest.split_once("..") else {
            return Err(PrimerError::invalid_grammar(format!(
                "bad SEARCH range '{rest}'"
            )));
        };

        let start = Self::parse_len(start)?;
        let end = Self::parse_len(end)?;
        if end < start {
            return Err(PrimerError::invalid_grammar(format!(
                "bad SEARCH range '{rest}'"
            )));
        }

        Ok(Self::Search { start, end })
    }

    pub fn parse_insert(rest: &str) -> PrimerResult<Self> {
        let mut fields = rest.split(':');
        let seq = fields.next().unwrap_or_default().as_bytes().to_vec();

        if seq.is_empty() {
            return Err(PrimerError::invalid_grammar("INSERT sequence is empty"));
        }

        let mut mismatches = 0usize;

        for field in fields {
            if let Some(mm) = field.strip_prefix("mm=") {
                mismatches = Self::parse_len(mm)?;
            } else if let Some(mm) = field.strip_prefix("mm") {
                mismatches = Self::parse_len(mm)?;
            } else {
                return Err(PrimerError::invalid_grammar(format!(
                    "unknown INSERT option '{field}'"
                )));
            }
        }

        Ok(Self::Insert { seq, mismatches })
    }

    pub fn parse_len(raw: &str) -> PrimerResult<usize> {
        raw.parse::<usize>()
            .map_err(|_| PrimerError::invalid_grammar(format!("bad integer '{raw}'")))
    }
}
