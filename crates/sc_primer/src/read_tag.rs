use anyhow::Result;
use int_to_dna::IntToDna;
use serde::{Deserialize, Serialize};
use std::fmt;

use crate::GrammarType;

/// Cell/UMI metadata carried with a mapper-facing molecule.
///
/// sc_primer owns this record because primer detection is also the point where
/// the assay provenance (`GrammarType`) becomes known.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct ReadTagRecord {
    pub read_id: String,
    pub original_read_id: Option<String>,
    pub cell_seq: Vec<u8>,
    pub cell_qual: Vec<u8>,
    pub umi_seq: Vec<u8>,
    pub umi_qual: Vec<u8>,
    #[serde(default)]
    pub grammar_type: GrammarType,
}

impl ReadTagRecord {
    /// Escape only the original identifier, never the metadata delimiters.
    /// Percent itself is escaped to keep distinct input IDs distinct.
    fn mapper_safe_read_id(id: &str) -> String {
        use std::fmt::Write;
        let mut safe = String::with_capacity(id.len());
        for byte in id.bytes() {
            if byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-' | b'.' | b':') {
                safe.push(char::from(byte));
            } else {
                write!(&mut safe, "%{byte:02X}").expect("writing to String cannot fail");
            }
        }
        safe
    }
}

impl ReadTagRecord {
    /// Backwards-compatible constructor. External/legacy tags are ordinary GEX
    /// unless the caller explicitly supplies provenance.
    pub fn new(
        read_id: String,
        original_read_id: Option<String>,
        cell_seq: impl AsRef<[u8]>,
        cell_qual: impl AsRef<[u8]>,
        umi_seq: impl AsRef<[u8]>,
        umi_qual: impl AsRef<[u8]>,
    ) -> Self {
        Self::new_with_grammar_type(
            read_id,
            original_read_id,
            cell_seq,
            cell_qual,
            umi_seq,
            umi_qual,
            GrammarType::Gex,
        )
    }

    pub fn new_with_grammar_type(
        read_id: String,
        original_read_id: Option<String>,
        cell_seq: impl AsRef<[u8]>,
        cell_qual: impl AsRef<[u8]>,
        umi_seq: impl AsRef<[u8]>,
        umi_qual: impl AsRef<[u8]>,
        grammar_type: GrammarType,
    ) -> Self {
        Self {
            read_id,
            original_read_id,
            cell_seq: cell_seq.as_ref().to_vec(),
            cell_qual: cell_qual.as_ref().to_vec(),
            umi_seq: umi_seq.as_ref().to_vec(),
            umi_qual: umi_qual.as_ref().to_vec(),
            grammar_type,
        }
    }

    /// Mapper QNAME format v3:
    /// `read|cell|cellqual|umi|umiqual|v3:grammar|`
    ///
    /// The legacy v1 and v2 hex formats are still accepted.
    pub fn extend_qname(&self, qname: &str) -> String {
        format!(
            "{}|{}|{}|{}|{}|v3:{}|",
            ReadTagRecord::mapper_safe_read_id(qname),
            Self::encode_dna(&self.cell_seq),
            Self::encode_quality(&self.cell_qual),
            Self::encode_dna(&self.umi_seq),
            Self::encode_quality(&self.umi_qual),
            self.grammar_type.code(),
        )
    }

    pub fn extend_fastq_qnames(&self, q1: &str, q2: &str) -> (String, String) {
        (self.extend_qname(q1), self.extend_qname(q2))
    }

    pub fn from_qname(qname: &str) -> Result<Self> {
        let mut fields = qname.split('|');
        let read_id = fields
            .next()
            .filter(|id| !id.is_empty())
            .ok_or_else(|| anyhow::anyhow!("QNAME contains an empty read ID: '{qname}'"))?;
        let cell_seq = fields
            .next()
            .ok_or_else(|| anyhow::anyhow!("QNAME is missing cell sequence: '{qname}'"))?;
        let cell_qual = fields
            .next()
            .ok_or_else(|| anyhow::anyhow!("QNAME is missing cell quality: '{qname}'"))?;
        let umi_seq = fields
            .next()
            .ok_or_else(|| anyhow::anyhow!("QNAME is missing UMI sequence: '{qname}'"))?;
        let umi_qual = fields
            .next()
            .ok_or_else(|| anyhow::anyhow!("QNAME is missing UMI quality: '{qname}'"))?;
        let next = fields
            .next()
            .ok_or_else(|| anyhow::anyhow!("QNAME metadata is not terminated: '{qname}'"))?;
        let compact = next.starts_with("v3:");
        let grammar_type = if next.is_empty() {
            GrammarType::Gex
        } else {
            let gt = GrammarType::from_code(next.strip_prefix("v3:").unwrap_or(next))?;
            match (fields.next(), fields.next()) {
                (Some(""), None) => {}
                _ => anyhow::bail!("QNAME contains malformed ReadTagRecord metadata: '{qname}'"),
            }
            gt
        };
        if next.is_empty() && fields.next().is_some() {
            anyhow::bail!("QNAME contains malformed ReadTagRecord metadata: '{qname}'");
        }
        Ok(Self {
            read_id: read_id.to_string(),
            original_read_id: None,
            cell_seq: if compact { Self::decode_dna(cell_seq)? } else { Self::hex_decode(cell_seq)? },
            cell_qual: if compact { Self::decode_quality(cell_qual)? } else { Self::hex_decode(cell_qual)? },
            umi_seq: if compact { Self::decode_dna(umi_seq)? } else { Self::hex_decode(umi_seq)? },
            umi_qual: if compact { Self::decode_quality(umi_qual)? } else { Self::hex_decode(umi_qual)? },
            grammar_type,
        })
    }

    pub fn from_slices(
        read_id: impl Into<String>,
        original_read_id: Option<String>,
        cell_seq: &[u8],
        cell_qual: &[u8],
        umi_seq: &[u8],
        umi_qual: &[u8],
    ) -> Self {
        Self::new(
            read_id.into(),
            original_read_id,
            cell_seq,
            cell_qual,
            umi_seq,
            umi_qual,
        )
    }

    pub fn from_tsv_fields(
        read_id: impl Into<String>,
        original_read_id: Option<String>,
        cell: &str,
        cell_qual: Option<&str>,
        umi: &str,
        umi_qual: Option<&str>,
    ) -> Self {
        Self::new(
            read_id.into(),
            original_read_id,
            cell.as_bytes(),
            cell_qual.map(ReadTagRecord::phred_from_ascii).unwrap_or_default(),
            umi.as_bytes(),
            umi_qual.map(ReadTagRecord::phred_from_ascii).unwrap_or_default(),
        )
    }

    pub fn cell_string(&self) -> String {
        String::from_utf8_lossy(&self.cell_seq).into_owned()
    }
    pub fn umi_string(&self) -> String {
        String::from_utf8_lossy(&self.umi_seq).into_owned()
    }
    pub fn cell_qual_string(&self) -> String {
        ReadTagRecord::phred_to_ascii(&self.cell_qual)
    }
    pub fn umi_qual_string(&self) -> String {
        ReadTagRecord::phred_to_ascii(&self.umi_qual)
    }
}

impl ReadTagRecord {
    // Noncanonical DNA is preserved verbatim using a tagged legacy escape.
    fn encode_dna(data: &[u8]) -> String {
        if data.iter().all(|b| matches!(*b, b'A' | b'C' | b'G' | b'T')) {
            IntToDna::new(data).to_base85()
        } else {
            format!("x:{}", Self::hex_encode(data))
        }
    }

    fn decode_dna(text: &str) -> Result<Vec<u8>> {
        if let Some(raw) = text.strip_prefix("x:") {
            return Self::hex_decode(raw);
        }
        let dna = IntToDna::from_base85(text).map_err(anyhow::Error::msg)?;
        Ok(dna.to_string(dna.size).into_bytes())
    }

    // Numeric Phred scores become Phred+33 ASCII. Escape delimiters,
    // mapper-unsafe characters and out-of-range scores without losing bytes.
    fn encode_quality(data: &[u8]) -> String {
        use std::fmt::Write;
        let mut out = String::with_capacity(data.len());
        for &q in data {
            if q <= 93 && !matches!(q + 33, b'%' | b'|' | b'@' | b'/') {
                out.push(char::from(q + 33));
            } else {
                write!(&mut out, "%{q:02X}").expect("writing to String cannot fail");
            }
        }
        out
    }

    fn decode_quality(text: &str) -> Result<Vec<u8>> {
        let mut out = Vec::with_capacity(text.len());
        let mut bytes = text.as_bytes().iter().copied();
        while let Some(b) = bytes.next() {
            if b == b'%' {
                let hi = bytes.next().and_then(|b| (b as char).to_digit(16));
                let lo = bytes.next().and_then(|b| (b as char).to_digit(16));
                match (hi, lo) {
                    (Some(hi), Some(lo)) => out.push((hi * 16 + lo) as u8),
                    _ => anyhow::bail!("invalid quality escape"),
                }
            } else if (33..=126).contains(&b) {
                out.push(b - 33);
            } else {
                anyhow::bail!("invalid quality character");
            }
        }
        Ok(out)
    }

    /// Recover cell identity from full metadata or historical partial QNAMEs.
    pub fn cell_from_qname(qname: &str) -> Option<String> {
        if let Ok(tag) = Self::from_qname(qname) {
            return String::from_utf8(tag.cell_seq).ok().filter(|s| !s.is_empty());
        }
        let field = qname.split('|').nth(1)?;
        if field.is_empty() { return None; }
        String::from_utf8(Self::hex_decode(field).ok()?).ok()
    }

    fn hex_encode(data: &[u8]) -> String {
        const HEX: &[u8; 16] = b"0123456789abcdef";
        let mut out = String::with_capacity(data.len() * 2);
        for &byte in data {
            out.push(HEX[(byte >> 4) as usize] as char);
            out.push(HEX[(byte & 0x0f) as usize] as char);
        }
        out
    }
    fn hex_decode(s: &str) -> Result<Vec<u8>> {
        if s.len() % 2 != 0 {
            anyhow::bail!("invalid hex string with odd length");
        }
        let mut out = Vec::with_capacity(s.len() / 2);
        for pair in s.as_bytes().chunks_exact(2) {
            out.push(u8::from_str_radix(std::str::from_utf8(pair)?, 16)?);
        }
        Ok(out)
    }

    fn phred_from_ascii(text: &str) -> Vec<u8> {
        text.as_bytes()
            .iter()
            .map(|q| q.saturating_sub(33))
            .collect()
    }
    fn phred_to_ascii(qual: &[u8]) -> String {
        qual.iter().map(|q| q.saturating_add(33) as char).collect()
    }
}

impl fmt::Display for ReadTagRecord {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "read_id={}, original_read_id={}, cell={}, cell_qual={}, umi={}, umi_qual={}, grammar_type={:?}",
            self.read_id, self.original_read_id.as_deref().unwrap_or("-"), self.cell_string(),
            self.cell_qual_string(), self.umi_string(), self.umi_qual_string(), self.grammar_type)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compact_qname_roundtrip_all_quality_bytes() {
        let qual: Vec<u8> = (0..=255).collect();
        let tag = ReadTagRecord::new("read".into(), None, b"ACGTAAAA", &qual, b"NacT", &qual);
        let qname = tag.extend_qname("read");
        assert!(qname.contains("|v3:"));
        assert!(!qname.contains('@') && !qname.contains('/'));
        assert!(qname.bytes().all(|b| (33..=126).contains(&b)));
        assert_eq!(ReadTagRecord::from_qname(&qname).unwrap(), tag);
        assert_eq!(ReadTagRecord::cell_from_qname(&qname).as_deref(), Some("ACGTAAAA"));
    }

    #[test]
    fn bd_barcode_preserves_nucleotide_length() {
        let cell = b"TGTGTTCGCTTGTGTTGTTTGTGGCTG";
        let tag = ReadTagRecord::new("read".into(), None, cell, [40; 27], b"AAAAAA", [40; 6]);
        let qname = tag.extend_qname("read");
        assert_eq!(ReadTagRecord::from_qname(&qname).unwrap(), tag);
        assert_eq!(ReadTagRecord::cell_from_qname(&qname).as_deref(), Some(std::str::from_utf8(cell).unwrap()));
    }

    #[test]
    fn legacy_qnames_and_compact_size() {
        let legacy = "read|41434754|28282828|5447|2727|";
        let tag = ReadTagRecord::from_qname(legacy).unwrap();
        assert_eq!(tag.cell_seq, b"ACGT");
        assert_eq!(tag.cell_qual, vec![40; 4]);
        let v2 = format!("{}{}|", legacy, tag.grammar_type.code());
        assert_eq!(ReadTagRecord::from_qname(&v2).unwrap(), tag);
        assert_eq!(ReadTagRecord::cell_from_qname("read|41434754").as_deref(), Some("ACGT"));
        let long = ReadTagRecord::new("read".into(), None, b"ACGTACGTACGTACGT", [40;16], b"ACGTACGTACGT", [40;12]);
        assert!(long.extend_qname("read").len() < 70);
        assert_eq!(ReadTagRecord::from_qname(&long.extend_qname("read")).unwrap(), long);
    }
}
