//! Lossless (string-valued) AIRR TSV ingestion, including vendor extensions.
use anyhow::{ensure, Context, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

pub type AirrRecord = BTreeMap<String, String>;

pub fn read_airr(path: &Path) -> Result<Vec<AirrRecord>> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .with_context(|| format!("opening AIRR {}", path.display()))?;
    let headers = reader.headers()?.clone();
    ensure!(
        headers.iter().collect::<BTreeSet<_>>().len() == headers.len(),
        "duplicate AIRR headers"
    );
    for key in ["cell_id", "sequence_id"] {
        ensure!(
            headers.iter().any(|h| h == key),
            "missing AIRR column {key}"
        );
    }
    let mut rows = Vec::new();
    for row in reader.records() {
        let row = row?;
        let record: AirrRecord = headers
            .iter()
            .zip(row.iter())
            .map(|(k, v)| (k.to_owned(), v.to_owned()))
            .collect();
        ensure!(
            !record["cell_id"].trim().is_empty() && !record["sequence_id"].trim().is_empty(),
            "empty AIRR cell_id or sequence_id"
        );
        rows.push(record);
    }
    Ok(rows)
}

/// Versioned, sequence-independent compact structural ID. Segment IDs are
/// reference-index scoped; this is not a biological clonotype identifier.
pub fn structural_id(id: &crate::RecombinationId, locus: &str) -> Result<String> {
    use base64::{engine::general_purpose::URL_SAFE_NO_PAD, Engine};
    let chain = ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"]
        .iter()
        .position(|c| *c == locus)
        .context("unknown receptor locus")?;
    let candidates = id.decode_numeric_candidates().map_err(anyhow::Error::msg)?;
    ensure!(
        candidates.len() == 1,
        "ambiguous structural recombination ID"
    );
    let d = &candidates[0];
    ensure!(
        d.chain.is_none_or(|c| c.to_string() == locus),
        "recombination locus mismatch"
    );
    let junction = u32::from(d.p_v3_len)
        + u32::from(d.n1_len)
        + u32::from(d.p_d5_len.unwrap_or(0))
        + u32::from(d.d_retained_len.unwrap_or(0))
        + u32::from(d.p_d3_len.unwrap_or(0))
        + u32::from(d.n2_len.unwrap_or(0))
        + u32::from(d.p_j5_len);
    let mut bytes = vec![1, chain as u8];
    for value in [
        u32::try_from(d.v_id)?,
        u32::from(d.v_del_3),
        junction,
        u32::from(d.j_del_5),
        u32::try_from(d.j_id)?,
    ] {
        bytes.extend_from_slice(&u16::try_from(value)?.to_be_bytes());
    }
    Ok(URL_SAFE_NO_PAD.encode(bytes))
}
