//! Lossless (string-valued) AIRR TSV ingestion, including vendor extensions.
use anyhow::{ensure, Context, Result};
use std::{collections::{BTreeMap, BTreeSet}, path::Path};

pub type AirrRecord = BTreeMap<String, String>;

pub fn read_airr(path: &Path) -> Result<Vec<AirrRecord>> {
    let mut reader = csv::ReaderBuilder::new().delimiter(b'\t').from_path(path)
        .with_context(|| format!("opening AIRR {}", path.display()))?;
    let headers = reader.headers()?.clone();
    ensure!(headers.iter().collect::<BTreeSet<_>>().len() == headers.len(), "duplicate AIRR headers");
    for key in ["cell_id", "sequence_id"] {
        ensure!(headers.iter().any(|h| h == key), "missing AIRR column {key}");
    }
    let mut rows = Vec::new();
    for row in reader.records() {
        let row = row?;
        let record: AirrRecord = headers.iter().zip(row.iter())
            .map(|(k,v)| (k.to_owned(), v.to_owned())).collect();
        ensure!(!record["cell_id"].trim().is_empty() && !record["sequence_id"].trim().is_empty(), "empty AIRR cell_id or sequence_id");
        rows.push(record);
    }
    Ok(rows)
}
