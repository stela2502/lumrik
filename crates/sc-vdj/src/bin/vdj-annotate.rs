//! Post-reconstruction exact receptor evidence; no BAM access required.
use anyhow::{ensure, Context, Result};
use clap::Parser;
use sc_vdj::airr::{read_airr, AirrRecord};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::PathBuf,
};

#[derive(Parser)]
#[command(
    version,
    about = "Annotate AIRR with exact reference matches and nucleotide convergence candidates"
)]
struct Args {
    /// One AIRR TSV per sample, specified as SAMPLE=PATH. Sample names must be unique.
    #[arg(long, required = true)]
    airr: Vec<String>,
    /// Normalized reference TSV (see sc-vdj README).
    #[arg(long)]
    reference: Option<PathBuf>,
    /// New output directory (must not exist).
    #[arg(long)]
    out: PathBuf,
}

#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct Key {
    locus: String,
    v: String,
    j: String,
    aa: String,
}
fn field<'a>(r: &'a AirrRecord, k: &str) -> &'a str {
    r.get(k).map(String::as_str).unwrap_or("").trim()
}
fn key(r: &AirrRecord) -> Option<Key> {
    let locus = field(r, "locus");
    let v = field(r, "v_call");
    let j = field(r, "j_call");
    let aa = field(r, "cdr3_aa").to_ascii_uppercase();
    if !matches!(locus, "IGH" | "IGK" | "IGL" | "TRA" | "TRB" | "TRG" | "TRD")
        || [v, j]
            .iter()
            .any(|s| s.is_empty() || s.contains(',') || s.contains(';') || s.contains(' '))
        || aa.is_empty()
        || !aa.bytes().all(|b| b"ACDEFGHIKLMNPQRSTVWY".contains(&b))
    {
        return None;
    }
    Some(Key {
        locus: locus.into(),
        v: v.into(),
        j: j.into(),
        aa,
    })
}
fn productive(r: &AirrRecord) -> bool {
    matches!(
        field(r, "productive").to_ascii_lowercase().as_str(),
        "t" | "true" | "1"
    )
}
// Require the nucleotide sequence to translate to the stated CDR3 protein.
fn dna(r: &AirrRecord, k: &Key) -> Option<String> {
    let nt = field(r, "cdr3").to_ascii_uppercase();
    if nt.len() != k.aa.len() * 3 {
        return None;
    }
    let code = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    for (codon, aa) in nt.as_bytes().chunks_exact(3).zip(k.aa.bytes()) {
        let mut i = 0;
        for b in codon {
            i = i * 4 + b"TCAG".iter().position(|x| x == b)?;
        }
        if code[i] != aa {
            return None;
        }
    }
    Some(nt)
}
#[derive(Default)]
struct Group {
    variants: BTreeSet<String>,
    cells: BTreeSet<(String, String)>,
    samples: BTreeSet<String>,
}
fn groups(rows: &[(String, AirrRecord)]) -> BTreeMap<Key, Group> {
    let mut groups = BTreeMap::<Key, Group>::new();
    for (sample, r) in rows {
        if !productive(r) {
            continue;
        }
        let Some(k) = key(r) else {
            continue;
        };
        let Some(nt) = dna(r, &k) else {
            continue;
        };
        let g = groups.entry(k).or_default();
        g.variants.insert(nt);
        g.cells.insert((sample.clone(), field(r, "cell_id").into()));
        g.samples.insert(sample.clone());
    }
    groups
}
const REF_FIELDS: [&str; 7] = [
    "reference_id",
    "antigen",
    "epitope",
    "hla",
    "evidence",
    "database",
    "species",
];
fn references(path: &PathBuf) -> Result<BTreeMap<Key, Vec<AirrRecord>>> {
    let mut reader = csv::ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let headers = reader.headers()?.clone();
    ensure!(
        headers.iter().collect::<BTreeSet<_>>().len() == headers.len(),
        "duplicate reference headers"
    );
    for col in ["locus", "v_call", "j_call", "cdr3_aa"]
        .into_iter()
        .chain(REF_FIELDS)
    {
        ensure!(
            headers.iter().any(|h| h == col),
            "missing reference column {col}"
        );
    }
    let mut out = BTreeMap::<Key, Vec<AirrRecord>>::new();
    for row in reader.records() {
        let row = row?;
        let r: AirrRecord = headers
            .iter()
            .zip(row.iter())
            .map(|(k, v)| (k.into(), v.into()))
            .collect();
        let k = key(&r).context("invalid or ambiguous reference receptor key")?;
        for col in ["reference_id", "antigen", "evidence", "database", "species"] {
            ensure!(!field(&r, col).is_empty(), "empty reference {col}");
        }
        out.entry(k).or_default().push(r);
    }
    Ok(out)
}
fn main() -> Result<()> {
    let a = Args::parse();
    let mut rows = Vec::new();
    let mut samples = BTreeSet::new();
    for input in &a.airr {
        let (sample, path) = input
            .split_once('=')
            .context("--airr expects SAMPLE=PATH")?;
        ensure!(
            !sample.is_empty() && samples.insert(sample.to_owned()),
            "empty or duplicate sample name"
        );
        eprintln!("Reading {sample}: {path}");
        rows.extend(
            read_airr(&PathBuf::from(path))?
                .into_iter()
                .map(|r| (sample.to_owned(), r)),
        );
    }
    let refs = a
        .reference
        .as_ref()
        .map(references)
        .transpose()?
        .unwrap_or_default();
    let gs = groups(&rows);
    std::fs::create_dir(&a.out)?;
    let mut conv = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(a.out.join("convergence.tsv"))?;
    conv.write_record([
        "sample_id",
        "cell_id",
        "sequence_id",
        "locus",
        "v_call",
        "j_call",
        "cdr3",
        "cdr3_aa",
        "structural_id",
        "distinct_cdr3_nt",
        "cells",
        "samples",
        "interpretation",
    ])?;
    let mut hits = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(a.out.join("antigen_candidates.tsv"))?;
    hits.write_record([
        "sample_id",
        "cell_id",
        "sequence_id",
        "locus",
        "v_call",
        "j_call",
        "cdr3_aa",
        "match_type",
        "reference_id",
        "antigen",
        "epitope",
        "hla",
        "evidence",
        "database",
        "species",
    ])?;
    for (sample, r) in &rows {
        if !productive(r) {
            continue;
        }
        let Some(k) = key(r) else {
            continue;
        };
        if let Some(g) = gs
            .get(&k)
            .filter(|g| g.variants.len() > 1 && dna(r, &k).is_some())
        {
            conv.write_record([
                sample.as_str(),
                field(r, "cell_id"),
                field(r, "sequence_id"),
                &k.locus,
                &k.v,
                &k.j,
                field(r, "cdr3"),
                &k.aa,
                field(r, "lumrik_structural_id"),
                &g.variants.len().to_string(),
                &g.cells.len().to_string(),
                &g.samples.len().to_string(),
                "distinct_nt_same_cdr3_aa_candidate",
            ])?;
        }
        if let Some(matches) = refs.get(&k).filter(|_| dna(r, &k).is_some()) {
            for reference in matches {
                let mut record = vec![
                    sample.as_str(),
                    field(r, "cell_id"),
                    field(r, "sequence_id"),
                    &k.locus,
                    &k.v,
                    &k.j,
                    &k.aa,
                    "exact_single_chain_cdr3_aa_vj",
                ];
                record.extend(REF_FIELDS.iter().map(|col| field(reference, col)));
                hits.write_record(record)?;
            }
        }
    }
    conv.flush()?;
    hits.flush()?;
    eprintln!(
        "Processed {} rearrangements from {} samples",
        rows.len(),
        samples.len()
    );
    Ok(())
}
