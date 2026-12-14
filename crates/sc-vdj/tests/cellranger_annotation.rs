//! Temporary local comparison; Cell Ranger is not ground truth.
use sc_vdj::index::{AnnotationReference, VdjIndex};
use std::{collections::{BTreeMap, BTreeSet}, path::PathBuf};

fn gene(s: &str) -> &str { s.trim().split('*').next().unwrap_or("") }

fn run(source: AnnotationReference) -> anyhow::Result<()> {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/cellranger_regression");
    let index = VdjIndex::load(std::env::var("VDJ_REGRESSION_INDEX")?)?;
    let engine = index.annotation_index(source)?;
    let mut input = csv::ReaderBuilder::new().delimiter(b'\t').from_path(dir.join("cellranger_regression.tsv"))?;
    let header = input.headers()?.clone();
    let col = |name: &str| header.iter().position(|x| x == name).expect(name);
    let mut out = csv::WriterBuilder::new().delimiter(b'\t').from_path(dir.join(format!("annotation-{source:?}.tsv")))?;
    out.write_record(["cell","contig","expected_locus","top_locus","segment","expected","expected_start","expected_end","actual","result","query_start_0","query_end_exclusive","mismatches","query_anchor_0","anchors_in_frame","observed_fragment"])?;
    let mut counts = BTreeMap::new();
    let mut cells = BTreeSet::new();
    let mut n = 0;
    let start = std::time::Instant::now();
    for row in input.records() {
        let row = row?;
        let get = |name: &str| &row[col(name)];
        let seq = get("sequence");
        let v = get("v_call");
        let locus = &v[..3];
        cells.insert(get("cell_id").to_owned());
        n += 1;
        let calls = engine.annotate(seq.as_bytes())?;
        let top = calls.first();
        let top_locus = top.map(|c| c.chain.as_str()).unwrap_or("");
        let selected = top.filter(|c| c.chain.as_str() == locus);
        for (kind, prefix) in [("V","v"),("D","d"),("J","j"),("C","c")] {
            let expected = get(&format!("{prefix}_call"));
            let hits = selected.map(|c| match kind { "V" => &c.v, "D" => &c.d, "J" => &c.j, _ => &c.c });
            let hits = hits.map(Vec::as_slice).unwrap_or(&[]);
            let result = if expected.is_empty() { if hits.is_empty() { "both_absent" } else { "additional" } } else if hits.is_empty() { "missing" } else if hits.iter().any(|h| expected.split(',').any(|e| gene(e)==gene(&h.name))) { "match" } else { "different" };
            *counts.entry((locus.to_owned(),kind,result)).or_insert(0usize) += 1;
            let frame = selected.and_then(|c| c.anchors_in_frame).map(|x| x.to_string()).unwrap_or_default();
            let es = get(&format!("{prefix}_sequence_start"));
            let ee = get(&format!("{prefix}_sequence_end"));
            if hits.is_empty() { out.write_record([get("cell_id"),get("sequence_id"),locus,top_locus,kind,expected,es,ee,"",result,"","","","",&frame,""])?; }
            for h in hits {
                assert!(h.query_start < h.query_end && h.query_end <= seq.len(), "{}: {h:?}", get("sequence_id"));
                out.write_record([get("cell_id"),get("sequence_id"),locus,top_locus,kind,expected,es,ee,&h.name,result,&h.query_start.to_string(),&h.query_end.to_string(),&h.mismatches.to_string(),&h.query_anchor.map(|x|x.to_string()).unwrap_or_default(),&frame,&seq[h.query_start..h.query_end]])?;
            }
        }
    }
    out.flush()?;
    assert_eq!((cells.len(),n),(100,216));
    eprintln!("{source:?}: {n} contigs in {:?}",start.elapsed());
    for ((locus,kind,result),count) in counts { eprintln!("{locus}\t{kind}\t{result}\t{count}"); }
    Ok(())
}
#[test]
#[ignore = "local patient-derived fixture and external index"]
fn genomic() -> anyhow::Result<()> { run(AnnotationReference::Genomic) }
#[test]
#[ignore = "local patient-derived fixture and external index"]
fn imgt() -> anyhow::Result<()> { run(AnnotationReference::Imgt) }
