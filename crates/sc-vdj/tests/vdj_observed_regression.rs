//! Historical AIRR calls are a comparison baseline, not biological truth.
use sc_vdj::index::{AnnotationReference, ReceptorAnnotation, SegmentMatch, VdjIndex};
use std::{collections::{BTreeMap, HashMap}, time::Instant};

const DATA: &str = include_str!("data/vdj_observed_regression.tsv");

#[test]
fn observed_fixture_integrity() {
    let rows: Vec<_> = DATA.lines().skip(1).collect();
    assert_eq!(rows.len(), 4095);
    for row in rows {
        let f: Vec<_> = row.split('\t').collect();
        assert_eq!(f.len(), 10, "{row}");
        assert!(!f[3].is_empty() && f[3].bytes().all(|b| matches!(b, b'A'|b'C'|b'G'|b'T')), "{}", f[0]);
    }
}

fn matches_expected(hits: &[SegmentMatch], expected: &str) -> bool {
    hits.iter().any(|h| expected.split(',').any(|e| e.trim() == h.name.as_str()))
}
fn names(hits: &[SegmentMatch]) -> String {
    hits.iter().map(|h| h.name.as_str()).collect::<Vec<_>>().join(",")
}
fn validate(hits: &[SegmentMatch], len: usize, case: &str) {
    for h in hits {
        assert!(h.query_start < h.query_end && h.query_end <= len, "{case}: invalid query coordinates {h:?}");
        assert!(h.reference_start < h.reference_end, "{case}: invalid reference coordinates {h:?}");
        assert_eq!(h.query_end-h.query_start, h.reference_end-h.reference_start, "{case}: ungapped lengths differ {h:?}");
        assert!(h.mismatches <= h.query_end-h.query_start, "{case}: invalid mismatches {h:?}");
        if let Some(a) = h.query_anchor { assert!(a >= h.query_start && a+3 <= h.query_end, "{case}: invalid anchor {h:?}"); }
    }
}

fn run(source: AnnotationReference) -> anyhow::Result<()> {
    let path = std::env::var("VDJ_REGRESSION_INDEX").expect("set VDJ_REGRESSION_INDEX to the index used for test.bam");
    let index = VdjIndex::load(path)?;
    let engine = index.annotation_index(source)?;
    let imgt = source == AnnotationReference::Imgt;
    let mut cache: HashMap<&str, Vec<ReceptorAnnotation>> = HashMap::new();
    let mut counts: BTreeMap<(String,String,String), [usize;4]> = BTreeMap::new();
    let mut failures = 0;
    let start = Instant::now();
    let report_path = std::env::var("VDJ_REGRESSION_REPORT").unwrap_or_else(|_| format!("vdj-observed-{source:?}.tsv"));
    let mut report = csv::WriterBuilder::new().delimiter(b'\t').from_path(&report_path)?;
    report.write_record(["case","locus","status","segment","expected","actual","result","sequence"])?;
    for row in DATA.lines().skip(1) {
        let f: Vec<_> = row.split('\t').collect();
        if !cache.contains_key(f[3]) { cache.insert(f[3], engine.annotate(f[3].as_bytes())?); }
        let calls = &cache[f[3]];
        for c in calls { for h in [&c.v,&c.d,&c.j,&c.c] { validate(h, f[3].len(), f[0]); } }
        let top = calls.first().filter(|c| c.chain.as_str()==f[1]);
        let empty: &[SegmentMatch] = &[];
        let fields = [("V", if imgt {f[8]} else {f[4]}, top.map_or(empty, |c| c.v.as_slice())),
                      ("D", if imgt {""} else {f[5]}, top.map_or(empty, |c| c.d.as_slice())),
                      ("J", if imgt {f[9]} else {f[6]}, top.map_or(empty, |c| c.j.as_slice())),
                      ("C", if imgt {""} else {f[7]}, top.map_or(empty, |c| c.c.as_slice()))];
        for (kind, expected, hits) in fields {
            let result = if expected.is_empty() { "unlabelled" } else if matches_expected(hits, expected) { "match" } else if hits.is_empty() { "missing" } else { "different" };
            let n = counts.entry((f[1].into(),f[2].into(),kind.into())).or_default();
            n[match result {"match"=>0,"missing"=>1,"different"=>2,_=>3}] += 1;
            if matches!(result,"missing"|"different") { failures += 1; }
            report.write_record([f[0],f[1],f[2],kind,expected,&names(hits),result,f[3]])?;
        }
    }
    report.flush()?;
    eprintln!("{source:?}: {} distinct sequences in {:.3}s; report {report_path}",cache.len(),start.elapsed().as_secs_f64());
    for ((locus,status,kind),n) in counts { eprintln!("{locus}\t{status}\t{kind}\tmatch={} missing={} different={} unlabelled={}",n[0],n[1],n[2],n[3]); }
    if std::env::var_os("VDJ_REGRESSION_STRICT").is_some() { assert_eq!(failures,0,"historical disagreements; inspect {report_path}"); }
    Ok(())
}

#[test]
#[ignore = "requires original external VDJ reference index"]
fn genomic_observed_regression() -> anyhow::Result<()> { run(AnnotationReference::Genomic) }

#[test]
#[ignore = "requires original external VDJ reference index with IMGT"]
fn imgt_observed_regression() -> anyhow::Result<()> { run(AnnotationReference::Imgt) }
