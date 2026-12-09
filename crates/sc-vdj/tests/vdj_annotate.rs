use std::{fs, process::Command};
#[test]
fn exact_matches_and_convergence() {
    let tmp = tempfile::tempdir().unwrap();
    let p = tmp.path();
    let header = "cell_id\tsequence_id\tproductive\tlocus\tv_call\tj_call\tcdr3\tcdr3_aa\n";
    fs::write(p.join("a.tsv"), format!("{header}c1\ts1\tT\tTRB\tTRBV1\tTRBJ1\tGCT\tA\nc1\ts2\tT\tTRB\tTRBV1\tTRBJ1\tGCT\tA\nc2\ts3\tF\tTRB\tTRBV1\tTRBJ1\tGCA\tA\n")).unwrap();
    fs::write(p.join("b.tsv"), format!("{header}c1\ts1\tT\tTRB\tTRBV1\tTRBJ1\tGCC\tA\nc2\ts2\tT\tTRA\tTRBV1\tTRBJ1\tGCA\tA\nc3\ts3\tT\tTRB\tTRBV1\tTRBJ1\tTTT\tA\n")).unwrap();
    fs::write(p.join("ref.tsv"), "locus\tv_call\tj_call\tcdr3_aa\treference_id\tantigen\tepitope\thla\tevidence\tdatabase\tspecies\nTRB\tTRBV1\tTRBJ1\tA\tr1\tantigen1\tpep\tHLA-A\tbinding\ttest\thuman\nTRB\tTRBV1\tTRBJ1\tA\tr2\tantigen2\tpep\tHLA-B\tbinding\ttest\thuman\n").unwrap();
    let status = Command::new(env!("CARGO_BIN_EXE_vdj-annotate"))
        .current_dir(p)
        .args([
            "--airr",
            "A=a.tsv",
            "--airr",
            "B=b.tsv",
            "--reference",
            "ref.tsv",
            "--out",
            "out",
        ])
        .status()
        .unwrap();
    assert!(status.success());
    let conv = fs::read_to_string(p.join("out/convergence.tsv")).unwrap();
    assert_eq!(conv.lines().count(), 4);
    assert!(conv
        .lines()
        .skip(1)
        .all(|l| l.ends_with("\t2\t2\t2\tdistinct_nt_same_cdr3_aa_candidate")));
    let hits = fs::read_to_string(p.join("out/antigen_candidates.tsv")).unwrap();
    assert_eq!(hits.lines().count(), 7);
    assert!(hits.contains("antigen1") && hits.contains("antigen2"));
}
