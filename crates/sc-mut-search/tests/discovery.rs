use rust_htslib::bcf::{self, Read};
use std::{collections::BTreeSet, path::PathBuf, process::Command};

struct Scratch(PathBuf);
impl Drop for Scratch {
    fn drop(&mut self) { let _ = std::fs::remove_dir_all(&self.0); }
}

#[test]
fn discovers_selected_targets_without_sample_quantification() {
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let scratch = Scratch(std::env::temp_dir().join(format!("sc-mut-search-{}-{}",
        std::process::id(), std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_nanos())));
    std::fs::create_dir(&scratch.0).unwrap();
    let vcf = scratch.0.join("targets.vcf");
    let output = Command::new(env!("CARGO_BIN_EXE_sc-mut-search"))
        .arg("discover").arg("--bam")
        .arg(fixtures.join("treated.sam")).arg(fixtures.join("control.sam"))
        .arg("--reference").arg(fixtures.join("reference.fa"))
        .args(["--substitutions", "C:T,G:A", "--out"]).arg(&vcf)
        .output().unwrap();
    assert!(output.status.success(), "scanner failed: {}", String::from_utf8_lossy(&output.stderr));
    let mut reader = bcf::Reader::from_path(&vcf).unwrap();
    assert!(reader.header().samples().is_empty());
    let mut actual = BTreeSet::new();
    for record in reader.records() {
        let record = record.unwrap();
        assert_eq!(record.rid(), Some(0));
        let alleles = record.alleles();
        assert_eq!(alleles.len(), 2);
        assert!(actual.insert((record.pos()+1, alleles[0][0], alleles[1][0])));
    }
    let expected = BTreeSet::from([
        (31, b'C', b'T'),
        (91, b'G', b'A'),
        (211, b'C', b'T'),
    ]);
    assert_eq!(actual, expected);
}

#[test]
fn synthetic_bulk_selected_sample_discovery() {
    let scratch = Scratch(std::env::temp_dir().join(format!("sc-mut-bulk-{}", std::process::id())));
    sc_simulate::FixtureArgs::generate_bulk(&scratch.0).unwrap();
    for threads in ["1", "4"] {
        let vcf = scratch.0.join(format!("discovered-{threads}.vcf"));
        let output = Command::new(env!("CARGO_BIN_EXE_sc-mut-search"))
            .args(["discover", "--bam"]).arg(scratch.0.join("treated.sam"))
            .arg("--reference").arg(scratch.0.join("genome.fa"))
            .args(["--threads", threads, "--batch-size", "12", "--substitutions", "C:T,G:A", "--out"])
            .arg(&vcf).output().unwrap();
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        let mut reader = bcf::Reader::from_path(&vcf).unwrap();
        let actual: Vec<_> = reader.records().map(|record| {
            let record = record.unwrap();
            assert_eq!(record.rid(), Some(0));
            let alleles = record.alleles();
            (record.pos()+1, alleles[0][0], alleles[1][0])
        }).collect();
        assert_eq!(actual, vec![(500, b'C', b'T')]);
    }
}
