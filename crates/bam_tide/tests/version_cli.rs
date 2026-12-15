// Verify that every executable in this crate reports its Cargo package version.
// These are integration tests: Cargo builds the binaries and supplies their paths.
use std::process::Command;

fn check_version(binary: &str, path: &str) {
    let output = Command::new(path)
        .arg("--version")
        .output()
        .unwrap_or_else(|e| panic!("could not execute {binary}: {e}"));
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "{binary} --version failed ({}): stdout={stdout:?}, stderr={stderr:?}",
        output.status
    );
    let version = env!("CARGO_PKG_VERSION");
    assert!(
        stdout.contains(version),
        "{binary} --version should contain Cargo package version {version:?}; got {stdout:?}"
    );
}

#[test]
fn version_bam_coverage_0() {
    check_version("bam-coverage", env!("CARGO_BIN_EXE_bam-coverage"));
}

#[test]
fn version_bam_quant_1() {
    check_version("bam-quant", env!("CARGO_BIN_EXE_bam-quant"));
}

#[test]
fn version_bam_subset_tag_3() {
    check_version("bam-subset-tag", env!("CARGO_BIN_EXE_bam-subset-tag"));
}

#[test]
fn version_bam_transcriptome_to_genome_5() {
    check_version("bam-transcriptome-to-genome", env!("CARGO_BIN_EXE_bam-transcriptome-to-genome"));
}

#[test]
fn version_fastq_primer_restore_7() {
    check_version("fastq-primer-restore", env!("CARGO_BIN_EXE_fastq-primer-restore"));
}

#[test]
fn version_gtf_splice_index_9() {
    check_version("gtf-splice-index", env!("CARGO_BIN_EXE_gtf-splice-index"));
}

