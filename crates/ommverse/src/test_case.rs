//! Small synthetic reference built through the production UCSC importer.
use crate::Ommverse;
use anyhow::{Result, Context};
use bigtools::{BigBedWrite, BedEntry, beddata::BedParserStreamingIterator};
use std::{collections::HashMap, fs, io::Write, path::{Path, PathBuf}};
use std::sync::atomic::{AtomicU64, Ordering};

/// Owns the reference files for the lifetime of the loaded model.
/// Coordinates are synthetic; `hg38` selects the production UCSC adapters.
pub struct TestCase {
    directory: PathBuf,
    pub root: PathBuf,
    pub index: PathBuf,
    pub bed: PathBuf,
    pub ommverse: Ommverse,
}
impl Drop for TestCase {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.directory);
    }
}
struct Scratch(PathBuf);
impl Drop for Scratch {
    fn drop(&mut self) { let _ = fs::remove_dir_all(&self.0); }
}

/// Create an independent, offline reference with two strand orientations.
/// No external executables, downloads or real human reference are required.
pub fn test_case() -> Result<TestCase> {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let directory = loop {
        let path = std::env::temp_dir().join(format!("ommverse-test-{}-{}", std::process::id(), NEXT.fetch_add(1, Ordering::Relaxed)));
        match fs::create_dir(&path) {
            Ok(()) => break path,
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e.into()),
        }
    };
    let mut scratch = Scratch(directory.clone());
    let root = directory.join("hg38");
    for sub in ["Genome", "Genes", "Protein", "Chromatin/FANTOM5", "Chromatin/ENCODE4"] {
        fs::create_dir_all(root.join(sub))?;
    }
    // All-A genomic sequence: plus CDS is AAA (lysine), minus CDS TTT (phenylalanine).
    let mut two = fs::File::create(root.join("Genome/hg38.2bit"))?;
    for word in [0x1A412743u32, 0, 1, 0] { two.write_all(&word.to_be_bytes())?; }
    two.write_all(b"\x04chr1")?;
    two.write_all(&25u32.to_be_bytes())?;
    for word in [10000u32, 0, 0, 0] { two.write_all(&word.to_be_bytes())?; }
    two.write_all(&vec![0xaa; 2500])?;
    drop(two);
    fs::write(root.join("Genome/hg38.chrom.sizes"), "chr1\t10000\n")?;
    let mut gtf = String::new();
    for (gene, tx, protein, strand, offset) in [("ALPHA", "TX_A", "P_A", "+", 100u32), ("BETA", "TX_B", "P_B", "-", 5000)] {
        let attrs = format!("gene_id \"{gene}\"; gene_name \"{gene}\"; transcript_id \"{tx}\"; transcript_name \"{tx}\"; protein_id \"{protein}\"; gene_type \"protein_coding\";");
        for (kind, start, end, phase) in [("transcript", 0, 100, "."), ("exon", 0, 30, "."), ("exon", 60, 100, "."), ("CDS", 6, 30, "0"), ("CDS", 60, 90, "0")] {
            gtf.push_str(&format!("chr1\tfixture\t{kind}\t{}\t{}\t.\t{strand}\t{phase}\t{attrs}\n", offset + start + 1, offset + end));
        }
    }
    fs::write(root.join("Genes/gencode.fixture.gtf"), gtf)?;
    write_bigbed(&root.join("Protein/unipAliSwissprot.bb"), &[(106, 130, "P_A"), (5006, 5030, "P_B")])?;
    let mut enhancer = flate2::write::GzEncoder::new(fs::File::create(root.join("Chromatin/FANTOM5/F5.hg38.enhancers.bed.gz"))?, flate2::Compression::default());
    enhancer.write_all(b"chr1\t150\t250\tENH_A\t100\t.\t150\t250\t0\t1\t100\t0\n")?;
    enhancer.finish()?;
    write_bigbed(&root.join("Chromatin/ENCODE4/TFrPeakClusters.bb"), &[(150, 250, "CTCF-A\t100\t.\t150\t250\t0\t1\t100\t0\tCTCF"), (300, 350, "CTCF-B\t100\t.\t300\t350\t0\t1\t50\t0\tCTCF")])?;
    let bed = root.join("input.bed");
    fs::write(&bed, "chr1\t100\t200\tinput_A\n")?;
    fs::write(root.join("reference.bed"), "chr1\t150\t250\tref_A\n")?;
    let ommverse = Ommverse::build_ucsc(&root).context("building synthetic Ommverse reference")?;
    let index = root.join("fixture.ommverse");
    ommverse.save(&index)?;
    let ommverse = Ommverse::load(&index)?;
    scratch.0 = PathBuf::new();
    Ok(TestCase { directory, root, index, bed, ommverse })
}

fn write_bigbed(path: &Path, records: &[(u32, u32, &str)]) -> Result<()> {
    let chroms = HashMap::from([("chr1".to_owned(), 10000u32)]);
    let mut writer = BigBedWrite::create_file(path, chroms)?;
    writer.options.max_zooms = 0;
    writer.options.channel_size = 0;
    let runtime = tokio::runtime::Builder::new_current_thread().build()?;
    let iter = records.iter().map(|&(start, end, rest)| ("chr1".to_owned(), BedEntry { start, end, rest: rest.to_owned() }));
    writer.write(BedParserStreamingIterator::wrap_infallible_iter(iter, true), runtime)
        .map_err(|e| anyhow::anyhow!("writing fixture BigBed {}: {e}", path.display()))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn production_build_roundtrip_and_strand_sequences() {
        let fixture = crate::test_case().unwrap();
        let omm = &fixture.ommverse;
        assert!(omm.gene("ALPHA").is_some());
        assert!(omm.gene("BETA").is_some());
        assert_eq!(omm.transcript_sequence("TX_A").unwrap().to_string(70), "A".repeat(70));
        assert_eq!(omm.transcript_sequence("TX_B").unwrap().to_string(70), "T".repeat(70));
        assert_eq!(omm.transcript_coding_sequence("TX_A").unwrap().unwrap().to_string(54), "A".repeat(54));
        assert_eq!(omm.transcript_coding_sequence("TX_B").unwrap().unwrap().to_string(54), "T".repeat(54));
        assert_eq!(omm.protein_sequence("P_A").unwrap().to_bytes(), vec![b'K'; 18]);
        assert_eq!(omm.protein_sequence("P_B").unwrap().to_bytes(), vec![b'F'; 18]);
        let blocks = |tx: &str, start, end| {
            omm.transcript(tx).unwrap().protein_range_to_genomic_blocks(start, end)
                .into_iter().map(|b| (b.start, b.end)).collect::<Vec<_>>()
        };
        assert_eq!(blocks("TX_A", 7, 9), vec![(127, 130), (160, 163)]);
        assert_eq!(blocks("TX_B", 9, 11), vec![(5027, 5030), (5060, 5063)]);
    }
}
