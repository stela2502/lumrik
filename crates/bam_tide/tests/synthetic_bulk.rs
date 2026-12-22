use anyhow::Result;
use flate2::read::GzDecoder;
use std::{fs::File, io::{BufRead, BufReader}, path::Path, process::Command};

fn total(path: &Path) -> Result<f64> {
    let reader = BufReader::new(GzDecoder::new(File::open(path)?));
    let mut rows = reader.lines().filter(|line| line.as_ref().map_or(true, |s| !s.starts_with('%') && !s.trim().is_empty()));
    let dimensions = rows.next().expect("matrix dimensions")?;
    let nnz: usize = dimensions.split_whitespace().nth(2).unwrap().parse()?;
    let mut sum = 0.;
    let mut count = 0;
    for row in rows {
        sum += row?.split_whitespace().nth(2).unwrap().parse::<f64>()?;
        count += 1;
    }
    assert_eq!(count, nnz);
    Ok(sum)
}

#[test]
fn synthetic_bulk_quantification() -> Result<()> {
    for tool in ["STAR", "samtools", "zcat"] {
        if !Command::new(tool).arg("--version")
            .output().is_ok_and(|output| output.status.success()) {
            eprintln!("SKIPPED synthetic_bulk_quantification: {tool} unavailable");
            return Ok(());
        }
    }
    let dir = tempfile::tempdir()?;
    let root = dir.path();
    sc_simulate::FixtureArgs::generate_bulk(root)?;
    let star_index = root.join("star-index");
    std::fs::create_dir(&star_index)?;
    let output = Command::new("STAR")
        .args(["--runMode", "genomeGenerate", "--runThreadN", "2", "--genomeDir"])
        .arg(&star_index)
        .arg("--genomeFastaFiles").arg(root.join("genome.fa"))
        .arg("--sjdbGTFfile").arg(root.join("genes.gtf"))
        .args(["--genomeSAindexNbases", "4", "--genomeChrBinNbits", "10", "--sjdbOverhang", "99"])
        .current_dir(root).output()?;
    assert!(output.status.success(), "STAR index: {}\n{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
    for sample in ["treated", "control"] {
        let prefix = root.join(format!("{sample}.star."));
        let output = Command::new("STAR")
            .args(["--runThreadN", "2", "--genomeDir"]).arg(&star_index)
            .arg("--readFilesIn").arg(root.join(format!("{sample}_R1.fastq.gz")))
            .arg(root.join(format!("{sample}_R2.fastq.gz")))
            .args(["--readFilesCommand", "zcat", "--outSAMtype", "BAM", "Unsorted",
                "--outSAMattributes", "NH", "HI", "AS", "nM", "NM", "MD",
                "--outSAMunmapped", "Within", "--outSAMmapqUnique", "60", "--outFileNamePrefix"])
            .arg(&prefix).current_dir(root).output()?;
        assert!(output.status.success(), "STAR {sample}: {}\n{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
        let bam = root.join(format!("{sample}.bam"));
        let output = Command::new("samtools").args(["collate", "-@", "2", "-o"])
            .arg(&bam).arg(root.join(format!("{sample}.star.Aligned.out.bam")))
            .current_dir(root).output()?;
        assert!(output.status.success(), "samtools collate: {}", String::from_utf8_lossy(&output.stderr));
        let output = Command::new("samtools").arg("quickcheck").arg(&bam).output()?;
        assert!(output.status.success(), "samtools quickcheck: {}", String::from_utf8_lossy(&output.stderr));
    }
    let index = root.join("splice.idx");
    let output = Command::new(env!("CARGO_BIN_EXE_gtf-splice-index"))
        .args(["build", "--annotation"]).arg(root.join("genes.gtf"))
        .arg("--index").arg(&index).output()?;
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    for threads in ["1", "4"] {
        for (sample, reference, alternate) in [("treated", 16., 8.), ("control", 24., 0.)] {
            let out = root.join(format!("{sample}-{threads}"));
            std::fs::create_dir_all(&out)?;
            let output = Command::new(env!("CARGO_BIN_EXE_bam-quant"))
                .arg("--bam").arg(root.join(format!("{sample}.bam")))
                .arg("--index").arg(&index)
                .arg("--genome").arg(root.join("genome.fa"))
                .arg("--vcf").arg(root.join("targets.vcf"))
                .args(["--analysis-type", "bulk", "--min-umi-count", "0", "--threads", threads])
                .arg("--outpath").arg(&out).output()?;
            println!("\n=== {sample}, threads={threads} ===\n{}", String::from_utf8_lossy(&output.stdout));
            eprintln!("{}", String::from_utf8_lossy(&output.stderr));
            assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
            for (layer, expected) in [("exprs", 24.), ("ref", reference), ("alt", alternate)] {
                assert_eq!(total(&out.join("raw").join(layer).join("matrix.mtx.gz"))?, expected, "{sample} {layer} threads={threads}");
            }
        }
    }
    Ok(())
}
