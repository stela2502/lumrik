use anyhow::{Context, Result};
use bam_tide::illumina_normalizer::{
    cli::{InsertRead, PrimerRead}, IlluminaNormalizer, IlluminaNormalizerConfig,
};
use sc_primer::{Chemistry, PrimerDetector};
use sc_vdj::{output::ReportWriter, NelruneIdentityResolver, VdjIndex, VdjIndexBuilder, VdjRunner};
use std::{collections::HashMap, fs, process::Command};

fn run(command: &mut Command) -> Result<()> {
    let output = command.output().with_context(|| format!("running {command:?}"))?;
    assert!(output.status.success(), "{command:?}: {}\n{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
    Ok(())
}

fn rows(text: &str) -> Vec<HashMap<&str, &str>> {
    let mut lines = text.lines();
    let header: Vec<_> = lines.next().expect("TSV header").split('\t').collect();
    lines.map(|line| {
        let values: Vec<_> = line.split('\t').collect();
        assert_eq!(header.len(), values.len(), "malformed TSV row: {line}");
        header.iter().copied().zip(values).collect()
    }).collect()
}

#[test]
fn synthetic_dream_receptors() -> Result<()> {
    for tool in ["STAR", "samtools", "zcat"] {
        if !Command::new(tool).arg("--version").output().is_ok_and(|o| o.status.success()) {
            eprintln!("SKIPPED synthetic_dream_receptors: {tool} unavailable");
            return Ok(());
        }
    }
    let dir = tempfile::tempdir()?;
    let root = dir.path();
    // Three B and three T cells: one of each scenario per cell type.
    sc_simulate::DreamRegion::synthetic(root, 3)?;
    let mut normalizer = IlluminaNormalizer::new(IlluminaNormalizerConfig {
        out: root.join("unused.fastq"), read_tags: root.join("unused.tsv"),
        primer_read: PrimerRead::R1, insert_read: InsertRead::R2,
        primer: PrimerDetector::from_chemistries([Chemistry::TenxFivePrime]).map_err(anyhow::Error::msg)?,
        additional_features: vec![], additional_feature_min_hits: 4,
        min_insert_len: 20, max_reads: None, threads: 2, gzip_level: 1, gzip: true,
    })?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build()?;
    let shards = pool.install(|| normalizer.prepare_fastqs_sharded(
        &[(root.join("R1.fastq.gz"), root.join("R2.fastq.gz"))], &root.join("prepared"), |_| {},
    ))?;
    // STAR genomeGenerate requires uncompressed reference inputs.
    for name in ["genome.fa", "genes.gtf"] {
        let mut input = flate2::read::MultiGzDecoder::new(fs::File::open(root.join(format!("{name}.gz")))?);
        std::io::copy(&mut input, &mut fs::File::create(root.join(name))?)?;
    }
    let star = root.join("star-index");
    fs::create_dir(&star)?;
    run(Command::new("STAR").args(["--runMode", "genomeGenerate", "--runThreadN", "2", "--genomeDir"])
        .arg(&star).arg("--genomeFastaFiles").arg(root.join("genome.fa"))
        .arg("--sjdbGTFfile").arg(root.join("genes.gtf"))
        .args(["--genomeSAindexNbases", "7", "--genomeChrBinNbits", "12", "--sjdbOverhang", "99"]).current_dir(root))?;
    let inputs = shards.iter().map(|p| p.to_string_lossy()).collect::<Vec<_>>().join(",");
    run(Command::new("STAR").args(["--runThreadN", "2", "--genomeDir"]).arg(&star)
        .arg("--readFilesIn").arg(inputs)
        .args(["--readFilesCommand", "zcat", "--outSAMtype", "BAM", "Unsorted", "--outSAMattributes", "NH", "HI", "AS", "nM", "NM", "MD", "--outSAMunmapped", "Within", "--outSAMmapqUnique", "60"]).current_dir(root))?;
    let bam = root.join("dream.bam");
    run(Command::new("samtools").args(["collate", "-@", "2", "-o"]).arg(&bam).arg(root.join("Aligned.out.bam")))?;
    run(Command::new("samtools").arg("quickcheck").arg(&bam))?;
    let mut index = VdjIndexBuilder::default().build(root.join("genes.gtf"), root.join("genome.fa"))?;
    index.attach_imgt(&root.join("imgt.fa.gz"), &root.join("imgt-index"), "Homo sapiens", 16)?;
    let index_path = root.join("reference.vdjidx");
    index.save(&index_path)?;
    let truth = fs::read_to_string(root.join("receptors.tsv"))?;
    let expected = rows(&truth);
    assert_eq!(expected.len(), 12);
    let mut failures = Vec::new();
    for threads in [1, 4] {
        let mut runner = VdjRunner::new(VdjIndex::load(&index_path)?, VdjRunner::DEFAULT_MIN_SEQUENCE_OVERLAP);
        runner.set_threads(threads);
        assert!(runner.read_bam(&bam, &NelruneIdentityResolver)? > 0);
        let mut calls = runner.identify();
        runner.rediscover_receptor_linkage_from_bam(&bam, &NelruneIdentityResolver, &mut calls)?;
        let out = root.join(format!("calls-{threads}"));
        let mut writer = ReportWriter::create(&out, true)?;
        for (cell, recombinations) in &calls {
            writer.write_cell(runner.cell_names.get(cell).context("missing cell name")?, recombinations, &runner.index)?;
        }
        writer.finish()?;
        let airr = fs::read_to_string(out.join("airr_rearrangements.tsv"))?;
        let observed = rows(&airr);
        for truth in &expected {
            let candidates: Vec<_> = observed.iter().filter(|r| r["cell_id"] == truth["cell"] && r["locus"] == truth["locus"]).collect();
            let matches = candidates.iter().any(|r| {
                [("v_call", "v"), ("d_call", "d"), ("j_call", "j"), ("c_call", "c")].iter().all(|(call, gene)| r[*call].split('*').next() == Some(truth[*gene]))
                    && r["junction"] == truth["junction"]
            });
            let label = format!("threads={threads} {} {} {} {}", truth["scenario"], truth["cell"], truth["locus"], truth["v"]);
            if matches { eprintln!("PASS {label}"); }
            else { failures.push(format!("FAIL {label}: expected {truth:?}; observed {candidates:?}")); }
        }
    }
    if !failures.is_empty() {
        let path = dir.keep();
        panic!("DREAM receptor mismatches; fixture and reports retained at {}\n{}", path.display(), failures.join("\n"));
    }
    Ok(())
}
