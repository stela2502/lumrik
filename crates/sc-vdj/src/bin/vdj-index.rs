use anyhow::{Context, Result};
use clap::Parser;
use lumrik_clap::{OutputFile, ReadableFile};
use sc_vdj::VdjIndexBuilder;
#[derive(Debug, Parser)]
#[command(version = env!("CARGO_PKG_VERSION"))]
#[command(
    author,
    version,
    name = "vdj-index",
    about = "Build a compact V/D/J/C index for sc-vdj"
)]
struct Cli {
    #[arg(long)]
    gtf: ReadableFile,
    #[arg(long)]
    genome: ReadableFile,
    #[arg(long)]
    out: OutputFile,
    /// IMGT germline FASTA (all organisms).
    #[arg(long, requires = "species")]
    imgt: Option<ReadableFile>,
    /// Exact normalized IMGT species, e.g. Homo sapiens.
    #[arg(long, requires = "imgt")]
    species: Option<String>,
    /// Exact multi-hit seed length (short D regions may require shorter seeds).
    #[arg(long, default_value_t = 16)]
    imgt_seed_len: usize,
    /// Run a directional edge benchmark (reads per locus, edge length and mutation count).
    #[arg(long, default_value_t = 0)]
    recognition_benchmark: usize,
}
fn main() -> Result<()> {
    let c = Cli::parse();
    c.out.prepare()?;
    let started = std::time::Instant::now();
    let mut idx = VdjIndexBuilder::default()
        .with_recognition_benchmark(c.recognition_benchmark)
        .build(&c.gtf, &c.genome)
        .context("building VDJ index")?;
    if let (Some(fasta), Some(species)) = (&c.imgt, &c.species) {
        let mut root = c.out.as_path().as_os_str().to_os_string();
        root.push(".imgt");
        let root = std::path::PathBuf::from(root);
        eprintln!(
            "[vdj-index] importing IMGT for {species} into {}",
            root.display()
        );
        idx.attach_imgt(fasta.as_path(), &root, species, c.imgt_seed_len)?;
        let imgt = idx.imgt().expect("attached IMGT");
        println!(
            "IMGT: {} regions; {} seeds; {} candidate sets",
            imgt.regions.len(),
            imgt.mapper.seed_count(),
            imgt.mapper.candidate_set_count()
        );
    }
    idx.save(&c.out)?;
    println!(
        "VDJ index 8-DEVELOP: {} segments -> {}",
        idx.len(),
        c.out.display()
    );
    for ((chain, kind), n) in idx.counts() {
        println!("  {chain} {kind:?}: {n}")
    }
    if let Some(recognition) = idx.recognition() {
        println!("Recognition index: {} masks / {} candidate masks; {}/{} junction-facing windows covered", recognition.index.mask_count(), recognition.stats.candidate_masks, recognition.stats.covered_windows, recognition.stats.unique_windows);
        println!(
            "Recognition payload: {} bytes; total build/save: {:.3}s",
            bincode::serialized_size(recognition)?,
            started.elapsed().as_secs_f64()
        );
    }
    Ok(())
}
