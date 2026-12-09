//! Read-only storage audit of an existing Ommverse index.
use anyhow::{Context, Result, ensure};
use clap::Parser;
use ommverse::{OMMVERSE_FORMAT_VERSION, Ommverse};
use serde::Serialize;
use std::{
    fs::File,
    io::{BufReader, Read},
    path::PathBuf,
    time::Instant,
};

#[derive(Parser)]
#[command(about = "Measure serialized Ommverse components without rebuilding or downloading")]
struct Args {
    /// Existing Ommverse index (current format only).
    index: PathBuf,
}

fn size<T: Serialize + ?Sized>(value: &T) -> Result<u64> {
    Ok(bincode::serialized_size(value)?)
}

fn main() -> Result<()> {
    let args = Args::parse();
    let mut reader = BufReader::with_capacity(1024 * 1024, File::open(&args.index)?);
    let disk = reader.get_ref().metadata()?.len();
    let mut header = [0u8; 8];
    reader.read_exact(&mut header)?;
    ensure!(&header[..4] == b"OMM1", "Not an Ommverse index");
    let version = u32::from_le_bytes(header[4..].try_into()?);
    ensure!(
        version == OMMVERSE_FORMAT_VERSION,
        "Expected format {}, found {}",
        OMMVERSE_FORMAT_VERSION,
        version
    );
    eprintln!(
        "[measure] reading {} ({} bytes)",
        args.index.display(),
        disk
    );
    let start = Instant::now();
    // Read the original serialized object, without rebuilding runtime lookups.
    let db: Ommverse =
        bincode::deserialize_from(&mut reader).context("Reading Ommverse payload")?;
    eprintln!("[measure] decoded in {:.2}s", start.elapsed().as_secs_f64());
    let mut rows: Vec<(&str, usize, u64)> = Vec::new();
    macro_rules! row {
        ($name:expr, $count:expr, $value:expr) => {{
            eprintln!("[measure] sizing {}", $name);
            rows.push(($name, $count, size($value)?));
        }};
    }
    row!("header", 1, &header);
    row!("assembly", 1, &db.assembly);
    row!("source_root", 1, &db.source_root);
    row!("genome_twobit", 1, &db.genome_twobit);
    row!(
        "splice",
        db.splice.transcripts.len(),
        &gtf_splice_index::index::compact_storage::CompactRef(&db.splice)
    );
    row!("proteins", db.proteins.len(), &db.proteins);
    row!(
        "protein_features",
        db.protein_features.features.len(),
        &db.protein_features
    );
    row!("report", 1, &db.report);
    row!(
        "interpro_entries",
        db.interpro_entries.len(),
        &db.interpro_entries
    );
    row!("chromatin", db.chromatin.len(), &db.chromatin);
    row!(
        "protein_binding",
        db.protein_binding.regions.len(),
        &db.protein_binding
    );
    row!(
        "ctcf",
        db.ctcf.anchors.len() + db.ctcf.domains.len(),
        &db.ctcf
    );
    row!(
        "experimental_loops",
        db.experimental_loops.loops.len(),
        &db.experimental_loops
    );
    row!(
        "sources",
        db.sources.as_ref().map_or(0, |s| s.resources.len()),
        &db.sources
    );
    rows.sort_by_key(|r| std::cmp::Reverse(r.2));
    println!("Assembly: {} | format: {}", db.assembly, version);
    println!(
        "{:<28} {:>12} {:>15} {:>12} {:>8}",
        "Component", "Entries", "Bytes", "MiB", "% disk"
    );
    let mut total = 0u64;
    for (name, count, bytes) in rows {
        total += bytes;
        println!(
            "{name:<28} {count:>12} {bytes:>15} {:>12.2} {:>7.2}%",
            bytes as f64 / 1048576.0,
            100.0 * bytes as f64 / disk as f64
        );
    }
    println!(
        "Measured: {total} bytes; file: {disk} bytes; difference: {} bytes",
        disk as i128 - total as i128
    );
    eprintln!("[measure] sizing nested components (already included above)");
    let mut feature_bytes = 0u64;
    let mut feature_count = 0usize;
    for p in &db.proteins {
        feature_bytes += size(&p.features)?;
        feature_count += p.features.len();
    }
    println!(
        "\nNested breakdown (runtime/legacy representation; not additive to compact disk total):"
    );
    for (name, count, bytes) in [
        (
            "splice.genes",
            db.splice.genes.len(),
            size(&db.splice.genes)?,
        ),
        (
            "splice.transcripts",
            db.splice.transcripts.len(),
            size(&db.splice.transcripts)?,
        ),
        (
            "splice.chr_buckets",
            db.splice.chr_buckets.len(),
            size(&db.splice.chr_buckets)?,
        ),
        ("proteins.features", feature_count, feature_bytes),
        (
            "protein_features.features",
            db.protein_features.features.len(),
            size(&db.protein_features.features)?,
        ),
        (
            "protein_features.chr_buckets",
            db.protein_features.chr_buckets.len(),
            size(&db.protein_features.chr_buckets)?,
        ),
        (
            "ctcf.anchors",
            db.ctcf.anchors.len(),
            size(&db.ctcf.anchors)?,
        ),
        (
            "ctcf.domains",
            db.ctcf.domains.len(),
            size(&db.ctcf.domains)?,
        ),
        (
            "experimental_loops.anchors",
            db.experimental_loops.anchors.len(),
            size(&db.experimental_loops.anchors)?,
        ),
    ] {
        println!(
            "{name:<32} {count:>12} {bytes:>15} {:>12.2} MiB",
            bytes as f64 / 1048576.0
        );
    }
    ensure!(
        total == disk,
        "Serialized field sizes do not reconcile with file length"
    );
    Ok(())
}
