//! Convert an existing Ommverse index without rebuilding references.
use anyhow::{Result, ensure};
use clap::Parser;
use ommverse::Ommverse;
use std::{fs, path::PathBuf};

#[derive(Parser)]
struct Args {
    input: PathBuf,
    output: PathBuf,
}
fn main() -> Result<()> {
    let args = Args::parse();
    ensure!(
        !args.output.exists(),
        "output already exists; choose a new path"
    );
    let old = fs::metadata(&args.input)?.len();
    eprintln!("[compact] loading {}", args.input.display());
    let db = Ommverse::load(&args.input)?;
    eprintln!("[compact] writing {}", args.output.display());
    db.save(&args.output)?;
    let new = fs::metadata(&args.output)?.len();
    eprintln!("[compact] validating output");
    let restored = Ommverse::load(&args.output)?;
    ensure!(
        db.splice.transcripts == restored.splice.transcripts
            && db.splice.genes == restored.splice.genes,
        "splice roundtrip mismatch"
    );
    println!(
        "Old: {old} bytes; new: {new} bytes; saved: {:.2}%",
        100.0 * (1.0 - new as f64 / old as f64)
    );
    Ok(())
}
