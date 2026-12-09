use anyhow::{Result, bail};
use std::path::Path;
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("import") if args.len() == 4 => {
            println!(
                "Imported {} IMGT regions",
                imgt::import(Path::new(&args[2]), Path::new(&args[3]))?
            );
        }
        Some("query") if args.len() == 5 => {
            let mut r = imgt::Reference::open(Path::new(&args[2]))?;
            let ids: Vec<_> = r
                .allele_regions(&args[3], &args[4])
                .map(|x| (x.id, x.length, x.header.clone()))
                .collect();
            for (id, len, h) in ids {
                println!(">{h}\n{}", String::from_utf8(r.fragment(id, 0, len)?)?);
            }
        }
        Some("recognize") if args.len() == 5 => {
            let mut r = imgt::Reference::open(Path::new(&args[2]))?;
            let index = r.recognition(&args[3])?;
            let hits = index.candidates(args[4].as_bytes());
            println!("locus\tfamily\tgene\tallele\tregion\tseeds");
            for hit in hits {
                let x = &r.regions[hit.reference_id as usize];
                let n = hit.seed_hits;
                println!(
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    x.locus(),
                    x.family(),
                    x.gene(),
                    x.allele,
                    x.region,
                    n
                );
            }
        }
        _ => bail!(
            "Usage: imgt import FASTA NEW_DIRECTORY | imgt query DIRECTORY SPECIES ALLELE | imgt recognize DIRECTORY SPECIES DNA"
        ),
    }
    Ok(())
}
