//! The Norn bulk regression scenario, with independent fragment-level truth.
use anyhow::Result;
use flate2::{write::GzEncoder, Compression};
use std::{fs::{self, File}, io::Write, path::Path};
use crate::materialize_norn_test_data::write_pair;

impl crate::materialize_norn_test_data::Args {
    pub(crate) fn generate_bulk(out: &Path) -> Result<()> {
        fs::create_dir_all(out)?;
        let out = out.canonicalize()?;
        let mut state = 412u64;
        let mut seq: Vec<u8> = (0..4096).map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 32) as usize % 4]
        }).collect();
        seq[499] = b'C'; seq[799] = b'G';
        let mut fa = File::create(out.join("genome.fa"))?;
        writeln!(fa, ">chrTest")?;
        for chunk in seq.chunks(80) { writeln!(fa, "{}", std::str::from_utf8(chunk)?)?; }
        let mut gtf = File::create(out.join("genes.gtf"))?;
        for kind in ["gene", "transcript", "exon"] {
            writeln!(gtf, "chrTest\tfixture\t{kind}\t101\t1500\t.\t+\t.\tgene_id \"gene1\"; transcript_id \"tx1\"; gene_name \"Gene1\";")?;
        }
        let mut samples = File::create(out.join("samples.tsv"))?;
        writeln!(samples, "sample\tr1\tr2\tdiscover_mutations")?;
        for sample in ["treated", "control"] {
            let p1 = out.join(format!("{sample}_R1.fastq.gz"));
            let p2 = out.join(format!("{sample}_R2.fastq.gz"));
            let mut r1 = GzEncoder::new(File::create(&p1)?, Compression::fast());
            let mut r2 = GzEncoder::new(File::create(&p2)?, Compression::fast());
            let mut sam = File::create(out.join(format!("{sample}.sam")))?;
            writeln!(sam, "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chrTest\tLN:4096")?;
            for i in 0..24 {
                let start = 450 + i % 12;
                let mut first = seq[start..start+100].to_vec();
                if sample == "treated" && i < 8 { first[499-start] = b'T'; }
                let start = 750 + i % 12;
                let mut second = seq[start..start+100].to_vec();
                if sample == "control" && i < 8 { second[799-start] = b'A'; }
                // SAM stores reverse-strand SEQ in reference orientation.
                let name = format!("norn_fixture_{i}_{sample}");
                let first_pos = 451 + i % 12;
                let second_pos = 751 + i % 12;
                let qual = "I".repeat(100);
                writeln!(sam, "{name}\t99\tchrTest\t{first_pos}\t60\t100M\t=\t{second_pos}\t400\t{}\t{qual}", std::str::from_utf8(&first)?)?;
                writeln!(sam, "{name}\t147\tchrTest\t{second_pos}\t60\t100M\t=\t{first_pos}\t-400\t{}\t{qual}", std::str::from_utf8(&second)?)?;
                let second: Vec<u8> = second.iter().rev().map(|b| match *b { b'A'=>b'T', b'C'=>b'G', b'G'=>b'C', _=>b'A' }).collect();
                write_pair(&mut r1, &mut r2, i, sample, &first, &second)?;
            }
            r1.finish()?; r2.finish()?;
            writeln!(samples, "{sample}\t{}\t{}\t{}", p1.display(), p2.display(), sample == "treated")?;
        }
        fs::write(out.join("targets.vcf"), "##fileformat=VCFv4.2\n##contig=<ID=chrTest,length=4096>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchrTest\t500\t.\tC\tT\t.\tPASS\t.\n")?;
        fs::write(out.join("expected_counts.tsv"), "sample\tgene\tchrom\tpos\tref\talt\texprs\tref_count\talt_count\ntreated\tgene1\tchrTest\t500\tC\tT\t24\t16\t8\ncontrol\tgene1\tchrTest\t500\tC\tT\t24\t24\t0\n")?;
        Ok(())
    }
}
