use anyhow::Result;
use flate2::read::GzDecoder;
use std::{fs::{self, File}, io::Read};

#[test]
fn bulk_fixture_has_expected_substitutions() -> Result<()> {
    let out = std::env::temp_dir().join(format!("lumrik-bulk-fixture-{}", std::process::id()));
    sc_simulate::FixtureArgs::generate_bulk(&out)?;
    for (sample, expected) in [("treated", 8), ("control", 0)] {
        let mut text = String::new();
        GzDecoder::new(File::open(out.join(format!("{sample}_R1.fastq.gz")))?).read_to_string(&mut text)?;
        let lines: Vec<_> = text.lines().collect();
        assert_eq!(lines.len(), 24*4);
        let alt = lines.chunks_exact(4).enumerate().filter(|(i, row)| row[1].as_bytes()[49-i%12] == b'T').count();
        assert_eq!(alt, expected);
    }
    fs::remove_dir_all(out)?;
    Ok(())
}

#[test]
fn dream_fixture_contains_all_three_receptor_scenarios() -> Result<()> {
    let out = std::env::temp_dir().join(format!("lumrik-dream-fixture-{}", std::process::id()));
    sc_simulate::DreamRegion::synthetic(&out, 3)?;
    assert_eq!(fs::read_to_string(out.join("cells.tsv"))?.lines().count(), 7);
    assert_eq!(fs::read_to_string(out.join("expression.tsv"))?.lines().count(), 73);
    let truth = fs::read_to_string(out.join("receptors.tsv"))?;
    assert_eq!(truth.lines().count(), 13);
    for scenario in ["exact", "divergent", "imgt_only"] {
        assert_eq!(truth.lines().filter(|row| row.split('\t').nth(7) == Some(scenario)).count(), 4);
    }
    fs::remove_dir_all(out)?;
    Ok(())
}
