//! Assign a discovered transcript identifier to a genomic BAM alignment.
use anyhow::{Context, Result};
use rust_htslib::bam::record::{Aux, Record};

/// Set `TX` to the stable, descriptive transcript identifier. Existing `TX`
/// (e.g. the original transcriptome alignment) is replaced deliberately;
/// callers must preserve it separately if it is needed for provenance.
pub trait BamTranscriptAssignment { fn set_transcript_assignment(&mut self, transcript_name: &str) -> Result<()>; }
impl BamTranscriptAssignment for Record {
fn set_transcript_assignment(&mut self, transcript_name: &str) -> Result<()> {
    anyhow::ensure!(!transcript_name.is_empty(), "empty transcript name");
    if self.aux(b"TX").is_ok() {
        self.remove_aux(b"TX").context("removing previous TX assignment")?;
    }
    self.push_aux(b"TX", Aux::String(transcript_name))
        .context("adding discovered transcript TX assignment")?;
    Ok(())
}
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn writes_and_replaces_transcript_tag() {
        let mut record = Record::new();
        record.set_transcript_assignment("TP53_205_mod_ex5_del").unwrap();
        assert!(matches!(record.aux(b"TX").unwrap(), Aux::String("TP53_205_mod_ex5_del")));
        record.set_transcript_assignment("TP53_205_mod_ex5_add_101_150").unwrap();
        assert!(matches!(record.aux(b"TX").unwrap(), Aux::String("TP53_205_mod_ex5_add_101_150")));
    }
}
