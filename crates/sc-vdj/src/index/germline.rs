//! Independent IMGT reference attached to the genomic VDJ index.
use anyhow::{ensure, Result};
use fast_tag_mapper::{CandidateHit, MultiHitMapper};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ImgtIndex {
    pub species: String,
    /// Region IDs refer to the original all-species 2bit collection, not SegmentId.
    pub regions: Vec<imgt::Region>,
    pub mapper: MultiHitMapper,
    root: PathBuf,
}

impl ImgtIndex {
    pub fn build(fasta: &Path, root: &Path, species: &str, k: usize) -> Result<Self> {
        ensure!((1..=32).contains(&k), "IMGT seed length must be 1..=32");
        imgt::import(fasta, root)?;
        let mut reference = imgt::Reference::open(root)?;
        let mapper = reference.recognition_with_seed_len(species, k)?;
        let regions = reference
            .regions
            .into_iter()
            .filter(|r| r.species == species)
            .collect();
        Ok(Self {
            species: species.into(),
            regions,
            mapper,
            root: root.canonicalize()?,
        })
    }

    pub fn region(&self, id: u64) -> Option<&imgt::Region> {
        let id = u32::try_from(id).ok()?;
        self.regions
            .binary_search_by_key(&id, |r| r.id)
            .ok()
            .map(|i| &self.regions[i])
    }

    pub fn candidates(&self, sequence: &[u8]) -> Vec<CandidateHit> {
        self.mapper.candidates(sequence)
    }

    /// Open once per consumer/worker for random-access fragments.
    pub fn open_sequences(&self) -> Result<imgt::Reference> {
        imgt::Reference::open(&self.root)
    }

    /// Name-based relationship only; does not assert genomic placement of an allele.
    pub fn gene_regions<'a>(
        &'a self,
        gene: &'a str,
    ) -> impl Iterator<Item = &'a imgt::Region> + 'a {
        self.regions
            .iter()
            .filter(move |r| r.gene().eq_ignore_ascii_case(gene))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::VdjIndex;
    #[test]
    fn imgt_roundtrip_shared_candidates() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let fasta = dir.path().join("imgt.fa");
        std::fs::write(
            &fasta,
            concat!(
                ">A|TRGV3*01|Homo sapiens|F|V-REGION|1..20|20 nt\nACGTACGTACGTACGTAAAA\n",
                ">B|TRGV3*02|Homo sapiens_HG02055|F|V-REGION|1..20|20 nt\nACGTACGTACGTACGTCCCC\n",
                ">C|TRGV3*01|Mus musculus|F|V-REGION|1..20|20 nt\nACGTACGTACGTACGTAAAA\n"
            ),
        )?;
        let mut index = VdjIndex::from_segments(vec![])?;
        index.attach_imgt(&fasta, &dir.path().join("regions"), "Homo sapiens", 16)?;
        let path = dir.path().join("test.idx");
        index.save(&path)?;
        let loaded = VdjIndex::load(&path)?;
        let imgt = loaded.imgt().unwrap();
        assert_eq!(imgt.regions.len(), 2);
        assert_eq!(imgt.gene_regions("TRGV3").count(), 2);
        let hits = imgt.candidates(b"ACGTACGTACGTACGT");
        assert_eq!(hits.len(), 2);
        assert_eq!(
            imgt.region(hits[0].reference_id).unwrap().allele,
            "TRGV3*01"
        );
        assert_eq!(imgt.open_sequences()?.fragment(0, 16, 20)?, b"AAAA");
        Ok(())
    }
}
