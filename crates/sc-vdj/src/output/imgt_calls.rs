//! Conservative allele annotation of observed, already reconstructed V/J segments.
use crate::recombination::local_alignment;
use crate::{Recombination, VdjIndex};
use anyhow::Result;
use std::collections::{BTreeSet, HashMap};

pub(super) struct ImgtCalls {
    sequences: imgt::Reference,
    cache: HashMap<u32, Vec<u8>>,
}

impl ImgtCalls {
    pub(super) fn open(index: &crate::index::ImgtIndex) -> Result<Self> {
        Ok(Self {
            sequences: index.open_sequences()?,
            cache: HashMap::new(),
        })
    }

    pub(super) fn annotate(
        &mut self,
        index: &VdjIndex,
        r: &Recombination,
    ) -> Result<(String, String)> {
        let Some(imgt) = index.imgt() else {
            return Ok(Default::default());
        };
        let (Some(v), Some(j)) = (index.segment(r.v), index.segment(r.j)) else {
            return Ok(Default::default());
        };
        let observed = &r.observed_rearrangement;
        let va = local_alignment(observed, &v.sequence);
        let ja = local_alignment(observed, &j.sequence);
        if va.score <= 0 || ja.score <= 0 || va.query_end > ja.query_start {
            return Ok(Default::default());
        }
        let vc = self.call(
            imgt,
            &observed[va.query_start..va.query_end],
            &v.name,
            "V-REGION",
        )?;
        let jc = self.call(
            imgt,
            &observed[ja.query_start..ja.query_end],
            &j.name,
            "J-REGION",
        )?;
        Ok((vc, jc))
    }

    fn call(
        &mut self,
        index: &crate::index::ImgtIndex,
        query: &[u8],
        gene: &str,
        kind: &str,
    ) -> Result<String> {
        if query.len() < 16 {
            return Ok(String::new());
        }
        let gene = gene.split('*').next().unwrap_or(gene);
        let hits: HashMap<_, _> = index
            .candidates(query)
            .into_iter()
            .map(|h| (h.reference_id, h.seed_hits))
            .collect();
        // Rank exact seed hits first, but evaluate every allele of the genomic gene:
        // a mutated or short observed fragment may lack an exact seed.
        let mut regions: Vec<_> = index
            .gene_regions(gene)
            .filter(|r| r.region == kind)
            .collect();
        regions
            .sort_by_key(|r| std::cmp::Reverse(hits.get(&u64::from(r.id)).copied().unwrap_or(0)));
        let mut best = 0;
        let mut alleles = BTreeSet::new();
        for region in regions {
            if !self.cache.contains_key(&region.id) {
                self.cache.insert(
                    region.id,
                    self.sequences.fragment(region.id, 0, region.length)?,
                );
            }
            let reference = &self.cache[&region.id];
            // Do not turn ambiguous bases into positive allele evidence.
            if !reference
                .iter()
                .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
            {
                continue;
            }
            let aln = local_alignment(query, reference);
            let span = aln.query_end - aln.query_start;
            if span < 16
                || span * 5 < query.len().min(reference.len()) * 4
                || aln.score < (span as i32 * 3 / 2)
            {
                continue;
            }
            if !query[aln.query_start..aln.query_end]
                .iter()
                .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
            {
                continue;
            }
            if aln.score > best {
                best = aln.score;
                alleles.clear();
            }
            if aln.score == best {
                alleles.insert(region.allele.as_str());
            }
        }
        Ok(alleles.into_iter().collect::<Vec<_>>().join(","))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn preserves_ties_and_resolves_distinct_alleles() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let fasta = dir.path().join("imgt.fa");
        std::fs::write(
            &fasta,
            concat!(
                ">A|TRGV3*01|Homo sapiens|F|V-REGION|1..24|24 nt\nACGTACGTACGTACGTAAAACCCC\n",
                ">B|TRGV3*02|Homo sapiens|F|V-REGION|1..24|24 nt\nACGTACGTACGTACGTGGGGTTTT\n"
            ),
        )?;
        let index =
            crate::index::ImgtIndex::build(&fasta, &dir.path().join("index"), "Homo sapiens", 16)?;
        let mut calls = ImgtCalls::open(&index)?;
        assert_eq!(
            calls.call(&index, b"ACGTACGTACGTACGT", "TRGV3", "V-REGION")?,
            "TRGV3*01,TRGV3*02"
        );
        assert_eq!(
            calls.call(&index, b"ACGTACGTACGTACGTAAAACCCC", "TRGV3", "V-REGION")?,
            "TRGV3*01"
        );
        assert!(calls.call(&index, b"ACGT", "TRGV3", "V-REGION")?.is_empty());
        Ok(())
    }
}
