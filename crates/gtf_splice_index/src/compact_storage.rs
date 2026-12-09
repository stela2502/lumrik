//! Lossless disk representation. Runtime transcript API and legacy serde layout remain unchanged.
use super::*;
use serde::{Deserializer, Serializer};

#[derive(Serialize, Deserialize)]
struct Compact {
    index: SpliceIndex,
    catalogues: Vec<Vec<RefBlock>>,
    // One contiguous stream per gene; width is derived from its catalogue.
    masks: Vec<Vec<u8>>,
    // Sparse exceptions for unusual ordering or duplicate exon intervals.
    exact: std::collections::BTreeMap<usize, Vec<RefBlock>>,
    rebuild_names: [bool; 3],
}

fn gene_names(index: &SpliceIndex) -> HashMap<String, usize> {
    let mut map = HashMap::new();
    for gene in &index.genes {
        for name in &gene.names {
            map.entry(name.clone()).or_insert(gene.id);
        }
    }
    map
}
fn transcript_names(index: &SpliceIndex) -> HashMap<String, usize> {
    let mut map = HashMap::new();
    for tx in &index.transcripts {
        for name in &tx.names {
            map.entry(name.clone()).or_insert(tx.id);
        }
    }
    map
}

impl Compact {
    fn encode(source: &SpliceIndex) -> Result<Self> {
        let mut catalogues = vec![Vec::new(); source.genes.len()];
        for tx in &source.transcripts {
            catalogues
                .get_mut(tx.gene_id)
                .context("invalid transcript gene ID")?
                .extend_from_slice(tx.exons());
        }
        for cat in &mut catalogues {
            cat.sort_unstable_by_key(|b| (b.start, b.end));
            cat.dedup();
        }
        let mut index = source.clone();
        let mut masks = vec![Vec::new(); catalogues.len()];
        let mut exact = std::collections::BTreeMap::new();
        for (ordinal, tx) in index.transcripts.iter_mut().enumerate() {
            let cat = &catalogues[tx.gene_id];
            let mut mask = vec![0u8; cat.len().div_ceil(8)];
            for exon in tx.exons() {
                let bit = cat
                    .binary_search_by_key(&(exon.start, exon.end), |b| (b.start, b.end))
                    .map_err(|_| anyhow::anyhow!("missing exon in catalogue"))?;
                mask[bit / 8] |= 1 << (bit % 8);
            }
            let decoded = decode_mask(cat, &mask)?;
            if decoded != tx.exons() {
                exact.insert(ordinal, tx.exons().to_vec());
            }
            masks[tx.gene_id].extend_from_slice(&mask);
            tx.replace_storage_exons(Vec::new());
        }
        // Only omit maps when reconstruction is exactly equivalent, including alias collisions.
        let rebuild_names = [
            SpliceIndex::build_chr_map(&index.chr_names) == index.chr_to_id,
            gene_names(&index) == index.gene_by_name,
            transcript_names(&index) == index.transcript_by_name,
        ];
        if rebuild_names[0] {
            index.chr_to_id.clear();
        }
        if rebuild_names[1] {
            index.gene_by_name.clear();
        }
        if rebuild_names[2] {
            index.transcript_by_name.clear();
        }
        Ok(Self {
            index,
            catalogues,
            masks,
            exact,
            rebuild_names,
        })
    }
    fn decode(self) -> Result<SpliceIndex> {
        let Self {
            mut index,
            catalogues,
            masks,
            mut exact,
            rebuild_names,
        } = self;
        anyhow::ensure!(
            catalogues.len() == index.genes.len() && masks.len() == catalogues.len(),
            "invalid compact splice dimensions"
        );
        let mut offsets = vec![0usize; catalogues.len()];
        for (ordinal, tx) in index.transcripts.iter_mut().enumerate() {
            let cat = catalogues
                .get(tx.gene_id)
                .context("invalid transcript gene ID")?;
            let start = offsets[tx.gene_id];
            let end = start
                .checked_add(cat.len().div_ceil(8))
                .context("exon mask offset overflow")?;
            let bits = masks[tx.gene_id]
                .get(start..end)
                .context("truncated gene mask stream")?;
            let decoded = decode_mask(cat, bits)?;
            tx.replace_storage_exons(exact.remove(&ordinal).unwrap_or(decoded));
            offsets[tx.gene_id] = end;
        }
        anyhow::ensure!(
            exact.is_empty()
                && offsets
                    .iter()
                    .zip(&masks)
                    .all(|(offset, stream)| *offset == stream.len()),
            "unused compact exon data"
        );
        if rebuild_names[0] {
            index.chr_to_id = SpliceIndex::build_chr_map(&index.chr_names);
        }
        if rebuild_names[1] {
            index.gene_by_name = gene_names(&index);
        }
        if rebuild_names[2] {
            index.transcript_by_name = transcript_names(&index);
        }
        index.rebuild_exon_masks();
        Ok(index)
    }
}
fn decode_mask(cat: &[RefBlock], bits: &[u8]) -> Result<Vec<RefBlock>> {
    anyhow::ensure!(
        bits.len() == cat.len().div_ceil(8),
        "invalid exon mask length"
    );
    if cat.len() % 8 != 0 {
        anyhow::ensure!(
            bits.last().copied().unwrap_or(0) >> (cat.len() % 8) == 0,
            "invalid exon mask padding"
        );
    }
    Ok(cat
        .iter()
        .enumerate()
        .filter_map(|(i, b)| (bits[i / 8] & (1 << (i % 8)) != 0).then_some(*b))
        .collect())
}

pub struct CompactRef<'a>(pub &'a SpliceIndex);
impl Serialize for CompactRef<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error> {
        serialize(self.0, serializer)
    }
}
pub fn serialize<S: Serializer>(
    index: &SpliceIndex,
    serializer: S,
) -> std::result::Result<S::Ok, S::Error> {
    Compact::encode(index)
        .map_err(serde::ser::Error::custom)?
        .serialize(serializer)
}
pub fn deserialize<'de, D: Deserializer<'de>>(
    deserializer: D,
) -> std::result::Result<SpliceIndex, D::Error> {
    Compact::deserialize(deserializer)?
        .decode()
        .map_err(serde::de::Error::custom)
}
pub(super) fn read_bincode(reader: impl Read) -> Result<SpliceIndex> {
    let compact: Compact = bincode::deserialize_from(reader)?;
    compact.decode()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_roundtrip_large_catalogue_and_aliases() -> Result<()> {
        let mut index = SpliceIndex::new(100);
        index.genes.push(Gene::new(0, "G"));
        for id in 0..2 {
            let mut tx = Transcript::new(id, 0, format!("T{id}"), 0, Strand::Minus);
            for i in 0..100 {
                if i % 2 == id as u32 || i == 99 {
                    tx.add_exon(RefBlock::new(i * 10, i * 10 + 5));
                }
            }
            tx.add_cds(RefBlock::new(20, 900));
            tx.finalize();
            index.transcripts.push(tx);
            index.genes[0].add_transcript(id);
        }
        index.gene_by_name = gene_names(&index);
        index.transcript_by_name = transcript_names(&index);
        index.transcript_by_name.insert("custom".into(), 1);
        let compact = Compact::encode(&index)?;
        assert_eq!(compact.masks[0].len(), 26);
        assert!(compact.exact.is_empty());
        let bytes = bincode::serialize(&CompactRef(&index))?;
        let restored = read_bincode(bytes.as_slice())?;
        assert_eq!(restored.transcripts, index.transcripts);
        assert_eq!(restored.genes, index.genes);
        assert_eq!(restored.transcript_by_name, index.transcript_by_name);
        assert_eq!(restored.gene_by_name, index.gene_by_name);
        Ok(())
    }
}
