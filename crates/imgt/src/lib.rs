//! Independent IMGT region reference. Coordinates in headers are source-relative.
use anyhow::{Context, Result, ensure};
use fast_tag_mapper::{MultiHitBuilder, MultiHitMapper};
use int_to_dna::TwoBitReader;
use serde::{Deserialize, Serialize};
use std::{
    fs::File,
    io::{BufRead, BufReader, BufWriter, Write},
    path::Path,
};
const MAGIC: &str = "IMGT-1-DEVELOP";

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Region {
    pub id: u32,
    pub accession: String,
    pub allele: String,
    pub species: String,
    pub organism: String,
    pub functionality: String,
    pub region: String,
    pub source_coordinates: String,
    pub header: String,
    pub length: u32,
    // Preserve all non-ACGT symbols: IntToDna alone cannot represent them.
    pub ambiguity: Vec<(u32, u8)>,
}
impl Region {
    pub fn gene(&self) -> &str {
        self.allele.split('*').next().unwrap_or(&self.allele)
    }
    pub fn locus(&self) -> &str {
        let gene = self.gene();
        ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"]
            .into_iter()
            .find(|p| gene.starts_with(p))
            .unwrap_or("other")
    }
    pub fn family(&self) -> &str {
        self.gene().split('-').next().unwrap_or(self.gene())
    }
}
#[derive(Serialize, Deserialize)]
struct Metadata {
    version: String,
    regions: Vec<Region>,
}
pub struct Reference {
    pub regions: Vec<Region>,
    reader: TwoBitReader,
}
impl Reference {
    pub fn open(root: &Path) -> Result<Self> {
        let meta: Metadata =
            bincode::deserialize_from(BufReader::new(File::open(root.join("regions.bin"))?))?;
        ensure!(meta.version == MAGIC, "unsupported IMGT index version");
        let reader = TwoBitReader::open(root.join("regions.2bit"))?;
        Ok(Self {
            regions: meta.regions,
            reader,
        })
    }
    pub fn fragment(&mut self, id: u32, start: u32, end: u32) -> Result<Vec<u8>> {
        let r = self.regions.get(id as usize).context("unknown region ID")?;
        ensure!(start <= end && end <= r.length, "invalid region interval");
        let mut seq = self
            .reader
            .sequence(&id.to_string(), start, end)?
            .to_string((end - start) as usize)
            .into_bytes();
        for &(pos, base) in &r.ambiguity {
            if pos >= start && pos < end {
                seq[(pos - start) as usize] = base;
            }
        }
        Ok(seq)
    }
    pub fn allele_regions<'a>(
        &'a self,
        species: &'a str,
        allele: &'a str,
    ) -> impl Iterator<Item = &'a Region> + 'a {
        self.regions
            .iter()
            .filter(move |r| r.species == species && r.allele == allele)
    }
    pub fn recognition(&mut self, species: &str) -> Result<MultiHitMapper> {
        self.recognition_with_seed_len(species, 16)
    }
    pub fn recognition_with_seed_len(&mut self, species: &str, k: usize) -> Result<MultiHitMapper> {
        let mut builder = MultiHitBuilder::new(k)?;
        let ids: Vec<_> = self
            .regions
            .iter()
            .filter(|r| r.species == species && r.locus() != "other")
            .map(|r| (r.id, r.length))
            .collect();
        ensure!(
            !ids.is_empty(),
            "no IMGT receptor regions for species {species}"
        );
        for (id, len) in ids {
            builder.add_reference(u64::from(id), &self.fragment(id, 0, len)?);
        }
        let mapper = builder.build();
        ensure!(
            mapper.seed_count() > 0,
            "no usable IMGT seeds for {species}"
        );
        Ok(mapper)
    }
}
fn record(header: String, seq: Vec<u8>, id: u32) -> Result<(Region, Vec<u8>)> {
    let f: Vec<_> = header.split('|').collect();
    ensure!(
        f.len() >= 7 && !seq.is_empty(),
        "invalid IMGT record: {header}"
    );
    let length = u32::try_from(seq.len())?;
    let ambiguity = seq
        .iter()
        .enumerate()
        .filter(|(_, b)| !matches!(**b, b'A' | b'C' | b'G' | b'T'))
        .map(|(i, b)| (i as u32, *b))
        .collect();
    let r = Region {
        id,
        accession: f[0].into(),
        allele: f[1].into(),
        species: f[2].split('_').next().unwrap_or(f[2]).into(),
        organism: f[2].into(),
        functionality: f[3].into(),
        region: f[4].into(),
        source_coordinates: f[5].into(),
        header: header.clone(),
        length,
        ambiguity,
    };
    Ok((r, seq))
}
fn put(w: &mut impl Write, n: u32) -> Result<()> {
    w.write_all(&n.to_be_bytes())?;
    Ok(())
}
/// Write standard UCSC twoBit, with numeric region IDs and N blocks.
fn write_twobit(path: &Path, records: &[(Region, Vec<u8>)]) -> Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    put(&mut w, 0x1A412743)?;
    put(&mut w, 0)?;
    put(&mut w, u32::try_from(records.len())?)?;
    put(&mut w, 0)?;
    let mut offset = 16usize
        + records
            .iter()
            .map(|(r, _)| 5 + r.id.to_string().len())
            .sum::<usize>();
    let blocks: Vec<Vec<(u32, u32)>> = records
        .iter()
        .map(|(r, _)| {
            let mut blocks: Vec<(u32, u32)> = Vec::new();
            for &(p, _) in &r.ambiguity {
                if let Some(last) = blocks.last_mut() {
                    if last.0 + last.1 == p {
                        last.1 += 1;
                        continue;
                    }
                }
                blocks.push((p, 1));
            }
            blocks
        })
        .collect();
    for ((r, s), b) in records.iter().zip(&blocks) {
        let name = r.id.to_string();
        w.write_all(&[name.len() as u8])?;
        w.write_all(name.as_bytes())?;
        put(&mut w, u32::try_from(offset)?)?;
        offset += 16 + 8 * b.len() + s.len().div_ceil(4);
    }
    for ((r, s), b) in records.iter().zip(&blocks) {
        put(&mut w, r.length)?;
        put(&mut w, b.len() as u32)?;
        for &(p, _) in b {
            put(&mut w, p)?;
        }
        for &(_, n) in b {
            put(&mut w, n)?;
        }
        put(&mut w, 0)?;
        put(&mut w, 0)?;
        for chunk in s.chunks(4) {
            let mut byte = 0;
            for (i, c) in chunk.iter().enumerate() {
                byte |= (match c {
                    b'C' => 1,
                    b'A' => 2,
                    b'G' => 3,
                    _ => 0,
                }) << (6 - 2 * i);
            }
            w.write_all(&[byte])?;
        }
    }
    w.flush()?;
    Ok(())
}
pub fn import(fasta: &Path, root: &Path) -> Result<usize> {
    let mut records = Vec::new();
    let mut header = None;
    let mut seq = Vec::new();
    for line in BufReader::new(File::open(fasta)?).lines() {
        let line = line?;
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(h) = line.strip_prefix('>') {
            if let Some(old) = header.replace(h.to_owned()) {
                records.push(record(
                    old,
                    std::mem::take(&mut seq),
                    u32::try_from(records.len())?,
                )?);
            }
        } else {
            ensure!(header.is_some(), "sequence before FASTA header");
            seq.extend(
                line.bytes()
                    .filter(|b| !b.is_ascii_whitespace())
                    .map(|b| b.to_ascii_uppercase()),
            );
        }
    }
    if let Some(h) = header {
        records.push(record(h, seq, u32::try_from(records.len())?)?);
    }
    ensure!(!records.is_empty(), "empty IMGT FASTA");
    // Require a new directory so an existing reference cannot be overwritten.
    std::fs::create_dir(root)?;
    write_twobit(&root.join("regions.2bit"), &records)?;
    let count = records.len();
    let mut w = BufWriter::new(File::create(root.join("regions.bin"))?);
    bincode::serialize_into(
        &mut w,
        &Metadata {
            version: MAGIC.into(),
            regions: records.into_iter().map(|(r, _)| r).collect(),
        },
    )?;
    w.flush()?;
    Ok(count)
}
