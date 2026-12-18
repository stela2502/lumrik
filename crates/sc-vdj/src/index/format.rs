use super::{Chain, SegmentKind, Strand, VdjIndex, VdjSegment};
use anyhow::{bail, Context, Result};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

const MAGIC_V5: &[u8; 8] = b"LVDJIDX5";
const MAGIC_V6: &[u8; 8] = b"LVDJIDX6";
const MAGIC_V7: &[u8; 8] = b"LVDJIDX7";
const VERSION_V5: u32 = 5;
const VERSION_V6: u32 = 6;
const VERSION_V7: u32 = 7;
// DEVELOP: experimental layouts are not released ABIs.
const MAGIC_DEVELOP: &[u8; 8] = b"LVDJDEV8";
const VERSION_DEVELOP: u32 = VERSION_V7 + 1;

// Keep the current VDJ on-disk ABI visible to the rest of Lumrik without
// coupling it to CARGO_PKG_VERSION. VDJ indices were already versioned this
// way; this constant makes that separation explicit.
pub(super) const VDJ_INDEX_FORMAT_VERSION: u32 = VERSION_DEVELOP;

impl VdjIndex {
        pub fn save<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        let path = path.as_ref();
        let mut w =
            BufWriter::new(File::create(path).with_context(|| format!("creating {}", path.display()))?);
        w.write_all(MAGIC_DEVELOP)?;
        VdjIndex::write_u32(&mut w, VERSION_DEVELOP)?;
        VdjIndex::write_u32(&mut w, self.segments.iter().filter(|s| !s.chromosome.is_empty()).count() as u32)?;
        for s in self.segments.iter().filter(|s| !s.chromosome.is_empty()) {
            VdjIndex::write_str(&mut w, &s.name)?;
            VdjIndex::write_str(&mut w, &s.transcript_id)?;
            VdjIndex::write_str(&mut w, &s.gene_id)?;
            VdjIndex::write_u8(&mut w, s.chain.code())?;
            VdjIndex::write_u8(
                &mut w,
                match s.kind {
                    SegmentKind::V => 0,
                    SegmentKind::D => 1,
                    SegmentKind::J => 2,
                    SegmentKind::C => 3,
                },
            )?;
            VdjIndex::write_str(&mut w, &s.chromosome)?;
            VdjIndex::write_u32(&mut w, s.start)?;
            VdjIndex::write_u32(&mut w, s.end)?;
            VdjIndex::write_u8(&mut w, if s.strand == Strand::Minus { 1 } else { 0 })?;
            VdjIndex::write_u32(&mut w, s.exon_blocks.len() as u32)?;
            for &(start, end) in &s.exon_blocks {
                VdjIndex::write_u32(&mut w, start)?;
                VdjIndex::write_u32(&mut w, end)?;
            }
            match s.coding_start {
                Some(x) => {
                    VdjIndex::write_u8(&mut w, 1)?;
                    VdjIndex::write_u32(&mut w, x)?;
                }
                None => VdjIndex::write_u8(&mut w, 0)?,
            }
            VdjIndex::write_bytes(&mut w, &s.sequence)?;
        }
        let payload = bincode::serialize(&self.recognition)?;
        VdjIndex::write_bytes(&mut w, &payload)?;
        let payload = bincode::serialize(&self.imgt)?;
        VdjIndex::write_bytes(&mut w, &payload)?;
        w.flush()?;
        Ok(())
    }

        pub fn load<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref();
        let mut r =
            BufReader::new(File::open(path).with_context(|| format!("opening {}", path.display()))?);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        let (precise_exon_blocks, has_coding_start) = match &magic {
            m if m == MAGIC_DEVELOP => (true, true),
            m if m == MAGIC_V7 => (true, true),
            m if m == MAGIC_V6 => (true, false),
            m if m == MAGIC_V5 => (false, false),
            _ => bail!(
                "{} is not a recognized sc-vdj index; regenerate it with vdj-index",
                path.display()
            ),
        };
        let version = VdjIndex::read_u32(&mut r)?;
        let expected = if &magic == MAGIC_DEVELOP {
            VERSION_DEVELOP
        } else if has_coding_start {
            VERSION_V7
        } else if precise_exon_blocks {
            VERSION_V6
        } else {
            VERSION_V5
        };
        if version != expected {
            bail!("unsupported VDJ index version {version}")
        }
        let n = VdjIndex::read_u32(&mut r)? as usize;
        let mut segments = Vec::with_capacity(n);
        for i in 0..n {
            let name = VdjIndex::read_str(&mut r)?;
            let transcript_id = VdjIndex::read_str(&mut r)?;
            let gene_id = VdjIndex::read_str(&mut r)?;
            let chain = Chain::from_code(VdjIndex::read_u8(&mut r)?)?;
            let kind = match VdjIndex::read_u8(&mut r)? {
                0 => SegmentKind::V,
                1 => SegmentKind::D,
                2 => SegmentKind::J,
                3 => SegmentKind::C,
                x => bail!("invalid segment kind {x}"),
            };
            let chromosome = VdjIndex::read_str(&mut r)?;
            let start = VdjIndex::read_u32(&mut r)?;
            let end = VdjIndex::read_u32(&mut r)?;
            let strand = if VdjIndex::read_u8(&mut r)? == 1 {
                Strand::Minus
            } else {
                Strand::Plus
            };
            let exon_blocks = if precise_exon_blocks {
                let exon_count = VdjIndex::read_u32(&mut r)? as usize;
                let mut blocks = Vec::with_capacity(exon_count);
                for _ in 0..exon_count {
                    blocks.push((VdjIndex::read_u32(&mut r)?, VdjIndex::read_u32(&mut r)?));
                }
                blocks
            } else {
                // Legacy v5 indices stored only the transcript span. This keeps
                // old library fixtures readable, but production nelrune-vdj
                // rejects such indices because intronic/exonic C cannot be
                // distinguished safely without the real exon blocks.
                vec![(start, end)]
            };
            let coding_start = if has_coding_start && VdjIndex::read_u8(&mut r)? != 0 {
                Some(VdjIndex::read_u32(&mut r)?)
            } else {
                None
            };
            let sequence = VdjIndex::read_bytes(&mut r)?;
            segments.push(VdjSegment {
                id: i as u16,
                name,
                transcript_id,
                gene_id,
                chain,
                kind,
                chromosome,
                start,
                end,
                strand,
                exon_blocks,
                coding_start,
                sequence,
            });
        }
        let mut index = VdjIndex::from_segments_with_exon_precision(segments, precise_exon_blocks)?;
        if version == VERSION_DEVELOP {
            eprintln!("Loading VDJ index 8-DEVELOP (experimental)");
            index.recognition = bincode::deserialize(&VdjIndex::read_bytes(&mut r)?)
                .context("reading VDJ recognition index")?;
            index.imgt = bincode::deserialize(&VdjIndex::read_bytes(&mut r).context("missing IMGT payload; rebuild 8-DEVELOP index")?)
                .context("reading IMGT index")?;
        }
        index.install_imgt_segments()?;
        Ok(index)
    }
}

impl VdjIndex {
    fn write_u8<W: Write>(w: &mut W, x: u8) -> Result<()> {
        w.write_all(&[x])?;
        Ok(())
    }
    fn read_u8<R: Read>(r: &mut R) -> Result<u8> {
        let mut b = [0];
        r.read_exact(&mut b)?;
        Ok(b[0])
    }
    fn write_u32<W: Write>(w: &mut W, x: u32) -> Result<()> {
        w.write_all(&x.to_le_bytes())?;
        Ok(())
    }
    fn read_u32<R: Read>(r: &mut R) -> Result<u32> {
        let mut b = [0; 4];
        r.read_exact(&mut b)?;
        Ok(u32::from_le_bytes(b))
    }
    fn write_bytes<W: Write>(w: &mut W, x: &[u8]) -> Result<()> {
        VdjIndex::write_u32(w, x.len() as u32)?;
        w.write_all(x)?;
        Ok(())
    }
    fn read_bytes<R: Read>(r: &mut R) -> Result<Vec<u8>> {
        let n = VdjIndex::read_u32(r)? as usize;
        let mut x = vec![0; n];
        r.read_exact(&mut x)?;
        Ok(x)
    }
    fn write_str<W: Write>(w: &mut W, x: &str) -> Result<()> {
        VdjIndex::write_bytes(w, x.as_bytes())
    }
    fn read_str<R: Read>(r: &mut R) -> Result<String> {
        String::from_utf8(VdjIndex::read_bytes(r)?).context("invalid UTF-8 in VDJ index")
    }
}
