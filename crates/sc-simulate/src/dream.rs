//! Mixed B/T paired-end fixture. IMGT supplies V/D/J segments; Ommverse
//! supplies ordinary genomic genes and constant-region coding sequences. Expected molecules precede fragmentation.
use anyhow::{bail, Context, Result};
use flate2::{write::GzEncoder, Compression};
use int_to_dna::{IntToDna, TwoBitReader};
use ommverse::Ommverse;
use sc_primer::{Chemistry, single_cell_systems::tenx::{TenxVersion, TenxWhitelist}};
use std::{collections::BTreeSet, fs::{self, File}, io::{BufWriter, Write}, path::Path};
use crate::materialize_norn_test_data::write_pair;

#[derive(Clone)]
pub(crate) struct Region { header: String, gene: String, seq: Vec<u8> }
impl Region {
fn regions(path: &Path) -> Result<Vec<Region>> {
    let text = fs::read_to_string(path)?;
    let mut out = Vec::new();
    for record in text.split('>').skip(1) {
        let mut lines = record.lines();
        let header = lines.next().unwrap_or_default();
        let f: Vec<_> = header.split('|').collect();
        if f.len() < 5 || f[2].trim() != "Homo sapiens" || f[3].trim() != "F" { continue; }
        let seq: Vec<u8> = lines.flat_map(|l| l.trim().bytes()).map(|b| b.to_ascii_uppercase()).collect();
        if seq.is_empty() || !seq.iter().all(|b| matches!(*b, b'A'|b'C'|b'G'|b'T')) { continue; }
        out.push(Region { header: header.to_owned(), gene: f[1].split('*').next().unwrap().to_owned(), seq });
    }
    out.sort_by(|a,b| a.header.cmp(&b.header));
    Ok(out)
}
}
impl Region {
fn aa(seq: &[u8]) -> Vec<u8> { IntToDna::new(seq).translate().to_bytes() }
}
impl Region {
fn select(all: &[Region], prefix: &str, kind: &str, n: usize) -> Result<Vec<Region>> {
    let mut seen = BTreeSet::new();
    let out: Vec<_> = all.iter().filter(|r| r.gene.starts_with(prefix) && r.header.split('|').nth(4) == Some(kind))
        .filter(|r| match kind {
            "V-REGION" => { let a = Region::aa(&r.seq); a.len() >= 90 && !a.contains(&b'*') && a.iter().skip(80).any(|&x| x == b'C') },
            "J-REGION" => (0..3).any(|f| Region::aa(&r.seq[f..]).windows(4).any(|w| matches!(w[0], b'F'|b'W') && w[1]==b'G' && w[3]==b'G')),
            "D-REGION" => r.seq.len() >= 9,
            _ => r.seq.len() >= 90,
        }).filter(|r| seen.insert(r.gene.clone())).take(n).cloned().collect();
    if out.len()!=n { bail!("IMGT: need {n} distinct {prefix} {kind}, found {}",out.len()); }
    Ok(out)
}
}
impl Region {
fn genomic_constant(omm: &Ommverse, symbol: &str) -> Result<Region> {
    let gene = omm.gene(symbol).with_context(|| format!("missing genomic constant gene {symbol}"))?;
    for &id in gene.transcript_ids() {
        let Some(tx) = omm.splice.transcripts.get(id) else { continue; };
        let Some(name) = tx.primary_name() else { continue; };
        let Some(dna) = omm.transcript_coding_sequence(name)? else { continue; };
        let seq = dna.to_string(dna.size).into_bytes();
        if seq.len() >= 300 && seq.iter().all(|b| matches!(*b, b'A'|b'C'|b'G'|b'T')) {
            return Ok(Region { header: String::new(), gene: symbol.to_owned(), seq });
        }
    }
    bail!("no usable genomic constant CDS for {symbol}")
}
}
impl Region {
fn emit_gene(fa: &mut impl Write, gtf: &mut impl Write, name: &str, seq: &[u8], pos: &mut usize, coding: bool) -> Result<()> {
    // All artificial receptor segments are forward, on a single chromosome.
    let start=*pos+1; let end=*pos+seq.len();
    writeln!(fa,"{}",std::str::from_utf8(seq)?)?;
    for feature in ["gene","transcript","exon","CDS"] {
        if feature=="CDS" && !coding { continue; }
        writeln!(gtf,"dream_immune\tLumrik\t{feature}\t{start}\t{end}\t.\t+\t{}\tgene_id \"{name}\"; transcript_id \"{name}.1\"; gene_name \"{name}\";",if feature=="CDS" {"0"} else {"."})?;
    }
    writeln!(fa,"{}","N".repeat(10_000))?; *pos=end+10_000; Ok(())
}
}
impl Region {
fn umi(mut n: usize) -> Vec<u8> { let mut s=vec![b'A';10]; for b in s.iter_mut().rev() { *b=b"ACGT"[n%4]; n/=4; } s }
}
impl Region {
fn receptor(v:&Region,d:Option<&Region>,j:&Region,c:&Region, clone:usize) -> Result<(Vec<u8>,String)> {
    let a=Region::aa(&v.seq); let anchor=a.iter().rposition(|&x|x==b'C').context("V lacks C anchor")?;
    let vend=(anchor+1)*3;
    for frame in 0..3 {
        let ja=Region::aa(&j.seq[frame..]);
        for (k,w) in ja.windows(4).enumerate() {
            if !matches!(w[0],b'F'|b'W') || w[1]!=b'G' || w[3]!=b'G' { continue; }
            let js=frame+k*3;
            let mut seq=v.seq[..vend].to_vec();
            seq.extend_from_slice([b"GCT",b"GGT",b"ACT",b"TCT",b"CCT"][clone%5]);
            if let Some(d)=d {
                let piece=d.seq.windows(9).find(|p| !Region::aa(p).contains(&b'*')).context("D lacks usable 9nt frame")?;
                seq.extend_from_slice(piece);
            }
            seq.extend_from_slice(b"GCTGGT");
            let janchor=seq.len();
            let jend=js+(j.seq.len()-js)/3*3;
            seq.extend_from_slice(&j.seq[js..jend]);
            if Region::aa(&seq).contains(&b'*') { continue; }
            let junction=String::from_utf8(seq[anchor*3..janchor+3].to_vec())?;
            seq.extend_from_slice(&c.seq[..c.seq.len().min(300)]);
            return Ok((seq,junction));
        }
    }
    bail!("no productive V/J combination for {} / {}",v.gene,j.gene)
}
}
impl Region {
pub fn generate(index:&Path,out:&Path,imgt:Option<&Path>,cells:usize)->Result<()> {
    if !(1..=1000).contains(&cells) { bail!("cells-per-type must be 1..1000"); }
    let omm=Ommverse::load(index)?;
    let imgt_path=match imgt { Some(p)=>p.to_owned(), None=> {
        let resource=omm.sources.as_ref().and_then(|s|s.resources.iter().find(|r|r.kind=="imgt_germline_nt")).and_then(|r|r.file.as_ref()).context("Ommverse has no IMGT source; supply --imgt")?;
        omm.source_root.join(resource)
    }};
    let all=Region::regions(&imgt_path).with_context(||format!("reading {}",imgt_path.display()))?;
    let mut genome=TwoBitReader::open(&omm.genome_twobit)?;
    let mut genes=Vec::new();
    // Use real genomic exon blocks for ordinary expression genes.
    for symbol in ["ACTB","GAPDH","RPLP0","B2M","CD19","MS4A1","CD79A","CD74","CD3D","CD3E","CD247","LCK"] {
        let gene=omm.gene(symbol).with_context(||format!("missing {symbol}"))?;
        let tx=omm.splice.transcripts.get(*gene.transcript_ids().first().context("no transcript")?).context("missing transcript")?;
        let exon=tx.exons().iter().max_by_key(|e|e.len()).context("no exon")?;
        let chr=omm.splice.chr_names.get(tx.chr_id).context("no chromosome")?;
        let seq=genome.sequence(chr,exon.start,exon.end)?.to_string(exon.len() as usize).into_bytes();
        if seq.len()<75 { bail!("short exon for {symbol}"); }
        genes.push((symbol,seq));
    }
    let mut loci=Vec::new();
    for locus in ["IGH","IGK","TRA","TRB"] {
        let vs=Region::select(&all,&format!("{locus}V"),"V-REGION",3)?;
        let js=Region::select(&all,&format!("{locus}J"),"J-REGION",1)?;
        let ds=if matches!(locus,"IGH"|"TRB") {Region::select(&all,&format!("{locus}D"),"D-REGION",1)?} else {vec![]};
        let cs=vec![Region::genomic_constant(&omm, match locus { "IGH"=>"IGHM", "IGK"=>"IGKC", "TRA"=>"TRAC", _=>"TRBC1" })?];
        loci.push((locus,vs,ds,js,cs));
    }
    Region::emit(out,cells,genes,loci)
}
}

impl Region {
    fn synthetic_sequence(seed: u64, codons: usize) -> Vec<u8> {
        let mut state=seed;
        let mut seq=Vec::with_capacity(codons*3);
        for _ in 0..codons {
            state=state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let n=(state >> 32) as usize;
            // No stop codons or cysteine; anchors are inserted explicitly.
            seq.extend_from_slice(&[b"GCT",b"GGT",b"ACT",b"TCT",b"CCT",b"AAG",b"GAC",b"TTC",b"ATC",b"CTG"][n%10][..]);
        }
        seq
    }
    fn synthetic_region(gene: String, kind: &str, seq: Vec<u8>) -> Self {
        Self { header: format!("SYNTH|{gene}*01|Homo sapiens|F|{kind}|1..{}|{} nt|1|",seq.len(),seq.len()), gene, seq }
    }
    pub(crate) fn synthetic(out: &Path,cells:usize)->Result<()> {
        let genes=["ACTB","GAPDH","RPLP0","B2M","CD19","MS4A1","CD79A","CD74","CD3D","CD3E","CD247","LCK"].into_iter().enumerate().map(|(i,name)|(name,Self::synthetic_sequence(100+i as u64,100))).collect();
        let mut loci=Vec::new();
        for (i,locus) in ["IGH","IGK","TRA","TRB"].into_iter().enumerate() {
            let seed=1000+i as u64*100;
            let vs=(0..3).map(|j| {
                let mut seq=Self::synthetic_sequence(seed+j as u64,100);
                seq[282..285].copy_from_slice(b"TGT");
                Self::synthetic_region(format!("{locus}V{}-1",j+1),"V-REGION",seq)
            }).collect();
            let mut j= b"TTCGGTGCTGGT".to_vec();
            j.extend(Self::synthetic_sequence(seed+10,12));
            let js=vec![Self::synthetic_region(format!("{locus}J1"),"J-REGION",j)];
            let ds=if matches!(locus,"IGH"|"TRB") {vec![Self::synthetic_region(format!("{locus}D1"),"D-REGION",Self::synthetic_sequence(seed+20,6))]} else {vec![]};
            let cs=vec![Self::synthetic_region(["IGHM","IGKC","TRAC","TRBC1"][i].to_owned(),"C-REGION",Self::synthetic_sequence(seed+30,100))];
            loci.push((locus,vs,ds,js,cs));
        }
        Self::emit(out,cells,genes,loci)
    }
    fn emit(out:&Path,cells:usize,genes:Vec<(&str,Vec<u8>)>,loci:Vec<(&str,Vec<Region>,Vec<Region>,Vec<Region>,Vec<Region>)>)->Result<()> {
    if !(1..=1000).contains(&cells) { bail!("cells-per-type must be 1..1000"); }
    fs::create_dir_all(out)?;
    let mut fa=GzEncoder::new(BufWriter::new(File::create(out.join("genome.fa.gz"))?), Compression::best());
    let mut gtf=GzEncoder::new(BufWriter::new(File::create(out.join("genes.gtf.gz"))?), Compression::best());
    let mut imgt_out=GzEncoder::new(BufWriter::new(File::create(out.join("imgt.fa.gz"))?), Compression::best());
    writeln!(fa,">dream_immune")?; let mut pos=0;
    for (name,seq) in &genes { Region::emit_gene(&mut fa,&mut gtf,name,seq,&mut pos,false)?; }
    for (_,vs,ds,js,cs) in &loci {
        for (i,v) in vs.iter().enumerate() {
            if i==2 { continue; } // IMGT-only V, deliberately absent from genome.
            let mut seq=v.seq.clone();
            if i==1 { for p in (12..seq.len().saturating_sub(30)).step_by(17) { seq[p]=if seq[p]==b'A' {b'G'} else {b'A'}; } }
            Region::emit_gene(&mut fa,&mut gtf,&v.gene,&seq,&mut pos,true)?;
        }
        for r in ds.iter().chain(js).chain(cs) { Region::emit_gene(&mut fa,&mut gtf,&r.gene,&r.seq,&mut pos,false)?; }
        for r in vs.iter().chain(ds).chain(js) { writeln!(imgt_out,">{}\n{}",r.header,std::str::from_utf8(&r.seq)?)?; }
    }
    fa.finish()?.flush()?; gtf.finish()?.flush()?; imgt_out.finish()?.flush()?;
    let whitelist=TenxWhitelist::builtin(TenxVersion::FivePrime).map_err(anyhow::Error::msg)?;
    let grammar=Chemistry::TenxFivePrime.grammar().map_err(anyhow::Error::msg)?;
    let mut r1=GzEncoder::new(BufWriter::new(File::create(out.join("R1.fastq.gz"))?), Compression::best()); let mut r2=GzEncoder::new(BufWriter::new(File::create(out.join("R2.fastq.gz"))?), Compression::best());
    let mut truth=BufWriter::new(File::create(out.join("receptors.tsv"))?);
    let mut annotations=BufWriter::new(File::create(out.join("cells.tsv"))?);
    let mut expr=BufWriter::new(File::create(out.join("expression.tsv"))?);
    writeln!(truth,"cell\tlocus\tv\td\tj\tc\tjunction\tscenario\tumis")?;
    writeln!(annotations,"cell\tcell_type\tsample\tgroup")?; writeln!(expr,"cell\tgene\tumis")?;
    let mut ordinal=0;
    for i in 0..2*cells {
        let b=i<cells; let local=i%cells; let barcode=whitelist.cell_id_to_seq((i+1) as u64).context("missing barcode")?;
        let cell=std::str::from_utf8(&barcode)?; let mut u=0;
        writeln!(annotations,"{cell}\t{}\tS{}\t{}",if b {"B"} else {"T"},local%4,if local%4<2 {"control"} else {"case"})?;
        for (g,(name,seq)) in genes.iter().enumerate() {
            let count=if g<4 {4+local%3} else if (b && g<8)||(!b && g>=8) {8+local%5} else {1};
            writeln!(expr,"{cell}\t{name}\t{count}")?;
            for k in 0..count {
                let primer=grammar.synthesize(&barcode,&Region::umi(u)).map_err(anyhow::Error::msg)?; u+=1;
                let start=(k*13+local)%(seq.len()-75+1);
                write_pair(&mut r1,&mut r2,ordinal,name,&primer,&seq[start..start+75])?; ordinal+=1;
            }
        }
        for (locus,vs,ds,js,cs) in loci.iter().skip(if b {0} else {2}).take(2) {
            let scenario=local%3; let v=&vs[scenario]; let d=ds.first(); let j=&js[0]; let c=&cs[0];
            let (seq,junction)=Region::receptor(v,d,j,c,local%5)?;
            let n=12;
            writeln!(truth,"{cell}\t{locus}\t{}\t{}\t{}\t{}\t{junction}\t{}\t{n}",v.gene,d.map(|r|r.gene.as_str()).unwrap_or(""),j.gene,c.gene,["exact","divergent","imgt_only"][scenario])?;
            for _ in 0..n {
                let primer=grammar.synthesize(&barcode,&Region::umi(u)).map_err(anyhow::Error::msg)?; u+=1;
                let last=seq.len().saturating_sub(100);
                for start in (0..=last).step_by(45).chain(std::iter::once(last)).collect::<BTreeSet<_>>() {
                    write_pair(&mut r1,&mut r2,ordinal,locus,&primer,&seq[start..(start+100).min(seq.len())])?; ordinal+=1;
                }
            }
        }
    }
    r1.finish()?.flush()?; r2.finish()?.flush()?; truth.flush()?; annotations.flush()?; expr.flush()?;
    eprintln!("[sc-simulate] {ordinal} mixed read pairs, {} cells",2*cells);
    Ok(())
}

}
