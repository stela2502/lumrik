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
struct Region { header: String, gene: String, seq: Vec<u8> }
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
fn aa(seq: &[u8]) -> Vec<u8> { IntToDna::new(seq).translate().to_bytes() }
fn select(all: &[Region], prefix: &str, kind: &str, n: usize) -> Result<Vec<Region>> {
    let mut seen = BTreeSet::new();
    let out: Vec<_> = all.iter().filter(|r| r.gene.starts_with(prefix) && r.header.split('|').nth(4) == Some(kind))
        .filter(|r| match kind {
            "V-REGION" => { let a = aa(&r.seq); a.len() >= 90 && !a.contains(&b'*') && a.iter().skip(80).any(|&x| x == b'C') },
            "J-REGION" => (0..3).any(|f| aa(&r.seq[f..]).windows(4).any(|w| matches!(w[0], b'F'|b'W') && w[1]==b'G' && w[3]==b'G')),
            "D-REGION" => r.seq.len() >= 9,
            _ => r.seq.len() >= 90,
        }).filter(|r| seen.insert(r.gene.clone())).take(n).cloned().collect();
    if out.len()!=n { bail!("IMGT: need {n} distinct {prefix} {kind}, found {}",out.len()); }
    Ok(out)
}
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
fn umi(mut n: usize) -> Vec<u8> { let mut s=vec![b'A';10]; for b in s.iter_mut().rev() { *b=b"ACGT"[n%4]; n/=4; } s }
fn receptor(v:&Region,d:Option<&Region>,j:&Region,c:&Region, clone:usize) -> Result<(Vec<u8>,String)> {
    let a=aa(&v.seq); let anchor=a.iter().rposition(|&x|x==b'C').context("V lacks C anchor")?;
    let vend=(anchor+1)*3;
    for frame in 0..3 {
        let ja=aa(&j.seq[frame..]);
        for (k,w) in ja.windows(4).enumerate() {
            if !matches!(w[0],b'F'|b'W') || w[1]!=b'G' || w[3]!=b'G' { continue; }
            let js=frame+k*3;
            let mut seq=v.seq[..vend].to_vec();
            seq.extend_from_slice([b"GCT",b"GGT",b"ACT",b"TCT",b"CCT"][clone%5]);
            if let Some(d)=d {
                let piece=d.seq.windows(9).find(|p| !aa(p).contains(&b'*')).context("D lacks usable 9nt frame")?;
                seq.extend_from_slice(piece);
            }
            seq.extend_from_slice(b"GCTGGT");
            let janchor=seq.len();
            let jend=js+(j.seq.len()-js)/3*3;
            seq.extend_from_slice(&j.seq[js..jend]);
            if aa(&seq).contains(&b'*') { continue; }
            let junction=String::from_utf8(seq[anchor*3..janchor+3].to_vec())?;
            seq.extend_from_slice(&c.seq[..c.seq.len().min(300)]);
            return Ok((seq,junction));
        }
    }
    bail!("no productive V/J combination for {} / {}",v.gene,j.gene)
}
pub fn generate(index:&Path,out:&Path,imgt:Option<&Path>,cells:usize)->Result<()> {
    if !(1..=1000).contains(&cells) { bail!("cells-per-type must be 1..1000"); }
    let omm=Ommverse::load(index)?;
    let imgt_path=match imgt { Some(p)=>p.to_owned(), None=> {
        let resource=omm.sources.as_ref().and_then(|s|s.resources.iter().find(|r|r.kind=="imgt_germline_nt")).and_then(|r|r.file.as_ref()).context("Ommverse has no IMGT source; supply --imgt")?;
        omm.source_root.join(resource)
    }};
    let all=regions(&imgt_path).with_context(||format!("reading {}",imgt_path.display()))?;
    fs::create_dir_all(out)?;
    let mut fa=GzEncoder::new(BufWriter::new(File::create(out.join("genome.fa.gz"))?), Compression::best());
    let mut gtf=GzEncoder::new(BufWriter::new(File::create(out.join("genes.gtf.gz"))?), Compression::best());
    let mut imgt_out=GzEncoder::new(BufWriter::new(File::create(out.join("imgt.fa.gz"))?), Compression::best());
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
    writeln!(fa,">dream_immune")?; let mut pos=0;
    for (name,seq) in &genes { emit_gene(&mut fa,&mut gtf,name,seq,&mut pos,false)?; }
    let mut loci=Vec::new();
    for locus in ["IGH","IGK","TRA","TRB"] {
        let vs=select(&all,&format!("{locus}V"),"V-REGION",3)?;
        let js=select(&all,&format!("{locus}J"),"J-REGION",1)?;
        let ds=if matches!(locus,"IGH"|"TRB") {select(&all,&format!("{locus}D"),"D-REGION",1)?} else {vec![]};
        let cs=vec![genomic_constant(&omm, match locus { "IGH"=>"IGHM", "IGK"=>"IGKC", "TRA"=>"TRAC", _=>"TRBC1" })?];
        for (i,v) in vs.iter().enumerate() {
            if i==2 { continue; } // IMGT-only V, deliberately absent from genome.
            let mut seq=v.seq.clone();
            if i==1 { for p in (12..seq.len().saturating_sub(30)).step_by(17) { seq[p]=if seq[p]==b'A' {b'G'} else {b'A'}; } }
            emit_gene(&mut fa,&mut gtf,&v.gene,&seq,&mut pos,true)?;
        }
        for r in ds.iter().chain(&js).chain(&cs) { emit_gene(&mut fa,&mut gtf,&r.gene,&r.seq,&mut pos,false)?; }
        for r in vs.iter().chain(&ds).chain(&js) { writeln!(imgt_out,">{}\n{}",r.header,std::str::from_utf8(&r.seq)?)?; }
        loci.push((locus,vs,ds,js,cs));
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
                let primer=grammar.synthesize(&barcode,&umi(u)).map_err(anyhow::Error::msg)?; u+=1;
                let start=(k*13+local)%(seq.len()-75+1);
                write_pair(&mut r1,&mut r2,ordinal,name,&primer,&seq[start..start+75])?; ordinal+=1;
            }
        }
        for (locus,vs,ds,js,cs) in loci.iter().skip(if b {0} else {2}).take(2) {
            let scenario=local%3; let v=&vs[scenario]; let d=ds.first(); let j=&js[0]; let c=&cs[0];
            let (seq,junction)=receptor(v,d,j,c,local%5)?;
            let n=12;
            writeln!(truth,"{cell}\t{locus}\t{}\t{}\t{}\t{}\t{junction}\t{}\t{n}",v.gene,d.map(|r|r.gene.as_str()).unwrap_or(""),j.gene,c.gene,["exact","divergent","imgt_only"][scenario])?;
            for _ in 0..n {
                let primer=grammar.synthesize(&barcode,&umi(u)).map_err(anyhow::Error::msg)?; u+=1;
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
