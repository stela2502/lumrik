//! Deterministic, evidence-stratified BAM reduction for VDJ regression tests.
use anyhow::{bail, Result};
use clap::Parser;
use rust_htslib::bam::{self, Read};
use rust_htslib::bam::record::{Aux, Cigar};
use sc_primer::ReadTagRecord;
use sc_vdj::{BamIdentityResolver, Chain, NelruneIdentityResolver, SegmentKind, VdjIndex};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::PathBuf;

#[derive(Parser)]
#[command(about = "Build a deterministic multi-cell VDJ regression BAM")]
struct Cli {
    #[arg(long)] bam: PathBuf,
    #[arg(long)] index: PathBuf,
    #[arg(long)] out: PathBuf,
    #[arg(long, default_value_t = 10, value_parser = clap::value_parser!(u32).range(1..=1000))]
    max_reads_per_cell_locus: u32,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
enum Kind { Junction, V, J, C, Other, Unmapped }
struct Candidate { ordinal: usize, record: bam::Record, umi: Vec<u8>, score: u64 }
type Key = (String, Chain);
type Buckets = BTreeMap<Kind, Vec<Candidate>>;

fn umi(r: &bam::Record) -> Vec<u8> {
    for tag in [b"UB", b"UR"] {
        if let Ok(Aux::String(s)) = r.aux(tag) { if !s.is_empty() { return s.as_bytes().to_vec(); } }
    }
    std::str::from_utf8(r.qname()).ok().and_then(|s| ReadTagRecord::from_qname(s).ok())
        .map(|t| t.umi_seq).filter(|u| !u.is_empty()).unwrap_or_else(|| r.qname().to_vec())
}
fn blocks(r: &bam::Record) -> Vec<(u32,u32)> {
    let mut p = r.pos().max(0) as u32;
    let mut out = Vec::new();
    for c in r.cigar().iter() {
        match *c {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => { out.push((p,p.saturating_add(n))); p=p.saturating_add(n); }
            Cigar::Del(n) | Cigar::RefSkip(n) => p=p.saturating_add(n),
            _ => {}
        }
    }
    out
}
fn score(r: &bam::Record) -> u64 {
    let q = r.qual();
    let mean = q.iter().map(|&x| if x == 255 {0} else {x as u64}).sum::<u64>() / q.len().max(1) as u64;
    mean * 256 + if r.mapq() == 255 {0} else {r.mapq() as u64}
}
fn admit(bucket: &mut Vec<Candidate>, ordinal: usize, r: &bam::Record, cap: usize) {
    let u = umi(r); let s = score(r);
    if let Some(i) = bucket.iter().position(|c| c.umi == u) {
        if bucket[i].score >= s { return; }
        bucket.swap_remove(i);
    }
    if bucket.len() == cap {
        let i = bucket.iter().enumerate().min_by_key(|(_,c)| (c.score, std::cmp::Reverse(c.ordinal))).unwrap().0;
        if bucket[i].score >= s { return; }
        bucket.swap_remove(i);
    }
    bucket.push(Candidate { ordinal, record:r.clone(), umi:u, score:s });
}
// Canonical exact 24-mers: unmapped evidence must match one selected locus
// unambiguously within its own cell, in either orientation.
fn kmers(seq: &[u8]) -> impl Iterator<Item=u64> + '_ {
    seq.windows(24).filter_map(|w| {
        let (mut f,mut r)=(0u64,0u64);
        for (i,&b) in w.iter().enumerate() {
            let x=match b { b'A'=>0,b'C'=>1,b'G'=>2,b'T'=>3,_=>return None };
            f=(f<<2)|x; r|=(3-x)<<(2*i);
        }
        Some(f.min(r))
    })
}
fn select(mut buckets: Buckets, cap: usize) -> Vec<(Kind,Candidate)> {
    for v in buckets.values_mut() { v.sort_by_key(|c| (c.score,std::cmp::Reverse(c.ordinal))); }
    let mut out=Vec::new(); let mut used=HashSet::new();
    // Prefer distinct UMIs, but allow another read from the same molecule
    // when it supplies a different evidence category.
    let plan=[Kind::Junction,Kind::V,Kind::J,Kind::C,Kind::Unmapped,Kind::Junction,Kind::V,Kind::J,Kind::Unmapped,Kind::Junction];
    let take = |kind, buckets: &mut Buckets, out: &mut Vec<(Kind,Candidate)>, used: &mut HashSet<Vec<u8>>| {
        if let Some(v)=buckets.get_mut(&kind) {
            if let Some(i)=v.iter().rposition(|c| !used.contains(&c.umi)).or_else(|| v.len().checked_sub(1)) {
                let c=v.remove(i); used.insert(c.umi.clone()); out.push((kind,c));
            }
        }
    };
    for kind in plan { if out.len()==cap {break;} take(kind,&mut buckets,&mut out,&mut used); }
    while out.len()<cap {
        let before=out.len();
        for kind in [Kind::Junction,Kind::V,Kind::J,Kind::C,Kind::Other,Kind::Unmapped] {
            if out.len()==cap {break;} take(kind,&mut buckets,&mut out,&mut used);
        }
        if out.len()==before {break;}
    }
    out
}
fn main() -> Result<()> {
    let cli=Cli::parse(); let cap=cli.max_reads_per_cell_locus as usize;
    if cli.out.exists() { bail!("Output already exists: {}",cli.out.display()); }
    let index=VdjIndex::load(&cli.index)?;
    let resolver=NelruneIdentityResolver;
    let mut reader=bam::Reader::from_path(&cli.bam)?;
    let header=bam::Header::from_template(reader.header());
    let names:Vec<_>=reader.header().target_names().iter().map(|n|String::from_utf8_lossy(n).into_owned()).collect();
    let mut groups:BTreeMap<Key,Buckets>=BTreeMap::new();
    for (ordinal,rec) in reader.records().enumerate() {
        let r=rec?;
        if r.is_unmapped() || r.is_secondary() || r.is_supplementary() {continue;}
        let Some(cell)=resolver.cell(&r) else {continue};
        let Some(chr)=names.get(r.tid() as usize) else {continue};
        let mut hits:BTreeMap<Chain,BTreeSet<SegmentKind>>=BTreeMap::new();
        for id in index.overlapping(chr,&blocks(&r)) {
            if let Some(s)=index.segment(id) { hits.entry(s.chain).or_default().insert(s.kind); }
        }
        // Do not guess the locus of an ambiguously mapped record.
        if hits.len()!=1 {continue;}
        let (chain,kinds)=hits.into_iter().next().unwrap();
        let kind=if kinds.contains(&SegmentKind::V) && (kinds.contains(&SegmentKind::J)||kinds.contains(&SegmentKind::D)) || kinds.contains(&SegmentKind::D)&&kinds.contains(&SegmentKind::J) {Kind::Junction}
            else if kinds.contains(&SegmentKind::J) {Kind::J}
            else if kinds.contains(&SegmentKind::V) {Kind::V}
            else if kinds.contains(&SegmentKind::C) {Kind::C} else {Kind::Other};
        admit(groups.entry((cell,chain)).or_default().entry(kind).or_default(),ordinal,&r,cap);
    }
    eprintln!("Mapped evidence: {} cell/locus groups",groups.len());
    // Only cells with mapped receptor evidence can recruit unmapped reads.
    let mut seeds:HashMap<String,HashMap<u64,u8>>=HashMap::new();
    for ((cell,chain),buckets) in &groups {
        let map=seeds.entry(cell.clone()).or_default();
        let bit=1u8 << (*chain as u8);
        for c in buckets.values().flatten() {
            for k in kmers(&c.record.seq().as_bytes()) { *map.entry(k).or_default() |= bit; }
        }
    }
    let mut reader=bam::Reader::from_path(&cli.bam)?;
    for (ordinal,rec) in reader.records().enumerate() {
        let r=rec?;
        if !r.is_unmapped() || r.is_secondary() || r.is_supplementary() {continue;}
        let Some(cell)=resolver.cell(&r) else {continue};
        let Some(map)=seeds.get(&cell) else {continue};
        let mask=kmers(&r.seq().as_bytes()).filter_map(|k|map.get(&k)).fold(0u8,|a,&b|a|b);
        if mask.count_ones()!=1 {continue;}
        let chain=Chain::ALL[mask.trailing_zeros() as usize];
        admit(groups.entry((cell,chain)).or_default().entry(Kind::Unmapped).or_default(),ordinal,&r,cap);
    }
    drop(seeds);
    let mut selected=BTreeMap::new(); let mut totals:BTreeMap<Chain,usize>=BTreeMap::new();
    for ((_,chain),buckets) in groups {
        for (_,c) in select(buckets,cap) {selected.insert(c.ordinal,c.record); *totals.entry(chain).or_default()+=1;}
    }
    let mut writer=bam::Writer::from_path(&cli.out,&header,bam::Format::Bam)?;
    for r in selected.values() {writer.write(r)?;}
    eprintln!("Wrote {} records to {}",selected.len(),cli.out.display());
    for (chain,n) in totals {eprintln!("{chain:?}\t{n}");}
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test] fn canonical_kmers_match_reverse_complement() {
        let s=b"ACGTTGCAACGTAGCTAGCTTGCA";
        let rc:Vec<_>=s.iter().rev().map(|b|match b {b'A'=>b'T',b'C'=>b'G',b'G'=>b'C',_=>b'A'}).collect();
        assert_eq!(kmers(s).collect::<Vec<_>>(),kmers(&rc).collect::<Vec<_>>());
    }
    #[test] fn selection_respects_cap() {
        let mut buckets=BTreeMap::new();
        for kind in [Kind::V,Kind::J,Kind::C,Kind::Junction,Kind::Unmapped] {
            buckets.insert(kind,(0..10).map(|i|Candidate{ordinal:i,record:bam::Record::new(),umi:vec![i as u8],score:i as u64}).collect());
        }
        assert_eq!(select(buckets,10).len(),10);
    }
}
