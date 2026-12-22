//! Independent, ungapped receptor annotation. Coordinates are zero-based, half-open.
use super::{Chain, SegmentKind, VdjIndex};
use anyhow::{anyhow, Result};
use int_to_dna::IntToDna;
use std::collections::BTreeSet;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnnotationReference { Genomic, Imgt, Combined }

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SegmentMatch {
    pub name: String,
    pub source: AnnotationReference,
    pub reference_id: u64,
    pub kind: SegmentKind,
    pub query_start: usize,
    pub query_end: usize,
    pub reference_start: usize,
    pub reference_end: usize,
    pub mismatches: usize,
    pub query_anchor: Option<usize>,
    pub reference_anchor: Option<usize>,
}
impl SegmentMatch {
    fn score(&self) -> isize {
        (self.query_end - self.query_start) as isize - 3 * self.mismatches as isize
    }
}

#[derive(Debug, Clone)]
pub struct ReceptorAnnotation {
    pub chain: Chain,
    /// Equal-scoring alternatives are retained, including alternative placements.
    pub v: Vec<SegmentMatch>,
    pub d: Vec<SegmentMatch>,
    pub j: Vec<SegmentMatch>,
    pub c: Vec<SegmentMatch>,
    /// None when anchors are missing or tied placements disagree.
    pub anchors_in_frame: Option<bool>,
}

#[derive(Debug, Clone)]
struct ReferenceSegment {
    source: AnnotationReference,
    id: u64,
    name: String,
    chain: Chain,
    kind: SegmentKind,
    dna: IntToDna,
    anchors: Vec<usize>,
    seeds: Vec<(usize, u16)>,
}

/// Prepared once per reference selection; reusable across arbitrary fragments.
#[derive(Debug, Clone, Default)]
pub struct AnnotationIndex { references: Vec<ReferenceSegment> }

impl AnnotationIndex {
fn anchors(dna: &IntToDna, kind: SegmentKind, frame: Option<usize>) -> Vec<usize> {
    let mut out = Vec::new();
    for f in 0..3 {
        if frame.is_some_and(|x| x != f) { continue; }
        let aa = dna.translate_frame(f).to_bytes();
        for (i, &a) in aa.iter().enumerate() {
            let hit = match kind {
                SegmentKind::V => a == b'C',
                SegmentKind::J => matches!(a, b'W' | b'F') && aa.get(i+1) == Some(&b'G') && aa.get(i+3) == Some(&b'G'),
                _ => false,
            };
            if hit { out.push(f + 3*i); }
        }
    }
    out
}
}

/// Observed variable-domain core, not a germline assignment or inferred V boundary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnknownV {
    pub chain: Chain,
    pub first_cys: usize,
    pub conserved_trp: usize,
    pub terminal_cys: usize,
    pub j_anchor: usize,
    pub d: Vec<SegmentMatch>,
    pub j: Vec<SegmentMatch>,
    pub c: Vec<SegmentMatch>,
}
impl UnknownV {
    pub fn observed_core<'a>(&self, sequence: &'a [u8]) -> Option<&'a [u8]> {
        sequence.get(self.first_cys..self.terminal_cys + 3)
    }
    /// Register only after the caller accepts the receptor and its molecule support.
    pub fn register(&self, sequence: &[u8], curator: &mut reference_curator::ReferenceCurator,
        mut observation: reference_curator::Observation) -> Result<reference_curator::CandidateId> {
        observation.kind = format!("{}_unknown_V_observed_core", self.chain.as_str());
        curator.observe(self.observed_core(sequence).ok_or_else(|| anyhow!("invalid observed V core"))?, observation)
    }
}

impl AnnotationIndex {
    /// Broad residue-spacing windows, not literal IMGT numbering. Keep all
    /// plausible triples; ambiguity must not be resolved by arbitrary ordering.
    fn domain_triples(query: &IntToDna) -> Vec<(usize, usize, usize)> {
        let mut out = Vec::new();
        for frame in 0..3 {
            let aa = query.translate_frame(frame).to_bytes();
            for (c1, &a) in aa.iter().enumerate() {
                if a != b'C' { continue; }
                for w in c1+12..=(c1+25).min(aa.len().saturating_sub(1)) {
                    if aa[w] != b'W' { continue; }
                    for c2 in w+48..=(w+78).min(aa.len().saturating_sub(1)) {
                        if aa[c2] == b'C' && !aa[c1..=c2].contains(&b'*') {
                            out.push((frame+3*c1, frame+3*w, frame+3*c2));
                        }
                    }
                }
            }
        }
        out
    }
}

impl AnnotationIndex {
    fn add(&mut self, id: u64, name: &str, chain: Chain, kind: SegmentKind, seq: &[u8], coding: Option<usize>) {
        let Ok(dna) = IntToDna::try_new(seq) else { return; };
        let mut positions = AnnotationIndex::anchors(&dna, kind, coding.map(|x| x % 3));
        if kind == SegmentKind::V {
            // Last cysteine per possible frame, within the terminal V window.
            positions.retain(|&p| p >= dna.size.saturating_sub(90) && coding.map_or(true, |x| p >= x));
            positions = (0..3).filter_map(|f| positions.iter().copied().filter(|p| p%3 == f).max()).collect();
        }
        // Prefer structurally supported terminal cysteines when a full domain
        // is available, but retain the existing fallback for partial references.
        if kind == SegmentKind::V {
            let supported: Vec<_> = AnnotationIndex::domain_triples(&dna).into_iter().map(|(_,_,c)| c)
                .filter(|c| coding.map_or(true, |x| c%3 == x%3 && *c >= x)).collect();
            if !supported.is_empty() { positions = supported; positions.sort_unstable(); positions.dedup(); }
        }
        let seeds = dna.overlap_seeds();
        self.references.push(ReferenceSegment { source: AnnotationReference::Genomic, id, name: name.into(), chain, kind, dna, anchors: positions, seeds });
    }

    pub(super) fn genomic(index: &VdjIndex) -> Self {
        let mut out = Self::default();
        for s in index.segments.iter().filter(|s| !s.chromosome.is_empty()) { out.add(s.id.into(), &s.name, s.chain, s.kind, &s.sequence, s.coding_start()); }
        out
    }

    /// Annotate a complete or partial transcription-oriented fragment. All three
    /// frames are searched independently. No productivity filter is applied.
    /// Returns one candidate annotation per locus with evidence, ranked by score.
    pub fn annotate(&self, sequence: &[u8]) -> Result<Vec<ReceptorAnnotation>> {
        let query = IntToDna::try_new(sequence).map_err(|e| anyhow!(e))?;
        let v_anchors = AnnotationIndex::anchors(&query, SegmentKind::V, None);
        let j_anchors = AnnotationIndex::anchors(&query, SegmentKind::J, None);
        let seeds = query.overlap_seeds();
        let mut out = Vec::new();
        for chain in Chain::ALL {
            let mut v = self.find(chain, SegmentKind::V, &query, &seeds, &v_anchors, 0, query.size);
            let mut j = self.find(chain, SegmentKind::J, &query, &seeds, &j_anchors, 0, query.size);
            // Select ordered V/J placements jointly, rather than requiring equal frames.
            if !v.is_empty() && !j.is_empty() {
                let mut best = None;
                let mut vi = BTreeSet::new(); let mut ji = BTreeSet::new();
                for (i,a) in v.iter().enumerate() { for (k,b) in j.iter().enumerate() {
                    if a.query_end > b.query_start { continue; }
                    let score = a.score()+b.score();
                    if best.map_or(true, |x| score > x) { best=Some(score); vi.clear(); ji.clear(); }
                    if best == Some(score) { vi.insert(i); ji.insert(k); }
                }}
                if best.is_some() {
                    v = v.into_iter().enumerate().filter_map(|(i,x)| vi.contains(&i).then_some(x)).collect();
                    j = j.into_iter().enumerate().filter_map(|(i,x)| ji.contains(&i).then_some(x)).collect();
                } else { AnnotationIndex::retain_best(&mut v); AnnotationIndex::retain_best(&mut j); if v[0].score() >= j[0].score() { j.clear(); } else { v.clear(); } }
            } else { AnnotationIndex::retain_best(&mut v); AnnotationIndex::retain_best(&mut j); }
            let mut d = Vec::new();
            if chain.has_d() && !v.is_empty() && !j.is_empty() {
                let lo = v.iter().map(|x| x.query_end).max().unwrap();
                let hi = j.iter().map(|x| x.query_start).min().unwrap();
                if lo < hi { d = self.find(chain, SegmentKind::D, &query, &seeds, &[], lo, hi); AnnotationIndex::retain_best(&mut d); }
            }
            let lo = j.iter().map(|x| x.query_end).max().or_else(|| v.iter().map(|x| x.query_end).max()).unwrap_or(0);
            let mut c = self.find(chain, SegmentKind::C, &query, &seeds, &[], lo, query.size);
            AnnotationIndex::retain_best(&mut c);
            if v.is_empty() && j.is_empty() && c.is_empty() { continue; }
            let mut frames = BTreeSet::new();
            for a in &v { for b in &j { frames.insert(a.query_anchor.zip(b.query_anchor).map(|(x,y)| x%3 == y%3)); }}
            let anchors_in_frame = if frames.len()==1 { frames.into_iter().next().flatten() } else { None };
            out.push(ReceptorAnnotation { chain, v,d,j,c,anchors_in_frame });
        }
        out.sort_by_key(|x| std::cmp::Reverse([&x.v,&x.d,&x.j,&x.c].iter().filter_map(|v| v.first()).map(SegmentMatch::score).sum::<isize>()));
        Ok(out)
    }

    /// Third, reference-independent V recognition path. Requires a uniquely
    /// supported observed domain and J motif; D evidence is mandatory for VDJ loci.
    /// Does not alter the frozen ordinary annotation results.
    pub fn unknown_v(&self, sequence: &[u8], chain: Chain) -> Result<Option<UnknownV>> {
        let calls = self.annotate(sequence)?;
        let Some(call) = calls.into_iter().find(|c| c.chain == chain) else { return Ok(None); };
        if !call.v.is_empty() || call.j.is_empty() { return Ok(None); }
        let query = IntToDna::try_new(sequence).map_err(|e| anyhow!(e))?;
        let seeds = query.overlap_seeds();
        let triples = AnnotationIndex::domain_triples(&query);
        let mut candidates = Vec::new();
        for (c1,w,c2) in triples {
            for j in &call.j {
                let Some(ja) = j.query_anchor else { continue; };
                if c2+3 > j.query_start || ja <= c2 || ja-c2 > 180 || ja%3 != c2%3 { continue; }
                let aa = query.translate_frame(c2%3).to_bytes();
                let lo = c1/3; let hi = ja/3;
                if aa[lo..=hi].contains(&b'*') { continue; }
                let mut d = Vec::new();
                if chain.has_d() {
                    d = self.find(chain, SegmentKind::D, &query, &seeds, &[], c2+3, j.query_start);
                    AnnotationIndex::retain_best(&mut d);
                    if d.is_empty() { continue; }
                }
                candidates.push(UnknownV { chain, first_cys:c1, conserved_trp:w, terminal_cys:c2,
                    j_anchor:ja, d, j:vec![j.clone()], c:call.c.clone() });
            }
        }
        let Some(mut first) = candidates.pop() else { return Ok(None); };
        for other in candidates {
            if (first.first_cys,first.conserved_trp,first.terminal_cys,first.j_anchor) !=
                (other.first_cys,other.conserved_trp,other.terminal_cys,other.j_anchor) { return Ok(None); }
            if !first.j.contains(&other.j[0]) { first.j.extend(other.j); }
        }
        Ok(Some(first))
    }

    fn find(&self, chain: Chain, kind: SegmentKind, query: &IntToDna, seeds: &[(usize,u16)], qa: &[usize], lo: usize, hi: usize) -> Vec<SegmentMatch> {
        let mut out = Vec::new();
        if hi <= lo { return out; }
        let min = match kind { SegmentKind::V => 45, SegmentKind::J => 15, SegmentKind::D => 8, SegmentKind::C => 24 };
        // Clip the query before comparison: D and C must not consume V/J evidence.
        let text = query.to_string(query.size);
        let Ok(window) = IntToDna::try_new(&text.as_bytes()[lo..hi]) else { return out; };
        let window_seeds = if lo==0 && hi==query.size { seeds.to_vec() } else { window.overlap_seeds() };
        for r in self.references.iter().filter(|r| r.chain==chain && r.kind==kind) {
            let mut offsets = BTreeSet::new();
            for &a in qa.iter().filter(|&&a| a>=lo && a<hi) { for &b in &r.anchors { offsets.insert((a-lo) as isize-b as isize); }}
            // Nucleotide seeds and protein anchors independently nominate offsets.
            offsets.extend(window.overlap_offsets_with_seeds(&r.dna,min,&window_seeds,&r.seeds));
            for offset in offsets {
                let a=offset.max(0) as usize; let b=(-offset).max(0) as usize;
                let Some((n,_))=window.overlap_mismatches(&r.dna,offset,usize::MAX) else { continue; };
                // Trim recombined reference ends using a linear ungapped score.
                // No alignment matrix or indel search is required.
                let anchor=r.anchors.iter().copied().find(|&p| p>=b && p+3<=b+n && qa.contains(&(lo+a+p-b)));
                let base = |dna: &IntToDna, p: usize| (dna.u8_encoded[p/4] >> (2*(p%4))) & 3;
                let delta = |i: usize| if base(&window,a+i)==base(&r.dna,b+i) { 1isize } else { -2 };
                let mut left=0; let mut right=n;
                if matches!(kind, SegmentKind::J | SegmentKind::D) {
                    let limit=anchor.map_or(n, |p|p-b);
                    let (mut sum,mut worst)=(0,0);
                    for i in 0..limit { sum+=delta(i); if sum<worst { worst=sum; left=i+1; } }
                }
                if matches!(kind, SegmentKind::V | SegmentKind::D) {
                    let limit=anchor.map_or(left, |p|(p-b+3).max(left));
                    let (mut sum,mut worst)=(0,0);
                    for i in (limit..n).rev() { sum+=delta(i); if sum<worst { worst=sum; right=i; } }
                }
                if right.saturating_sub(left)<min { continue; }
                let m=(left..right).filter(|&i|delta(i)<0).count();
                if m*5>right-left { continue; }
                out.push(SegmentMatch { source:r.source, name:r.name.clone(),reference_id:r.id,kind,query_start:lo+a+left,query_end:lo+a+right,reference_start:b+left,reference_end:b+right,mismatches:m,query_anchor:anchor.map(|p|lo+a+p-b),reference_anchor:anchor });
            }
        }
        out
    }
}
impl AnnotationIndex {
    fn retain_best(hits: &mut Vec<SegmentMatch>) {
        if let Some(best)=hits.iter().map(SegmentMatch::score).max() { hits.retain(|x|x.score()==best); }
    }
}

impl VdjIndex {
    /// Prepare genomic or IMGT references independently. Keep the returned
    /// engine for a batch; IMGT sequences are read only during preparation.
    pub fn annotation_index(&self, source: AnnotationReference) -> Result<AnnotationIndex> {
        if source==AnnotationReference::Genomic { return Ok(AnnotationIndex::genomic(self)); }
        let mut out = if source == AnnotationReference::Combined { AnnotationIndex::genomic(self) } else { AnnotationIndex::default() };
        let Some(imgt) = self.imgt() else {
            if source == AnnotationReference::Combined { return Ok(out); }
            return Err(anyhow!("VDJ index has no attached IMGT reference"));
        };
        let mut reader=imgt.open_sequences()?;
        let genomic_count = out.references.len();
        for r in &imgt.regions {
            let Some(chain)=Chain::ALL.into_iter().find(|c|c.as_str()==r.locus()) else { continue; };
            let kind=match r.region.as_str() { "V-REGION"=>SegmentKind::V,"D-REGION"=>SegmentKind::D,"J-REGION"=>SegmentKind::J,"C-REGION"=>SegmentKind::C,_=>continue };
            out.add(r.id.into(),&r.allele,chain,kind,&reader.fragment(r.id,0,r.length)?,None);
        }
        for r in &mut out.references[genomic_count..] { r.source = AnnotationReference::Imgt; }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn unknown_v_requires_domain_and_junction() -> Result<()> {
        let mut idx = AnnotationIndex::default();
        let j = b"TGGGGCCAAGGGACCTTCACCGTCTCCTCAG";
        idx.add(2,"J",Chain::Igh,SegmentKind::J,j,None);
        idx.add(3,"D",Chain::Igh,SegmentKind::D,b"GATGACGAT",None);
        let mut q = b"TGT".to_vec();
        q.extend(b"GCT".repeat(17)); q.extend_from_slice(b"TGG");
        q.extend(b"GCT".repeat(62)); q.extend_from_slice(b"TGTGATGACGAT");
        q.extend_from_slice(j);
        let hit = idx.unknown_v(&q,Chain::Igh)?.expect("observed domain and DJ");
        assert_eq!(hit.first_cys,0); assert_eq!(hit.terminal_cys,243);
        let mut curator = reference_curator::ReferenceCurator::new();
        let id = hit.register(&q,&mut curator,reference_curator::Observation {
            source:"test".into(), sample:None, run:None, kind:String::new(), support:3,
        })?;
        assert_eq!(curator.candidate(&id).unwrap().sequence, q[..246]);
        q[54..57].copy_from_slice(b"GCT");
        assert!(idx.unknown_v(&q,Chain::Igh)?.is_none());
        Ok(())
    }
    #[test]
    fn independent_frames_and_reference_coordinates() -> Result<()> {
        let v=b"GCTGAGACCGTCAAGCTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGTGCTGT";
        let j=b"TGGGGCCAAGGGACCTTCACCGTCTCCTCAG";
        let mut idx=AnnotationIndex::default();
        idx.add(1,"V",Chain::Igh,SegmentKind::V,v,Some(0));
        idx.add(2,"J",Chain::Igh,SegmentKind::J,j,None);
        let mut query=v.to_vec(); query.extend_from_slice(b"A"); query.extend_from_slice(j);
        let calls=idx.annotate(&query)?;
        let call=&calls[0];
        assert_eq!(call.v[0].name,"V"); assert_eq!(call.j[0].name,"J");
        assert_eq!(call.anchors_in_frame,Some(false));
        assert_eq!(call.j[0].query_start,v.len()+1);
        Ok(())
    }
}
