//! Opt-in collector diagnostics; never participates in call selection.
use super::*;
use crate::index::AnnotationIndex;
use std::{cell::RefCell, fmt::Write as _};
thread_local! { static EVENTS: RefCell<Option<CollectorTrace>> = const { RefCell::new(None) }; }
pub(super) struct CollectorTrace { events: Vec<String> }
impl CollectorTrace {
pub(super) fn enabled(chain: Chain, id: Option<u64>, name: Option<&str>) -> bool {
    let Ok(locus) = std::env::var("SC_VDJ_TRACE_LOCUS") else { return false; };
    if locus != "ALL" && locus != chain.as_str() { return false; }
    std::env::var("SC_VDJ_TRACE_CELL").map_or(true, |s| name == Some(s.as_str()) || id.is_some_and(|id| id.to_string() == s))
}
pub(super) fn begin() { EVENTS.with(|e| *e.borrow_mut() = Some(Self { events: Vec::new() })); }
pub(super) fn event(f: impl FnOnce() -> String) {
    EVENTS.with(|e| { if let Some(v) = e.borrow_mut().as_mut() { v.events.push(f()); } });
}
pub(super) fn report(index: &VdjIndex, chain: Chain, id: Option<u64>, name: Option<&str>, rank: usize, total: usize,
    summary: &ReceptorSequenceEvidence, engine: &anyhow::Result<AnnotationIndex>, result: &std::result::Result<Recombination, &'static str>) {
    let events = EVENTS.with(|e| e.borrow_mut().take().map(|trace| trace.events).unwrap_or_default());
    let raw = summary.consensus(index);
    let mut out = String::new();
    let _ = writeln!(out, "\n>{} id={id:?} locus={} rank={rank}/{total} nt={} UMIs={} features={}", name.unwrap_or("?"), chain.as_str(), raw.len(), summary.supporting_umis.len(), summary.support_features);
    for chunk in raw.chunks(60) { let _ = writeln!(out, "{}", String::from_utf8_lossy(chunk)); }
    let _ = writeln!(out);
    for f in 0..3 { let _ = writeln!(out, "FRAME {f}: {}", String::from_utf8_lossy(&ProductivityAssessment::translate(raw.get(f..).unwrap_or_default()))); }
    let _ = writeln!(out, "Mapper anchors: {:?}", summary.germline_anchors);
    for (sid,n) in &summary.segment_support { if let Some(s)=index.segment(*sid) { let _=writeln!(out,"Mapper support {} {:?}: {n}",s.name,s.kind); } }
    for e in events { let _ = writeln!(out,"LEGACY {e}"); }
    match result {
        Err(reason) => { let _=writeln!(out,"LEGACY REJECTED: {reason}"); },
        Ok(r) => { let _=writeln!(out,"LEGACY ACCEPTED: {} productive={} in_frame={} stop={} junction={} C={:?}",r.productivity_status.as_str(),r.productive,r.in_frame,r.stop_codon,String::from_utf8_lossy(&r.airr_junction),r.constant.as_ref().and_then(|c|index.segment(c.segment)).map(|s|&s.name)); }
    }
    match engine.as_ref().map_err(|e|e.to_string()).and_then(|e|e.annotate(&raw).map_err(|e|e.to_string())) {
        Err(e) => { let _=writeln!(out,"ANNOTATION ERROR: {e}"); },
        Ok(calls) => {
            let _=writeln!(out,"ANNOTATION ranked loci: {:?}",calls.iter().map(|c|c.chain.as_str()).collect::<Vec<_>>());
            if let Some(c)=calls.iter().find(|c|c.chain==chain) {
                let _=writeln!(out,"ANNOTATION anchors_in_frame={:?}",c.anchors_in_frame);
                for (kind,hits) in [("V",&c.v),("D",&c.d),("J",&c.j),("C",&c.c)] {
                    if hits.is_empty() { let _=writeln!(out,"{kind}: NO RETAINED HIT"); }
                    for h in hits {
                        let span=h.query_end-h.query_start;
                        let _=writeln!(out,"{kind} {} source={:?} query={}..{} ref={}..{} mismatches={} identity={:.2}% query_anchor={:?} ref_anchor={:?} frame={:?}",h.name,h.source,h.query_start,h.query_end,h.reference_start,h.reference_end,h.mismatches,100.0*(span-h.mismatches) as f64/span as f64,h.query_anchor,h.reference_anchor,h.query_anchor.map(|p|p%3));
                        if let Some(p)=h.query_anchor { let _=writeln!(out,"anchor codon={}",String::from_utf8_lossy(raw.get(p..p+3).unwrap_or_default())); }
                        let _=writeln!(out,"observed {}",String::from_utf8_lossy(&raw[h.query_start..h.query_end]));
                    }
                }
            } else { let _=writeln!(out,"ANNOTATION: no retained hit for requested locus"); }
        }
    }
    let _=writeln!(out,"=== END COLLECTOR ===");
    eprint!("{out}");
}

}
