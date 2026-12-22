//! Opt-in per-attempt diagnostics. Timers are inclusive, not additive.
use super::*;
use std::{cell::RefCell, collections::BTreeMap, io::{BufWriter, Write}, sync::{Mutex, OnceLock}, time::Instant};

type Metrics = BTreeMap<&'static str, (u64, u64)>;
thread_local! { static ACTIVE: RefCell<Option<Metrics>> = RefCell::new(None); }
static OUTPUT: OnceLock<Option<Mutex<BufWriter<std::fs::File>>>> = OnceLock::new();
const KEYS: &[&str] = &["consensus", "forward_vj", "reverse_vj", "forward_v", "reverse_v", "forward_j", "reverse_j", "other_segment", "bounded_d", "constant", "sequence_candidates", "reference_alignment", "local_alignment", "packed_hit", "packed_fallback", "forward_ok", "forward_failed", "reverse_ok", "reverse_failed", "sequence_candidate_count", "union_candidate_count", "seed_path_accepted", "nominated_fallback", "all_reference_fallback"];
impl Timer {
fn output() -> Option<&'static Mutex<BufWriter<std::fs::File>>> {
    OUTPUT.get_or_init(|| std::env::var_os("SC_VDJ_RECONSTRUCTION_PROFILE").map(|path| {
        let mut w = BufWriter::new(std::fs::File::create(path).expect("create reconstruction profile"));
        write!(w, "cell_id\tlocus\trank\tlength\tumis\tfeatures\tanchors\tv_nominated\td_nominated\tj_nominated\tc_nominated\tv_support\td_support\tj_support\tc_support\tresult\tproductivity\tstable_id\telapsed_ns").unwrap();
        for key in KEYS { write!(w, "\t{key}_count\t{key}_ns").unwrap(); }
        writeln!(w).unwrap();
        Mutex::new(w)
    })).as_ref()
}
pub(super) fn begin(cell: Option<u64>) -> Option<Instant> {
    if cell.is_none() || Self::output().is_none() { return None; }
    ACTIVE.with(|a| *a.borrow_mut() = Some(BTreeMap::new()));
    Some(Instant::now())
}
pub(super) fn add(key: &'static str, n: u64) {
    ACTIVE.with(|a| { if let Some(m) = a.borrow_mut().as_mut() { m.entry(key).or_default().0 += n; } });
}

pub(super) fn timer(key: &'static str) -> Timer {
    Timer(ACTIVE.with(|a| a.borrow().is_some()).then(Instant::now), key)
}
}
pub(super) struct Timer(Option<Instant>, &'static str);
impl Drop for Timer {
    fn drop(&mut self) {
        if let Some(t) = self.0 { ACTIVE.with(|a| { if let Some(m) = a.borrow_mut().as_mut() { let x = m.entry(self.1).or_default(); x.0 += 1; x.1 += t.elapsed().as_nanos() as u64; } }); }
    }
}
impl Timer {
pub(super) fn finish(start: Instant, cell: u64, rank: usize, s: &ReceptorSequenceEvidence, index: &VdjIndex, chain: Chain, result: &std::result::Result<Recombination, &'static str>) {
    let elapsed = start.elapsed().as_nanos();
    let metrics = ACTIVE.with(|a| a.borrow_mut().take().unwrap());
    let mut counts = [0u64; 4]; let mut support = [0u64; 4];
    for id in s.segment_ids() { if let Some(seg) = index.segment(id) { if seg.chain == chain { let k = seg.kind as usize; counts[k] += 1; support[k] += u64::from(s.segment_support(id)); } } }
    let (status, productivity, stable) = match result { Ok(r) => ("accepted", r.productivity_status.as_str(), r.stable_id.to_string()), Err(e) => (*e, "", String::new()) };
    let mut w = Self::output().unwrap().lock().unwrap();
    write!(w, "{cell}\t{}\t{rank}\t{}\t{}\t{}\t{}", chain.as_str(), s.len(), s.supporting_umis.len(), s.support_features, s.germline_anchors.len()).unwrap();
    for x in counts.into_iter().chain(support) { write!(w, "\t{x}").unwrap(); }
    write!(w, "\t{status}\t{productivity}\t{stable}\t{elapsed}").unwrap();
    for key in KEYS { let (n, ns) = metrics.get(key).copied().unwrap_or_default(); write!(w, "\t{n}\t{ns}").unwrap(); }
    writeln!(w).unwrap();
    // Static writer is not dropped at process exit.
    w.flush().unwrap();
}

}
