//! Opt-in trace of the real initial evidence pipeline for one cell.
use crate::cellrep::EvidenceId;
use std::{
    collections::HashSet,
    fs::File,
    io::{BufWriter, Write},
    path::Path,
    sync::{
        atomic::{AtomicBool, Ordering},
        Mutex,
    },
};

static ACTIVE: AtomicBool = AtomicBool::new(false);
static REPORT: Mutex<Option<Report>> = Mutex::new(None);
struct Report {
    cell: u64,
    ids: HashSet<EvidenceId>,
    writer: BufWriter<File>,
    error: Option<std::io::Error>,
}

pub fn start(cell: u64, path: &Path) -> std::io::Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    writeln!(writer, "event\tevidence_id\tdecision\tdetail")?;
    *REPORT.lock().unwrap() = Some(Report {
        cell,
        ids: HashSet::new(),
        writer,
        error: None,
    });
    ACTIVE.store(true, Ordering::Relaxed);
    Ok(())
}
pub fn finish() -> std::io::Result<()> {
    ACTIVE.store(false, Ordering::Relaxed);
    if let Some(mut r) = REPORT.lock().unwrap().take() {
        if let Some(e) = r.error.take() {
            return Err(e);
        }
        r.writer.flush()?;
    }
    Ok(())
}
fn line(r: &mut Report, id: Option<EvidenceId>, event: &str, decision: &str, detail: &str) {
    let key = id
        .map(|i| format!("{}:{}", i.flush, i.entry))
        .unwrap_or_default();
    if let Err(e) = writeln!(
        r.writer,
        "{event}\t{key}\t{decision}\t{}",
        detail.replace(['\t', '\n', '\r'], " ")
    ) {
        r.error = Some(e);
    }
}
pub(crate) fn record(
    cell: u64,
    id: Option<EvidenceId>,
    decision: &str,
    detail: impl FnOnce() -> String,
) {
    if !ACTIVE.load(Ordering::Relaxed) {
        return;
    }
    if let Some(r) = REPORT.lock().unwrap().as_mut() {
        if r.cell != cell {
            return;
        }
        if let Some(id) = id {
            r.ids.insert(id);
        }
        line(r, id, "bam", decision, &detail());
    }
}
pub(crate) fn event(id: EvidenceId, event: &str, decision: &str, detail: impl FnOnce() -> String) {
    if !ACTIVE.load(Ordering::Relaxed) {
        return;
    }
    if let Some(r) = REPORT.lock().unwrap().as_mut() {
        if r.ids.contains(&id) {
            line(r, Some(id), event, decision, &detail());
        }
    }
}
