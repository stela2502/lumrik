use anyhow::{Context, Result, bail};
use clap::Parser;
use lumrik_status::{ServerContent, ServerSnapshot, StatusMetric, StatusSection, MemoryStatus, StatusServer};
use run_stats::RunStats;
use sc_primer::BdCellVersion;
use sc_vdj::output::ReportWriter;
use sc_vdj::{
    BamIngestProgress, CellEvidenceVdj, Chain, NelruneIdentityResolver, SegmentKind, VdjIndex,
    VdjIndexBuilder, VdjRunner,
};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write as IoWrite;
use std::net::{IpAddr, Ipv4Addr, SocketAddr};
use std::path::{Path, PathBuf};
use std::sync::{Arc, RwLock};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

#[derive(Debug, Parser)]
#[command(version = env!("CARGO_PKG_VERSION"))]
#[command(
    author,
    version,
    name = "vdj",
    about = "Reconstruct single-cell V(D)J receptors from a retained Nelrune BAM",
    after_help = "LIVE STATUS\n  By default nelrune vdj serves the Lumrik live dashboard on --health-port 8787.\n  Open the printed URL in a browser. On a cluster, use --health-hostname to control\n  the hostname shown in that URL, or forward the port over SSH.\n  Use --no-health-server to disable it."
)]
pub(super) struct Cli {
    #[arg(long)]
    bam: lumrik_clap::ReadableFile,
    #[arg(long)]
    index: Option<lumrik_clap::ReadableFile>,
    #[arg(long)]
    gtf: Option<lumrik_clap::ReadableFile>,
    #[arg(long)]
    genome: Option<lumrik_clap::ReadableFile>,
    #[arg(long)]
    out: lumrik_clap::OutputDir,
    #[arg(long, default_value_t = 12)]
    min_sequence_overlap: usize,
    /// CPU threads for BAM decoding and independent V(D)J chain reconstruction.
    #[arg(long, default_value_t = 8)]
    threads: usize,
    /// Nelrune output directory or its final exonic MEX directory.
    /// When supplied, only barcodes present in the exonic output are admitted
    /// into the expensive V(D)J evidence pipeline.
    #[arg(value_parser = lumrik_clap::ReadableDir::parse_path, long)]
    exonic: Option<PathBuf>,
    #[arg(long)]
    write_sequences: bool,
    /// Reconstruct only the reverse complement of the transcript-oriented collector.
    #[arg(long)]
    reverse_orientation: bool,
    /// Stop the initial evidence-collection BAM pass after approximately this many
    /// records, finishing the current physical query before reconstruction.
    /// Later confirmation/rescan passes still scan the full BAM.
    #[arg(long = "max-reads", alias = "max-bam-records")]
    max_bam_records: Option<usize>,
    /// Write initial read-admission and assembly trace for this numeric cell ID.
    #[arg(long)]
    report: Option<u64>,
    /// BD/Rhapsody whitelist version used to emit the official positional
    /// Rustody cell id in AIRR output (v1, v2.96, or v2.384).
    #[arg(long)]
    bd_cell_version: Option<String>,
    /// Port for the live Lumrik V(D)J dashboard.
    #[arg(long, default_value_t = 8787)]
    health_port: u16,
    /// Hostname shown in the live-server URL. Useful on clusters.
    #[arg(long)]
    health_hostname: Option<String>,
    /// Disable the live Lumrik status server.
    #[arg(long, default_value_t = false)]
    no_health_server: bool,
}

#[derive(Debug, Clone)]
struct VdjRunStatus {
    started_unix_ms: u128,
    finished_unix_ms: Option<u128>,
    stage: String,
    public_url: Option<String>,
    threads: usize,
    phase: usize,
    phase_started: Instant,
    phase_times: [Option<Duration>; 5],
    reference_segments: usize,

    bam_path: String,
    initial_bam_read_time: Duration,
    rescan_bam_read_time: Duration,
    bam_records: usize,
    allowed_cell_records: usize,
    receptor_overlap_records: usize,
    unmapped_candidates: usize,
    unmapped_igh_admitted: usize,
    unmapped_igh_rescued_cells: usize,
    unmapped_igh_v_mappings: usize,
    unmapped_igh_d_mappings: usize,
    unmapped_igh_j_mappings: usize,
    unmapped_igh_c_mappings: usize,
    preliminary_cells: Option<usize>,
    evidence_cells: usize,
    compact_summaries: usize,
    last_batch_seconds: f64,
    last_batch_records_per_second: f64,
    last_batch_new_models: usize,
    physical_fragments: usize,
    cells_with_v: usize,
    cells_with_d: usize,
    cells_with_j: usize,
    cells_with_c: usize,
    j_constant_linked_cells: usize,
    j_constant_linked_fragments: usize,
    igh_vj_cells: usize,
    igh_dj_no_v_cells: usize,
    igh_j_no_vd_cells: usize,
    igh_intronic_c_cells: usize,
    igh_intronic_c_records: usize,

    calls_cells: usize,
    recombinations: usize,
    productive: usize,
    mean_calls_per_cell: f64,
    calls_by_chain: [usize; 7],
    receptor_evidence_cells: [usize; 7],

    rescan_records: usize,
    rescan_wanted_records: usize,
    rescan_batches: usize,
    receptor_rediscovery_hits: usize,
    constant_hits: usize,
    linked_fragments: usize,
    junction_support_reads: usize,
    junction_spanning_reads: usize,
    junction_conflicting_reads: usize,
    junction_refined_calls: usize,
    junction_refined_bases: usize,
    rescued_constants: usize,
}

impl VdjRunStatus {
    fn new(threads: usize) -> Self {
        Self {
            started_unix_ms: VdjRunStatus::unix_ms(),
            finished_unix_ms: None,
            stage: "0/3 preparing V(D)J reference".to_string(),
            public_url: None,
            threads,
            phase: 0,
            phase_started: Instant::now(),
            phase_times: [None; 5],
            reference_segments: 0,
            bam_path: String::new(),
            initial_bam_read_time: Duration::ZERO,
            rescan_bam_read_time: Duration::ZERO,
            bam_records: 0,
            allowed_cell_records: 0,
            receptor_overlap_records: 0,
            unmapped_candidates: 0,
            unmapped_igh_admitted: 0,
            unmapped_igh_rescued_cells: 0,
            unmapped_igh_v_mappings: 0,
            unmapped_igh_d_mappings: 0,
            unmapped_igh_j_mappings: 0,
            unmapped_igh_c_mappings: 0,
            preliminary_cells: None,
            evidence_cells: 0,
            compact_summaries: 0,
            last_batch_seconds: 0.0,
            last_batch_records_per_second: 0.0,
            last_batch_new_models: 0,
            physical_fragments: 0,
            cells_with_v: 0,
            cells_with_d: 0,
            cells_with_j: 0,
            cells_with_c: 0,
            j_constant_linked_cells: 0,
            j_constant_linked_fragments: 0,
            igh_vj_cells: 0,
            igh_dj_no_v_cells: 0,
            igh_j_no_vd_cells: 0,
            igh_intronic_c_cells: 0,
            igh_intronic_c_records: 0,
            calls_cells: 0,
            recombinations: 0,
            productive: 0,
            mean_calls_per_cell: 0.0,
            calls_by_chain: [0; 7],
            receptor_evidence_cells: [0; 7],
            rescan_records: 0,
            rescan_wanted_records: 0,
            rescan_batches: 0,
            receptor_rediscovery_hits: 0,
            constant_hits: 0,
            linked_fragments: 0,
            junction_support_reads: 0,
            junction_spanning_reads: 0,
            junction_conflicting_reads: 0,
            junction_refined_calls: 0,
            junction_refined_bases: 0,
            rescued_constants: 0,
        }
    }
}

impl VdjRunStatus {
    fn phase_time(&self, phase: usize) -> String {
        if let Some(elapsed) = self.phase_times.get(phase).and_then(|x| *x) {
            return VdjRunStatus::format_duration(elapsed);
        }
        if self.phase == phase {
            return VdjRunStatus::format_duration(self.phase_started.elapsed());
        }
        "pending".to_string()
    }

    fn run_elapsed(&self) -> Duration {
        let end_ms = self.finished_unix_ms.unwrap_or_else(VdjRunStatus::unix_ms);
        Duration::from_millis(end_ms.saturating_sub(self.started_unix_ms) as u64)
    }

    fn initial_bam_records_per_second(&self) -> f64 {
        let seconds = self.initial_bam_read_time.as_secs_f64();
        if seconds > 0.0 {
            self.bam_records as f64 / seconds
        } else {
            0.0
        }
    }

    fn rescan_bam_records_per_second(&self) -> f64 {
        let seconds = self.rescan_bam_read_time.as_secs_f64();
        if seconds > 0.0 {
            self.rescan_records as f64 / seconds
        } else {
            0.0
        }
    }
}

impl ServerContent for VdjRunStatus {
    fn server_snapshot(&self) -> ServerSnapshot {
        let memory = MemoryStatus::read();
        let productive_pct = if self.recombinations == 0 {
            0.0
        } else {
            100.0 * self.productive as f64 / self.recombinations as f64
        };
        let rescan_complete = self.bam_records > 0 && self.rescan_records == self.bam_records;

        ServerSnapshot {
            title: "Lumrik V(D)J".to_string(),
            subtitle:
                "Evidence, receptor reconstruction, and splice-supported constant confirmation"
                    .to_string(),
            started_unix_ms: self.started_unix_ms,
            finished_unix_ms: self.finished_unix_ms,
            stage: self.stage.clone(),
            public_url: self.public_url.clone(),
            sections: vec![
                StatusSection::new(
                    "Input",
                    vec![
                        StatusMetric::new("Stage time", self.phase_time(1)),
                        StatusMetric::new("BAM records", self.bam_records.to_string()),
                        StatusMetric::new(
                            "Allowed-cell records",
                            VdjRunStatus::format_count_pct(self.allowed_cell_records, self.bam_records),
                        ),
                        StatusMetric::new(
                            "Receptor-overlap records",
                            self.receptor_overlap_records.to_string(),
                        ),
                        StatusMetric::new(
                            "Preliminary cells",
                            self.preliminary_cells
                                .map(|n| n.to_string())
                                .unwrap_or_else(|| "not supplied".to_string()),
                        ),
                    ],
                ),
                StatusSection::new(
                    "Receptor evidence",
                    vec![
                        StatusMetric::new("BAM entries", self.bam_records.to_string()),
                        StatusMetric::new(
                            "BAM entries / second",
                            format!("{:.0}", self.initial_bam_records_per_second()),
                        ),
                        StatusMetric::new("Models", self.compact_summaries.to_string()),
                        StatusMetric::new(
                            "New models / last batch",
                            self.last_batch_new_models.to_string(),
                        ),
                        StatusMetric::new(
                            "Last batch time",
                            format!("{:.3} s", self.last_batch_seconds),
                        ),
                        StatusMetric::new(
                            "Last batch BAM records / second",
                            format!("{:.0}", self.last_batch_records_per_second),
                        ),
                        StatusMetric::new(
                            "IGH / IGK / IGL evidence cells",
                            format!(
                                "{} / {} / {}",
                                self.receptor_evidence_cells[0],
                                self.receptor_evidence_cells[1],
                                self.receptor_evidence_cells[2],
                            ),
                        ),
                        StatusMetric::new(
                            "TRA / TRB / TRG / TRD evidence cells",
                            format!(
                                "{} / {} / {} / {}",
                                self.receptor_evidence_cells[3],
                                self.receptor_evidence_cells[4],
                                self.receptor_evidence_cells[5],
                                self.receptor_evidence_cells[6],
                            ),
                        ),
                        StatusMetric::new("Cells with evidence", self.evidence_cells.to_string()),
                        StatusMetric::new(
                            "V / J evidence cells",
                            format!("{} / {}", self.cells_with_v, self.cells_with_j),
                        ),
                        StatusMetric::new(
                            "D evidence cells",
                            VdjRunStatus::format_count_pct(self.cells_with_d, self.evidence_cells),
                        ),
                        StatusMetric::new(
                            "Retained exonic C cells",
                            VdjRunStatus::format_count_pct(self.cells_with_c, self.evidence_cells),
                        ),
                        StatusMetric::new(
                            "J→C linked cells",
                            VdjRunStatus::format_count_pct(self.j_constant_linked_cells, self.evidence_cells),
                        ),
                        StatusMetric::new(
                            "J→C splice-linked fragments",
                            self.j_constant_linked_fragments.to_string(),
                        ),
                        StatusMetric::new(
                            "Compact summaries / fragments",
                            format!("{} / {}", self.compact_summaries, self.physical_fragments),
                        ),
                    ],
                ),
                StatusSection::new(
                    "Unmapped model refinement",
                    vec![
                        StatusMetric::new("Candidates", self.unmapped_candidates.to_string()),
                        StatusMetric::new(
                            "Model-matched records",
                            VdjRunStatus::format_count_pct(self.unmapped_igh_admitted, self.unmapped_candidates),
                        ),
                        StatusMetric::new(
                            "Refined cells",
                            self.unmapped_igh_rescued_cells.to_string(),
                        ),
                        StatusMetric::new(
                            "V / D / J / C mappings",
                            format!(
                                "{} / {} / {} / {}",
                                self.unmapped_igh_v_mappings,
                                self.unmapped_igh_d_mappings,
                                self.unmapped_igh_j_mappings,
                                self.unmapped_igh_c_mappings,
                            ),
                        ),
                    ],
                ),
                StatusSection::new(
                    "IGH transcription / rearrangement state",
                    vec![
                        StatusMetric::new("V + J evidence cells", self.igh_vj_cells.to_string()),
                        StatusMetric::new("D + J / no V cells", self.igh_dj_no_v_cells.to_string()),
                        StatusMetric::new("J / no V,D cells", self.igh_j_no_vd_cells.to_string()),
                        StatusMetric::new(
                            "Intronic C cells / records",
                            format!(
                                "{} / {}",
                                self.igh_intronic_c_cells, self.igh_intronic_c_records
                            ),
                        ),
                    ],
                ),
                StatusSection::new(
                    "Reconstruction",
                    vec![
                        StatusMetric::new("Stage time", self.phase_time(2)),
                        StatusMetric::new(
                            "IGH / IGK / IGL evidence cells",
                            format!(
                                "{} / {} / {}",
                                self.receptor_evidence_cells[0],
                                self.receptor_evidence_cells[1],
                                self.receptor_evidence_cells[2],
                            ),
                        ),
                        StatusMetric::new(
                            "TRA / TRB / TRG / TRD evidence cells",
                            format!(
                                "{} / {} / {} / {}",
                                self.receptor_evidence_cells[3],
                                self.receptor_evidence_cells[4],
                                self.receptor_evidence_cells[5],
                                self.receptor_evidence_cells[6],
                            ),
                        ),
                        StatusMetric::new(
                            "Called cells / recombinations",
                            format!("{} / {}", self.calls_cells, self.recombinations),
                        ),
                        StatusMetric::new(
                            "Productive",
                            format!("{} ({productive_pct:.1}%)", self.productive),
                        ),
                        StatusMetric::new(
                            "IGH / IGK / IGL",
                            format!(
                                "{} / {} / {}",
                                self.calls_by_chain[0],
                                self.calls_by_chain[1],
                                self.calls_by_chain[2]
                            ),
                        ),
                        StatusMetric::new(
                            "TRA / TRB / TRG / TRD",
                            format!(
                                "{} / {} / {} / {}",
                                self.calls_by_chain[3],
                                self.calls_by_chain[4],
                                self.calls_by_chain[5],
                                self.calls_by_chain[6]
                            ),
                        ),
                    ],
                ),
                StatusSection::new(
                    "Confirmation rescan",
                    vec![
                        StatusMetric::new("Stage time", self.phase_time(3)),
                        StatusMetric::new(
                            "BAM scan progress",
                            VdjRunStatus::format_count_pct(self.rescan_records, self.bam_records),
                        ),
                        StatusMetric::new(
                            "BAM entries / second",
                            format!("{:.0}", self.rescan_bam_records_per_second()),
                        ),
                        StatusMetric::new(
                            "Full BAM pass",
                            if rescan_complete {
                                "complete"
                            } else {
                                "in progress"
                            },
                        ),
                        StatusMetric::new(
                            "Wanted-cell records",
                            self.rescan_wanted_records.to_string(),
                        ),
                        StatusMetric::new("Evidence batches", self.rescan_batches.to_string()),
                        StatusMetric::new(
                            "CDR3/receptor hits",
                            self.receptor_rediscovery_hits.to_string(),
                        ),
                        StatusMetric::new(
                            "Junction-support reads",
                            self.junction_support_reads.to_string(),
                        ),
                        StatusMetric::new(
                            "Full-junction spanning reads",
                            self.junction_spanning_reads.to_string(),
                        ),
                        StatusMetric::new(
                            "Junction-conflicting reads",
                            self.junction_conflicting_reads.to_string(),
                        ),
                        StatusMetric::new(
                            "Refined calls / bases",
                            format!(
                                "{} / {}",
                                self.junction_refined_calls, self.junction_refined_bases
                            ),
                        ),
                        StatusMetric::new("Constant-region hits", self.constant_hits.to_string()),
                        StatusMetric::new("Linked fragments", self.linked_fragments.to_string()),
                        StatusMetric::new(
                            "Constant calls rescued",
                            self.rescued_constants.to_string(),
                        ),
                    ],
                ),
                StatusSection::new(
                    "Performance",
                    vec![
                        StatusMetric::new("Total elapsed", VdjRunStatus::format_duration(self.run_elapsed())),
                        StatusMetric::new("Reference preparation", self.phase_time(0)),
                        StatusMetric::new("Output writing", self.phase_time(4)),
                        StatusMetric::new("Worker threads", self.threads.to_string()),
                        StatusMetric::new(
                            "Reference segments",
                            self.reference_segments.to_string(),
                        ),
                        StatusMetric::new(
                            "Process RSS / peak",
                            format!(
                                "{:.0} / {:.0} MiB",
                                memory.process_rss_mib, memory.process_peak_rss_mib
                            ),
                        ),
                        StatusMetric::new(
                            "System memory available",
                            format!("{:.0} MiB", memory.system_available_mib),
                        ),
                    ],
                ),
                StatusSection::new(
                    "Source",
                    vec![StatusMetric::new("BAM", self.bam_path.clone())],
                ),
            ],
        }
    }
}

impl VdjRunStatus {
    fn unix_ms() -> u128 {
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_millis()
    }

    fn update_status<F>(status: &Arc<RwLock<VdjRunStatus>>, update: F)
    where
        F: FnOnce(&mut VdjRunStatus),
    {
        if let Ok(mut state) = status.write() {
            update(&mut state);
        }
    }

    fn advance_stage(status: &Arc<RwLock<VdjRunStatus>>, next_phase: usize, stage: impl Into<String>) {
        let stage = stage.into();
        VdjRunStatus::update_status(status, |state| {
            if state.phase < state.phase_times.len() && state.phase_times[state.phase].is_none() {
                state.phase_times[state.phase] = Some(state.phase_started.elapsed());
            }
            state.phase = next_phase;
            state.phase_started = Instant::now();
            state.stage = stage;
        });
    }

    fn finish_status(status: &Arc<RwLock<VdjRunStatus>>, stage: impl Into<String>) {
        let stage = stage.into();
        VdjRunStatus::update_status(status, |state| {
            if state.phase < state.phase_times.len() && state.phase_times[state.phase].is_none() {
                state.phase_times[state.phase] = Some(state.phase_started.elapsed());
            }
            state.stage = stage;
            state.finished_unix_ms = Some(VdjRunStatus::unix_ms());
        });
    }

    fn format_duration(duration: Duration) -> String {
        let total = duration.as_secs();
        let days = total / 86_400;
        let hours = (total % 86_400) / 3_600;
        let minutes = (total % 3_600) / 60;
        let seconds = total % 60;
        if days > 0 {
            format!("{days}d {hours:02}h {minutes:02}m {seconds:02}s")
        } else if hours > 0 {
            format!("{hours}h {minutes:02}m {seconds:02}s")
        } else if minutes > 0 {
            format!("{minutes}m {seconds:02}s")
        } else {
            format!("{seconds}s")
        }
    }

    fn format_count_pct(count: usize, denominator: usize) -> String {
        let pct = if denominator == 0 {
            0.0
        } else {
            100.0 * count as f64 / denominator as f64
        };
        format!("{count} ({pct:.1}%)")
    }

    fn preliminary_cell_ids(exonic: Option<&Path>) -> Result<Option<HashSet<u64>>> {
        let Some(path) = exonic else {
            return Ok(None);
        };
        let cells = scdata::MexFeatureIndex::read_mtx_cell_ids(path)
            .with_context(|| format!("reading preliminary Nelrune cells from {}", path.display()))?;
        eprintln!(
            "[nelrune vdj] preliminary allowed-cell set: {} barcode(s) from {}",
            cells.len(),
            path.display()
        );
        Ok(Some(cells))
    }

    fn sync_ingest_progress_status(
        status: &Arc<RwLock<VdjRunStatus>>,
        progress: BamIngestProgress,
        evidence: &CellEvidenceVdj,
    ) {
        VdjRunStatus::update_status(status, |state| {
            state.bam_records = progress.bam_records;
            state.initial_bam_read_time = progress.bam_read_time;
            state.allowed_cell_records = progress.allowed_cell_records;
            state.receptor_overlap_records = progress.receptor_overlap_records;
            state.unmapped_candidates = progress.unmapped_candidates;
            state.unmapped_igh_admitted = progress.unmapped_igh_admitted;
            state.unmapped_igh_rescued_cells = progress.unmapped_igh_rescued_cells;
            state.unmapped_igh_v_mappings = progress.unmapped_igh_v_mappings;
            state.unmapped_igh_d_mappings = progress.unmapped_igh_d_mappings;
            state.unmapped_igh_j_mappings = progress.unmapped_igh_j_mappings;
            state.unmapped_igh_c_mappings = progress.unmapped_igh_c_mappings;
            state.evidence_cells = evidence.cell_count();
            state.compact_summaries = evidence.live_model_count();
        });
    }

    fn sync_evidence_status(
        status: &Arc<RwLock<VdjRunStatus>>,
        evidence: &CellEvidenceVdj,
        index: &VdjIndex,
    ) {
        let mut cells = 0usize;
        let mut summaries = 0usize;
        let mut fragments = 0usize;
        let mut cells_by_kind = [0usize; 4];
        let mut receptor_evidence_cells = [0usize; 7];
        let mut j_constant_linked_cells = 0usize;
        let mut j_constant_linked_fragments = 0usize;
        let mut igh_vj_cells = 0usize;
        let mut igh_dj_no_v_cells = 0usize;
        let mut igh_j_no_vd_cells = 0usize;
        let mut igh_intronic_c_cells = 0usize;
        let mut igh_intronic_c_records = 0usize;

        for (_cell_id, cell) in evidence.cells() {
            cells = cells.saturating_add(1);
            summaries = summaries.saturating_add(cell.summary_count());
            fragments = fragments.saturating_add(cell.physical_fragments());
            let linked = cell.j_constant_linked_fragments(index);
            j_constant_linked_fragments = j_constant_linked_fragments.saturating_add(linked);
            if linked > 0 {
                j_constant_linked_cells = j_constant_linked_cells.saturating_add(1);
            }

            let igh_v = cell.segment_mappings(Chain::Igh, SegmentKind::V) > 0;
            let igh_d = cell.segment_mappings(Chain::Igh, SegmentKind::D) > 0;
            let igh_j = cell.segment_mappings(Chain::Igh, SegmentKind::J) > 0;
            if igh_v && igh_j {
                igh_vj_cells = igh_vj_cells.saturating_add(1);
            } else if !igh_v && igh_d && igh_j {
                igh_dj_no_v_cells = igh_dj_no_v_cells.saturating_add(1);
            } else if !igh_v && !igh_d && igh_j {
                igh_j_no_vd_cells = igh_j_no_vd_cells.saturating_add(1);
            }
            let intronic = cell.intronic_constant_records(Chain::Igh);
            if intronic > 0 {
                igh_intronic_c_cells = igh_intronic_c_cells.saturating_add(1);
                igh_intronic_c_records = igh_intronic_c_records.saturating_add(intronic);
            }

            for chain in Chain::ALL {
                if [SegmentKind::V, SegmentKind::D, SegmentKind::J]
                    .into_iter()
                    .any(|kind| cell.segment_mappings(chain, kind) > 0)
                {
                    let slot = VdjRunStatus::chain_slot(chain);
                    receptor_evidence_cells[slot] = receptor_evidence_cells[slot].saturating_add(1);
                }
            }

            for (slot, kind) in [
                SegmentKind::V,
                SegmentKind::D,
                SegmentKind::J,
                SegmentKind::C,
            ]
            .into_iter()
            .enumerate()
            {
                if Chain::ALL
                    .into_iter()
                    .any(|chain| cell.segment_mappings(chain, kind) > 0)
                {
                    cells_by_kind[slot] = cells_by_kind[slot].saturating_add(1);
                }
            }
        }

        VdjRunStatus::update_status(status, |state| {
            state.evidence_cells = cells;
            state.compact_summaries = summaries;
            state.physical_fragments = fragments;
            state.receptor_evidence_cells = receptor_evidence_cells;
            state.cells_with_v = cells_by_kind[0];
            state.cells_with_d = cells_by_kind[1];
            state.cells_with_j = cells_by_kind[2];
            state.cells_with_c = cells_by_kind[3];
            state.j_constant_linked_cells = j_constant_linked_cells;
            state.j_constant_linked_fragments = j_constant_linked_fragments;
            state.igh_vj_cells = igh_vj_cells;
            state.igh_dj_no_v_cells = igh_dj_no_v_cells;
            state.igh_j_no_vd_cells = igh_j_no_vd_cells;
            state.igh_intronic_c_cells = igh_intronic_c_cells;
            state.igh_intronic_c_records = igh_intronic_c_records;
        });
    }

    fn chain_slot(chain: Chain) -> usize {
        match chain {
            Chain::Igh => 0,
            Chain::Igk => 1,
            Chain::Igl => 2,
            Chain::Tra => 3,
            Chain::Trb => 4,
            Chain::Trg => 5,
            Chain::Trd => 6,
        }
    }

    fn yaml_quote(value: &str) -> String {
        let mut out = String::with_capacity(value.len() + 2);
        out.push('"');
        for ch in value.chars() {
            match ch {
                '\\' => out.push_str("\\\\"),
                '"' => out.push_str("\\\""),
                '\n' => out.push_str("\\n"),
                '\r' => out.push_str("\\r"),
                '\t' => out.push_str("\\t"),
                _ => out.push(ch),
            }
        }
        out.push('"');
        out
    }

    fn duration_ms(value: Option<Duration>) -> u128 {
        value.map(|d| d.as_millis()).unwrap_or(0)
    }

    fn write_run_summary_yaml(path: &Path, state: &VdjRunStatus) -> Result<()> {
        let memory = MemoryStatus::read();
        let mut w = File::create(path).with_context(|| format!("creating {}", path.display()))?;
        writeln!(w, "schema: lumrik-vdj-run-summary-v1")?;
        writeln!(w, "run:")?;
        writeln!(w, "  stage: {}", VdjRunStatus::yaml_quote(&state.stage))?;
        writeln!(w, "  started_unix_ms: {}", state.started_unix_ms)?;
        match state.finished_unix_ms {
            Some(value) => writeln!(w, "  finished_unix_ms: {value}")?,
            None => writeln!(w, "  finished_unix_ms: null")?,
        }
        writeln!(w, "  elapsed_ms: {}", state.run_elapsed().as_millis())?;
        writeln!(w, "  threads: {}", state.threads)?;
        writeln!(w, "  reference_segments: {}", state.reference_segments)?;

        writeln!(w, "input:")?;
        writeln!(w, "  bam_records: {}", state.bam_records)?;
        writeln!(w, "  allowed_cell_records: {}", state.allowed_cell_records)?;
        writeln!(
            w,
            "  receptor_overlap_records: {}",
            state.receptor_overlap_records
        )?;
        match state.preliminary_cells {
            Some(value) => writeln!(w, "  preliminary_cells: {value}")?,
            None => writeln!(w, "  preliminary_cells: null")?,
        }

        writeln!(w, "unmapped_igh_rescue:")?;
        writeln!(w, "  candidates: {}", state.unmapped_candidates)?;
        writeln!(w, "  admitted_records: {}", state.unmapped_igh_admitted)?;
        writeln!(w, "  rescued_cells: {}", state.unmapped_igh_rescued_cells)?;
        writeln!(w, "  v_mappings: {}", state.unmapped_igh_v_mappings)?;
        writeln!(w, "  d_mappings: {}", state.unmapped_igh_d_mappings)?;
        writeln!(w, "  j_mappings: {}", state.unmapped_igh_j_mappings)?;
        writeln!(w, "  c_mappings: {}", state.unmapped_igh_c_mappings)?;

        writeln!(w, "evidence:")?;
        writeln!(w, "  cells: {}", state.evidence_cells)?;
        writeln!(w, "  compact_summaries: {}", state.compact_summaries)?;
        writeln!(w, "  physical_fragments: {}", state.physical_fragments)?;
        writeln!(w, "  cells_with_v: {}", state.cells_with_v)?;
        writeln!(w, "  cells_with_d: {}", state.cells_with_d)?;
        writeln!(w, "  cells_with_j: {}", state.cells_with_j)?;
        writeln!(w, "  cells_with_retained_exonic_c: {}", state.cells_with_c)?;
        writeln!(
            w,
            "  j_constant_linked_cells: {}",
            state.j_constant_linked_cells
        )?;
        writeln!(
            w,
            "  j_constant_linked_fragments: {}",
            state.j_constant_linked_fragments
        )?;

        writeln!(w, "igh_state:")?;
        writeln!(w, "  v_j_cells: {}", state.igh_vj_cells)?;
        writeln!(w, "  d_j_no_v_cells: {}", state.igh_dj_no_v_cells)?;
        writeln!(w, "  j_no_v_d_cells: {}", state.igh_j_no_vd_cells)?;
        writeln!(w, "  intronic_c_cells: {}", state.igh_intronic_c_cells)?;
        writeln!(w, "  intronic_c_records: {}", state.igh_intronic_c_records)?;

        writeln!(w, "receptor_evidence_cells:")?;
        for (slot, chain) in Chain::ALL.into_iter().enumerate() {
            writeln!(
                w,
                "  {}: {}",
                chain.to_string(),
                state.receptor_evidence_cells[slot]
            )?;
        }

        writeln!(w, "calls:")?;
        writeln!(w, "  called_cells: {}", state.calls_cells)?;
        writeln!(w, "  recombinations: {}", state.recombinations)?;
        writeln!(w, "  productive: {}", state.productive)?;
        writeln!(
            w,
            "  mean_per_called_cell: {:.6}",
            state.mean_calls_per_cell
        )?;
        for (slot, chain) in Chain::ALL.into_iter().enumerate() {
            writeln!(w, "  {}: {}", chain.to_string(), state.calls_by_chain[slot])?;
        }

        writeln!(w, "confirmation_rescan:")?;
        writeln!(w, "  bam_records_scanned: {}", state.rescan_records)?;
        writeln!(w, "  wanted_cell_records: {}", state.rescan_wanted_records)?;
        writeln!(w, "  evidence_batches: {}", state.rescan_batches)?;
        writeln!(
            w,
            "  receptor_rediscovery_hits: {}",
            state.receptor_rediscovery_hits
        )?;
        writeln!(w, "  constant_region_hits: {}", state.constant_hits)?;
        writeln!(w, "  linked_fragments: {}", state.linked_fragments)?;
        writeln!(
            w,
            "  junction_support_reads: {}",
            state.junction_support_reads
        )?;
        writeln!(
            w,
            "  junction_spanning_reads: {}",
            state.junction_spanning_reads
        )?;
        writeln!(
            w,
            "  junction_conflicting_reads: {}",
            state.junction_conflicting_reads
        )?;
        writeln!(
            w,
            "  junction_refined_calls: {}",
            state.junction_refined_calls
        )?;
        writeln!(
            w,
            "  junction_refined_bases: {}",
            state.junction_refined_bases
        )?;
        writeln!(w, "  constant_calls_rescued: {}", state.rescued_constants)?;
        writeln!(
            w,
            "  complete_bam_pass: {}",
            state.bam_records > 0 && state.rescan_records == state.bam_records
        )?;

        writeln!(w, "timings_ms:")?;
        writeln!(
            w,
            "  reference_preparation: {}",
            VdjRunStatus::duration_ms(state.phase_times[0])
        )?;
        writeln!(
            w,
            "  evidence_collection: {}",
            VdjRunStatus::duration_ms(state.phase_times[1])
        )?;
        writeln!(w, "  reconstruction: {}", VdjRunStatus::duration_ms(state.phase_times[2]))?;
        writeln!(
            w,
            "  confirmation_rescan: {}",
            VdjRunStatus::duration_ms(state.phase_times[3])
        )?;
        writeln!(w, "  output_writing: {}", VdjRunStatus::duration_ms(state.phase_times[4]))?;
        writeln!(w, "memory_mib:")?;
        writeln!(w, "  process_rss: {:.3}", memory.process_rss_mib)?;
        writeln!(w, "  process_peak_rss: {:.3}", memory.process_peak_rss_mib)?;
        writeln!(w, "  system_available: {:.3}", memory.system_available_mib)?;
        w.flush()?;
        Ok(())
    }

    fn write_static_report(path: &Path, state: &VdjRunStatus) -> Result<()> {
        let html = state.server_snapshot().snapshot_html();
        let mut w = File::create(path).with_context(|| format!("creating {}", path.display()))?;
        w.write_all(html.as_bytes())?;
        w.flush()?;
        Ok(())
    }

    /// Report final output objects, not intermediate candidate counts.
    fn final_receptor_summary(
        calls: &[(u64, Vec<sc_vdj::recombination::Recombination>)],
        stats: &RunStats,
        elapsed: Duration,
    ) -> String {
        use std::fmt::Write as _;
        let mut out = String::new();
        let mut rows = [[0usize; 6]; 7]; // cells, calls, productive, unproductive, unknown, missing C
        let mut status_counts = std::collections::BTreeMap::<(usize, &str), usize>::new();
        let mut unique_cells = 0;
        let mut productive_cells = 0;
        let mut pairs = [0usize; 3];
        for (_, receptors) in calls {
            unique_cells += usize::from(!receptors.is_empty());
            let mut present = [false; 7];
            let mut productive = [false; 7];
            for r in receptors {
                let i = VdjRunStatus::chain_slot(r.chain);
                present[i] = true;
                rows[i][1] += 1;
                *status_counts.entry((i, r.productivity_status.as_str())).or_default() += 1;
                if r.productive {
                    rows[i][2] += 1;
                    productive[i] = true;
                } else if r.productivity_status.is_unknown() {
                    rows[i][4] += 1;
                } else {
                    rows[i][3] += 1;
                }
                rows[i][5] += usize::from(r.constant.is_none());
            }
            for i in 0..7 {
                rows[i][0] += usize::from(present[i]);
            }
            productive_cells += usize::from(productive.iter().any(|&p| p));
            pairs[0] += usize::from(productive[0] && productive[1]);
            pairs[1] += usize::from(productive[0] && productive[2]);
            pairs[2] += usize::from(productive[3] && productive[4]);
        }
        let count = |chain: Chain, key: &str| {
            stats.get_issue_count(&format!(
                "vdj.reconstruction.{}.{key}",
                chain.as_str().to_ascii_lowercase()
            ))
        };
        let metric = |key: &str| stats.get_issue_count(key);
        let _ = writeln!(out, "\n== Evidence collection ==");
        for (label, key) in [
            ("BAM records", "vdj.input.records"),
            ("Primary reads", "vdj.input.primary"),
            ("Accepted evidence records", "vdj.receptor_overlap_records"),
            ("Evidence cells", "vdj.cells_with_evidence"),
            ("Initial collectors", "vdj.selection.collectors"),
            ("Selected collectors", "vdj.selection.selected"),
            ("Packed search merges", "vdj.model_route.packed_search_merges"),
            ("Homopolymer attempts", "vdj.model_route.final_homopolymer_attempts"),
            ("Homopolymer merges", "vdj.model_route.final_homopolymer_merges"),
            ("Constant calls rescued", "vdj.receptor_rediscovery_constant_calls"),
            ("Insertion correction examined", "vdj.insertion_correction.examined"),
            ("Insertion correction corrected", "vdj.insertion_correction.corrected"),
            ("Insertion bases removed", "vdj.insertion_correction.bases"),
        ] {
            let _ = writeln!(out, "{label:<34} {:>12}", metric(key));
        }
        let _ = writeln!(out, "\n== Unmapped recruitment ==");
        for key in ["matched", "contained", "extended", "rejected", "ambiguous", "cells"] {
            let _ = writeln!(out, "{key:<34} {:>12}", metric(&format!("vdj.unmapped.{key}")));
        }
        let _ = writeln!(out, "{:<34} {:>12}", "Candidates", metric("vdj.unmapped_candidates"));
        let _ = writeln!(out, "\n== Reconstruction strategy (before final selection) ==");
        let _ = writeln!(out, "Locus    Cells tried   Attempted   Reconstructed   Skipped   VJ rejected");
        for chain in Chain::ALL {
            let _ = writeln!(out, "{:<5} {:>12} {:>11} {:>15} {:>9} {:>13}",
                chain.as_str(), count(chain, "cells_attempted"),
                count(chain, "summaries_attempted"), count(chain, "summaries_reconstructed"),
                count(chain, "summaries_skipped_after_productive"),
                count(chain, "reject_vj_overlap") + count(chain, "reject_unsupported_vj_connection"));
        }
        let _ = writeln!(out, "\n== Productive candidate ranks (before final selection) ==");
        let _ = writeln!(out, "Locus       1       2       3       4       5      6+   Early stops");
        for chain in Chain::ALL {
            let _ = writeln!(out, "{:<5} {:>7} {:>7} {:>7} {:>7} {:>7} {:>7} {:>13}",
                chain.as_str(), count(chain, "productive_rank_1"), count(chain, "productive_rank_2"),
                count(chain, "productive_rank_3"), count(chain, "productive_rank_4"),
                count(chain, "productive_rank_5"), count(chain, "productive_rank_6_plus"),
                count(chain, "productive_early_stop"));
        }
        let _ = writeln!(
            out,
            "\n== Processing performance ==\nStage                              Wall seconds"
        );
        for (label, key) in [
            ("Index loading/building", "vdj.index_load_or_build"),
            ("Evidence collection", "vdj.initial_evidence_collection"),
            ("  Model construction (included)", "vdj.batch.model_build"),
            ("  Model merging (included)", "vdj.batch.model_merge"),
            ("Recombination calling", "vdj.recombination_calling"),
            ("Receptor rediscovery", "vdj.receptor_rediscovery"),
            ("Output writing", "vdj.output_write"),
        ] {
            let _ = writeln!(
                out,
                "{label:<34} {:>12.3}",
                stats.timer_duration(key).as_secs_f64()
            );
        }
        let _ = writeln!(
            out,
            "{:<34} {:>12.3}",
            "Overall (through output)",
            elapsed.as_secs_f64()
        );
        let _ = writeln!(
            out,
            "\nReconstruction work (summed worker elapsed seconds; not CPU or wall time):"
        );
        for (label, key) in [
            ("Direct identification", "diagnostic_direct_ns"),
            ("Legacy sequence rescue", "diagnostic_rescue_ns"),
            (
                "Final selection / constant rescue",
                "diagnostic_finalize_ns",
            ),
        ] {
            let seconds: f64 = Chain::ALL
                .into_iter()
                .map(|chain| count(chain, key) as f64 / 1e9)
                .sum();
            let _ = writeln!(out, "{label:<34} {seconds:>12.3}");
        }
        let _ = writeln!(out, "\n== Final receptor reconstruction summary ==");
        let _ = writeln!(
            out,
            "Locus    Cells   Calls   Productive   Unproductive   Unknown   Missing C"
        );
        let mut total = [0usize; 6];
        for chain in Chain::ALL {
            let r = rows[VdjRunStatus::chain_slot(chain)];
            for i in 0..6 {
                total[i] += r[i];
            }
            let _ = writeln!(
                out,
                "{:<5} {:>8} {:>7} {:>12} {:>14} {:>9} {:>11}",
                chain.as_str(),
                r[0],
                r[1],
                r[2],
                r[3],
                r[4],
                r[5]
            );
        }
        let _ = writeln!(
            out,
            "Total {:>8} {:>7} {:>12} {:>14} {:>9} {:>11}",
            "-", total[1], total[2], total[3], total[4], total[5]
        );
        let _ = writeln!(out, "\n== Productivity status breakdown ==");
        for chain in Chain::ALL {
            for (&(slot, status), &n) in &status_counts {
                if slot == VdjRunStatus::chain_slot(chain) {
                    let _ = writeln!(out, "{:<5} {:<40} {:>8}", chain.as_str(), status, n);
                }
            }
        }
        let _ = writeln!(
            out,
            "Unique cells with receptors: {unique_cells} / {} evidence cells",
            stats.get_issue_count("vdj.cells_with_evidence")
        );
        let _ = writeln!(
            out,
            "Unique cells with productive receptors: {productive_cells}"
        );
        let _ = writeln!(
            out,
            "Productive paired cells: IGH+IGK {} | IGH+IGL {} | TRA+TRB {} (categories may overlap)",
            pairs[0], pairs[1], pairs[2]
        );
        if total[1] > 0 {
            let _ = writeln!(
                out,
                "Productive fraction: {:.2}%",
                100.0 * total[2] as f64 / total[1] as f64
            );
        }
        out
    }
}

impl Cli {
pub fn run() -> Result<()> {
    let report_started = Instant::now();
    let c = Cli::parse_from(std::iter::once("vdj".to_string()).chain(std::env::args().skip(2)));
    use sc_vdj::recombination::ReconstructionOrientation;
    let orientation = if c.reverse_orientation {
        ReconstructionOrientation::Reverse
    } else {
        ReconstructionOrientation::Forward
    };
    ReconstructionOrientation::set_reconstruction_orientation(orientation);
    eprintln!("[nelrune vdj] reconstruction orientation: {orientation:?} only");
    let status = Arc::new(RwLock::new(VdjRunStatus::new(c.threads.max(1))));
    VdjRunStatus::update_status(&status, |state| {
        state.bam_path = c.bam.display().to_string();
    });
    let _status_server = if c.no_health_server {
        None
    } else {
        let addr = SocketAddr::new(IpAddr::V4(Ipv4Addr::UNSPECIFIED), c.health_port);
        let server = StatusServer::spawn(Arc::clone(&status), addr)?;
        let hostname = StatusServer::public_hostname(c.health_hostname.as_deref());
        let url = format!("http://{}:{}", hostname, server.addr().port());
        VdjRunStatus::update_status(&status, |state| state.public_url = Some(url.clone()));
        eprintln!("[nelrune vdj] live dashboard: {url}");
        eprintln!("[nelrune vdj] status JSON: {url}/status   health probe: {url}/health");
        Some(server)
    };

    let mut run_stats = RunStats::new(None, 0.0, 0);
    let loading_prebuilt_index = c.index.is_some();
    run_stats.start_counter();
    run_stats.start_timer("vdj.index_load_or_build");
    let index = match (&c.index, &c.gtf, &c.genome) {
        (Some(p), None, None) => {
            VdjIndex::load(p).with_context(|| format!("loading {}", p.display()))?
        }
        (None, Some(g), Some(f)) => VdjIndexBuilder::default().build(g, f)?,
        _ => bail!("provide either --index or --gtf + --genome"),
    };
    run_stats.stop_timer("vdj.index_load_or_build");
    if loading_prebuilt_index && !index.has_precise_exon_blocks() {
        bail!(
            "VDJ index uses legacy span-only coordinates; rebuild it with the current vdj-index so constant-gene exons and introns can be distinguished"
        );
    }
    if loading_prebuilt_index {
        run_stats.stop_file_io_time();
    } else {
        run_stats.stop_single_processor_time();
    }
    VdjRunStatus::update_status(&status, |state| state.reference_segments = index.len());

    let preliminary_cells = VdjRunStatus::preliminary_cell_ids(c.exonic.as_deref())?;
    if preliminary_cells.is_none() {
        eprintln!(
            "[nelrune vdj] no --exonic cell gate supplied; collecting receptor evidence from all BAM cell IDs"
        );
    }
    VdjRunStatus::update_status(&status, |state| {
        state.preliminary_cells = preliminary_cells.as_ref().map(HashSet::len);
    });

    let mut runner = VdjRunner::new(
        index,
        c.min_sequence_overlap,
    );
    runner.set_threads(c.threads);
    if let Some(cell) = c.report {
        c.out.prepare()?;
        sc_vdj::cell_report::Report::start(cell, &c.out.join(format!("cell_{cell}_report.tsv")))?;
    }

    VdjRunStatus::advance_stage(&status, 1, "1/3 initial V(D)J evidence collection");
    run_stats.start_timer("vdj.initial_evidence_collection");
    let status_for_read = Arc::clone(&status);
    let mut ticker_last = Instant::now();
    let mut ticker_last_models = 0usize;
    let mut ticker_last_records = 0usize;
    let (n, initial_timing) = runner.read_bam_with_progress_for_cells_limited(
        &c.bam,
        &NelruneIdentityResolver,
        preliminary_cells.as_ref(),
        c.max_bam_records,
        &mut run_stats,
        move |progress, evidence, _index| {
            // Per-batch status obeys the CellHash contract: local/new work drives
            // updates and persistent evidence is never traversed here.
            let elapsed = ticker_last.elapsed().as_secs_f64();
            let delta_records = progress.bam_records.saturating_sub(ticker_last_records);
            let records_per_second = if elapsed > 0.0 {
                delta_records as f64 / elapsed
            } else {
                0.0
            };

            VdjRunStatus::sync_ingest_progress_status(&status_for_read, progress, evidence);
            if let Ok(mut state) = status_for_read.write() {
                let delta_models = state.compact_summaries.saturating_sub(ticker_last_models);
                state.last_batch_seconds = elapsed;
                state.last_batch_records_per_second = records_per_second;
                state.last_batch_new_models = delta_models;
                eprintln!(
                    "[nelrune vdj] batch ticker: {:.3}s; {:.0} BAM records/s; {} new models; {} total models; {} BAM records",
                    elapsed,
                    records_per_second,
                    delta_models,
                    state.compact_summaries,
                    state.bam_records,
                );
                ticker_last_models = state.compact_summaries;
            }
            // Start the next interval after the cheap incremental status update.
            ticker_last = Instant::now();
            ticker_last_records = progress.bam_records;
        },
    )?;



    // Exact expensive evidence/dashboard totals are refreshed once at the stage
    // boundary, never once per BAM batch.
    VdjRunStatus::sync_evidence_status(&status, &runner.evidence, &runner.index);
    // `n` remains the public return value: receptor-overlap records ingested.
    let _ = n;
    run_stats.stop_timer("vdj.initial_evidence_collection");
    run_stats.add_timer_duration("vdj.initial_bam_read", initial_timing.bam_read);
    run_stats.add_timer_duration(
        "vdj.initial_evidence_processing",
        initial_timing.evidence_processing,
    );
    run_stats.file_io_time += initial_timing.bam_read;
    run_stats.multi_processor_time += initial_timing.evidence_processing;

    let receptor_evidence = runner.receptor_evidence_cells();
    VdjRunStatus::update_status(&status, |state| {
        for (chain, evidence_cells) in receptor_evidence {
            state.receptor_evidence_cells[VdjRunStatus::chain_slot(chain)] = evidence_cells;
        }
    });

    VdjRunStatus::advance_stage(&status, 2, "2/3 reconstructing cell-specific receptors");
    run_stats.start_counter();
    run_stats.start_timer("vdj.recombination_calling");
    let mut calls = runner.identify_with_report(&mut run_stats);
    sc_vdj::cell_report::Report::finish()?;
    for (chain, evidence_cells) in receptor_evidence {
        let prefix = format!("vdj.evidence.{}", chain.to_string().to_ascii_lowercase());
        run_stats.report_n(format!("{prefix}.cells"), evidence_cells);
        eprintln!(
            "[nelrune vdj] {} receptor evidence: {} cell(s); all retained",
            chain, evidence_cells
        );
    }
    run_stats.stop_timer("vdj.recombination_calling");
    run_stats.stop_multi_processor_time();

    let mut nr = 0usize;
    let mut productive = 0usize;
    let mut calls_by_chain = [0usize; 7];
    let mut calls_cells = 0usize;
    for (_, cell_calls) in &calls {
        if !cell_calls.is_empty() {
            calls_cells += 1;
        }
        for call in cell_calls {
            nr += 1;
            if call.productive {
                productive += 1;
            }
            calls_by_chain[VdjRunStatus::chain_slot(call.chain)] += 1;
        }
    }
    VdjRunStatus::update_status(&status, |state| {
        state.calls_cells = calls_cells;
        state.recombinations = nr;
        state.productive = productive;
        state.calls_by_chain = calls_by_chain;
        state.mean_calls_per_cell = nr as f64 / calls_cells.max(1) as f64;
    });

    VdjRunStatus::advance_stage(
        &status,
        3,
        "3/3 remapping CDR3s and confirming constant regions",
    );
    run_stats.start_timer("vdj.receptor_rediscovery");
    let status_for_rescan = Arc::clone(&status);
    let rescan = runner.rediscover_receptor_linkage_from_bam_with_report_and_progress(
        &c.bam,
        &NelruneIdentityResolver,
        &mut calls,
        c.max_bam_records,
        move |progress| {
            VdjRunStatus::update_status(&status_for_rescan, |state| {
                state.rescan_records = progress.bam_records_scanned;
                state.rescan_bam_read_time = progress.bam_read_time;
                state.rescan_wanted_records = progress.wanted_cell_records;
                state.rescan_batches = progress.batches_completed;
                state.receptor_rediscovery_hits = progress.receptor_hit_records;
                state.constant_hits = progress.constant_hit_records;
                state.linked_fragments = progress.linked_fragments;
                state.junction_support_reads = progress.junction_support_reads;
                state.junction_spanning_reads = progress.junction_spanning_reads;
                state.junction_conflicting_reads = progress.junction_conflicting_reads;
            });
        },
    )?;
    run_stats.add_timer_duration("vdj.rediscovery_bam_read", rescan.bam_read_time);
    run_stats.add_timer_duration(
        "vdj.rediscovery_evidence_processing",
        rescan.evidence_processing_time,
    );
    run_stats.stop_timer("vdj.receptor_rediscovery");
    run_stats.file_io_time += rescan.bam_read_time;
    run_stats.multi_processor_time += rescan.evidence_processing_time;
    VdjRunStatus::update_status(&status, |state| {
        state.rescan_records = rescan.bam_records_scanned;
        state.rescan_bam_read_time = rescan.bam_read_time;
        state.rescan_wanted_records = rescan.wanted_cell_records;
        state.receptor_rediscovery_hits = rescan.receptor_hit_records;
        state.constant_hits = rescan.constant_hit_records;
        state.linked_fragments = rescan.linked_fragments;
        state.junction_support_reads = rescan.junction_support_reads;
        state.junction_spanning_reads = rescan.junction_spanning_reads;
        state.junction_conflicting_reads = rescan.junction_conflicting_reads;
        state.junction_refined_calls = rescan.junction_refined_calls;
        state.junction_refined_bases = rescan.junction_refined_bases;
        state.rescued_constants = rescan.rescued;
    });

    VdjRunStatus::advance_stage(&status, 4, "writing V(D)J summaries");
    run_stats.start_counter();
    run_stats.start_timer("vdj.output_write");
    let mut writer = ReportWriter::create(&c.out, c.write_sequences)?;
    if let Some(raw) = c.bd_cell_version.as_deref() {
        let version = BdCellVersion::parse(raw)
            .map_err(|e| anyhow::anyhow!("invalid --bd-cell-version {raw}: {e}"))?;
        writer = writer.with_bd_cell_version(version);
    }
    let mut by_chain = HashMap::<String, usize>::new();
    for (cell_id, rs) in &calls {
        let name = runner
            .cell_names
            .get(cell_id)
            .map(String::as_str)
            .unwrap_or("unknown");
        writer.write_cell(name, rs, &runner.index)?;
        for r in rs {
            *by_chain.entry(r.chain.to_string()).or_default() += 1;
            let prefix = format!("vdj.final.{}", r.chain.as_str().to_ascii_lowercase());
            run_stats.report_n(format!("{prefix}.{}", r.productivity_status.as_str()), 1);
            if r.chain.has_d() && r.d.is_none() {
                run_stats.report_n(format!("{prefix}.d_unresolved"), 1);
            }
            if r.constant.is_none() {
                run_stats.report_n(format!("{prefix}.constant_missing"), 1);
            }
        }
    }
    writer.finish()?;
    run_stats.stop_timer("vdj.output_write");
    run_stats.stop_file_io_time();

    run_stats.total = run_stats.get_issue_count("vdj.input.primary");
    run_stats.cellular_reads = run_stats.get_issue_count("vdj.input.cellular");
    run_stats.no_sample = run_stats.total.saturating_sub(run_stats.cellular_reads);
    run_stats.multimapper = run_stats.get_issue_count("vdj.input.multi");
    run_stats.report_n("vdj.threads", c.threads.max(1));
    run_stats.report_n("vdj.receptor_overlap_records", n);
    let ingest_status = status
        .read()
        .expect("reading VDJ status after BAM ingestion")
        .clone();
    run_stats.report_n("vdj.unmapped_candidates", ingest_status.unmapped_candidates);
    run_stats.report_n(
        "vdj.unmapped_igh_admitted",
        ingest_status.unmapped_igh_admitted,
    );
    run_stats.report_n(
        "vdj.unmapped_igh_rescued_cells",
        ingest_status.unmapped_igh_rescued_cells,
    );
    run_stats.report_n(
        "vdj.unmapped_igh_v_mappings",
        ingest_status.unmapped_igh_v_mappings,
    );
    run_stats.report_n(
        "vdj.unmapped_igh_d_mappings",
        ingest_status.unmapped_igh_d_mappings,
    );
    run_stats.report_n(
        "vdj.unmapped_igh_j_mappings",
        ingest_status.unmapped_igh_j_mappings,
    );
    run_stats.report_n(
        "vdj.unmapped_igh_c_mappings",
        ingest_status.unmapped_igh_c_mappings,
    );
    if let Some(cells) = preliminary_cells.as_ref() {
        run_stats.report_n("vdj.preliminary_cells", cells.len());
    }
    run_stats.report_n("vdj.cells_with_evidence", runner.evidence.cell_count());
    run_stats.report_n("vdj.recombinations", nr);
    run_stats.report_n("vdj.receptor_rediscovery_constant_calls", rescan.rescued);
    run_stats.report_n("vdj.junction_support_reads", rescan.junction_support_reads);
    run_stats.report_n(
        "vdj.junction_spanning_reads",
        rescan.junction_spanning_reads,
    );
    run_stats.report_n(
        "vdj.junction_conflicting_reads",
        rescan.junction_conflicting_reads,
    );
    run_stats.report_n("vdj.junction_refined_calls", rescan.junction_refined_calls);
    run_stats.report_n("vdj.junction_refined_bases", rescan.junction_refined_bases);
    for (chain, count) in &by_chain {
        run_stats.report_n(format!("vdj.calls.{}", chain.to_ascii_lowercase()), *count);
    }
    let summary = VdjRunStatus::final_receptor_summary(&calls, &run_stats, report_started.elapsed());
    let report = format!("{}\n{summary}", ReportWriter::format_vdj_run_stats(&run_stats, &c.bam));
    std::fs::write(c.out.join("vdj-mapping-info.txt"), &report)?;

    VdjRunStatus::finish_status(&status, "finished — receptors reconstructed");

    let final_status = status
        .read()
        .map_err(|_| anyhow::anyhow!("VDJ run-status lock poisoned"))?
        .clone();
    VdjRunStatus::write_run_summary_yaml(&c.out.join("vdjlog.jaml"), &final_status)?;
    VdjRunStatus::write_static_report(&c.out.join("vdj.log.html"), &final_status)?;

    // Keep a conventional persistent log beside the structured/static status
    // reports. The YAML/HTML files remain the authoritative final dashboard
    // snapshot; this file is deliberately human-readable.
    let mut run_log =
        File::create(c.out.join("nelrune-vdj.log")).context("creating nelrune-vdj.log")?;
    writeln!(run_log, "{report}")?;
    writeln!(run_log, "final stage: {}", final_status.stage)?;
    writeln!(run_log, "evidence cells: {}", runner.evidence.cell_count())?;
    writeln!(run_log, "recombinations: {nr}")?;
    writeln!(run_log, "constant calls rescued: {}", rescan.rescued)?;
    run_log.flush()?;

    eprintln!("{summary}");
    eprintln!("Full counters: {}", c.out.join("vdj-mapping-info.txt").display());
    eprintln!(
        "nelrune-vdj: {n} receptor-overlapping BAM records; {} evidence cell(s); {nr} recombination(s); {} constant call(s) added by CDR3/constant remapping; outputs in {}",
        runner.evidence.cell_count(),
        rescan.rescued,
        c.out.display()
    );
    Ok(())
}
}

#[cfg(test)]
mod reporting_contract_tests {
    use super::*;

    #[test]
    fn vdj_snapshot_preserves_bcr_tcr_counts_and_completion() {
        let status = Arc::new(RwLock::new(VdjRunStatus::new(4)));
        VdjRunStatus::advance_stage(&status, 2, "reconstruction");
        VdjRunStatus::update_status(&status, |s| {
            s.bam_records = 1234;
            s.calls_by_chain = [1, 2, 3, 4, 5, 6, 7];
            s.receptor_evidence_cells = [11, 12, 13, 14, 15, 16, 17];
            s.recombinations = 28;
            s.productive = 14;
        });
        let snapshot = status.read().unwrap().server_snapshot();
        assert_eq!(snapshot.stage, "reconstruction");
        assert!(snapshot.finished_unix_ms.is_none());
        for (label, value) in [
            ("BAM records", "1234"),
            ("IGH / IGK / IGL", "1 / 2 / 3"),
            ("TRA / TRB / TRG / TRD", "4 / 5 / 6 / 7"),
            ("TRA / TRB / TRG / TRD evidence cells", "14 / 15 / 16 / 17"),
            ("Productive", "14 (50.0%)"),
        ] {
            assert!(snapshot.sections.iter().flat_map(|s| &s.metrics).any(|m| m.label == label && m.value == value), "missing metric {label}: {value}");
        }
        VdjRunStatus::finish_status(&status, "complete");
        let final_snapshot = status.read().unwrap().server_snapshot();
        assert_eq!(final_snapshot.stage, "complete");
        assert!(final_snapshot.finished_unix_ms.unwrap() >= snapshot.started_unix_ms);
    }
}
