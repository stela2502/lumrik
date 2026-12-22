mod imgt_calls;
use crate::{Recombination, VdjIndex};
use anyhow::{Context, Result};
use run_stats::RunStats;
use sc_primer::{BdCellVersion, RhapsodyWhitelist};
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

pub struct ReportWriter {
    calls: BufWriter<File>,
    airr: BufWriter<File>,
    receptors: BufWriter<File>,
    observed: Option<BufWriter<File>>,
    naive: Option<BufWriter<File>>,
    rhapsody: Option<RhapsodyWhitelist>,
    imgt_calls: Option<imgt_calls::ImgtCalls>,
}

impl ReportWriter {
    pub fn create<P: AsRef<Path>>(dir: P, write_sequences: bool) -> Result<Self> {
        let dir = dir.as_ref();
        fs::create_dir_all(dir)?;

        let mut calls = ReportWriter::writer(dir.join("vdj_calls.tsv"))?;
        writeln!(calls, "cell\trustody_cell_id\trecombination_id\tchain\tstage\tv\td\tj\tc\tproductivity_status\tsupport_umis\tsupport_features\treceptor_rediscovery_reads\tjunction_support_reads\tjunction_spanning_reads\tjunction_conflicting_reads\tjunction_refined_bases\tconstant_link_fragments\tconstant_spanning_reads\tconstant_link_call\tv_del_3\tp_v3_len\tp_v3\tn1_len\tn1\tp_d5_len\tp_d5\td_del_5\td_retained_len\td_retained\td_del_3\tp_d3_len\tp_d3\tn2_len\tn2\tp_j5_len\tp_j5\tj_del_5\tpn_alternative\tobserved_rearrangement\tnaive_recombination\tobserved_receptor_sequence\tpost_j_fragment\tvj_genomic_distance_bp")?;

        let mut airr = ReportWriter::writer(dir.join("airr_rearrangements.tsv"))?;
        writeln!(airr, "sequence_id\tsequence\tsequence_aa\tproductive\tvj_in_frame\tstop_codon\tcomplete_vdj\tlocus\tv_call\td_call\tj_call\tc_call\tjunction\tjunction_aa\tcdr3\tcdr3_aa\tnp1\tnp2\tnp1_length\tnp2_length\tcell_id\tlumrik_rustody_cell_id\tlumrik_productivity_status\tlumrik_recombination_id\tlumrik_supporting_umis\tlumrik_supporting_features\tlumrik_receptor_rediscovery_reads\tlumrik_junction_support_reads\tlumrik_junction_spanning_reads\tlumrik_junction_conflicting_reads\tlumrik_junction_refined_bases\tlumrik_constant_link_fragments\tlumrik_constant_spanning_reads\tlumrik_constant_link_call\tlumrik_v_cys_anchor\tlumrik_j_anchor\tlumrik_structural_id\tlumrik_genomic_v_call\tlumrik_genomic_j_call\tlumrik_imgt_v_call\tlumrik_imgt_j_call\tlumrik_vj_genomic_distance_bp")?;

        let mut receptors = ReportWriter::writer(dir.join("vdj_receptors.tsv"))?;
        writeln!(receptors, "cell\theavy_recombination_id\tlight_recombination_id\theavy_chain\theavy_v\theavy_d\theavy_j\theavy_c\theavy_support_features\theavy_receptor_rediscovery_reads\theavy_constant_link_fragments\theavy_constant_spanning_reads\theavy_naive_recombination\tlight_chain\tlight_v\tlight_j\tlight_c\tlight_support_features\tlight_receptor_rediscovery_reads\tlight_constant_link_fragments\tlight_constant_spanning_reads\tlight_naive_recombination")?;

        let observed = write_sequences
            .then(|| ReportWriter::writer(dir.join("vdj_observed.fasta")))
            .transpose()?;
        let naive = write_sequences
            .then(|| ReportWriter::writer(dir.join("vdj_naive.fasta")))
            .transpose()?;
        Ok(Self {
            calls,
            airr,
            receptors,
            observed,
            naive,
            rhapsody: None,
            imgt_calls: None,
        })
    }

    pub fn with_bd_cell_version(mut self, version: BdCellVersion) -> Self {
        self.rhapsody = Some(RhapsodyWhitelist::builtin(version));
        self
    }

    pub fn write_cell(
        &mut self,
        cell: &str,
        recombinations: &[Recombination],
        index: &VdjIndex,
    ) -> Result<()> {
        if self.imgt_calls.is_none() {
            if let Some(imgt) = index.imgt() { self.imgt_calls = Some(imgt_calls::ImgtCalls::open(imgt)?); }
        }
        let heavy = ReportWriter::strongest(recombinations, true);
        let light = ReportWriter::strongest(recombinations, false);
        writeln!(
            self.receptors,
            "{}",
            ReportWriter::receptor_row(cell, heavy, light, index).join("\t")
        )?;

        for r in recombinations {
            let v = ReportWriter::seg(index, Some(r.v));
            let d = ReportWriter::seg(index, r.d);
            let j = ReportWriter::seg(index, Some(r.j));
            let c = r
                .constant
                .as_ref()
                .map(|x| ReportWriter::seg(index, Some(x.segment)))
                .unwrap_or_default();
            let unresolved_d = r.chain.has_d() && r.d.is_none();
            let stage = if unresolved_d { "VjDUnresolved" } else if r.chain.has_d() { "Vdj" } else { "Vj" };
            let x = &r.junction;
            let v_genomic = index.segment(r.v);
            let j_genomic = index.segment(r.j);
            let distance = v_genomic.zip(j_genomic)
                .and_then(|(v, j)| ReportWriter::genomic_vj_distance(v, j))
                .map(|bp| ((u64::from(bp) + 5_000) / 10_000 * 10_000).to_string()).unwrap_or_default();
            let mut fields = vec![
                cell.to_string(),
                self.rhapsody
                    .as_ref()
                    .and_then(|wl| wl.cell_id_for_seq(cell.as_bytes()))
                    .map(|x| x.to_string())
                    .unwrap_or_default(),
                r.stable_id.to_string(),
                r.chain.to_string(),
                stage.into(),
                v,
                d,
                j,
                c,
                r.productivity_status.as_str().to_string(),
                r.supporting_umis.to_string(),
                r.supporting_features.to_string(),
                r.rediscovery_reads.to_string(),
                r.junction_support_reads.to_string(),
                r.junction_spanning_reads.to_string(),
                r.junction_conflicting_reads.to_string(),
                r.junction_refined_bases.to_string(),
                r.constant_link_fragments.to_string(),
                r.constant_spanning_reads.to_string(),
                r.constant_segment
                    .map(|segment| ReportWriter::seg(index, Some(segment)))
                    .unwrap_or_default(),
                x.v_del_3.to_string(),
                x.p_v3_len().to_string(),
                ReportWriter::dna(&x.p_v3),
                x.n1_len().to_string(),
                ReportWriter::dna(&x.n1),
                x.p_d5_len().to_string(),
                ReportWriter::dna(&x.p_d5),
                ReportWriter::opt(x.d_del_5),
                x.d_retained_len().to_string(),
                ReportWriter::dna(&x.d_retained),
                ReportWriter::opt(x.d_del_3),
                x.p_d3_len().to_string(),
                ReportWriter::dna(&x.p_d3),
                x.n2_len().to_string(),
                ReportWriter::dna(&x.n2),
                x.p_j5_len().to_string(),
                ReportWriter::dna(&x.p_j5),
                x.j_del_5.to_string(),
                x.pn_alternative.to_string(),
                ReportWriter::dna(&r.observed_rearrangement),
                ReportWriter::dna(&r.naive_recombination),
                ReportWriter::dna(&r.observed_receptor_sequence),
                ReportWriter::dna(r.observed_receptor_sequence.get(r.observed_rearrangement.len()..).unwrap_or_default()),
            ];
            fields.push(distance.clone());
            writeln!(self.calls, "{}", fields.join("\t"))?;

            let np1 = if r.chain.has_d() {
                [x.p_v3.as_slice(), x.n1.as_slice(), x.p_d5.as_slice()].concat()
            } else {
                [x.p_v3.as_slice(), x.n1.as_slice(), x.p_j5.as_slice()].concat()
            };
            let np2 = if r.chain.has_d() {
                [x.p_d3.as_slice(), x.n2.as_slice(), x.p_j5.as_slice()].concat()
            } else {
                Vec::new()
            };
            let sequence_aa = ReportWriter::airr_sequence_aa(&r.observed_rearrangement, &r.airr_junction);
            let v_cys_anchor = matches!(r.airr_junction_aa.first(), Some(&b'C'));
            let j_anchor = matches!(r.airr_junction_aa.last(), Some(&b'W') | Some(&b'F'));
            let (imgt_v, imgt_j) = match &mut self.imgt_calls {
                Some(calls) => calls.annotate(index, r)?,
                None => Default::default(),
            };
            let airr = vec![
                format!("{}|{}", cell, r.stable_id),
                ReportWriter::dna(&r.observed_rearrangement),
                sequence_aa,
                ReportWriter::airr_tf(r.productive, r.productivity_status.is_unknown()),
                ReportWriter::airr_tf(r.in_frame, r.productivity_status.is_unknown()),
                ReportWriter::airr_tf(r.stop_codon, r.productivity_status.is_unknown()),
                "T".into(),
                r.chain.to_string(),
                if imgt_v.is_empty() { ReportWriter::seg(index, Some(r.v)) } else { imgt_v.clone() },
                ReportWriter::seg(index, r.d),
                if imgt_j.is_empty() { ReportWriter::seg(index, Some(r.j)) } else { imgt_j.clone() },
                r.constant
                    .as_ref()
                    .map(|q| ReportWriter::seg(index, Some(q.segment)))
                    .unwrap_or_default(),
                ReportWriter::dna(&r.airr_junction),
                String::from_utf8_lossy(&r.airr_junction_aa).into_owned(),
                ReportWriter::dna(&r.cdr3),
                String::from_utf8_lossy(&r.cdr3_aa).into_owned(),
                if unresolved_d { String::new() } else { ReportWriter::dna(&np1) },
                if unresolved_d { String::new() } else { ReportWriter::dna(&np2) },
                if unresolved_d { String::new() } else { np1.len().to_string() },
                if unresolved_d { String::new() } else { np2.len().to_string() },
                cell.to_string(),
                self.rhapsody
                    .as_ref()
                    .and_then(|wl| wl.cell_id_for_seq(cell.as_bytes()))
                    .map(|x| x.to_string())
                    .unwrap_or_default(),
                r.productivity_status.as_str().to_string(),
                r.stable_id.to_string(),
                r.supporting_umis.to_string(),
                r.supporting_features.to_string(),
                r.rediscovery_reads.to_string(),
                r.junction_support_reads.to_string(),
                r.junction_spanning_reads.to_string(),
                r.junction_conflicting_reads.to_string(),
                r.junction_refined_bases.to_string(),
                r.constant_link_fragments.to_string(),
                r.constant_spanning_reads.to_string(),
                r.constant_segment
                    .map(|segment| ReportWriter::seg(index, Some(segment)))
                    .unwrap_or_default(),
                ReportWriter::airr_bool(v_cys_anchor),
                ReportWriter::airr_bool(j_anchor),
                r.stable_id.structural_id(&r.chain.to_string()).unwrap_or_default(),
                ReportWriter::genomic_seg(index, r.v),
                ReportWriter::genomic_seg(index, r.j),
                imgt_v,
                imgt_j,
                distance,
            ];
            writeln!(self.airr, "{}", airr.join("\t"))?;

            let header = format!(
                "{}|{}|{}",
                ReportWriter::fasta_token(cell),
                r.chain,
                ReportWriter::fasta_token(&r.stable_id.to_string())
            );
            if let Some(w) = &mut self.observed {
                writeln!(w, ">{header}")?;
                writeln!(w, "{}", ReportWriter::dna(&r.observed_receptor_sequence))?;
            }
            if let Some(w) = &mut self.naive {
                writeln!(w, ">{header}")?;
                writeln!(w, "{}", ReportWriter::dna(&r.naive_recombination))?;
            }
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        self.calls.flush()?;
        self.airr.flush()?;
        self.receptors.flush()?;
        if let Some(w) = &mut self.observed {
            w.flush()?;
        }
        if let Some(w) = &mut self.naive {
            w.flush()?;
        }
        Ok(())
    }
}

impl ReportWriter {
pub fn write_run_stats<P: AsRef<Path>>(
    path: P,
    receptor_records: usize,
    cells: usize,
    recombinations: usize,
    by_chain: &HashMap<String, usize>,
) -> Result<()> {
    let mut info = RunStats::new(None, 0.0, 0);
    info.total = receptor_records;
    info.report_n("vdj.receptor_overlap_records", receptor_records);
    info.report_n("vdj.cells_with_evidence", cells);
    info.report_n("vdj.recombinations", recombinations);
    for (chain, count) in by_chain {
        info.report_n(format!("vdj.calls.{}", chain.to_ascii_lowercase()), *count);
    }
    ReportWriter::write_run_stats_report(path, &info)
}
}

impl ReportWriter {
pub fn write_run_stats_report<P: AsRef<Path>>(path: P, info: &RunStats) -> Result<()> {
    let mut w = ReportWriter::writer(path.as_ref().to_path_buf())?;
    write!(w, "{info}")?;
    w.flush()?;
    Ok(())
}
}

impl ReportWriter {
/// VDJ counters have different units; do not normalize them all by reads.
pub fn format_vdj_run_stats(info: &RunStats, bam: &Path) -> String {
    use std::fmt::Write as _;
    let mut out = String::new();
    let count = |key: &str| info.get_issue_count(&format!("vdj.input.{key}"));
    let total = count("primary");
    let fraction = |n: usize| if total == 0 { "NA".to_string() } else {
        format!("{:.2}%", 100.0 * n as f64 / total as f64)
    };
    let _ = writeln!(out, "RunStats (VDJ)\n\nCounts");
    let _ = writeln!(out, "  scope              : {}{}",
        if count("indexed") > 0 { "indexed receptor regions and unmapped" } else { "sequential BAM" },
        if count("limited") > 0 { " (record limit requested)" } else { "" });
    let _ = writeln!(out, "  BAM records visited: {}", count("records"));
    let _ = writeln!(out, "  total reads        : {total} (primary records visited)");
    for (label, n) in [("cellular reads", count("cellular")),
        ("no cell id", total.saturating_sub(count("cellular"))),
        ("unmapped", count("unmapped")), ("unique mapped", count("unique")),
        ("multimapper", count("multi")), ("mapped NH unknown", count("unknown_nh"))] {
        let _ = writeln!(out, "  {label:<19}: {n} ({})", fraction(n));
    }
    let _ = writeln!(out, "  ok reads           : NA (see accepted evidence records)");
    let _ = writeln!(out, "  accepted evidence records: {}", info.get_issue_count("vdj.receptor_overlap_records"));
    for label in ["no gene id", "pcr duplicates", "filtered (unknown)",
        "  -> bad quality", "  -> too short", "  -> N's", "  -> polyA"] {
        let _ = writeln!(out, "  {label:<19}: NA (not measured as a read filter)");
    }
    // Norn publishes the STAR summary beside the BAM. Its counts refer to
    // the whole mapping job, not the VDJ subset or a --max-reads test.
    if let Some(parent) = bam.parent() {
        if let Ok(log) = std::fs::read_to_string(parent.join("Log.final.out")) {
            let _ = writeln!(out, "\nSTAR mapping summary (whole job; sibling Log.final.out)");
            for line in log.lines() {
                if let Some((key, value)) = line.split_once('|') {
                    let key = key.trim();
                    if key == "Number of input reads" || key.contains("mapped reads")
                        || key.contains("mapped to") || key.contains("unmapped:") {
                        let _ = writeln!(out, "  {key}: {}", value.trim());
                    }
                }
            }
        }
    }
    let _ = writeln!(out, "\nVDJ counters (native units; no common denominator)");
    for (key, value) in &info.reads_log {
        if !key.starts_with("vdj.input.") {
            let _ = writeln!(out, "  {key}: {value}");
        }
    }
    // Preserve shared timing formatting without its read-based counters.
    let legacy = info.to_string();
    if let Some((_, timings)) = legacy.split_once("\nTimings\n") {
        let _ = writeln!(out, "\nTimings\n{timings}");
    }
    out
}
}

impl ReportWriter {
    fn strongest<'a>(rs: &'a [Recombination], heavy: bool) -> Option<&'a Recombination> {
        rs.iter()
            .filter(|r| r.chain.has_d() == heavy)
            .max_by_key(|r| {
                (
                    r.supporting_features,
                    std::cmp::Reverse(r.v),
                    std::cmp::Reverse(r.j),
                )
            })
    }
    fn receptor_row(
        cell: &str,
        heavy: Option<&Recombination>,
        light: Option<&Recombination>,
        index: &VdjIndex,
    ) -> Vec<String> {
        let heavy_id = heavy.map(|r| r.stable_id.to_string()).unwrap_or_default();
        let light_id = light.map(|r| r.stable_id.to_string()).unwrap_or_default();
        let mut v = vec![cell.to_string(), heavy_id, light_id];
        v.extend(ReportWriter::role_details(heavy, index, true));
        v.extend(ReportWriter::role_details(light, index, false));
        v
    }
    fn role_details(r: Option<&Recombination>, index: &VdjIndex, heavy: bool) -> Vec<String> {
        match r {
            None => vec![String::new(); if heavy { 10 } else { 9 }],
            Some(r) => {
                let c = r
                    .constant
                    .as_ref()
                    .map(|x| ReportWriter::seg(index, Some(x.segment)))
                    .unwrap_or_default();
                if heavy {
                    vec![
                        r.chain.to_string(),
                        ReportWriter::seg(index, Some(r.v)),
                        ReportWriter::seg(index, r.d),
                        ReportWriter::seg(index, Some(r.j)),
                        c,
                        r.supporting_features.to_string(),
                        r.rediscovery_reads.to_string(),
                        r.constant_link_fragments.to_string(),
                        r.constant_spanning_reads.to_string(),
                        ReportWriter::dna(&r.naive_recombination),
                    ]
                } else {
                    vec![
                        r.chain.to_string(),
                        ReportWriter::seg(index, Some(r.v)),
                        ReportWriter::seg(index, Some(r.j)),
                        c,
                        r.supporting_features.to_string(),
                        r.rediscovery_reads.to_string(),
                        r.constant_link_fragments.to_string(),
                        r.constant_spanning_reads.to_string(),
                        ReportWriter::dna(&r.naive_recombination),
                    ]
                }
            }
        }
    }
}
impl ReportWriter {
fn writer(path: PathBuf) -> Result<BufWriter<File>> {
    if let Some(p) = path.parent() {
        fs::create_dir_all(p)?
    }
    Ok(BufWriter::new(
        File::create(&path).with_context(|| format!("creating {}", path.display()))?,
    ))
}
}
impl ReportWriter {
fn genomic_seg(index: &VdjIndex, id: crate::SegmentId) -> String {
    index.segment(id).filter(|s| !s.chromosome.is_empty())
        .map(|s| s.name.clone()).unwrap_or_default()
}
}
impl ReportWriter {
fn seg(index: &VdjIndex, id: Option<crate::SegmentId>) -> String {
    id.and_then(|x| index.segment(x))
        .map(|x| x.name.clone())
        .unwrap_or_default()
}
}
impl ReportWriter {
    /// Reference-inferred distance between the V 3' and J 5' boundaries.
    /// Absolute distance also supports inversional rearrangements.
    fn genomic_vj_distance(v: &crate::VdjSegment, j: &crate::VdjSegment) -> Option<u32> {
        use crate::{SegmentKind, Strand};
        if v.kind != SegmentKind::V || j.kind != SegmentKind::J
            || v.chain != j.chain || v.chromosome != j.chromosome
            || v.start >= v.end || j.start >= j.end {
            return None;
        }
        let v3 = match v.strand { Strand::Plus => v.end, Strand::Minus => v.start };
        let j5 = match j.strand { Strand::Plus => j.start, Strand::Minus => j.end };
        Some(v3.abs_diff(j5))
    }
}

impl ReportWriter {
fn dna(x: &[u8]) -> String {
    String::from_utf8_lossy(x).into_owned()
}
}
impl ReportWriter {
    fn opt(x: Option<u16>) -> String {
        x.map(|x| x.to_string()).unwrap_or_default()
    }

    fn airr_sequence_aa(sequence: &[u8], junction: &[u8]) -> String {
        if junction.len() < 3 {
            return String::new();
        }
        let Some(junction_start) = ReportWriter::find_subslice(sequence, junction) else {
            return String::new();
        };
        let frame = junction_start % 3;
        String::from_utf8_lossy(&ReportWriter::translate_dna(&sequence[frame..])).into_owned()
    }

    fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
        (!needle.is_empty() && needle.len() <= haystack.len())
            .then(|| haystack.windows(needle.len()).position(|w| w == needle))
            .flatten()
    }

    fn translate_dna(seq: &[u8]) -> Vec<u8> {
        seq.chunks_exact(3)
            .map(|c| ReportWriter::codon_aa(c[0], c[1], c[2]))
            .collect()
    }

    fn codon_aa(a: u8, b: u8, c: u8) -> u8 {
        let idx = |x: u8| match x.to_ascii_uppercase() {
            b'T' | b'U' => Some(0usize),
            b'C' => Some(1),
            b'A' => Some(2),
            b'G' => Some(3),
            _ => None,
        };
        let (Some(a), Some(b), Some(c)) = (idx(a), idx(b), idx(c)) else {
            return b'X';
        };
        const TABLE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
        TABLE[a * 16 + b * 4 + c]
    }

    fn airr_bool(x: bool) -> String {
        if x {
            "T".into()
        } else {
            "F".into()
        }
    }

    fn airr_tf(x: bool, unknown: bool) -> String {
        if unknown {
            String::new()
        } else if x {
            "T".into()
        } else {
            "F".into()
        }
    }
    fn fasta_token(x: &str) -> String {
        x.chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.' | ':') {
                    c
                } else {
                    '_'
                }
            })
            .collect()
    }
}

#[cfg(test)]
mod genomic_vj_distance_tests {
    use super::*;
    use crate::{Chain, SegmentKind, Strand, VdjSegment};

    fn segment(kind: SegmentKind, start: u32, end: u32, strand: Strand) -> VdjSegment {
        VdjSegment { id: 0, name: String::new(), transcript_id: String::new(),
            gene_id: String::new(), chain: Chain::Igh, kind, chromosome: "chr14".into(),
            start, end, strand, exon_blocks: vec![(start, end)], coding_start: None,
            sequence: Vec::new() }
    }

    #[test]
    fn distance_uses_transcription_boundaries() {
        let mut v = segment(SegmentKind::V, 100, 200, Strand::Plus);
        let mut j = segment(SegmentKind::J, 1200, 1250, Strand::Plus);
        assert_eq!(ReportWriter::genomic_vj_distance(&v, &j), Some(1000));
        v.strand = Strand::Minus;
        assert_eq!(ReportWriter::genomic_vj_distance(&v, &j), Some(1100));
        v.start = 1200; v.end = 1250;
        j.start = 100; j.end = 200; j.strand = Strand::Minus;
        assert_eq!(ReportWriter::genomic_vj_distance(&v, &j), Some(1000));
        j.chromosome = "chr2".into();
        assert_eq!(ReportWriter::genomic_vj_distance(&v, &j), None);
    }
}
