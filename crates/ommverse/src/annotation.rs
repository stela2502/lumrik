//! Declarative region queries. All coordinates are zero-based, half-open.
use crate::{Ommverse, RefBlock, Strand};
use anyhow::{Context, Result, bail};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
    path::Path,
};

pub const DEFAULT_PRESET: &str = "gene-annotation";
pub const DEFAULT: &str = "version: 1\nqueries:\n  - name: genomic\n    feature: [gene, transcript, exon, intron, cds, utr, promoter, downstream, tss, tes]\n";
mod keywords;
use keywords::*;
#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Grammar {
    pub version: u32,
    pub queries: Vec<Query>,
    #[serde(default)]
    pub sources: BTreeMap<String, Track>,
}
#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Track {
    pub path: String,
    pub assembly: String,
    #[serde(default)]
    pub metadata: BTreeMap<String, String>,
}
#[derive(Debug, Deserialize, Serialize)]
#[serde(untagged)]
pub enum Features {
    One(String),
    Many(Vec<String>),
}
impl Features {
    fn names(&self) -> Vec<&str> {
        match self {
            Self::One(s) => vec![s],
            Self::Many(v) => v.iter().map(String::as_str).collect(),
        }
    }
}
#[derive(Debug, Deserialize, Serialize)]
#[serde(untagged)]
pub enum Relation {
    Name(String),
    Spec {
        #[serde(rename = "type")]
        kind: String,
        #[serde(default)]
        distance: u32,
    },
}
impl Default for Relation {
    fn default() -> Self {
        Self::Name("overlap".into())
    }
}
impl Relation {
    fn kind(&self) -> &str {
        match self {
            Self::Name(s) => s,
            Self::Spec { kind, .. } => kind,
        }
    }
    fn distance(&self) -> u32 {
        match self {
            Self::Name(_) => 0,
            Self::Spec { distance, .. } => *distance,
        }
    }
}
fn upstream() -> u32 {
    3000
}
fn downstream() -> u32 {
    100
}
fn gene_downstream() -> u32 {
    1000
}
#[derive(Debug, Deserialize, Serialize)]
#[serde(default, deny_unknown_fields)]
pub struct Parameters {
    pub upstream: u32,
    pub downstream: u32,
    pub gene_downstream: u32,
}
impl Default for Parameters {
    fn default() -> Self {
        Self {
            upstream: upstream(),
            downstream: downstream(),
            gene_downstream: gene_downstream(),
        }
    }
}
#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Summary {
    pub metrics: Vec<String>,
    #[serde(default)]
    pub group_by: Vec<String>,
    pub background_bp: Option<u64>,
}
#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub name: String,
    pub feature: Features,
    pub source: Option<String>,
    #[serde(default)]
    pub relation: Relation,
    #[serde(default)]
    pub parameters: Parameters,
    #[serde(default)]
    pub filter: BTreeMap<String, String>,
    pub summarize: Option<Summary>,
}
#[derive(Debug, Clone)]
pub struct Region {
    pub chromosome: String,
    pub block: RefBlock,
    pub id: String,
    pub extra: Vec<String>,
}
#[derive(Debug, Clone)]
struct Feature {
    chr: usize,
    block: RefBlock,
    kind: String,
    id: String,
    gene: String,
    tx: String,
    strand: Strand,
    tss: Option<u32>,
    metadata: BTreeMap<String, String>,
}
struct PreparedQuery {
    features: Vec<Feature>,
    unresolved: BTreeMap<String, usize>,
}
pub struct Plan {
    pub grammar: Grammar,
    queries: Vec<PreparedQuery>,
    chromosomes: std::collections::HashMap<String, usize>,
    lengths: BTreeMap<usize, u32>,
}

pub fn describe(category: Option<&str>, name: Option<&str>) -> Result<String> {
    keywords::describe(category, name)
}
pub fn read_bed(path: &Path) -> Result<Vec<Region>> {
    Ok(bed_reader::read_bed(path)?
        .into_iter()
        .map(|r| Region {
            chromosome: r.chromosome,
            block: RefBlock::new(r.start, r.end),
            id: r.id,
            extra: r.extra,
        })
        .collect())
}

fn report_unresolved(label: &str, unresolved: &BTreeMap<String, usize>, resolved: usize) -> Result<()> {
    if unresolved.is_empty() {
        return Ok(());
    }
    let excluded: usize = unresolved.values().sum();
    eprintln!("[ommverse] WARNING: {label}: {excluded} regions on unknown chromosomes:");
    for (chromosome, count) in unresolved {
        eprintln!("  {chromosome}: {count} regions");
    }
    if resolved == 0 {
        bail!("{label}: no regions on recognized chromosomes")
    }
    eprintln!("[ommverse] {label}: continuing with {resolved} of {} regions", resolved + excluded);
    Ok(())
}

fn block(s: u32, e: u32) -> Option<RefBlock> {
    (s < e).then(|| RefBlock::new(s, e))
}
fn overlap(a: RefBlock, b: RefBlock) -> u32 {
    a.end.min(b.end).saturating_sub(a.start.max(b.start))
}
fn distance(a: RefBlock, b: RefBlock) -> u32 {
    a.start
        .saturating_sub(b.end)
        .max(b.start.saturating_sub(a.end))
}
fn tx_blocks(t: &crate::Transcript, kind: &str, p: &Parameters) -> Vec<RefBlock> {
    let Some((s, e)) = t.span() else {
        return vec![];
    };
    let minus = t.strand == Strand::Minus;
    let one = |s, e| block(s, e).into_iter().collect();
    match kind {
        "transcript" => one(s, e),
        "exon" => t.exons().to_vec(),
        "intron" => t
            .exons()
            .windows(2)
            .filter_map(|w| block(w[0].end, w[1].start))
            .collect(),
        "cds" | "utr" => {
            let Some((cs, ce)) = t.cds_span() else {
                return vec![];
            };
            t.exons()
                .iter()
                .flat_map(|x| {
                    if kind == "cds" {
                        vec![block(x.start.max(cs), x.end.min(ce))]
                    } else {
                        vec![block(x.start, x.end.min(cs)), block(x.start.max(ce), x.end)]
                    }
                })
                .flatten()
                .collect()
        }
        "promoter" if t.strand != Strand::Unknown => {
            if minus {
                one(e.saturating_sub(p.downstream), e.saturating_add(p.upstream))
            } else {
                one(s.saturating_sub(p.upstream), s.saturating_add(p.downstream))
            }
        }
        "downstream" if t.strand != Strand::Unknown => {
            if minus {
                one(s.saturating_sub(p.gene_downstream), s)
            } else {
                one(e, e.saturating_add(p.gene_downstream))
            }
        }
        "tss" if t.strand != Strand::Unknown => {
            if minus {
                one(e - 1, e)
            } else {
                one(s, s + 1)
            }
        }
        "tes" if t.strand != Strand::Unknown => {
            if minus {
                one(s, s + 1)
            } else {
                one(e - 1, e)
            }
        }
        _ => vec![],
    }
}
fn feature(chr: usize, block: RefBlock, kind: &str, id: String) -> Feature {
    Feature {
        chr,
        block,
        kind: kind.into(),
        id,
        gene: String::new(),
        tx: String::new(),
        strand: Strand::Unknown,
        tss: None,
        metadata: BTreeMap::new(),
    }
}
impl Plan {
    pub fn prepare(
        omm: &Ommverse,
        grammar: Grammar,
        base: &Path,
        offline: bool,
        yes: bool,
    ) -> Result<Self> {
        if grammar.version != 1 {
            bail!("unsupported grammar version {}", grammar.version)
        }
        let chromosomes = omm.splice.build_chr_map_fuzzy();
        let mut lengths = BTreeMap::new();
        if let Ok(mut genome) = crate::TwoBitReader::open(&omm.genome_twobit) {
            let names: Vec<String> = genome.sequence_names().map(str::to_owned).collect();
            for name in names {
                if let Some(&chr) = chromosomes.get(&name) {
                    lengths.insert(chr, genome.sequence_len(&name)?);
                }
            }
        }
        let mut names = BTreeSet::new();
        let mut queries = Vec::new();
        // Validate all syntax before any resource acquisition.
        for q in &grammar.queries {
            if !names.insert(&q.name) {
                bail!("duplicate query {}", q.name)
            }
            let rel = relation(q.relation.kind())?;
            for k in q.feature.names() {
                feature_keyword(k)?.validate(q, &grammar)?;
            }
            if let Some(summary) = &q.summarize {
                if !rel.supports_summary() {
                    bail!("summaries currently require overlap relation")
                }
                for m in &summary.metrics {
                    metric(m)?.validate(summary)?;
                }
            }
        }
        for q in &grammar.queries {
            let mut fs = Vec::new();
            let mut unresolved = BTreeMap::new();
            for kind in q.feature.names() {
                feature_keyword(kind)?.load(
                    omm,
                    q,
                    &grammar,
                    base,
                    offline,
                    yes,
                    &chromosomes,
                    &mut fs,
                    &mut unresolved,
                )?;
            }
            for key in q.filter.keys() {
                if !fs.iter().any(|f| f.metadata.contains_key(key)) {
                    bail!("{}: unavailable filter field {key}", q.name)
                }
            }
            fs.retain(|f| q.filter.iter().all(|(k, v)| f.metadata.get(k) == Some(v)));
            if fs.is_empty() {
                bail!("{}: no reference features selected", q.name)
            }
            if let Some(s) = &q.summarize {
                for key in &s.group_by {
                    if key != "feature_type" && fs.iter().any(|f| !f.metadata.contains_key(key)) {
                        bail!("{}: unavailable group field {key}", q.name)
                    }
                }
            }
            for f in &mut fs {
                if let Some(&len) = lengths.get(&f.chr) {
                    f.block.end = f.block.end.min(len);
                }
            }
            fs.retain(|f| f.block.start < f.block.end);
            if fs.is_empty() {
                bail!("{}: no valid reference features", q.name)
            }
            fs.sort_by_key(|f| (f.chr, f.block.start, f.block.end));
            queries.push(PreparedQuery { features: fs, unresolved });
        }
        Ok(Self {
            grammar,
            queries,
            chromosomes,
            lengths,
        })
    }
}

fn union(mut v: Vec<(usize, RefBlock)>) -> Vec<(usize, RefBlock)> {
    v.sort_by_key(|(c, b)| (*c, b.start, b.end));
    let mut out: Vec<(usize, RefBlock)> = Vec::new();
    for (c, b) in v {
        if let Some((pc, p)) = out.last_mut() {
            if *pc == c && b.start <= p.end {
                p.end = p.end.max(b.end);
                continue;
            }
        }
        out.push((c, b))
    }
    out
}
fn coverage(v: &[(usize, RefBlock)]) -> u64 {
    v.iter().map(|(_, b)| u64::from(b.len())).sum()
}
fn intersection(a: &[(usize, RefBlock)], b: &[(usize, RefBlock)]) -> u64 {
    let (mut i, mut j, mut n) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        let (ac, x) = a[i];
        let (bc, y) = b[j];
        if ac == bc {
            n += u64::from(overlap(x, y));
        }
        if (ac, x.end) < (bc, y.end) {
            i += 1
        } else {
            j += 1
        }
    }
    n
}
fn ratio(a: u64, b: u64) -> String {
    if b == 0 {
        "NA".into()
    } else {
        (a as f64 / b as f64).to_string()
    }
}
impl Plan {
    /// Execute on format-independent regions. Output is streamed in genomic order.
    pub fn execute(
        &self,
        regions: &[Region],
        mut annotations: impl Write,
        mut stats: impl Write,
    ) -> Result<()> {
        writeln!(
            annotations,
            "region_id\tchromosome\tstart\tend\tbed_extra_yaml\tquery\tsource\tstatus\tfeature_type\tfeature_id\tfeature_start\tfeature_end\tgene_name\ttranscript_id\tstrand\toverlap_bp\tregion_overlap_fraction\tfeature_overlap_fraction\tdistance\tdistance_to_tss\tmetadata_yaml"
        )?;
        writeln!(stats, "query\tgroup\tmetric\tvalue")?;
        let mut input = Vec::new();
        let mut unresolved = BTreeMap::new();
        let mut unresolved_indices = Vec::new();
        for (i, r) in regions.iter().enumerate() {
            if r.block.start >= r.block.end {
                bail!("invalid region {}", r.id)
            }
            if let Some(&c) = self.chromosomes.get(&r.chromosome) {
                if self.lengths.get(&c).is_some_and(|&len| r.block.end > len) {
                    bail!("region {} exceeds chromosome length", r.id)
                }
                input.push((c, r.block, i))
            } else {
                *unresolved.entry(r.chromosome.clone()).or_insert(0) += 1;
                unresolved_indices.push(i);
            }
        }
        report_unresolved("input BED", &unresolved, input.len())?;
        input.sort_by_key(|(c, b, i)| (*c, b.start, b.end, *i));
        let a = union(input.iter().map(|(c, b, _)| (*c, *b)).collect());
        let ac = coverage(&a);
        for (q, p) in self.grammar.queries.iter().zip(&self.queries) {
            let rel = relation(q.relation.kind())?;
            let fs = &p.features;
            let mut groups: BTreeMap<Vec<String>, Vec<usize>> = BTreeMap::new();
            let group = |f: &Feature| -> Vec<String> {
                q.summarize
                    .as_ref()
                    .map(|s| {
                        s.group_by
                            .iter()
                            .map(|k| {
                                if k == "feature_type" {
                                    f.kind.clone()
                                } else {
                                    f.metadata[k].clone()
                                }
                            })
                            .collect()
                    })
                    .unwrap_or_default()
            };
            if q.summarize.is_some() {
                for (j, f) in fs.iter().enumerate() {
                    groups.entry(group(f)).or_default().push(j)
                }
            }
            let mut matched_inputs: BTreeMap<Vec<String>, BTreeSet<usize>> = BTreeMap::new();
            let mut matched_refs = BTreeSet::new();
            let mut active = Vec::<usize>::new();
            let mut cursor = 0;
            for &(chr, b, i) in &input {
                let r = &regions[i];
                let d = q.relation.distance();
                let lo = b.start.saturating_sub(d);
                let hi = b.end.saturating_add(d);
                active.retain(|&j| fs[j].chr == chr && fs[j].block.end >= lo);
                while cursor < fs.len() && (fs[cursor].chr, fs[cursor].block.start) <= (chr, hi) {
                    if fs[cursor].chr == chr && fs[cursor].block.end >= lo {
                        active.push(cursor)
                    }
                    cursor += 1
                }
                let extra = serde_yaml::to_string(&r.extra)?
                    .replace('\n', "\\n")
                    .replace('\t', "\\t");
                let prefix = format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    r.id,
                    r.chromosome,
                    b.start,
                    b.end,
                    extra,
                    q.name,
                    q.source.as_deref().unwrap_or("gencode")
                );
                let mut found = false;
                for &j in &active {
                    let f = &fs[j];
                    if !rel.matches(b, f.block, &q.relation) {
                        continue;
                    }
                    found = true;
                    let n = overlap(b, f.block);
                    if q.summarize.is_some() {
                        matched_inputs.entry(group(f)).or_default().insert(i);
                        matched_refs.insert(j);
                    }
                    let tss = f
                        .tss
                        .map(|t| {
                            {
                                let delta = if t < b.start {
                                    i64::from(b.start) - i64::from(t)
                                } else if t >= b.end {
                                    i64::from(b.end - 1) - i64::from(t)
                                } else {
                                    0
                                };
                                if f.strand == Strand::Minus {
                                    -delta
                                } else {
                                    delta
                                }
                            }
                            .to_string()
                        })
                        .unwrap_or_default();
                    let metadata = serde_yaml::to_string(&f.metadata)?
                        .replace('\n', "\\n")
                        .replace('\t', "\\t");
                    writeln!(
                        annotations,
                        "{prefix}\tmatched\t{}\t{}\t{}\t{}\t{}\t{}\t{:?}\t{}\t{}\t{}\t{}\t{}\t{}",
                        f.kind,
                        f.id.replace('\t', "\\t"),
                        f.block.start,
                        f.block.end,
                        f.gene,
                        f.tx,
                        f.strand,
                        n,
                        ratio(n.into(), b.len().into()),
                        ratio(n.into(), f.block.len().into()),
                        distance(b, f.block),
                        tss,
                        metadata
                    )?;
                }
                if !found {
                    writeln!(annotations, "{prefix}\tno_match{}", "\t".repeat(13))?;
                }
            }
            for &i in &unresolved_indices {
                let r = &regions[i];
                let extra = serde_yaml::to_string(&r.extra)?.replace('\n', "\\n").replace('\t', "\\t");
                writeln!(annotations, "{}\t{}\t{}\t{}\t{}\t{}\t{}\tunknown_chromosome{}",
                    r.id, r.chromosome, r.block.start, r.block.end, extra, q.name,
                    q.source.as_deref().unwrap_or("gencode"), "\t".repeat(13))?;
            }
            if let Some(s) = &q.summarize {
                for (g, ids) in groups {
                    let bu = union(ids.iter().map(|&j| (fs[j].chr, fs[j].block)).collect());
                    let bc = coverage(&bu);
                    let ix = intersection(&a, &bu);
                    let im = matched_inputs.get(&g).map_or(0, |x| x.len()) as u64;
                    let rm = ids.iter().filter(|j| matched_refs.contains(*j)).count() as u64;
                    let ni = input.len() as u64;
                    let nr = ids.len() as u64;
                    let label = serde_yaml::to_string(&g)?.replace('\n', "\\n");
                    for m in &s.metrics {
                        let v = metric(m)?.calculate(&MetricContext {
                            ni,
                            nr,
                            im,
                            rm,
                            ac,
                            bc,
                            ix,
                            background: s.background_bp,
                        })?;
                        writeln!(stats, "{}\t{}\t{}\t{}", q.name, label, m, v)?;
                    }
                }
                if !unresolved.is_empty() || !p.unresolved.is_empty() {
                    writeln!(stats, "{}\t[]\tinput_excluded_unknown_chromosome\t{}", q.name, unresolved_indices.len())?;
                    writeln!(stats, "{}\t[]\treference_excluded_unknown_chromosome\t{}", q.name, p.unresolved.values().sum::<usize>())?;
                }
            }
        }
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn unknown_chromosomes_are_reported_and_excluded() {
        let grammar: Grammar = serde_yaml::from_str("version: 1\nqueries:\n  - name: comparison\n    feature: gene\n    summarize:\n      metrics: [input_count, intersection_bp, jaccard]\n").unwrap();
        let plan = Plan {
            grammar,
            queries: vec![PreparedQuery {
                features: vec![feature(0, RefBlock::new(100, 200), "gene", "G1".into())],
                unresolved: BTreeMap::from([("GL000208.1".into(), 2)]),
            }],
            chromosomes: [("chr1".into(), 0)].into_iter().collect(),
            lengths: BTreeMap::new(),
        };
        let regions = vec![
            Region { chromosome: "chr1".into(), block: RefBlock::new(100, 200), id: "known".into(), extra: vec![] },
            Region { chromosome: "GL000208.1".into(), block: RefBlock::new(100, 200), id: "unknown".into(), extra: vec!["signal".into()] },
        ];
        let (mut rows, mut stats) = (Vec::new(), Vec::new());
        plan.execute(&regions, &mut rows, &mut stats).unwrap();
        let rows = String::from_utf8(rows).unwrap();
        let stats = String::from_utf8(stats).unwrap();
        assert!(rows.lines().any(|r| r.starts_with("known\t") && r.contains("\tmatched\tgene\tG1\t")), "{rows}");
        assert!(rows.lines().any(|r| r.starts_with("unknown\t") && r.contains("signal") && r.contains("\tunknown_chromosome\t")), "{rows}");
        for expected in ["input_count\t1", "intersection_bp\t100", "jaccard\t1", "input_excluded_unknown_chromosome\t1", "reference_excluded_unknown_chromosome\t2"] {
            assert!(stats.lines().any(|r| r.ends_with(expected)), "missing {expected}: {stats}");
        }
        assert!(plan.execute(&regions[1..], Vec::new(), Vec::new()).unwrap_err().to_string().contains("no regions on recognized chromosomes"));
    }
    #[test]
    fn union_and_intersection() {
        let a = union(vec![(0, RefBlock::new(0, 10)), (0, RefBlock::new(5, 15))]);
        let b = union(vec![(0, RefBlock::new(10, 20)), (1, RefBlock::new(0, 10))]);
        assert_eq!(coverage(&a), 15);
        assert_eq!(intersection(&a, &b), 5);
        assert_eq!(overlap(RefBlock::new(0, 5), RefBlock::new(5, 10)), 0);
    }
    #[test]
    fn default_grammar() {
        let g: Grammar = serde_yaml::from_str(DEFAULT).unwrap();
        assert_eq!(g.version, 1);
        assert_eq!(g.queries[0].parameters.upstream, 3000);
    }
}

// Presets compose registered operations; their descriptions are generated at export.
const PRESETS: &[(&str, &str, &str)] = &[
    (DEFAULT_PRESET, "Overlap with genes, transcripts, exons, introns, CDS, UTRs, promoters, downstream regions, TSS and TES", DEFAULT),
    ("nearby-genes", "Genes within 100 kb", "version: 1\nqueries:\n  - name: nearby_genes\n    feature: gene\n    relation: {type: nearby, distance: 100000}\n"),
    ("enhancer-annotation", "FANTOM5 enhancers", "version: 1\nqueries:\n  - name: enhancers\n    source: fantom5\n    feature: enhancer\n"),
    ("tf-binding", "ENCODE4 CTCF peaks; edit factor as needed", "version: 1\nqueries:\n  - name: binding\n    source: encode4\n    feature: rpeak\n    filter: {factor: CTCF}\n"),
    ("peak-comparison", "Compare against a custom BED; edit path and assembly", "version: 1\nsources:\n  published:\n    path: reference.bed\n    assembly: hg38\nqueries:\n  - name: comparison\n    source: published\n    feature: peak\n    summarize:\n      metrics: [intersection_bp, jaccard, dice]\n"),
    ("overlap-statistics", "Gene overlap and coverage statistics", "version: 1\nqueries:\n  - name: gene_overlap\n    feature: gene\n    summarize:\n      metrics: [input_count, reference_count, input_matched_fraction, intersection_bp, jaccard, dice]\n"),
];

pub fn list_presets() -> String {
    PRESETS.iter().map(|(name, description, _)| format!("{name}{}: {description}\n", if *name == DEFAULT_PRESET { " (default)" } else { "" })).collect()
}

pub fn export_preset(name: &str, documented: bool) -> Result<String> {
    let name = if name == "default" { DEFAULT_PRESET } else { name };
    let (_, _, yaml) = PRESETS.iter().find(|(n, _, _)| *n == name)
        .with_context(|| format!("Unknown preset '{name}'; use ommverse grammar export --list"))?;
    let grammar: Grammar = serde_yaml::from_str(yaml)?;
    let mut text = String::new();
    if documented {
        let mut operations = BTreeSet::new();
        for q in &grammar.queries {
            for k in q.feature.names() { operations.insert(("feature", k)); }
            operations.insert(("relation", q.relation.kind()));
            if let Some(summary) = &q.summarize {
                for m in &summary.metrics { operations.insert(("metric", m.as_str())); }
            }
        }
        for (category, operation) in operations {
            for line in describe(Some(category), Some(operation))?.lines() {
                text.push_str("# ");
                text.push_str(line);
                text.push('\n');
            }
        }
    }
    text.push_str(yaml);
    Ok(text)
}

#[cfg(test)]
mod preset_tests {
    use super::*;
    #[test]
    fn default_preset_is_shared_with_execution() {
        assert_eq!(export_preset(DEFAULT_PRESET, false).unwrap(), DEFAULT);
        assert_eq!(export_preset("default", false).unwrap(), DEFAULT);
        assert_eq!(list_presets().matches("(default)").count(), 1);
        let grammar: Grammar = serde_yaml::from_str(DEFAULT).unwrap();
        let features = grammar.queries[0].feature.names();
        assert!(features.contains(&"tss"));
        assert!(features.contains(&"tes"));
    }

    #[test]
    fn exported_presets_parse_and_use_registered_operations() {
        for (name, _, _) in PRESETS {
            for documented in [false, true] {
                let g: Grammar = serde_yaml::from_str(&export_preset(name, documented).unwrap()).unwrap();
                for q in &g.queries {
                    for k in q.feature.names() { feature_keyword(k).unwrap().validate(q, &g).unwrap(); }
                    let rel = relation(q.relation.kind()).unwrap();
                    if let Some(s) = &q.summarize {
                        assert!(rel.supports_summary());
                        for m in &s.metrics { metric(m).unwrap().validate(s).unwrap(); }
                    }
                }
            }
        }
    }
}
