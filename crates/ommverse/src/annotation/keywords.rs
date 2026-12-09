#![allow(unused_variables)]
//! Registered operations: documentation, validation and execution share these definitions.
use super::*;
pub(super) trait GrammarKeyword {
    fn name(&self) -> &'static str;
    fn description(&self) -> &'static str;
    fn example(&self) -> String;
}
pub(super) trait RelationKeyword: GrammarKeyword {
    fn matches(&self, a: RefBlock, b: RefBlock, r: &Relation) -> bool;
    fn supports_summary(&self) -> bool;
}
pub(super) trait MetricKeyword: GrammarKeyword {
    fn validate(&self, s: &Summary) -> Result<()>;
    fn calculate(&self, c: &MetricContext) -> Result<String>;
}
pub(super) trait FeatureKeyword: GrammarKeyword {
    fn validate(&self, q: &Query, g: &Grammar) -> Result<()>;
    fn load(
        &self,
        omm: &Ommverse,
        q: &Query,
        grammar: &Grammar,
        base: &Path,
        offline: bool,
        yes: bool,
        chromosomes: &std::collections::HashMap<String, usize>,
        fs: &mut Vec<Feature>,
        unresolved: &mut BTreeMap<String, usize>,
    ) -> Result<()>;
}
struct RelationOp {
    name: &'static str,
    doc: &'static str,
    run: fn(RefBlock, RefBlock, &Relation) -> bool,
    summary: bool,
}
struct MetricOp {
    name: &'static str,
    doc: &'static str,
    run: fn(&MetricContext) -> Result<String>,
    background: bool,
}
struct FeatureOp {
    name: &'static str,
    doc: &'static str,
    source: &'static str,
    run: fn(
        &str,
        &Ommverse,
        &Query,
        &Grammar,
        &Path,
        bool,
        bool,
        &std::collections::HashMap<String, usize>,
        &mut Vec<Feature>,
        &mut BTreeMap<String, usize>,
    ) -> Result<()>,
}
impl GrammarKeyword for RelationOp {
    fn name(&self) -> &'static str {
        self.name
    }
    fn description(&self) -> &'static str {
        self.doc
    }
    fn example(&self) -> String {
        if self.name == "nearby" {
            "relation: {type: nearby, distance: 100000}".into()
        } else {
            format!("relation: {}", self.name)
        }
    }
}
impl GrammarKeyword for MetricOp {
    fn name(&self) -> &'static str {
        self.name
    }
    fn description(&self) -> &'static str {
        self.doc
    }
    fn example(&self) -> String {
        format!(
            "summarize:\n  metrics: [{}]{}",
            self.name,
            if self.background {
                "\n  background_bp: 1000000"
            } else {
                ""
            }
        )
    }
}
impl GrammarKeyword for FeatureOp {
    fn name(&self) -> &'static str {
        self.name
    }
    fn description(&self) -> &'static str {
        self.doc
    }
    fn example(&self) -> String {
        format!(
            "source: {}\nfeature: {}{}",
            if self.source == "custom" {
                "published"
            } else {
                self.source
            },
            self.name,
            if self.name == "rpeak" {
                "\nfilter: {factor: CTCF}"
            } else {
                ""
            }
        )
    }
}
impl RelationKeyword for RelationOp {
    fn matches(&self, a: RefBlock, b: RefBlock, r: &Relation) -> bool {
        (self.run)(a, b, r)
    }
    fn supports_summary(&self) -> bool {
        self.summary
    }
}
impl MetricKeyword for MetricOp {
    fn validate(&self, s: &Summary) -> Result<()> {
        if self.background && s.background_bp.unwrap_or(0) == 0 {
            bail!("{} requires positive background_bp", self.name)
        }
        Ok(())
    }
    fn calculate(&self, c: &MetricContext) -> Result<String> {
        (self.run)(c)
    }
}
impl FeatureKeyword for FeatureOp {
    fn validate(&self, q: &Query, g: &Grammar) -> Result<()> {
        let source = q.source.as_deref().unwrap_or("gencode");
        if !(if self.source == "custom" {
            g.sources.contains_key(source)
        } else {
            source == self.source
        }) {
            bail!(
                "{}: unsupported source/feature {}/{}",
                q.name,
                source,
                self.name
            )
        }
        if self.name == "rpeak" && !q.filter.contains_key("factor") {
            bail!("rpeak requires factor filter")
        }
        Ok(())
    }
    fn load(
        &self,
        omm: &Ommverse,
        q: &Query,
        g: &Grammar,
        base: &Path,
        offline: bool,
        yes: bool,
        chromosomes: &std::collections::HashMap<String, usize>,
        fs: &mut Vec<Feature>,
        unresolved: &mut BTreeMap<String, usize>,
    ) -> Result<()> {
        (self.run)(self.name, omm, q, g, base, offline, yes, chromosomes, fs, unresolved)
    }
}
pub(super) struct MetricContext {
    pub ni: u64,
    pub nr: u64,
    pub im: u64,
    pub rm: u64,
    pub ac: u64,
    pub bc: u64,
    pub ix: u64,
    pub background: Option<u64>,
}
static RELATIONS: &[RelationOp] = &[
    RelationOp {
        name: "overlap",
        doc: "At least one shared base; half-open intervals.",
        run: |a, b, r| a.overlaps(b),
        summary: true,
    },
    RelationOp {
        name: "contains",
        doc: "Input contains the complete reference feature.",
        run: |a, b, r| a.contains(b),
        summary: false,
    },
    RelationOp {
        name: "within",
        doc: "Reference feature contains the complete input.",
        run: |a, b, r| b.contains(a),
        summary: false,
    },
    RelationOp {
        name: "exact",
        doc: "Identical interval boundaries.",
        run: |a, b, r| a == b,
        summary: false,
    },
    RelationOp {
        name: "nearby",
        doc: "Boundary gap at most distance bp; default distance 0.",
        run: |a, b, r| distance(a, b) <= r.distance(),
        summary: false,
    },
];
static METRICS: &[MetricOp] = &[
    MetricOp {
        name: "input_count",
        doc: "Number of input intervals. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(c.ni.to_string()),
    },
    MetricOp {
        name: "reference_count",
        doc: "Number of selected reference intervals. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(c.nr.to_string()),
    },
    MetricOp {
        name: "input_matched_count",
        doc: "Input intervals with at least one match. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(c.im.to_string()),
    },
    MetricOp {
        name: "reference_matched_count",
        doc: "Reference intervals with at least one match. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(c.rm.to_string()),
    },
    MetricOp {
        name: "input_matched_fraction",
        doc: "Matched input count / input count. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(ratio(c.im, c.ni)),
    },
    MetricOp {
        name: "reference_matched_fraction",
        doc: "Matched reference count / reference count. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(ratio(c.rm, c.nr)),
    },
    MetricOp {
        name: "input_coverage_bp",
        doc: "Union of input intervals in bp. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(c.ac.to_string()),
    },
    MetricOp {
        name: "reference_coverage_bp",
        doc: "Union of reference intervals in bp. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(c.bc.to_string()),
    },
    MetricOp {
        name: "intersection_bp",
        doc: "Intersection of merged sets in bp. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(c.ix.to_string()),
    },
    MetricOp {
        name: "input_coverage_fraction",
        doc: "Intersection / input union coverage. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(ratio(c.ix, c.ac)),
    },
    MetricOp {
        name: "reference_coverage_fraction",
        doc: "Intersection / reference union coverage. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(ratio(c.ix, c.bc)),
    },
    MetricOp {
        name: "jaccard",
        doc: "Intersection / union of both sets. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(ratio(c.ix, c.ac + c.bc - c.ix)),
    },
    MetricOp {
        name: "dice",
        doc: "Twice intersection / sum of set coverages. Zero denominators yield NA.",
        background: false,
        run: |c| Ok(ratio(2 * c.ix, c.ac + c.bc)),
    },
    MetricOp {
        name: "fold_enrichment",
        doc: "Observed / uniform expected overlap; explicit eligible background_bp required. Zero denominators yield NA.",
        background: true,
        run: |c| {
            Ok({
                let bg = c.background.context("missing background_bp")?;
                if c.ac + c.bc - c.ix > bg {
                    bail!("background smaller than union of compared sets")
                }
                if c.ac == 0 || c.bc == 0 {
                    "NA".into()
                } else {
                    (c.ix as f64 * bg as f64 / (c.ac as f64 * c.bc as f64)).to_string()
                }
            })
        },
    },
];
static FEATURES: &[FeatureOp] = &[
    FeatureOp {
        name: "gene",
        source: "gencode",
        doc: "Gene span across transcripts",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for g in &omm.splice.genes {
                    let mut spans = BTreeMap::<usize, (u32, u32)>::new();
                    for &id in g.transcript_ids() {
                        let t = &omm.splice.transcripts[id];
                        if let Some((s, e)) = t.span() {
                            spans
                                .entry(t.chr_id)
                                .and_modify(|x| {
                                    x.0 = x.0.min(s);
                                    x.1 = x.1.max(e)
                                })
                                .or_insert((s, e));
                        }
                    }
                    for (chr, (s, e)) in spans {
                        let mut f =
                            feature(chr, RefBlock::new(s, e), kind, format!("gene:{}", g.id));
                        f.gene = g.primary_name().unwrap_or("").into();
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "transcript",
        source: "gencode",
        doc: "Transcript span",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for t in &omm.splice.transcripts {
                    for (i, b) in tx_blocks(t, kind, &q.parameters).into_iter().enumerate() {
                        let mut f = feature(t.chr_id, b, kind, format!("{}:{}:{}", kind, t.id, i));
                        f.gene = omm.splice.genes[t.gene_id]
                            .primary_name()
                            .unwrap_or("")
                            .into();
                        f.tx = t.primary_name().unwrap_or("").into();
                        f.strand = t.strand;
                        f.tss = t.span().and_then(|(s, e)| match t.strand {
                            Strand::Plus => Some(s),
                            Strand::Minus => Some(e - 1),
                            _ => None,
                        });
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "exon",
        source: "gencode",
        doc: "Individual transcript exons",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for t in &omm.splice.transcripts {
                    for (i, b) in tx_blocks(t, kind, &q.parameters).into_iter().enumerate() {
                        let mut f = feature(t.chr_id, b, kind, format!("{}:{}:{}", kind, t.id, i));
                        f.gene = omm.splice.genes[t.gene_id]
                            .primary_name()
                            .unwrap_or("")
                            .into();
                        f.tx = t.primary_name().unwrap_or("").into();
                        f.strand = t.strand;
                        f.tss = t.span().and_then(|(s, e)| match t.strand {
                            Strand::Plus => Some(s),
                            Strand::Minus => Some(e - 1),
                            _ => None,
                        });
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "intron",
        source: "gencode",
        doc: "Gaps between consecutive exons",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for t in &omm.splice.transcripts {
                    for (i, b) in tx_blocks(t, kind, &q.parameters).into_iter().enumerate() {
                        let mut f = feature(t.chr_id, b, kind, format!("{}:{}:{}", kind, t.id, i));
                        f.gene = omm.splice.genes[t.gene_id]
                            .primary_name()
                            .unwrap_or("")
                            .into();
                        f.tx = t.primary_name().unwrap_or("").into();
                        f.strand = t.strand;
                        f.tss = t.span().and_then(|(s, e)| match t.strand {
                            Strand::Plus => Some(s),
                            Strand::Minus => Some(e - 1),
                            _ => None,
                        });
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "cds",
        source: "gencode",
        doc: "Exonic coding sequence",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for t in &omm.splice.transcripts {
                    for (i, b) in tx_blocks(t, kind, &q.parameters).into_iter().enumerate() {
                        let mut f = feature(t.chr_id, b, kind, format!("{}:{}:{}", kind, t.id, i));
                        f.gene = omm.splice.genes[t.gene_id]
                            .primary_name()
                            .unwrap_or("")
                            .into();
                        f.tx = t.primary_name().unwrap_or("").into();
                        f.strand = t.strand;
                        f.tss = t.span().and_then(|(s, e)| match t.strand {
                            Strand::Plus => Some(s),
                            Strand::Minus => Some(e - 1),
                            _ => None,
                        });
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "utr",
        source: "gencode",
        doc: "Exonic sequence outside coding span",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for t in &omm.splice.transcripts {
                    for (i, b) in tx_blocks(t, kind, &q.parameters).into_iter().enumerate() {
                        let mut f = feature(t.chr_id, b, kind, format!("{}:{}:{}", kind, t.id, i));
                        f.gene = omm.splice.genes[t.gene_id]
                            .primary_name()
                            .unwrap_or("")
                            .into();
                        f.tx = t.primary_name().unwrap_or("").into();
                        f.strand = t.strand;
                        f.tss = t.span().and_then(|(s, e)| match t.strand {
                            Strand::Plus => Some(s),
                            Strand::Minus => Some(e - 1),
                            _ => None,
                        });
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "promoter",
        source: "gencode",
        doc: "Strand-aware TSS window; parameters upstream=3000, downstream=100",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for t in &omm.splice.transcripts {
                    for (i, b) in tx_blocks(t, kind, &q.parameters).into_iter().enumerate() {
                        let mut f = feature(t.chr_id, b, kind, format!("{}:{}:{}", kind, t.id, i));
                        f.gene = omm.splice.genes[t.gene_id]
                            .primary_name()
                            .unwrap_or("")
                            .into();
                        f.tx = t.primary_name().unwrap_or("").into();
                        f.strand = t.strand;
                        f.tss = t.span().and_then(|(s, e)| match t.strand {
                            Strand::Plus => Some(s),
                            Strand::Minus => Some(e - 1),
                            _ => None,
                        });
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "downstream",
        source: "gencode",
        doc: "Strand-aware transcript end window; gene_downstream=1000",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for t in &omm.splice.transcripts {
                    for (i, b) in tx_blocks(t, kind, &q.parameters).into_iter().enumerate() {
                        let mut f = feature(t.chr_id, b, kind, format!("{}:{}:{}", kind, t.id, i));
                        f.gene = omm.splice.genes[t.gene_id]
                            .primary_name()
                            .unwrap_or("")
                            .into();
                        f.tx = t.primary_name().unwrap_or("").into();
                        f.strand = t.strand;
                        f.tss = t.span().and_then(|(s, e)| match t.strand {
                            Strand::Plus => Some(s),
                            Strand::Minus => Some(e - 1),
                            _ => None,
                        });
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "tss",
        source: "gencode",
        doc: "Single transcription start base",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for t in &omm.splice.transcripts {
                    for (i, b) in tx_blocks(t, kind, &q.parameters).into_iter().enumerate() {
                        let mut f = feature(t.chr_id, b, kind, format!("{}:{}:{}", kind, t.id, i));
                        f.gene = omm.splice.genes[t.gene_id]
                            .primary_name()
                            .unwrap_or("")
                            .into();
                        f.tx = t.primary_name().unwrap_or("").into();
                        f.strand = t.strand;
                        f.tss = t.span().and_then(|(s, e)| match t.strand {
                            Strand::Plus => Some(s),
                            Strand::Minus => Some(e - 1),
                            _ => None,
                        });
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "tes",
        source: "gencode",
        doc: "Single transcription end base",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for t in &omm.splice.transcripts {
                    for (i, b) in tx_blocks(t, kind, &q.parameters).into_iter().enumerate() {
                        let mut f = feature(t.chr_id, b, kind, format!("{}:{}:{}", kind, t.id, i));
                        f.gene = omm.splice.genes[t.gene_id]
                            .primary_name()
                            .unwrap_or("")
                            .into();
                        f.tx = t.primary_name().unwrap_or("").into();
                        f.strand = t.strand;
                        f.tss = t.span().and_then(|(s, e)| match t.strand {
                            Strand::Plus => Some(s),
                            Strand::Minus => Some(e - 1),
                            _ => None,
                        });
                        fs.push(f)
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "enhancer",
        source: "fantom5",
        doc: "FANTOM5 enhancer regions",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for x in &omm.chromatin {
                    if let Some(&chr) = chromosomes.get(&x.chromosome) {
                        fs.push(feature(chr, x.region, kind, x.name.clone()))
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "protein_binding",
        source: "encode4",
        doc: "Compact ENCODE4 binding union",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                for (i, x) in omm.protein_binding.regions.iter().enumerate() {
                    if let Some(&chr) =
                        chromosomes.get(&omm.protein_binding.chromosomes[x.chromosome_id as usize])
                    {
                        fs.push(feature(chr, x.region, kind, format!("union:{i}")))
                    }
                }
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "rpeak",
        source: "encode4",
        doc: "Cached ENCODE4 representative peaks; requires factor equality filter",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                if !q.filter.contains_key("factor") {
                    bail!("rpeak currently requires a factor filter to bound memory")
                }
                let path = crate::sources::encode4::prepare_query_resource(omm, offline, yes)?;
                crate::read_all_bigbed(&path, |chrom, s, e, rest| {
                    if let Some(&chr) = chromosomes.get(chrom) {
                        let mut f = feature(
                            chr,
                            RefBlock::new(s, e),
                            kind,
                            format!("{chrom}:{s}-{e}:{rest}"),
                        );
                        f.metadata.insert("raw".into(), rest.into());
                        if let Some(factor) = q.filter.get("factor") {
                            if !rest.split('\t').any(|v| v == factor) {
                                return Ok(());
                            }
                            f.metadata.insert("factor".into(), factor.clone());
                        }
                        fs.push(f)
                    }
                    Ok(())
                })?;
            };
            Ok(())
        },
    },
    FeatureOp {
        name: "peak",
        source: "custom",
        doc: "User BED track declared in sources with path, assembly and metadata",
        run: |kind, omm, q, grammar, base, offline, yes, chromosomes, fs, unresolved| {
            let source = q.source.as_deref().unwrap_or("gencode");
            {
                let track = &grammar.sources[source];
                if track.assembly != omm.assembly {
                    bail!("track {source}: assembly mismatch")
                }
                let mut missing = BTreeMap::new();
                let mut resolved = 0;
                for r in read_bed(&base.join(&track.path))? {
                    let Some(&chr) = chromosomes.get(&r.chromosome) else {
                        *missing.entry(r.chromosome).or_insert(0) += 1;
                        continue;
                    };
                    resolved += 1;
                    let mut f = feature(chr, r.block, kind, r.id);
                    f.metadata = track.metadata.clone();
                    fs.push(f)
                }
                report_unresolved(&format!("track {source}"), &missing, resolved)?;
                for (chromosome, count) in missing {
                    *unresolved.entry(chromosome).or_insert(0) += count;
                }
            };
            Ok(())
        },
    },
];
pub(super) fn relation(name: &str) -> Result<&'static dyn RelationKeyword> {
    RELATIONS
        .iter()
        .find(|x| x.name() == name)
        .map(|x| x as &dyn RelationKeyword)
        .with_context(|| format!("unsupported relation {name}"))
}
pub(super) fn metric(name: &str) -> Result<&'static dyn MetricKeyword> {
    METRICS
        .iter()
        .find(|x| x.name() == name)
        .map(|x| x as &dyn MetricKeyword)
        .with_context(|| format!("unsupported metric {name}"))
}
pub(super) fn feature_keyword(name: &str) -> Result<&'static dyn FeatureKeyword> {
    FEATURES
        .iter()
        .find(|x| x.name() == name)
        .map(|x| x as &dyn FeatureKeyword)
        .with_context(|| format!("unsupported feature {name}"))
}
pub(super) fn describe(category: Option<&str>, name: Option<&str>) -> Result<String> {
    let mut out = String::new();
    if category.is_none() {
        out.push_str("OQG v1: version, sources and queries. Each query selects feature(s), source, relation, parameters, equality filter and optional summarize (metrics, group_by, background_bp).\nUse grammar describe <feature|relation|metric> [name] for details.\n");
    }
    let mut found = false;
    for (cat, ops) in [
        (
            "feature",
            FEATURES
                .iter()
                .map(|x| x as &dyn GrammarKeyword)
                .collect::<Vec<_>>(),
        ),
        (
            "relation",
            RELATIONS.iter().map(|x| x as &dyn GrammarKeyword).collect(),
        ),
        (
            "metric",
            METRICS.iter().map(|x| x as &dyn GrammarKeyword).collect(),
        ),
    ] {
        if category.is_some_and(|c| c != cat) {
            continue;
        }
        for op in ops {
            if name.is_some_and(|n| n != op.name()) {
                continue;
            }
            found = true;
            out.push_str(&format!("{} {}: {}\n", cat, op.name(), op.description()));
            if name.is_some() {
                out.push_str(&format!("Example:\n{}\n", op.example()));
            }
        }
    }
    if !found {
        bail!("unknown grammar category or operation")
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn registered_metrics_are_discoverable_and_executable() {
        let c = MetricContext {
            ni: 2,
            nr: 2,
            im: 1,
            rm: 1,
            ac: 10,
            bc: 10,
            ix: 5,
            background: Some(100),
        };
        for op in METRICS {
            assert!(
                describe(Some("metric"), Some(op.name()))
                    .unwrap()
                    .contains(op.description())
            );
            assert!(op.calculate(&c).is_ok());
        }
        assert_eq!(
            metric("jaccard").unwrap().calculate(&c).unwrap(),
            (1.0_f64 / 3.0).to_string()
        );
        assert!(metric("unknown").is_err());
    }
    #[test]
    fn registered_relations_and_features_are_discoverable() {
        for op in FEATURES {
            assert!(describe(Some("feature"), Some(op.name())).is_ok());
        }
        for op in RELATIONS {
            assert!(describe(Some("relation"), Some(op.name())).is_ok());
        }
        assert!(describe(Some("feature"), Some("unknown")).is_err());
    }
}

#[cfg(test)]
mod biological_fixture_tests {
    use super::*;

    fn execute(fixture: &crate::TestCase, yaml: &str, bed: &Path) -> (String, String) {
        let grammar = serde_yaml::from_str(yaml).expect("parse fixture grammar");
        let plan = Plan::prepare(&fixture.ommverse, grammar, &fixture.root, true, false)
            .unwrap_or_else(|e| panic!("preflight failed for {yaml}: {e:#}"));
        let regions = read_bed(bed).expect("read fixture BED");
        let (mut rows, mut stats) = (Vec::new(), Vec::new());
        plan.execute(&regions, &mut rows, &mut stats)
            .unwrap_or_else(|e| panic!("execution failed for {yaml}: {e:#}"));
        (String::from_utf8(rows).unwrap(), String::from_utf8(stats).unwrap())
    }

    #[test]
    fn every_feature_has_expected_coordinates() {
        let fixture = crate::test_case().unwrap();
        let bed = fixture.root.join("whole.bed");
        std::fs::write(&bed, "chr1\t0\t10000\n").unwrap();
        for op in FEATURES {
            let expected: &[(u32, u32)] = match op.name() {
                "gene" | "transcript" => &[(100, 200), (5000, 5100)],
                "exon" => &[(100, 130), (160, 200), (5000, 5030), (5060, 5100)],
                "intron" => &[(130, 160), (5030, 5060)],
                "cds" => &[(106, 130), (160, 190), (5006, 5030), (5060, 5090)],
                "utr" => &[(100, 106), (190, 200), (5000, 5006), (5090, 5100)],
                "promoter" => &[(90, 103), (5097, 5110)],
                "downstream" => &[(200, 210), (4990, 5000)],
                "tss" => &[(100, 101), (5099, 5100)],
                "tes" => &[(199, 200), (5000, 5001)],
                "enhancer" | "peak" => &[(150, 250)],
                "protein_binding" | "rpeak" => &[(150, 250), (300, 350)],
                name => panic!("Missing biological feature expectations for {name}"),
            };
            let source = if op.name() == "peak" { "published" } else { op.source };
            let filter = if op.name() == "rpeak" { "    filter: {factor: CTCF}\n" } else { "" };
            let yaml = format!("version: 1\nsources:\n  published: {{path: reference.bed, assembly: hg38}}\nqueries:\n  - name: test\n    source: {source}\n    feature: {}\n    parameters: {{upstream: 10, downstream: 3, gene_downstream: 10}}\n{filter}", op.name());
            let (rows, _) = execute(&fixture, &yaml, &bed);
            let mut observed = rows.lines().skip(1).map(|line| {
                let f: Vec<_> = line.split('\t').collect();
                assert_eq!(f[7], "matched", "{}: {line}", op.name());
                assert_eq!(f[8], op.name());
                (f[10].parse::<u32>().unwrap(), f[11].parse::<u32>().unwrap())
            }).collect::<Vec<_>>();
            observed.sort_unstable();
            assert_eq!(observed, expected, "{}: {rows}", op.name());
        }
    }

    #[test]
    fn every_relation_has_expected_matches() {
        let fixture = crate::test_case().unwrap();
        let bed = fixture.root.join("relations.bed");
        std::fs::write(&bed, "chr1\t100\t200\nchr1\t150\t250\nchr1\t160\t170\nchr1\t140\t260\nchr1\t250\t260\nchr1\t261\t270\n").unwrap();
        for op in RELATIONS {
            let expected: &[&str] = match op.name() {
                "overlap" => &["region_1", "region_2", "region_3", "region_4"],
                "contains" => &["region_2", "region_4"],
                "within" => &["region_2", "region_3"],
                "exact" => &["region_2"],
                "nearby" => &["region_1", "region_2", "region_3", "region_4", "region_5"],
                name => panic!("Missing biological relation expectations for {name}"),
            };
            let yaml = format!("version: 1\nqueries:\n  - name: test\n    source: fantom5\n    feature: enhancer\n    relation: {}\n", op.name());
            let (rows, _) = execute(&fixture, &yaml, &bed);
            let mut observed: Vec<_> = rows.lines().skip(1).filter_map(|line| {
                let f: Vec<_> = line.split('\t').collect();
                (f[7] == "matched").then_some(f[0])
            }).collect();
            observed.sort_unstable();
            assert_eq!(observed, expected, "{}: {rows}", op.name());
        }
    }

    #[test]
    fn every_metric_has_independent_expected_value() {
        let fixture = crate::test_case().unwrap();
        for op in METRICS {
            let expected = match op.name() {
                "input_count" | "reference_count" | "input_matched_count" | "reference_matched_count" | "input_matched_fraction" | "reference_matched_fraction" => 1.0,
                "input_coverage_bp" | "reference_coverage_bp" => 100.0,
                "intersection_bp" => 50.0,
                "input_coverage_fraction" | "reference_coverage_fraction" | "dice" => 0.5,
                "jaccard" => 1.0 / 3.0,
                "fold_enrichment" => 5.0,
                name => panic!("Missing biological metric expectations for {name}"),
            };
            let yaml = format!("version: 1\nqueries:\n  - name: test\n    source: fantom5\n    feature: enhancer\n    summarize:\n      metrics: [{}]\n      background_bp: 1000\n", op.name());
            let (_, stats) = execute(&fixture, &yaml, &fixture.bed);
            let fields: Vec<_> = stats.lines().nth(1).unwrap().split('\t').collect();
            assert_eq!(fields[2], op.name());
            let observed: f64 = fields[3].parse().unwrap();
            assert!((observed - expected).abs() < 1e-10, "{}: expected {expected}, observed {observed}", op.name());
        }
    }

    #[test]
    fn every_exported_preset_executes_with_expected_evidence() {
        let fixture = crate::test_case().unwrap();
        let mut passed = 0;
        eprintln!("Testing exported OQG presets:");
        for (name, _, _) in super::super::PRESETS {
            eprintln!("  {name}: exporting and executing query");
            let expected: &[(&str, u32, u32)] = match *name {
                "gene-annotation" => &[("gene", 100, 200), ("transcript", 100, 200), ("exon", 100, 130), ("exon", 160, 200), ("intron", 130, 160), ("cds", 106, 130), ("cds", 160, 190), ("utr", 100, 106), ("utr", 190, 200), ("promoter", 0, 200), ("tss", 100, 101), ("tes", 199, 200)],
                "nearby-genes" => &[("gene", 100, 200), ("gene", 5000, 5100)],
                "enhancer-annotation" => &[("enhancer", 150, 250)],
                "tf-binding" => &[("rpeak", 150, 250)],
                "peak-comparison" => &[("peak", 150, 250)],
                "overlap-statistics" => &[("gene", 100, 200)],
                name => panic!("Missing biological preset expectations for {name}"),
            };
            let yaml = export_preset(name, true).unwrap();
            let (rows, stats) = execute(&fixture, &yaml, &fixture.bed);
            let mut observed: Vec<_> = rows.lines().skip(1).map(|line| {
                let f: Vec<_> = line.split('\t').collect();
                assert_eq!(f[7], "matched", "{name}: {line}");
                (f[8], f[10].parse::<u32>().unwrap(), f[11].parse::<u32>().unwrap())
            }).collect();
            observed.sort_unstable();
            let mut expected = expected.to_vec();
            expected.sort_unstable();
            assert_eq!(observed, expected, "{name}: {rows}");
            for (feature, start, end) in &observed {
                eprintln!("    verified {feature}: [{start}, {end})");
            }
            if *name == "peak-comparison" || *name == "overlap-statistics" {
                assert!(stats.lines().any(|line| line.ends_with("\tintersection_bp\t50")) == (*name == "peak-comparison"), "{name}: {stats}");
                if *name == "overlap-statistics" {
                    assert!(stats.lines().any(|line| line.ends_with("\tintersection_bp\t100")), "{stats}");
                }
            }
            if *name == "peak-comparison" {
                eprintln!("    verified intersection_bp = 50");
            } else if *name == "overlap-statistics" {
                eprintln!("    verified intersection_bp = 100");
            }
            passed += 1;
            eprintln!("  {name}: PASS");
        }
        assert_eq!(passed, super::super::PRESETS.len());
        eprintln!(
            "{passed}/{} presets passed biological evidence checks",
            super::super::PRESETS.len()
        );
    }
}
