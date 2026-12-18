//! Technology-independent AIRR summaries and conservative receptor matching.
use anyhow::{Context, Result, bail};
use clap::Parser;
use sc_primer::{Chemistry, PrimerDetector};
use std::{collections::{BTreeMap, BTreeSet}, fs::File, io::{BufRead, BufReader, Write}, path::{Path, PathBuf}};

#[derive(Debug, Parser)]
#[command(about = "Summarize AIRR receptors and optionally compare two datasets")]
pub(crate) struct Args {
    #[arg(long, required = true, num_args = 1..)] input: Vec<PathBuf>,
    #[arg(long, num_args = 1..)] compare: Vec<PathBuf>,
    /// Resolve numeric cell identifiers using this chemistry when necessary.
    #[arg(long, value_enum)] chemistry: Option<Chemistry>,
    /// Print up to this many diagnostic cells per locus and problem type.
    #[arg(long, default_value_t = 0, requires = "compare")] examples: usize,
}
#[derive(Debug)]
struct Call { cell: String, numeric: Option<u64>, locus: String, genes: [String;4], nt: String, aa: String, productive: Option<bool>, umi: Option<u64> }
fn barcode(s: &str) -> String {
    if let Some((seq, "1")) = s.rsplit_once('-') {
        if seq.bytes().all(|b| matches!(b,b'A'|b'C'|b'G'|b'T')) { return seq.into(); }
    }
    s.into()
}
// Prefer J and C evidence: some TRA V genes are shared with TRD.
fn infer_locus(genes: [&str; 4]) -> &'static str {
    const LOCI: [&str; 7] = ["IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG"];
    for gene in [genes[2], genes[3], genes[1], genes[0]] {
        let mut candidates = LOCI.into_iter().filter(|locus| {
            gene.split(',').any(|call| call.trim().starts_with(locus))
        });
        if let Some(first) = candidates.next() {
            if candidates.next().is_none() { return first; }
        }
    }
    "UNKNOWN"
}
impl Table {
    fn read(path: &Path) -> Result<Vec<Call>> {
        let mut lines = BufReader::new(File::open(path).with_context(|| format!("opening {}",path.display()))?).lines();
        let header = lines.next().context("empty AIRR file")??;
        let cols: Vec<_> = header.split('\t').collect();
        for key in ["cell_id", "v_call", "j_call"] { if !cols.contains(&key) { bail!("{} missing AIRR column {key}",path.display()); } }
        let mut calls = Vec::new();
        for (i,line) in lines.enumerate() {
            let line = line?; if line.trim().is_empty() { continue; }
            let fields: Vec<_> = line.split('\t').collect();
            if fields.len()!=cols.len() { bail!("{}:{}: wrong field count",path.display(),i+2); }
            let get = |key: &str| cols.iter().position(|c| *c==key).map(|j| fields[j].trim()).unwrap_or("");
            let cell = get("cell_id"); if cell.is_empty() { bail!("{}:{}: empty cell_id",path.display(),i+2); }
            let productive = match get("productive").to_ascii_lowercase().as_str() { "t"|"true"|"1"=>Some(true), "f"|"false"|"0"=>Some(false), _=>None };
            calls.push(Call { cell: barcode(cell), numeric: get("lumrik_rustody_cell_id").parse().ok(), locus: if get("locus").is_empty() { infer_locus([get("v_call"), get("d_call"), get("j_call"), get("c_call")]).into() } else { get("locus").to_ascii_uppercase() }, genes: ["v_call","d_call","j_call","c_call"].map(|k| get(k).to_string()), nt:get("junction").to_ascii_uppercase(), aa:get("junction_aa").to_ascii_uppercase(), productive, umi:["lumrik_supporting_umis","umi_count","duplicate_count"].iter().find_map(|k| get(k).parse().ok()) });
        }
        Ok(calls)
    }
    fn read_dataset(paths: &[PathBuf]) -> Result<Vec<Call>> {
        let mut calls = Vec::new();
        let mut seen = BTreeSet::new();
        for path in paths {
            if !seen.insert(path.canonicalize()?) { bail!("duplicate AIRR input: {}", path.display()); }
            calls.extend(Table::read(path)?);
        }
        Ok(calls)
    }
    fn emit(out: &mut String, dataset: &str, locus: &str, metric: &str, value: impl std::fmt::Display) { use std::fmt::Write; writeln!(out,"{dataset}\t{locus}\t{metric}\t{value}").unwrap(); }
}
fn summary(out: &mut String, label: &str, calls: &[Call]) {
    let loci: BTreeSet<_> = calls.iter().map(|c| c.locus.as_str()).collect();
    for locus in std::iter::once("ALL").chain(loci) {
        let mut cells = BTreeMap::new(); let mut umis = Vec::new(); let mut n=0; let mut productive=0; let mut unknown=0;
        for c in calls.iter().filter(|c| locus=="ALL" || c.locus==locus) { n+=1; *cells.entry(&c.cell).or_insert(0usize)+=1; productive+=usize::from(c.productive==Some(true)); unknown+=usize::from(c.productive.is_none()); if let Some(u)=c.umi { umis.push(u); } }
        for (k,v) in [("calls",n),("cells",cells.len()),("productive",productive),("unproductive",n-productive-unknown),("productivity_unknown",unknown),("umi_known",umis.len())] { Table::emit(out,label,locus,k,v); }
        let mut histogram=BTreeMap::new(); for n in cells.values() { *histogram.entry(*n).or_insert(0usize)+=1; } for (n,count) in histogram { Table::emit(out,label,locus,&format!("cells_with_{n}_calls"),count); }
        umis.sort_unstable(); if !umis.is_empty() { for (k,i) in [("umi_min",0),("umi_median",(umis.len()-1)/2),("umi_p95",(umis.len()-1)*95/100),("umi_max",umis.len()-1)] { Table::emit(out,label,locus,k,umis[i]); } }
    }
    let mut cells: BTreeMap<&str,BTreeSet<&str>>=BTreeMap::new(); for c in calls.iter().filter(|c| c.productive==Some(true)) { cells.entry(&c.cell).or_default().insert(&c.locus); }
    for (name,a,b) in [("IGH_IGK","IGH","IGK"),("IGH_IGL","IGH","IGL"),("TRA_TRB","TRA","TRB"),("TRG_TRD","TRG","TRD")] { Table::emit(out,label,"ALL",name,cells.values().filter(|s| s.contains(a)&&s.contains(b)).count()); }
}
impl Table {
    fn gene_set(s:&str)->BTreeSet<&str> { s.split(',').map(|x| x.trim().split('*').next().unwrap_or("")).filter(|x| !x.is_empty()).collect() }
    fn agreement(a:&str,b:&str,genes:bool)->&'static str { if a.is_empty()||b.is_empty() { "missing" } else if if genes { !Table::gene_set(a).is_disjoint(&Table::gene_set(b)) } else { a==b } { "agree" } else { "conflict" } }
}
fn compare(out:&mut String,a:&[Call],b:&[Call],detector:Option<&PrimerDetector>, limit:usize, example_table: &mut Table, partner_table: &mut Table) {
    let numeric = |c:&Call| c.cell.parse::<u64>().ok().or(c.numeric).or_else(|| detector.and_then(|d| d.cell_id_for_seq(c.cell.as_bytes())));
    // Only bridge numeric IDs when the opposite dataset actually uses them.
    let an:BTreeSet<_>=a.iter().filter_map(|c| c.cell.parse::<u64>().ok()).collect(); let bn:BTreeSet<_>=b.iter().filter_map(|c| c.cell.parse::<u64>().ok()).collect();
    let key=|c:&Call,other:&BTreeSet<u64>| { if let Some(n)=numeric(c).filter(|n| other.contains(n)) { n.to_string() } else { c.cell.clone() } };
    let mut left:BTreeMap<(String,String),Vec<&Call>>=BTreeMap::new(); let mut right=left.clone();
    for c in a { left.entry((key(c,&bn),c.locus.clone())).or_default().push(c); } for c in b { right.entry((key(c,&an),c.locus.clone())).or_default().push(c); }
    let ac:BTreeSet<_>=left.keys().map(|k| &k.0).collect(); let bc:BTreeSet<_>=right.keys().map(|k| &k.0).collect();
    for (k,n) in [("shared_cells",ac.intersection(&bc).count()),("input_only_cells",ac.difference(&bc).count()),("compare_only_cells",bc.difference(&ac).count())] { Table::emit(out,"comparison","ALL",k,n); }
    let mut examples = Vec::new();
    let mut counts:BTreeMap<(String,String),usize>=BTreeMap::new();
    for k in left.keys().chain(right.keys()).collect::<BTreeSet<_>>() {
        let x=left.get(k).map(Vec::as_slice).unwrap_or(&[]); let y=right.get(k).map(Vec::as_slice).unwrap_or(&[]);
        if limit > 0 && x.is_empty() && ac.contains(&k.0) && y.len() == 1 && y[0].productive == Some(true) {
            examples.push(("missing_receptor", k, None, y[0]));
        }
        let mut usedx=BTreeSet::new(); let mut usedy=BTreeSet::new();
        let mut add=|metric:&str,n:usize| { *counts.entry((k.1.clone(),metric.into())).or_default()+=n; *counts.entry(("ALL".into(),metric.into())).or_default()+=n; };
        // Match only mutually unique candidates, strongest evidence first. Ambiguous calls remain unmatched.
        for tier in 0..3 {
            let mut edges=Vec::new(); for (i,p) in x.iter().enumerate().filter(|(i,_)| !usedx.contains(i)) { for (j,q) in y.iter().enumerate().filter(|(j,_)| !usedy.contains(j)) { let matched=match tier { 0=>Table::agreement(&p.nt,&q.nt,false)=="agree",1=>Table::agreement(&p.aa,&q.aa,false)=="agree",_=>Table::agreement(&p.genes[0],&q.genes[0],true)=="agree"&&Table::agreement(&p.genes[2],&q.genes[2],true)=="agree" }; if matched { edges.push((i,j)); } } }
            for &(i,j) in &edges { if edges.iter().filter(|e| e.0==i).count()!=1 || edges.iter().filter(|e| e.1==j).count()!=1 { continue; } usedx.insert(i); usedy.insert(j); let p=x[i]; let q=y[j]; add(["matched_junction_nt","matched_junction_aa","matched_vj_only"][tier],1); for (g,name) in ["v","d","j","c"].iter().enumerate() { add(&format!("{name}_{}",Table::agreement(&p.genes[g],&q.genes[g],true)),1); } for (name,u,v) in [("junction_nt",&p.nt,&q.nt),("junction_aa",&p.aa,&q.aa)] { add(&format!("{name}_{}",Table::agreement(u,v,false)),1); } add(match (p.productive,q.productive) { (Some(u),Some(v)) if u==v=>"productivity_agree",(Some(_),Some(_))=>"productivity_conflict",_=>"productivity_missing" },1); }
        }
        if limit > 0 && x.len() == 1 && y.len() == 1 {
            let p = x[0]; let q = y[0];
            if Table::agreement(&p.nt, &q.nt, false) == "conflict" {
                examples.push(("junction_conflict", k, Some(p), q));
            } else if Table::agreement(&p.nt, &q.nt, false) == "agree" && p.productive.is_some() && q.productive.is_some() && p.productive != q.productive {
                examples.push(("productivity_conflict", k, Some(p), q));
            }
        }
        add("input_unmatched_calls",x.len()-usedx.len()); add("compare_unmatched_calls",y.len()-usedy.len());
    }
    for ((locus,metric),n) in counts { Table::emit(out,"comparison",&locus,&metric,n); }
    if limit == 0 { return; }
    let partners = |locus: &str| -> &'static [&'static str] { match locus {
        "IGH" => &["IGK", "IGL"], "IGK" | "IGL" => &["IGH"],
        "TRA" => &["TRB"], "TRB" => &["TRA"], "TRG" => &["TRD"], "TRD" => &["TRG"], _ => &[],
    }};
    let paired = |k: &(String,String)| partners(&k.1).iter().any(|l| {
        let pk = (k.0.clone(), l.to_string());
        [&left, &right].iter().all(|m| m.get(&pk).is_some_and(|v| v.iter().any(|c| c.productive == Some(true))))
    });
    examples.sort_by_key(|(kind,k,_,q)| {
        let u = q.umi.unwrap_or(0);
        (*kind, k.1.clone(), !paired(k), !(50..=150).contains(&u), std::cmp::Reverse(u.min(150)), k.0.clone())
    });
    let mut emitted = BTreeMap::new();
    for (kind,k,p,q) in examples {
        let n = emitted.entry((kind,k.1.as_str())).or_insert(0usize);
        if *n >= limit { continue; }
        *n += 1;
        let label = format!("example_{kind}_{}", *n);
        let input_cell = p.or_else(|| left.range((k.0.clone(), String::new())..).next().filter(|(key,_)| key.0 == k.0).and_then(|(_,v)| v.first().copied()));
        let mut row = vec![format!("{}_{label}", k.1), kind.into(), k.1.clone(), k.0.clone(),
            input_cell.map(|c| c.cell.clone()).unwrap_or_default(),
            input_cell.and_then(numeric).map(|v| v.to_string()).unwrap_or_default(), paired(k).to_string()];
        for (side,call) in [("input",p),("compare",Some(q))] {
            row.extend(Table::call_fields(call));
            let map = if side == "input" { &left } else { &right };
            for partner in partners(&k.1) {
                if let Some(calls) = map.get(&(k.0.clone(),partner.to_string())) {
                    for c in calls {
                        let mut partner_row = vec![row[0].clone(), side.into(), c.locus.clone()];
                        partner_row.extend(Table::call_fields(Some(c)));
                        partner_table.rows.push(partner_row);
                    }
                }
            }
        }
        example_table.rows.push(row);
    }
}
// A single table representation drives both TSV and terminal rendering.
struct Table { header: Vec<String>, rows: Vec<Vec<String>> }
impl Table {
    fn new(header: &[&str]) -> Self { Self { header: header.iter().map(|s| s.to_string()).collect(), rows: Vec::new() } }
    fn write(&self, base: &Path, suffix: &str, title: &str) -> Result<()> {
        let path = base.with_extension(suffix);
        let mut file = File::create(&path).with_context(|| format!("writing {}", path.display()))?;
        let mut widths: Vec<_> = self.header.iter().map(String::len).collect();
        for row in &self.rows { for (w, v) in widths.iter_mut().zip(row) { *w = (*w).max(v.len()); } }
        println!("\n{title}");
        for row in std::iter::once(&self.header).chain(&self.rows) {
            writeln!(file, "{}", row.join("\t"))?;
            println!("{}", row.iter().zip(&widths).map(|(v,w)| format!("{v:<width$}", width=*w)).collect::<Vec<_>>().join("  ").trim_end());
        }
        Ok(())
    }
}
const CALL_FIELDS: [&str;8] = ["v", "d", "j", "c", "junction_nt", "junction_aa", "productive", "umi"];
impl Table {
    fn call_fields(call: Option<&Call>) -> Vec<String> {
        let Some(c) = call else { return vec![String::new(); CALL_FIELDS.len()]; };
        let mut row = c.genes.to_vec();
        row.extend([c.nt.clone(), c.aa.clone(), c.productive.map(|v| v.to_string()).unwrap_or_default(), c.umi.map(|v| v.to_string()).unwrap_or_default()]);
        row
    }
    fn example_tables() -> (Table, Table) {
        let mut examples = Table::new(&["example_id", "problem", "locus", "cell", "input_barcode", "input_numeric_id", "shared_productive_partner"]);
        for side in ["input", "compare"] { examples.header.extend(CALL_FIELDS.iter().map(|f| format!("{side}_{f}"))); }
        let mut partners = Table::new(&["example_id", "dataset", "locus"]);
        partners.header.extend(CALL_FIELDS.iter().map(|f| f.to_string()));
        (examples, partners)
    }
    fn metric_tables(raw: &str, has_compare: bool) -> (Table, Table, Table) {
        let mut metrics: BTreeMap<(&str,&str), BTreeMap<&str,&str>> = BTreeMap::new();
        let mut max_calls = 0;
        for line in raw.lines().skip(1) {
            let fields: Vec<_> = line.split('\t').collect();
            let [dataset,locus,metric,value] = fields.as_slice() else { continue; };
            metrics.entry((*dataset,*locus)).or_default().insert(*metric,*value);
            if let Some(n) = metric.strip_prefix("cells_with_").and_then(|s| s.strip_suffix("_calls")).and_then(|s| s.parse::<usize>().ok()) { max_calls = max_calls.max(n); }
        }
        let mut summary = Table::new(&["dataset","locus","calls","cells","productive","unproductive","productivity_unknown","umi_known","umi_min","umi_median","umi_p95","umi_max"]);
        summary.header.extend((1..=max_calls).map(|n| format!("cells_with_{n}_calls")));
        let mut pairing = Table::new(&["pair","input"]);
        if has_compare { pairing.header.push("compare".into()); }
        let mut comparison = Table::new(&["locus","shared_cells","input_only_cells","compare_only_cells","matched_calls","input_unmatched_calls","compare_unmatched_calls","compare_recovery_pct","matched_junction_nt","matched_junction_aa","matched_vj_only"]);
        for field in ["v","d","j","c","junction_nt","junction_aa","productivity"] { for status in ["agree","conflict","missing"] { comparison.header.push(format!("{field}_{status}")); } }
        for ((dataset,locus), values) in &metrics {
            let get = |key: &str| values.get(key).copied().unwrap_or("0").to_string();
            if *dataset != "comparison" {
                let mut row = vec![dataset.to_string(),locus.to_string()];
                row.extend(summary.header[2..].iter().map(|k| if k.starts_with("umi_") && k != "umi_known" { values.get(k.as_str()).copied().unwrap_or("").to_string() } else { get(k) }));
                summary.rows.push(row);
            } else {
                let matched: usize = ["matched_junction_nt","matched_junction_aa","matched_vj_only"].iter().map(|k| get(k).parse::<usize>().unwrap_or(0)).sum();
                let total = matched + get("compare_unmatched_calls").parse::<usize>().unwrap_or(0);
                let mut row = vec![locus.to_string()];
                row.extend(comparison.header[1..].iter().map(|k| match k.as_str() {
                    "matched_calls" => matched.to_string(),
                    "compare_recovery_pct" => if total == 0 { String::new() } else { format!("{:.2}", 100.0 * matched as f64 / total as f64) },
                    "shared_cells" | "input_only_cells" | "compare_only_cells" if *locus != "ALL" => String::new(),
                    _ => get(k),
                }));
                comparison.rows.push(row);
            }
        }
        for pair in ["IGH_IGK","IGH_IGL","TRA_TRB","TRG_TRD"] {
            let mut row = vec![pair.to_string()];
            for side in &pairing.header[1..] { row.push(metrics.get(&(side.as_str(),"ALL")).and_then(|m| m.get(pair)).copied().unwrap_or("0").to_string()); }
            pairing.rows.push(row);
        }
        (summary,pairing,comparison)
    }
}
pub(crate) fn run(args:Args)->Result<()> {
    let a=Table::read_dataset(&args.input)?; let mut out=String::from("dataset\tlocus\tmetric\tvalue\n"); summary(&mut out,"input",&a);
    let (mut examples, mut partners) = Table::example_tables();
    let has_compare = !args.compare.is_empty();
    if has_compare { let b=Table::read_dataset(&args.compare)?; summary(&mut out,"compare",&b); let detector=args.chemistry.map(PrimerDetector::from_chemistry).transpose().map_err(|e| anyhow::anyhow!("chemistry: {e}"))?; compare(&mut out,&a,&b,detector.as_ref(),args.examples,&mut examples,&mut partners); }
    let (summary,pairing,comparison) = Table::metric_tables(&out,has_compare);
    let base = &args.input[0];
    summary.write(base,"summary.tsv","Receptor summary")?;
    pairing.write(base,"pairing.tsv","Productive receptor pairing")?;
    if has_compare { comparison.write(base,"comparison.tsv","Receptor comparison")?; }
    if args.examples > 0 {
        examples.write(base,"examples.tsv","Diagnostic examples")?;
        partners.write(base,"examples.partners.tsv","Diagnostic partner receptors")?;
    }
    Ok(())
}

#[cfg(test)]
mod locus_tests {
    use super::infer_locus;
    #[test]
    fn infer_missing_locus() {
        assert_eq!(infer_locus(["IGHV4-59", "", "IGHJ4", "IGHM"]), "IGH");
        assert_eq!(infer_locus(["TRAV14/DV4", "", "TRDJ1", "TRDC"]), "TRD");
        assert_eq!(infer_locus(["", "", "", ""]), "UNKNOWN");
    }
}
