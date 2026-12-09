//! Read-only summary of published ClonoMap tables.
use anyhow::{Context, Result, bail};
use clap::{Parser, ValueEnum};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    io::{BufRead, BufReader, Write},
    path::{Path, PathBuf},
};

#[derive(Clone, Debug, ValueEnum)]
enum Format {
    Table,
    Tsv,
}

#[derive(Debug, Parser)]
#[command(
    name = "clonomap summary",
    about = "Summarize existing ClonoMap results without reanalysis"
)]
pub(super) struct SummaryCli {
    folder: PathBuf,
    #[arg(long, value_enum, default_value = "table")]
    format: Format,
}

fn discover(path: &Path, found: &mut Vec<PathBuf>) -> Result<()> {
    if path.join("cells.tsv").is_file() && path.join("families.tsv").is_file() {
        found.push(path.to_owned());
        return Ok(());
    }
    for entry in fs::read_dir(path).with_context(|| format!("reading {}", path.display()))? {
        let entry = entry?;
        if entry.file_type()?.is_dir() {
            // Avoid traversing large unrelated Norn output trees.
            if matches!(
                entry.file_name().to_str(),
                Some("prepare" | "star" | "nelrune" | "vdj" | "work" | "plots")
            ) {
                continue;
            }
            discover(&entry.path(), found)?;
        }
    }
    Ok(())
}

fn read_table(
    path: &Path,
    required: &[&str],
    mut row: impl FnMut(&[&str], &[usize]) -> Result<()>,
) -> Result<()> {
    let mut lines = BufReader::new(fs::File::open(path)?).lines();
    let header = lines.next().context("missing TSV header")??;
    let names: Vec<_> = header.split('\t').collect();
    let indices = required
        .iter()
        .map(|name| {
            names
                .iter()
                .position(|n| n == name)
                .with_context(|| format!("{}: missing column {name}", path.display()))
        })
        .collect::<Result<Vec<_>>>()?;
    for (i, line) in lines.enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() != names.len() {
            bail!(
                "{}:{}: expected {} columns, got {}",
                path.display(),
                i + 2,
                names.len(),
                fields.len()
            );
        }
        row(&fields, &indices).with_context(|| format!("{}:{}", path.display(), i + 2))?;
    }
    Ok(())
}

fn present(s: &str) -> bool {
    !matches!(s, "" | "NA" | "unknown")
}

const HEADER: &[&str] = &[
    "sample",
    "receptor",
    "cells",
    "functional_primary",
    "functional_secondary",
    "both_functional",
    "paired_membership",
    "selected_paired_clonotypes",
    "largest_selected_pair",
    "expanded_selected_pair_cells",
    "families",
    "expanded_families",
    "largest_family",
    "duplicate_cells",
    "hc_only_attached",
    "lc_only_attached",
    "unresolved_membership",
    "bcr_isotypes",
    "bcr_mean_hc_mutations",
    "bcr_mixed_isotype_families",
];

fn summarize(path: &Path, sample: &str, system: &str) -> Result<Vec<String>> {
    let mut seen = BTreeSet::new();
    let mut clones = BTreeMap::<Vec<String>, usize>::new();
    let mut memberships = BTreeMap::<String, usize>::new();
    let mut isotypes = BTreeMap::<String, usize>::new();
    let (mut primary, mut secondary, mut both, mut duplicates, mut mutation_sum, mut mutation_n) =
        (0usize, 0, 0, 0, 0, 0);
    read_table(
        &path.join("cells.tsv"),
        &[
            "source",
            "cell",
            "clone_membership",
            "hc_functional",
            "lc_functional",
            "has_potential_duplicates",
            "hc_chain",
            "hc_v_call",
            "hc_j_call",
            "hc_cdr3_nt",
            "lc_chain",
            "lc_v_call",
            "lc_j_call",
            "lc_cdr3_nt",
            "hc_c_call_selected",
            "hc_mutation_count",
        ],
        |fields, ix| {
            let v = |i: usize| fields[ix[i]];
            if !seen.insert((v(0).to_owned(), v(1).to_owned())) {
                bail!("duplicate scoped cell");
            }
            *memberships.entry(v(2).to_owned()).or_default() += 1;
            let h = v(3) == "true";
            let l = v(4) == "true";
            primary += usize::from(h);
            secondary += usize::from(l);
            both += usize::from(h && l);
            duplicates += usize::from(v(5) == "true");
            if h && l && v(2) == "paired" && (6..14).all(|i| present(v(i))) {
                *clones
                    .entry((6..14).map(|i| v(i).to_owned()).collect())
                    .or_default() += 1;
            }
            if system == "BCR" && h {
                *isotypes
                    .entry(if present(v(14)) { v(14) } else { "unknown" }.to_owned())
                    .or_default() += 1;
                if present(v(15)) {
                    mutation_sum += v(15).parse::<usize>()?;
                    mutation_n += 1;
                }
            }
            Ok(())
        },
    )?;
    let (mut families, mut expanded, mut largest, mut mixed) = (0usize, 0, 0, 0);
    read_table(
        &path.join("families.tsv"),
        &["cells", "hc_c_counts"],
        |fields, ix| {
            let n = fields[ix[0]].parse::<usize>()?;
            families += 1;
            expanded += usize::from(n > 1);
            largest = largest.max(n);
            if system == "BCR"
                && fields[ix[1]]
                    .split(';')
                    .filter_map(|s| s.split_once('='))
                    .filter(|(k, _)| present(k))
                    .count()
                    > 1
            {
                mixed += 1;
            }
            Ok(())
        },
    )?;
    let count = |k: &str| memberships.get(k).copied().unwrap_or(0);
    let unresolved = memberships
        .iter()
        .filter(|(k, _)| k.contains("unresolved") || k.contains("ambiguous"))
        .map(|(_, n)| *n)
        .sum::<usize>();
    let bcr = system == "BCR";
    let na = "NA".to_owned();
    Ok(vec![
        sample.into(),
        system.into(),
        seen.len().to_string(),
        primary.to_string(),
        secondary.to_string(),
        both.to_string(),
        count("paired").to_string(),
        clones.len().to_string(),
        clones.values().copied().max().unwrap_or(0).to_string(),
        clones
            .values()
            .filter(|&&n| n > 1)
            .sum::<usize>()
            .to_string(),
        families.to_string(),
        expanded.to_string(),
        largest.to_string(),
        duplicates.to_string(),
        count("hc_only").to_string(),
        count("lc_only").to_string(),
        unresolved.to_string(),
        if bcr {
            isotypes
                .iter()
                .map(|(k, n)| format!("{k}={n}"))
                .collect::<Vec<_>>()
                .join(";")
        } else {
            na.clone()
        },
        if bcr && mutation_n > 0 {
            format!("{:.2}", mutation_sum as f64 / mutation_n as f64)
        } else {
            na.clone()
        },
        if bcr { mixed.to_string() } else { na },
    ])
}

pub(super) fn run(args: SummaryCli) -> Result<()> {
    let mut roots = Vec::new();
    discover(&args.folder, &mut roots)?;
    if roots.is_empty() {
        bail!("no ClonoMap results found in {}", args.folder.display());
    }
    roots.sort();
    let mut rows = vec![HEADER.iter().map(|s| s.to_string()).collect::<Vec<_>>()];
    for root in roots {
        let name = root
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("sample");
        let (base, direct_system) = if matches!(name, "TCR_ab" | "TCR_gd") {
            (root.parent().unwrap_or(&root), Some(name))
        } else {
            (root.as_path(), None)
        };
        let sample = if base.ends_with("clonomap/clonomap_out") {
            base.parent().and_then(Path::parent).unwrap_or(base)
        } else {
            base
        };
        let sample = sample
            .file_name()
            .unwrap_or(sample.as_os_str())
            .to_string_lossy();
        if let Some(system) = direct_system {
            rows.push(summarize(&root, &sample, system)?);
            continue;
        }
        rows.push(summarize(&root, &sample, "BCR")?);
        for system in ["TCR_ab", "TCR_gd"] {
            let dir = root.join(system);
            if dir.is_dir() {
                rows.push(summarize(&dir, &sample, system)?);
            }
        }
    }
    let mut out = std::io::stdout().lock();
    match args.format {
        Format::Tsv => {
            for row in rows {
                writeln!(out, "{}", row.join("\t"))?;
            }
        }
        Format::Table => {
            // Compact comparison followed by detailed metrics per repertoire.
            for row in &rows {
                writeln!(out, "{}", row[..14].join("\t"))?;
            }
            for row in rows.iter().skip(1) {
                writeln!(out, "\n{} / {}", row[0], row[1])?;
                for (key, value) in HEADER[14..].iter().zip(&row[14..]) {
                    writeln!(out, "  {key}: {value}")?;
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn observed_pairs_exclude_rescued_cells() -> Result<()> {
        let dir = std::env::temp_dir().join(format!("clonomap-summary-{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        fs::write(
            dir.join("cells.tsv"),
            "source\tcell\tclone_membership\thc_functional\tlc_functional\thas_potential_duplicates\thc_chain\thc_v_call\thc_j_call\thc_cdr3_nt\tlc_chain\tlc_v_call\tlc_j_call\tlc_cdr3_nt\thc_c_call_selected\thc_mutation_count\ns\ta\tpaired\ttrue\ttrue\tfalse\tIGH\tV\tJ\tAAA\tIGK\tV\tJ\tCCC\tIGHM\t2\ns\tb\thc_only\ttrue\tfalse\tfalse\tIGH\tV\tJ\tAAA\tIGK\tV\tJ\tCCC\tIGHM\t4\n",
        )?;
        fs::write(dir.join("families.tsv"), "cells\thc_c_counts\n2\tIGHM=2\n")?;
        let row = summarize(&dir, "sample", "BCR")?;
        assert_eq!(
            &row[2..13],
            &["2", "2", "1", "1", "1", "1", "1", "0", "1", "1", "2"]
        );
        assert_eq!(row[18], "3.00");
        let mut roots = Vec::new();
        discover(&dir, &mut roots)?;
        assert_eq!(roots, vec![dir.clone()]);
        fs::remove_dir_all(dir)?;
        Ok(())
    }
}
