use anyhow::{Result, ensure};
use plotters::prelude::*;
use sc_vdj::airr::AirrRecord;
use std::{collections::BTreeMap, path::Path};

const LOCI: [&str; 7] = ["TRA", "TRB", "TRG", "TRD", "IGH", "IGK", "IGL"];
#[derive(Default)]
pub(crate) struct CellVdj {
    pub available: bool,
    n: u64,
    productive: u64,
    chains: [u64; 7],
    good: [u64; 7],
}
fn locus(row: &AirrRecord) -> Option<usize> {
    if let Some(s) = row.get("locus").filter(|s| !s.trim().is_empty()) {
        return LOCI.iter().position(|l| s.trim().eq_ignore_ascii_case(l));
    }
    // Prefer J/C calls: shared TRAV/DV genes are not sufficient to assign a locus.
    for key in ["j_call", "c_call", "v_call"] {
        if let Some(s) = row.get(key) {
            let calls: Vec<_> = s.split(',').filter(|s| !s.trim().is_empty()).collect();
            if calls.is_empty() {
                continue;
            }
            let first = LOCI.iter().position(|l| calls[0].trim().starts_with(l))?;
            if key == "v_call" && calls.iter().any(|s| s.contains("/DV")) {
                return None;
            }
            if calls.iter().all(|s| s.trim().starts_with(LOCI[first])) {
                return Some(first);
            }
            return None;
        }
    }
    None
}
impl CellVdj {
    pub fn new(available: bool, rows: &[AirrRecord]) -> Self {
        let mut c = Self {
            available,
            n: rows.len() as u64,
            ..Self::default()
        };
        for row in rows {
            let productive = row.get("productive").is_some_and(|s| {
                matches!(s.trim().to_ascii_lowercase().as_str(), "t" | "true" | "1")
            });
            c.productive += productive as u64;
            if let Some(i) = locus(row) {
                c.chains[i] += 1;
                c.good[i] += productive as u64;
            }
        }
        c
    }
    fn t(&self) -> bool {
        self.chains[..4].iter().any(|&n| n > 0)
    }
    fn b(&self) -> bool {
        self.chains[4..].iter().any(|&n| n > 0)
    }
    pub fn receptor(&self) -> &str {
        match (self.available, self.t(), self.b(), self.n > 0) {
            (false, _, _, _) => "Unavailable",
            (_, true, true, _) => "Mixed",
            (_, true, false, _) => "TCR",
            (_, false, true, _) => "BCR",
            (_, false, false, true) => "Unknown",
            _ => "None",
        }
    }
    pub fn productive_label(&self) -> &str {
        if !self.available {
            "Unavailable"
        } else if self.productive > 0 {
            "Productive"
        } else {
            "No confirmed productive chain"
        }
    }
    pub fn columns(cells: &[Self]) -> Vec<(String, Vec<u64>)> {
        let mut cols = vec![
            (
                "vdj_available".into(),
                cells.iter().map(|c| c.available as u64).collect(),
            ),
            (
                "vdj_detected".into(),
                cells.iter().map(|c| (c.n > 0) as u64).collect(),
            ),
            (
                "vdj_productive".into(),
                cells.iter().map(|c| (c.productive > 0) as u64).collect(),
            ),
            ("vdj_n_chains".into(), cells.iter().map(|c| c.n).collect()),
            (
                "vdj_n_productive_chains".into(),
                cells.iter().map(|c| c.productive).collect(),
            ),
        ];
        for (i, l) in LOCI.iter().enumerate() {
            cols.push((
                format!("vdj_{l}"),
                cells.iter().map(|c| c.chains[i]).collect(),
            ));
        }
        cols
    }
}
const METRICS: [&str; 10] = [
    "cells",
    "available",
    "detected",
    "tcr",
    "bcr",
    "productive",
    "tra_trb",
    "trg_trd",
    "igh_light",
    "mixed",
];
#[derive(Default)]
struct Summary {
    counts: [u64; 10],
    chains: [u64; 7],
}
impl Summary {
    fn add(&mut self, c: &CellVdj) {
        let g = &c.good;
        for (n, yes) in self.counts.iter_mut().zip([
            true,
            c.available,
            c.n > 0,
            c.t(),
            c.b(),
            c.productive > 0,
            g[0] > 0 && g[1] > 0,
            g[2] > 0 && g[3] > 0,
            g[4] > 0 && (g[5] > 0 || g[6] > 0),
            c.t() && c.b(),
        ]) {
            *n += yes as u64;
        }
        for (n, v) in self.chains.iter_mut().zip(c.chains) {
            *n += v;
        }
    }
}
fn plot(
    path: &Path,
    groups: &BTreeMap<(String, String), Summary>,
    composition: bool,
) -> Result<()> {
    let rows: Vec<_> = groups.iter().filter(|(_, s)| s.counts[1] > 0).collect();
    if rows.is_empty() {
        return Ok(());
    }
    let root = SVGBackend::new(path, (1200, 100 + 35 * rows.len() as u32)).into_drawing_area();
    root.fill(&WHITE)?;
    let mut chart = ChartBuilder::on(&root)
        .margin(15)
        .caption(
            if composition {
                "Chain composition (%)"
            } else {
                "Receptor detection (% of available cells)"
            },
            ("sans-serif", 22),
        )
        .x_label_area_size(35)
        .y_label_area_size(300)
        .build_cartesian_2d(0f64..100f64, 0f64..rows.len() as f64)?;
    chart
        .configure_mesh()
        .disable_y_mesh()
        .y_labels(rows.len())
        .y_label_formatter(&|y| {
            let i = y.floor() as usize;
            rows.get(i)
                .map(|((a, b), _)| format!("{a} {b}"))
                .unwrap_or_default()
        })
        .draw()?;
    let labels: &[&str] = if composition { &LOCI } else { &["TCR", "BCR"] };
    for (j, label) in labels.iter().enumerate() {
        let color = Palette99::pick(j).mix(0.9);
        chart
            .draw_series(rows.iter().enumerate().map(|(i, (_, s))| {
                let denom = if composition {
                    s.chains.iter().sum::<u64>()
                } else {
                    s.counts[1]
                };
                let n = if composition {
                    s.chains[j]
                } else {
                    s.counts[3 + j]
                };
                let pct = if denom == 0 {
                    0.0
                } else {
                    100.0 * n as f64 / denom as f64
                };
                let y = i as f64 + j as f64 / labels.len() as f64;
                Rectangle::new(
                    [(0., y), (pct, y + 0.85 / labels.len() as f64)],
                    color.filled(),
                )
            }))?
            .label(*label)
            .legend(move |(x, y)| Rectangle::new([(x, y - 4), (x + 12, y + 4)], color.filled()));
    }
    chart
        .configure_series_labels()
        .background_style(WHITE.mix(0.9))
        .border_style(BLACK)
        .draw()?;
    root.present()?;
    Ok(())
}
pub(crate) fn report(
    dir: &Path,
    kind: &str,
    samples: &[String],
    labels: Option<&[String]>,
    cells: &[CellVdj],
) -> Result<()> {
    ensure!(
        samples.len() == cells.len() && labels.map_or(true, |v| v.len() == cells.len()),
        "VDJ summary length mismatch"
    );
    let mut groups = BTreeMap::<(String, String), Summary>::new();
    for (i, c) in cells.iter().enumerate() {
        groups
            .entry((
                samples[i].clone(),
                labels.map(|v| v[i].clone()).unwrap_or_default(),
            ))
            .or_default()
            .add(c);
    }
    let mut w = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(dir.join(format!("vdj_{kind}_summary.tsv")))?;
    let mut header = vec!["sample".to_owned()];
    if labels.is_some() {
        header.push(kind.into());
    }
    header.extend(METRICS.map(String::from));
    header.extend(LOCI.map(String::from));
    header.extend(["detected_pct", "tcr_pct", "bcr_pct", "productive_pct"].map(String::from));
    w.write_record(header)?;
    for ((sample, label), s) in &groups {
        let mut row = vec![sample.clone()];
        if labels.is_some() {
            row.push(label.clone());
        }
        row.extend(s.counts.map(|n| n.to_string()));
        row.extend(s.chains.map(|n| n.to_string()));
        for n in &s.counts[2..6] {
            row.push(if s.counts[1] == 0 {
                "NA".into()
            } else {
                format!("{:.3}", 100.0 * *n as f64 / s.counts[1] as f64)
            });
        }
        w.write_record(row)?;
    }
    w.flush()?;
    if labels.is_some() {
        plot(
            &dir.join(format!("vdj_{kind}_detection.svg")),
            &groups,
            false,
        )?;
    }
    if kind == "cell_type" {
        plot(&dir.join("vdj_cell_type_chains.svg"), &groups, true)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn receptor_and_availability() {
        let row = |j: &str, p: &str| {
            AirrRecord::from([("j_call".into(), j.into()), ("productive".into(), p.into())])
        };
        let c = CellVdj::new(
            true,
            &[
                row("TRAJ1*01", "T"),
                row("TRBJ1*01", "true"),
                row("IGHJ1*01", "F"),
            ],
        );
        assert_eq!(c.receptor(), "Mixed");
        let mut s = Summary::default();
        s.add(&c);
        s.add(&CellVdj::new(false, &[]));
        s.add(&CellVdj::new(true, &[]));
        assert_eq!(s.counts, [3, 2, 1, 1, 1, 1, 1, 0, 0, 1]);
        assert_eq!(CellVdj::new(false, &[]).receptor(), "Unavailable");
        assert_eq!(CellVdj::new(true, &[]).receptor(), "None");
    }
}
