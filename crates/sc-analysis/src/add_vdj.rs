//! In-place AIRR integration; no expression matrix reads or writes.
use crate::annotate::read_obs_keys;
use crate::vdj_summary::{self, CellVdj};
use anyhow::{Context, Result, ensure};
use clap::Args;
use hdf5::{File, types::VarLenUnicode};
use sc_vdj::airr::{AirrRecord, read_airr};
use std::{
    collections::{HashMap, HashSet},
    path::PathBuf,
    str::FromStr,
};

#[derive(Args, Debug)]
pub struct AddVdjCli {
    /// Existing H5AD to modify in place.
    #[arg(long)]
    data: PathBuf,
    /// AIRR TSV files, including separate TCR/BCR files.
    #[arg(long, required = true, num_args = 1..)]
    airr: Vec<PathBuf>,
    /// Sample name for each AIRR file, in the same order (may repeat).
    #[arg(long, required = true, num_args = 1..)]
    sample_names: Vec<String>,
    #[arg(long, default_value = "cluster")]
    cluster_column: String,
    #[arg(long, default_value = "cell_type")]
    cell_type_column: String,
}

// Only normalize the conventional single GEM group suffix; reject collisions.
fn barcode(s: &str) -> &str {
    s.strip_suffix("-1").unwrap_or(s)
}

pub fn run_add_vdj(cli: AddVdjCli) -> Result<()> {
    ensure!(
        cli.airr.len() == cli.sample_names.len(),
        "provide one sample name per AIRR file"
    );
    let file = File::open_rw(&cli.data)?;
    let obs = file.group("obs")?;
    let samples = read_obs_keys(&file, "sample")?;
    let cells = read_obs_keys(&file, "cellid")?;
    ensure!(
        samples.len() == cells.len(),
        "obs sample/cellid length mismatch"
    );
    ensure!(
        read_obs_keys(&file, "_index")?.len() == cells.len(),
        "obs index length mismatch"
    );
    ensure!(
        !obs.link_exists("vdj_airr"),
        "obs/vdj_airr already exists; refusing to overwrite"
    );
    let mut lookup = HashMap::new();
    for (i, (sample, cell)) in samples.iter().zip(&cells).enumerate() {
        ensure!(
            lookup.insert((sample.as_str(), barcode(cell)), i).is_none(),
            "ambiguous barcode {cell} in sample {sample}"
        );
    }
    let known: HashSet<_> = samples.iter().map(String::as_str).collect();
    let mut records: Vec<Vec<AirrRecord>> = vec![Vec::new(); cells.len()];
    let mut total = 0;
    let mut matched = 0;
    for (path, sample) in cli.airr.iter().zip(&cli.sample_names) {
        ensure!(
            known.contains(sample.as_str()),
            "unknown H5AD sample {sample}"
        );
        let mut hits = 0;
        let mut count = 0;
        for row in read_airr(path)? {
            count += 1;
            if let Some(&i) = lookup.get(&(sample.as_str(), barcode(&row["cell_id"]))) {
                records[i].push(row);
                hits += 1;
            }
        }
        total += count;
        matched += hits;
        eprintln!(
            "{} ({sample}): {hits}/{count} AIRR rows matched",
            path.display()
        );
    }
    ensure!(matched > 0, "no AIRR rows matched; H5AD unchanged");
    let matched_cells = records.iter().filter(|r| !r.is_empty()).count();
    let values: Vec<VarLenUnicode> = records
        .iter()
        .map(|r| -> Result<_> { Ok(VarLenUnicode::from_str(&serde_json::to_string(r)?)?) })
        .collect::<Result<_>>()?;
    let supplied: HashSet<_> = cli.sample_names.iter().map(String::as_str).collect();
    let summaries: Vec<_> = samples
        .iter()
        .zip(&records)
        .map(|(s, r)| CellVdj::new(supplied.contains(s.as_str()), r))
        .collect();
    let numeric = CellVdj::columns(&summaries);
    let receptor: Vec<String> = summaries.iter().map(|c| c.receptor().to_owned()).collect();
    let productive: Vec<String> = summaries
        .iter()
        .map(|c| c.productive_label().to_owned())
        .collect();
    let receptor_values = receptor
        .iter()
        .map(|s| VarLenUnicode::from_str(s))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let attr = obs.attr("column-order")?;
    let mut order = attr.read_raw::<VarLenUnicode>()?;
    for name in ["vdj_airr", "vdj_receptor_type"]
        .into_iter()
        .chain(numeric.iter().map(|(n, _)| n.as_str()))
    {
        ensure!(
            !obs.link_exists(name) && !order.iter().any(|s| s.as_str() == name),
            "existing VDJ column {name}"
        );
        order.push(VarLenUnicode::from_str(name)?);
    }
    let dir = cli
        .data
        .parent()
        .unwrap_or_else(|| std::path::Path::new("."));
    vdj_summary::report(dir, "sample", &samples, None, &summaries)?;
    for (kind, column) in [
        ("cluster", &cli.cluster_column),
        ("cell_type", &cli.cell_type_column),
    ] {
        if obs.link_exists(column) {
            let labels = read_obs_keys(&file, column)?;
            vdj_summary::report(dir, kind, &samples, Some(&labels), &summaries)?;
        }
    }
    if file.link_exists("obsm/X_umap") {
        let u = file.dataset("obsm/X_umap")?.read_2d::<f32>()?;
        ensure!(
            u.nrows() == cells.len() && u.ncols() >= 2,
            "invalid UMAP dimensions"
        );
        if u.nrows() > 0 {
            crate::report::scatter_labels(
                &dir.join("vdj_umap_receptor.svg"),
                "VDJ receptor type",
                &u,
                &receptor,
            )?;
            crate::report::scatter_labels(
                &dir.join("vdj_umap_productive.svg"),
                "VDJ productivity",
                &u,
                &productive,
            )?;
        }
    }
    drop(attr);
    let result = (|| -> Result<()> {
        let ds = obs
            .new_dataset::<VarLenUnicode>()
            .shape(values.len())
            .create("vdj_airr")?;
        ds.write(&values)?;
        for (key, value) in [
            ("encoding-type", "string-array"),
            ("encoding-version", "0.2.0"),
        ] {
            ds.new_attr::<VarLenUnicode>()
                .shape(())
                .create(key)?
                .write_scalar(&VarLenUnicode::from_str(value)?)?;
        }
        let ds = obs
            .new_dataset_builder()
            .with_data(&receptor_values)
            .create("vdj_receptor_type")?;
        for (key, value) in [
            ("encoding-type", "string-array"),
            ("encoding-version", "0.2.0"),
        ] {
            ds.new_attr::<VarLenUnicode>()
                .shape(())
                .create(key)?
                .write_scalar(&VarLenUnicode::from_str(value)?)?;
        }
        for (name, values) in &numeric {
            let ds = obs
                .new_dataset_builder()
                .with_data(values)
                .create(name.as_str())?;
            for (key, value) in [("encoding-type", "array"), ("encoding-version", "0.2.0")] {
                ds.new_attr::<VarLenUnicode>()
                    .shape(())
                    .create(key)?
                    .write_scalar(&VarLenUnicode::from_str(value)?)?;
            }
        }
        let name = std::ffi::CString::new("column-order")?;
        ensure!(
            unsafe { hdf5_sys::h5a::H5Adelete(obs.id(), name.as_ptr()) } >= 0,
            "cannot update column-order"
        );
        obs.new_attr::<VarLenUnicode>()
            .shape(order.len())
            .create("column-order")?
            .write(&order)?;
        file.flush()?;
        Ok(())
    })();
    result.context("writing VDJ obs in place; H5AD may be partially modified on error")?;
    eprintln!(
        "Imported {matched}/{total} AIRR rows into {matched_cells}/{} cells; {} unmatched rows",
        cells.len(),
        total - matched
    );
    Ok(())
}
