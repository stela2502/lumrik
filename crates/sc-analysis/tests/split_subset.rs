use sc_anndata::{AnnData, Column, Matrix, Table};
use std::{collections::BTreeMap, fs, path::PathBuf, process::Command};

struct Scratch(PathBuf);
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn split_and_combined_subset_preserve_cell_data() -> anyhow::Result<()> {
    let dir = Scratch(std::env::temp_dir().join(format!(
            "lumrik-subset-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)?
                .as_nanos()
        )));
    fs::create_dir(&dir.0)?;
    let input = dir.0.join("input.h5ad");
    let output = dir.0.join("subset.h5ad");
    let mut obs = Table::new(
        "_index",
        ["c0", "c1", "c2", "c3"].map(str::to_owned).to_vec(),
    );
    obs.add_column(
        "sample",
        Column::String(["B", "C", "A", "B"].map(str::to_owned).to_vec()),
    )?;
    obs.add_column(
        "vdj_airr",
        Column::String(["b0", "c1", "a2", "b3"].map(str::to_owned).to_vec()),
    )?;
    let x = Matrix::DenseF32(ndarray::arr2(&[[1.0], [2.0], [3.0], [4.0]]));
    AnnData {
        x: x.clone(),
        obs,
        var: Table::new("_index", vec!["gene".into()]),
        obsm: BTreeMap::from([("X_umap".into(), x.clone())]),
        layers: BTreeMap::from([("counts".into(), x)]),
    }
    .write_h5ad(&input)?;
    let run = |values: &[&str], dest: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_sc-analyse"))
            .args(["split", "--column", "sample", "--data"])
            .arg(&input)
            .arg("--subset")
            .args(values)
            .arg("--out")
            .arg(dest)
            .output()
    };
    let missing = run(&["A", "missing"], &output)?;
    assert!(!missing.status.success());
    assert!(String::from_utf8_lossy(&missing.stderr).contains("missing"));
    assert!(!output.exists());
    let result = run(&["A", "B", "A"], &output)?;
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let selected = AnnData::read_h5ad(&output)?.data;
    assert_eq!(selected.obs.index, vec!["c0", "c2", "c3"]);
    assert_eq!(
        selected.obs.columns["vdj_airr"].get_string(1).as_deref(),
        Some("a2")
    );
    for matrix in [
        &selected.x,
        &selected.obsm["X_umap"],
        &selected.layers["counts"],
    ] {
        match matrix {
            Matrix::DenseF32(a) => assert_eq!(*a, ndarray::arr2(&[[1.0], [3.0], [4.0]])),
            _ => panic!("expected dense matrix"),
        }
    }
    assert!(!run(&["B"], &output)?.status.success());
    assert_eq!(AnnData::read_h5ad(&input)?.data.obs.len(), 4);
    let split = dir.0.join("groups");
    let result = Command::new(env!("CARGO_BIN_EXE_sc-analyse"))
        .args(["split", "--by", "sample", "--data"])
        .arg(&input)
        .arg("--out")
        .arg(&split)
        .output()?;
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(fs::read_dir(&split)?.count(), 3);
    assert_eq!(
        AnnData::read_h5ad(split.join("B.h5ad"))?.data.obs.index,
        vec!["c0", "c3"]
    );
    Ok(())
}
