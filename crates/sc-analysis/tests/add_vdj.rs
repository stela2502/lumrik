use hdf5::{File, types::VarLenUnicode};
use std::{fs, path::PathBuf, process::Command, str::FromStr};

struct Scratch(PathBuf);
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn add_vdj_matches_samples_and_preserves_expression() -> anyhow::Result<()> {
    let dir = Scratch(std::env::temp_dir().join(format!(
            "lumrik-add-vdj-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)?
                .as_nanos()
        )));
    fs::create_dir(&dir.0)?;
    let data = dir.0.join("analysis.h5ad");
    let strings = |v: &[&str]| {
        v.iter()
            .map(|s| VarLenUnicode::from_str(s).unwrap())
            .collect::<Vec<_>>()
    };
    {
        let file = File::create(&data)?;
        let obs = file.create_group("obs")?;
        for (name, values) in [
            ("_index", ["A_AAAC", "B_AAAC", "A_GGGG"]),
            ("sample", ["A", "B", "A"]),
            ("cellid", ["AAAC", "AAAC", "GGGG"]),
        ] {
            obs.new_dataset_builder()
                .with_data(&strings(&values))
                .create(name)?;
        }
        obs.new_attr_builder()
            .with_data(&strings(&["sample", "cellid"]))
            .create("column-order")?;
        file.new_dataset_builder()
            .with_data(&[1_i32, 2, 3])
            .create("X")?;
    }
    let t = dir.0.join("t.tsv");
    let b = dir.0.join("b.tsv");
    let other = dir.0.join("other.tsv");
    let header = "cell_id\tsequence_id\tjunction_aa\tvendor_field\n";
    fs::write(
        &t,
        format!(
            "{header}AAAC-1\tt1\tCASS\tkeep\nAAAC-1\tt2\tCATS\tsecond\nTTTT-1\tmissing\tCAS\tx\n"
        ),
    )?;
    fs::write(
        &b,
        format!(
            "{}\tlumrik_structural_id\tlumrik_recombination_id\nAAAC-1\tb1\tCAR\tb\tAQAAAAEAAAABAAAA\tHC:test\n",
            header.trim_end()
        ),
    )?;
    fs::write(&other, format!("{header}AAAC-1\tother\tCAT\tc\n"))?;
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_sc-analyse"))
            .arg("add-vdj")
            .arg("--data")
            .arg(&data)
            .arg("--airr")
            .args([&t, &b, &other])
            .args(["--sample-names", "A", "A", "B"])
            .output()
    };
    let result = run()?;
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(String::from_utf8_lossy(&result.stderr).contains("4/5 AIRR rows"));
    assert!(!run()?.status.success(), "must refuse overwrite");
    let file = File::open(&data)?;
    assert_eq!(file.dataset("X")?.read_raw::<i32>()?, vec![1, 2, 3]);
    let obs = file.group("obs")?;
    let values = obs.dataset("vdj_airr")?.read_raw::<VarLenUnicode>()?;
    let rows: Vec<serde_json::Value> = values
        .iter()
        .map(|v| serde_json::from_str(v.as_str()))
        .collect::<Result<_, _>>()?;
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0].as_array().unwrap().len(), 3);
    assert_eq!(rows[0][0]["sequence_id"], "t1");
    assert_eq!(rows[0][0]["vendor_field"], "keep");
    assert_eq!(rows[0][1]["sequence_id"], "t2");
    assert_eq!(rows[0][2]["sequence_id"], "b1");
    assert_eq!(rows[0][2]["lumrik_structural_id"], "AQAAAAEAAAABAAAA");
    assert_eq!(rows[0][2]["lumrik_recombination_id"], "HC:test");
    assert_eq!(
        rows[1],
        serde_json::json!([{"cell_id":"AAAC-1","sequence_id":"other","junction_aa":"CAT","vendor_field":"c"}])
    );
    assert_eq!(rows[2], serde_json::json!([]));
    let order = obs.attr("column-order")?.read_raw::<VarLenUnicode>()?;
    assert_eq!(&order[..3], &strings(&["sample", "cellid", "vdj_airr"]));
    assert_eq!(
        obs.dataset("vdj_available")?.read_raw::<u64>()?,
        vec![1, 1, 1]
    );
    assert_eq!(
        obs.dataset("vdj_n_chains")?.read_raw::<u64>()?,
        vec![3, 1, 0]
    );
    assert_eq!(
        obs.dataset("vdj_receptor_type")?
            .read_raw::<VarLenUnicode>()?,
        strings(&["Unknown", "Unknown", "None"])
    );
    assert!(dir.0.join("vdj_sample_summary.tsv").is_file());
    Ok(())
}
