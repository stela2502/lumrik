use std::process::Command;

#[test]
fn exported_query_runs_through_cli() {
    let fixture = ommverse::test_case().expect("build test reference");
    let grammar = fixture.root.join("query.yaml");
    let output = fixture.root.join("result.tsv");
    let run = |args: &[&str]| {
        let result = Command::new(env!("CARGO_BIN_EXE_ommverse"))
            .current_dir(&fixture.root)
            .args(args)
            .output()
            .expect("launch ommverse");
        assert!(result.status.success(), "{args:?}: {}", String::from_utf8_lossy(&result.stderr));
    };
    run(&["grammar", "export", "peak-comparison", "--documented", "-o", grammar.to_str().unwrap()]);
    run(&["grammar", "check", "--grammar", grammar.to_str().unwrap(), "--ommverse", fixture.index.to_str().unwrap(), "--offline"]);
    run(&["annotate", "--bed", fixture.bed.to_str().unwrap(), "--ommverse", fixture.index.to_str().unwrap(), "--grammar", grammar.to_str().unwrap(), "--output", output.to_str().unwrap(), "--offline"]);
    let rows = std::fs::read_to_string(&output).unwrap();
    let row: Vec<_> = rows.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!((&row[7..9], row[10], row[11], row[15]), (&["matched", "peak"][..], "150", "250", "50"), "{rows}");
    let stats = std::fs::read_to_string(output.with_extension("statistics.tsv")).unwrap();
    assert!(stats.lines().any(|line| line.ends_with("\tintersection_bp\t50")), "{stats}");
    assert!(output.with_extension("resolved.yaml").is_file());
}
