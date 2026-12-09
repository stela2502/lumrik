// Verify that every executable in this crate reports its Cargo package version.
// These are integration tests: Cargo builds the binaries and supplies their paths.
use std::process::Command;

fn check_version(binary: &str, path: &str) {
    let output = Command::new(path)
        .arg("--version")
        .output()
        .unwrap_or_else(|e| panic!("could not execute {binary}: {e}"));
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "{binary} --version failed ({}): stdout={stdout:?}, stderr={stderr:?}",
        output.status
    );
    let version = env!("CARGO_PKG_VERSION");
    assert!(
        stdout.contains(version),
        "{binary} --version should contain Cargo package version {version:?}; got {stdout:?}"
    );
}

#[test]
fn version_convert_feature_observations_0() {
    check_version(
        "convert-feature-observations",
        env!("CARGO_BIN_EXE_convert-feature-observations"),
    );
}

#[test]
fn version_mex_compare_1() {
    check_version("mex-compare", env!("CARGO_BIN_EXE_mex-compare"));
}

#[test]
fn version_nelrune_2() {
    check_version("nelrune", env!("CARGO_BIN_EXE_nelrune"));
}

#[test]
fn version_nelrune_reference_map_3() {
    check_version(
        "nelrune-reference-map",
        env!("CARGO_BIN_EXE_nelrune-reference-map"),
    );
}
