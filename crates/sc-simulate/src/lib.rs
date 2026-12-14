//! Reference-backed raw sequencing fixture generation.
mod materialize_norn_test_data;
mod ont_fixture;

pub fn run() -> anyhow::Result<()> {
    materialize_norn_test_data::run(std::env::args())
}

/// Generate or verify a reference-backed ONT experiment.
pub fn generate_ont(config: &std::path::Path, out: &std::path::Path, verify: bool) -> anyhow::Result<()> {
    ont_fixture::execute(config, out, verify)
}

mod dream;
