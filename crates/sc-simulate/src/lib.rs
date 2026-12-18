//! Reference-backed raw sequencing fixture generation.
mod materialize_norn_test_data;
mod ont_fixture;

pub fn run() -> anyhow::Result<()> {
    materialize_norn_test_data::Args::run(std::env::args())
}

/// Generate or verify a reference-backed ONT experiment.
pub fn generate_ont(config: &std::path::Path, out: &std::path::Path, verify: bool) -> anyhow::Result<()> {
    ont_fixture::Fixture::execute(config, out, verify)
}

mod dream;

mod bulk_fixture;

/// Generate the paired-end mutation discovery fixture without external data.
pub fn generate_bulk(out: &std::path::Path) -> anyhow::Result<()> {
    materialize_norn_test_data::Args::generate_bulk(out)
}

/// Generate a self-contained mixed B/T experiment.
pub fn generate_dream(out: &std::path::Path, cells_per_type: usize) -> anyhow::Result<()> {
    dream::Region::synthetic(out, cells_per_type)
}
