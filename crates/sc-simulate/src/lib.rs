//! Reference-backed raw sequencing fixture generation.
mod materialize_norn_test_data;
mod ont_fixture;
mod dream;
mod bulk_fixture;
pub use materialize_norn_test_data::Args as FixtureArgs;
pub use dream::Region as DreamRegion;
pub use ont_fixture::Fixture as OntFixture;
