use anyhow::Result;
use sc_analysis::add_vdj::AddVdjCli;
use clap::{Parser, Subcommand};
use sc_analysis::annotate::AnnotateCli;
use sc_analysis::cli::AnalysisCli;
use sc_analysis::snp::{SnpCli, run};
use sc_analysis::split::SplitCli;

#[derive(Parser)]
#[command(name = "sc-analyse", version, about = "Lumrik single-cell analysis")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Analyze single-cell gene expression data.
    Gex(AnalysisCli),
    /// Analyze single-cell SNP evidence.
    Snp(SnpCli),
    /// Import annotation table columns into H5AD obs.
    Annotate(AnnotateCli),
    /// Import AIRR receptor records into an existing H5AD in place.
    AddVdj(AddVdjCli),
    /// Split an H5AD by values in an obs column.
    Split(SplitCli),
}

fn main() -> Result<()> {
    match Cli::parse().command {
        Command::Gex(cli) => cli.run(),
        Command::Snp(cli) => run(cli),
        Command::Annotate(cli) => cli.run(),
        Command::AddVdj(cli) => cli.run(),
        Command::Split(cli) => cli.run(),
    }
}
