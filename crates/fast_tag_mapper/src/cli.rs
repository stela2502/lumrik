use clap::Args;

use crate::{BuiltinTagSet, FastMapper};

#[derive(Debug, Clone, Args)]
pub struct FastMapperCli {
    /// Built-in BD sample tags
    #[arg(long, value_enum)]
    pub species: Option<BuiltinTagSet>,

    /// Additional FASTA file containing feature tags
    #[arg(long)]
    pub tags: Option<lumrik_clap::ReadableFile>,

    /// Minimum supporting exact 16-bp seed hits
    #[arg(long, default_value_t = 20)]
    pub min_hits: u32,
}

impl FastMapperCli {
    pub fn mapper(&self) -> anyhow::Result<FastMapper> {
        let mut mapper = match self.species {
            Some(BuiltinTagSet::Mouse) => FastMapper::mouse_samples(),
            Some(BuiltinTagSet::Human) => FastMapper::human_samples(),
            None => FastMapper::new(),
        };

        if let Some(path) = &self.tags {
            mapper.load_fasta(path)?;
        }

        Ok(mapper.with_min_hits(self.min_hits))
    }
}
