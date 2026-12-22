use anyhow::Result;
use std::path::{Path, PathBuf};

pub const HG38_ENHANCERS_URL: &str = "https://fantom.gsc.riken.jp/5/datafiles/reprocessed/hg38_latest/extra/enhancer/F5.hg38.enhancers.bed.gz";

impl super::ProviderSpec {
pub fn enhancer_url(assembly: &str) -> Option<&'static str> {
    match assembly {
        "hg38" => Some(HG38_ENHANCERS_URL),
        _ => None,
    }
}
}

impl super::ResourceSpec {
    pub fn fetch_fantom5(assembly: &str, root: &Path) -> Result<Option<PathBuf>> {
        let Some(url) = super::ProviderSpec::enhancer_url(assembly) else { return Ok(None); };
        let path = root.join("Chromatin").join("FANTOM5/F5.hg38.enhancers.bed.gz");
        Self::download(url, &path)?;
        Ok(Some(path))
    }
}
