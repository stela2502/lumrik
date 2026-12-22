use anyhow::Result;
use std::path::{Path, PathBuf};

/// ENCODE4 representative DNA-associated-protein peaks.  This is the UCSC
/// integrated rPeak backbone: 912 factors aggregated across 1,152 biosamples.
pub const HG38_TF_RPEAKS_URL: &str =
    "https://hgdownload.soe.ucsc.edu/gbdb/hg38/encode4/regulation/tfRpeak/TFrPeakClusters.bb";

impl super::ProviderSpec {
pub fn tf_rpeaks_url(assembly: &str) -> Option<&'static str> {
    match assembly {
        "hg38" => Some(HG38_TF_RPEAKS_URL),
        _ => None,
    }
}
}

impl super::ResourceSpec {
    pub fn fetch_encode4(assembly: &str, root: &Path) -> Result<Option<PathBuf>> {
        let Some(url) = super::ProviderSpec::tf_rpeaks_url(assembly) else { return Ok(None); };
        let path = root.join("Chromatin").join("ENCODE4/TFrPeakClusters.bb");
        Self::download(url, &path)?;
        Ok(Some(path))
    }
}
