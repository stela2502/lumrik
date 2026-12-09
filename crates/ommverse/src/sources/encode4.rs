use anyhow::{Context, Result};
use std::path::{Path, PathBuf};
use std::process::Command;

/// ENCODE4 representative DNA-associated-protein peaks.  This is the UCSC
/// integrated rPeak backbone: 912 factors aggregated across 1,152 biosamples.
pub const HG38_TF_RPEAKS_URL: &str =
    "https://hgdownload.soe.ucsc.edu/gbdb/hg38/encode4/regulation/tfRpeak/TFrPeakClusters.bb";

pub fn tf_rpeaks_url(assembly: &str) -> Option<&'static str> {
    match assembly {
        "hg38" => Some(HG38_TF_RPEAKS_URL),
        _ => None,
    }
}

pub fn fetch(assembly: &str, root: &Path) -> Result<Option<PathBuf>> {
    let Some(url) = tf_rpeaks_url(assembly) else {
        return Ok(None);
    };
    let dir = root.join("Chromatin").join("ENCODE4");
    std::fs::create_dir_all(&dir)?;
    let out = dir.join("TFrPeakClusters.bb");
    if !out.is_file() {
        eprintln!("[ommverse] fetch {url}");
        let status = Command::new("wget")
            .args(["--continue", "--output-document"])
            .arg(&out)
            .arg(url)
            .status()
            .with_context(|| format!("starting wget for {url}"))?;
        if !status.success() {
            anyhow::bail!("wget failed for {url}");
        }
    }
    Ok(Some(out))
}

/// Resolve the detailed rPeak resource from the existing reference manifest.
/// Missing resources require explicit approval (size is not assumed known).
pub fn prepare_query_resource(omm: &crate::Ommverse, offline: bool, yes: bool) -> Result<PathBuf> {
    let config = omm.source_root.join("sources.yaml");
    let manifest = super::SourceManifest::load_optional(&config)?.or_else(|| omm.sources.clone());
    let resource = manifest.as_ref().and_then(|m| {
        m.resources
            .iter()
            .find(|r| r.source.eq_ignore_ascii_case("encode4") && r.kind == "protein_binding")
    });
    let path = omm.source_root.join(
        resource
            .and_then(|r| r.file.as_deref())
            .unwrap_or(Path::new("Chromatin/ENCODE4/TFrPeakClusters.bb")),
    );
    if !path.is_file() {
        let url = resource
            .and_then(|r| r.providers.iter().min_by_key(|p| p.priority))
            .map(|p| p.url.as_str())
            .or_else(|| tf_rpeaks_url(&omm.assembly))
            .context("no configured ENCODE rPeak URL")?;
        if offline {
            anyhow::bail!(
                "offline: missing {} ({}; configuration {})",
                path.display(),
                url,
                config.display()
            );
        }
        eprintln!(
            "[ommverse] Required download (size unknown, persistent cache): {url} -> {}",
            path.display()
        );
        if !yes {
            anyhow::bail!(
                "download requires --yes; configuration {}",
                config.display()
            );
        }
        super::download(url, &path).with_context(|| {
            format!(
                "could not download {url}; try again later or adjust {}",
                config.display()
            )
        })?;
    }
    bigtools::BigBedRead::open_file(&path).with_context(|| {
        format!(
            "invalid cached BigBed {}; check {}",
            path.display(),
            config.display()
        )
    })?;
    Ok(path)
}
