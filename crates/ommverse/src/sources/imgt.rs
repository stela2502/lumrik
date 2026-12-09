//! Shared, organism-independent IMGT/GENE-DB acquisition.
use super::{ProviderSpec, ResourceSpec, download, resolved};
use std::path::Path;

const BASE: &str = "https://www.imgt.org/download/GENE-DB";
const FILES: &[(&str, &str, &str)] = &[
    ("imgt_release", "RELEASE", "text"),
    ("imgt_documentation", "README.txt", "text"),
    (
        "imgt_gene_list",
        "IMGTGENEDB-GeneList",
        "semicolon-separated",
    ),
    (
        "imgt_germline_nt",
        "IMGTGENEDB-ReferenceSequences.fasta-nt-WithoutGaps-F+ORF+allP",
        "fasta",
    ),
];

pub(super) fn fetch(cache_root: &Path) -> (Vec<ResourceSpec>, Vec<String>) {
    // Shared across assemblies, even if the caller uses a relative cache path.
    let root = cache_root.join("IMGT").join("GENE-DB");
    let mut resources = Vec::new();
    let mut failures = Vec::new();
    for &(kind, name, format) in FILES {
        let path = root.join(name);
        let url = format!("{BASE}/{}", name.replace('+', "%2B"));
        let mut resource = ResourceSpec {
            kind: kind.into(),
            source: "IMGT/GENE-DB".into(),
            release: None,
            format: Some(format.into()),
            file: Some(Path::new("..").join("IMGT").join("GENE-DB").join(name)),
            providers: vec![ProviderSpec {
                name: "IMGT".into(),
                url: url.clone(),
                priority: 10,
                adapter: None,
            }],
            resolved: None,
        };
        match download(&url, &path) {
            Ok(()) => resource.resolved = Some(resolved("IMGT".into(), url, Some(&path))),
            Err(err) => {
                let message = format!("{kind}: {err:#}");
                eprintln!("[ommverse] warning: {message}");
                failures.push(message);
            }
        }
        resources.push(resource);
    }
    if let Ok(release) = std::fs::read_to_string(root.join("RELEASE")) {
        for resource in &mut resources {
            resource.release = Some(release.trim().to_owned());
        }
    }
    (resources, failures)
}
