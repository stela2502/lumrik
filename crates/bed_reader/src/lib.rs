//! Independent BED interval reader; coordinates are zero-based and half-open.
use anyhow::{bail, Context, Result};
use std::{fs::File, io::{BufRead, BufReader}, path::Path};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BedRecord {
    pub chromosome: String,
    pub start: u32,
    pub end: u32,
    pub id: String,
    pub extra: Vec<String>,
}
impl BedRecord {
    pub fn name(&self) -> Option<&str> { self.extra.first().map(String::as_str) }
    pub fn strand(&self) -> Option<&str> { self.extra.get(2).map(String::as_str) }
}

pub fn read_bed(path: &Path) -> Result<Vec<BedRecord>> {
    let file = File::open(path).with_context(|| format!("Cannot open BED '{}'; check the path and read permissions", path.display()))?;
    let reader: Box<dyn BufRead> = if path.extension().is_some_and(|x| x == "gz") {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
    } else { Box::new(BufReader::new(file)) };
    parse_bed(reader).with_context(|| format!("Cannot read BED '{}'; expected tab-separated chromosome, start, end and optional columns", path.display()))
}

pub fn parse_bed(reader: impl BufRead) -> Result<Vec<BedRecord>> {
    let mut out = Vec::new();
    for (i, line) in reader.lines().enumerate() {
        let n = i + 1;
        let line = line.with_context(|| format!("Reading BED line {n}"))?;
        if line.trim().is_empty() || line.starts_with('#') || line.starts_with("track ") || line.starts_with("browser ") { continue; }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() < 3 || f[0].is_empty() { bail!("BED line {n}: expected chromosome and two tab-separated coordinates"); }
        let start: u32 = f[1].parse().with_context(|| format!("BED line {n}: start '{}' must be a nonnegative integer", f[1]))?;
        let end: u32 = f[2].parse().with_context(|| format!("BED line {n}: end '{}' must be a nonnegative integer", f[2]))?;
        if start >= end { bail!("BED line {n}: start {start} must be less than end {end}"); }
        out.push(BedRecord { chromosome: f[0].into(), start, end, id: format!("region_{n}"), extra: f[3..].iter().map(|x| x.to_string()).collect() });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn preserves_duplicates_and_extra_columns() {
        let records = parse_bed(&b"# header\nchr1\t1\t9\ta\t0\t+\t\nchr1\t1\t9\tb\n"[..]).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].id, "region_2");
        assert_eq!(records[0].extra, ["a", "0", "+", ""]);
        assert_eq!(records[0].strand(), Some("+"));
        assert_eq!(records[1].name(), Some("b"));
    }
    #[test]
    fn invalid_coordinates_report_line() {
        assert!(parse_bed(&b"chr1\t9\t1\n"[..]).unwrap_err().to_string().contains("line 1"));
    }
}
