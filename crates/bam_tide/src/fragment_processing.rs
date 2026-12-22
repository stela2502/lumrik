//! Shared grouping and ordered, worker-local BAM batch processing.
use anyhow::{ensure, Context, Result};
use rust_htslib::bam::{self, Read};
use std::path::Path;
use rust_htslib::bam::Record;
use std::collections::HashSet;
use crate::quantification::bam_collector::read_group::ReadGroup;

#[derive(Debug, Clone)]
pub struct BamFetchRegion {
    pub chromosome: String,
    pub start: u32,
    pub end: u32,
}

pub enum BamInput {
    Sequential(bam::Reader),
    Indexed {
        reader: bam::IndexedReader,
        regions: Vec<BamFetchRegion>,
        next_region: usize,
        active_region: bool,
        unmapped_started: bool,
        done: bool,
    },
}

impl BamInput {
    /// Preserve physical record order, even when a BAM index exists.
    pub fn open_sequential(path: &Path) -> Result<Self> {
        Ok(Self::Sequential(bam::Reader::from_path(path)
            .with_context(|| format!("opening {}", path.display()))?))
    }

    pub fn records(&mut self) -> impl Iterator<Item = Result<Record>> + '_ {
        std::iter::from_fn(move || {
            let mut record = Record::new();
            self.next_record(&mut record).map(|result| result.map(|_| record))
        })
    }

    pub fn open(path: &Path, regions: Vec<BamFetchRegion>) -> Result<Self> {
        match bam::IndexedReader::from_path(path) {
            Ok(reader) => Ok(Self::Indexed {
                reader,
                regions,
                next_region: 0,
                active_region: false,
                unmapped_started: false,
                done: false,
            }),
            Err(_) => Ok(Self::Sequential(
                bam::Reader::from_path(path)
                    .with_context(|| format!("opening {}", path.display()))?,
            )),
        }
    }

    pub fn set_threads(&mut self, threads: usize) -> Result<()> {
        match self {
            Self::Sequential(reader) => reader.set_threads(threads),
            Self::Indexed { reader, .. } => reader.set_threads(threads),
        }
        .context("configuring multithreaded BAM decoding")
    }

    pub fn header(&self) -> bam::HeaderView {
        match self {
            Self::Sequential(reader) => reader.header().to_owned(),
            Self::Indexed { reader, .. } => reader.header().to_owned(),
        }
    }

    pub fn next_record(&mut self, record: &mut bam::Record) -> Option<Result<()>> {
        match self {
            Self::Sequential(reader) => {
                reader.read(record).map(|result| result.map_err(Into::into))
            }
            Self::Indexed {
                reader,
                regions,
                next_region,
                active_region,
                unmapped_started,
                done,
            } => loop {
                if *done {
                    return None;
                }
                if *active_region {
                    if let Some(result) = reader.read(record) {
                        return Some(result.context("reading indexed BAM region"));
                    }
                    *active_region = false;
                }
                if *next_region < regions.len() {
                    let region = &regions[*next_region];
                    *next_region += 1;
                    if reader
                        .fetch((
                            region.chromosome.as_bytes(),
                            region.start as i64,
                            region.end as i64,
                        ))
                        .is_err()
                    {
                        continue;
                    }
                    *active_region = true;
                    continue;
                }
                if !*unmapped_started {
                    *unmapped_started = true;
                    if let Err(error) = reader.fetch(bam::FetchDefinition::Unmapped) {
                        eprintln!(
                            "indexed BAM unmapped fetch unavailable; skipping unmapped records: {}",
                            error
                        );
                        *done = true;
                        return None;
                    }
                    *active_region = true;
                    continue;
                }
                *done = true;
                return None;
            },
        }
    }
}

/// Bounded evidence batches for streams that cannot require strict QNAME
/// collation (including indexed BAM traversal). Only consecutive resolved
/// query keys are grouped; unresolved records do not change the active key.
pub struct EvidenceBatch<K, D> {
    key: Option<K>,
    data: D,
    accepted: usize,
    limit: usize,
    records: usize,
}

impl<K: Eq, D: Default> EvidenceBatch<K, D> {
    pub fn new(limit: usize) -> Self {
        assert!(limit > 0);
        Self { key: None, data: D::default(), accepted: 0, limit, records: 0 }
    }

    /// Count input records, extending a record cap through the active query.
    pub fn admit(&mut self, key: Option<&K>, cap: Option<usize>) -> bool {
        if cap.is_some_and(|limit| self.records >= limit) && key != self.key.as_ref() {
            return false;
        }
        self.records = self.records.saturating_add(1);
        true
    }

    pub fn records(&self) -> usize { self.records }

    /// Return whether a new query started and any completed evidence batch.
    pub fn begin_query(&mut self, key: K) -> (bool, Option<D>) {
        if self.key.as_ref() == Some(&key) { return (false, None); }
        self.key = Some(key);
        let completed = if self.accepted >= self.limit { self.take() } else { None };
        (true, completed)
    }

    pub fn accept(&mut self) -> &mut D {
        self.accepted = self.accepted.saturating_add(1);
        &mut self.data
    }

    pub fn take(&mut self) -> Option<D> {
        if self.accepted == 0 { return None; }
        self.accepted = 0;
        Some(std::mem::take(&mut self.data))
    }
}

/// Collect a consumer-specific representation of a complete fragment.
/// Grouping precedes filtering, preserving mate and supplementary evidence.
pub trait ReadCollector: Sized + Send + Sync {
    fn from_feature(group: ReadGroup) -> Result<Option<Self>>;
}

impl ReadCollector for ReadGroup {
    fn from_feature(group: ReadGroup) -> Result<Option<Self>> { Ok(Some(group)) }
}

pub use scdata::DataCollector;

impl DataCollector for crate::quantification::new_transcript_data::NewTranscriptData {
    type MergeReport = ();
    fn merge(&mut self, other: Self) -> Result<()> {
        Self::merge(self, other)
    }
}

impl DataCollector for crate::summary_table::CoverageCounts {
    type MergeReport = ();
    fn merge(&mut self, other: Self) -> Result<()> {
        Self::merge(self, &other);
        Ok(())
    }
}

/// Consecutive QNAME grouping. Strict checking retains completed names and
/// therefore costs memory proportional to the number of fragments.
pub struct FragmentBuffer {
    current: Option<ReadGroup>,
    seen: Option<HashSet<Vec<u8>>>,
}

impl FragmentBuffer {
    pub fn new(check_collation: bool) -> Self {
        Self { current: None, seen: check_collation.then(HashSet::new) }
    }

    pub fn push(&mut self, record: Record) -> Result<Option<ReadGroup>> {
        if let Some(group) = self.current.as_mut() {
            if group.qname() == record.qname() {
                group.push(record)?;
                return Ok(None);
            }
        }
        let completed = self.current.take();
        if let Some(seen) = self.seen.as_mut() {
            if let Some(group) = completed.as_ref() { seen.insert(group.qname().to_vec()); }
            ensure!(!seen.contains(record.qname()), "non-collated BAM; use samtools collate or sort -n");
        }
        self.current = Some(ReadGroup::new(record));
        Ok(completed)
    }

    pub fn finish(&mut self) -> Option<ReadGroup> { self.current.take() }

    /// Pull one complete fragment, optionally transforming or filtering records
    /// before grouping (e.g. transcriptome-to-genome projection).
    pub fn next_group<E: Into<anyhow::Error>>(
        &mut self,
        records: &mut impl Iterator<Item = std::result::Result<Record, E>>,
        mut prepare: impl FnMut(Record) -> Result<Option<Record>>,
    ) -> Result<Option<ReadGroup>> {
        for record in records {
            if let Some(record) = prepare(record.map_err(Into::into)?)? {
                if let Some(group) = self.push(record)? { return Ok(Some(group)); }
            }
        }
        Ok(self.finish())
    }

    /// Reuse the caller's batch allocation and collect at most `limit` fragments.
    pub fn next_batch<R: ReadCollector, E: Into<anyhow::Error>>(
        &mut self,
        records: &mut impl Iterator<Item = std::result::Result<Record, E>>,
        batch: &mut Vec<R>,
        limit: usize,
    ) -> Result<()> {
        ensure!(limit > 0, "fragment batch size must be positive");
        batch.clear();
        while batch.len() < limit {
            let Some(group) = self.next_group(records, |record| Ok(Some(record)))? else { break; };
            if let Some(read) = R::from_feature(group)? { batch.push(read); }
        }
        Ok(())
    }

}

#[cfg(test)]
mod tests {
    use super::*;
    #[derive(Default)]
    struct Counts(Vec<usize>);
    impl DataCollector for Counts {
        type MergeReport = ();
        fn merge(&mut self, other: Self) -> Result<()> { self.0.extend(other.0); Ok(()) }
    }
    #[test]
    fn evidence_batch_keeps_query_and_cap_boundaries() {
        let mut batch = EvidenceBatch::<u64, Vec<u64>>::new(2);
        assert!(batch.admit(Some(&1), Some(3)));
        assert_eq!(batch.begin_query(1), (true, None));
        batch.accept().push(10);
        assert!(batch.admit(Some(&1), Some(3)));
        assert_eq!(batch.begin_query(1), (false, None));
        batch.accept().push(11);
        assert!(batch.admit(None, Some(3)));
        assert!(batch.admit(Some(&1), Some(3)));
        assert_eq!(batch.begin_query(1), (false, None));
        batch.accept().push(12);
        assert!(!batch.admit(Some(&2), Some(3)));
        assert_eq!(batch.records(), 4);
        assert_eq!(batch.begin_query(2), (true, Some(vec![10, 11, 12])));
        batch.accept().push(20);
        assert_eq!(batch.take(), Some(vec![20]));
        assert_eq!(batch.take(), None);
    }

    #[test]
    fn ordered_parallel_collection() {
        let reads: Vec<_> = (0..101).collect();
        for threads in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            let mut output = Counts::default();
            pool.install(|| output.collect_batch(&reads, 7, |d, r| {
                d.0.push(*r); Ok(())
            })).unwrap();
            assert_eq!(output.0, reads);
        }
    }
    fn record(name: &[u8], flags: u16) -> Record {
        let mut r = Record::new();
        r.set(name, None, b"A", &[30]);
        r.set_flags(flags);
        r
    }
    #[test]
    fn grouping_preserves_mates_and_supplementary_records() {
        let mut buffer = FragmentBuffer::new(true);
        assert!(buffer.push(record(b"a", 65)).unwrap().is_none());
        assert!(buffer.push(record(b"a", 129)).unwrap().is_none());
        assert!(buffer.push(record(b"a", 2048)).unwrap().is_none());
        let group = buffer.push(record(b"b", 0)).unwrap().unwrap();
        assert_eq!(group.records().len(), 3);
        assert_eq!(buffer.finish().unwrap().qname(), b"b");
    }
    #[test]
    fn rejects_noncollated_input() {
        let mut buffer = FragmentBuffer::new(true);
        buffer.push(record(b"a", 0)).unwrap();
        buffer.push(record(b"b", 0)).unwrap();
        assert!(buffer.push(record(b"a", 0)).is_err());
    }
}
