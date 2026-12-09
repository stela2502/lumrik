use sc_vdj::{Chain, SegmentKind, Strand, VdjIndex, VdjSegment};

#[test]
fn cross_gene_splice_retains_both_segment_ids() {
    let segment = |name: &str, kind, start, end| VdjSegment {
        id: 0,
        name: name.into(),
        transcript_id: name.into(),
        gene_id: name.into(),
        chain: Chain::Igh,
        kind,
        chromosome: "chr1".into(),
        start,
        end,
        strand: Strand::Plus,
        exon_blocks: vec![(start, end)],
        coding_start: None,
        sequence: vec![b'A'; (end - start) as usize],
    };
    let index = VdjIndex::from_segments(vec![
        segment("Gene_V", SegmentKind::V, 100, 150),
        segment("Gene_unrelated", SegmentKind::D, 300, 350),
        segment("Gene_J", SegmentKind::J, 500, 550),
    ])
    .unwrap();
    // 50M350N50M at zero-based position 100.
    let ids = index.overlapping("chr1", &[(100, 150), (500, 550)]);
    let mut names: Vec<_> = ids
        .iter()
        .map(|&id| index.segment(id).unwrap().name.as_str())
        .collect();
    names.sort_unstable();
    assert_eq!(
        names,
        vec!["Gene_J", "Gene_V"],
        "incorrect VDJ block overlap assignments"
    );
}
