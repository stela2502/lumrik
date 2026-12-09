use gtf_splice_index::{IdNameKeys, MatchOptions, RefBlock, SpliceIndex, SplicedRead, Strand};

#[test]
fn cross_gene_splice_returns_both_aligned_genes() {
    let gtf = concat!(
        "chr1\tsrc\texon\t101\t150\t.\t+\t.\tgene_id \"V\"; gene_name \"Gene_V\"; transcript_id \"TV\";\n",
        "chr1\tsrc\texon\t301\t350\t.\t+\t.\tgene_id \"X\"; gene_name \"Gene_unrelated\"; transcript_id \"TX\";\n",
        "chr1\tsrc\texon\t501\t550\t.\t+\t.\tgene_id \"J\"; gene_name \"Gene_J\"; transcript_id \"TJ\";\n",
    );
    let index = SpliceIndex::new(100)
        .from_reader(std::io::Cursor::new(gtf.as_bytes()), IdNameKeys::default())
        .unwrap();
    let mut read = SplicedRead::new(
        index.chr_id("chr1").unwrap(),
        Strand::Plus,
        vec![RefBlock::new(100, 150), RefBlock::new(500, 550)],
    );
    read.junctions = vec![(150, 500)];
    read.finalize();
    let hits = index.match_genes(&read, MatchOptions::default());
    let mut names: Vec<_> = hits
        .iter()
        .map(|h| index.gene_name(h.gene_id).unwrap())
        .collect();
    names.sort_unstable();
    eprintln!(
        "Whole-read gene matches: {:?}",
        hits.iter()
            .map(|h| (index.gene_name(h.gene_id), h.best_hit.class))
            .collect::<Vec<_>>()
    );
    assert_eq!(
        names,
        vec!["Gene_J", "Gene_V"],
        "cross-gene read must retain both aligned genes and exclude skipped gene"
    );
}
