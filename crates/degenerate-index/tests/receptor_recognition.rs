use degenerate_index::{BuildConfig, Builder};
use onehot_dna::OneHotSequence;

// Human ClonoMap calls: IGHV3-79/IGHD5-18/IGHJ4 and TRAV17/TRAJ53.
const IGH: &[u8] = b"CAGACTGTGGTGGATACAGCTATGGTGGGATATGACTAC";
const TRA: &[u8] = b"GCTACGGACAGGGCGGGAGGTAGCAACTATAAACTGACA";
// Mouse Iglv3, existing sc-vdj reference.vdjidx integration fixture.
const IGL: &[u8] = b"GTACCTGCATTATGGCCTGGACTCCTCTCTTCTTCTTCTTTGTTCTTCATTGCTCAGGTTCTTTCTCCCAACTTGTGCTCACTCAGTCATCTTCAGCCTCTTTCTCCCTGGGAGCCTCAGCAAAACTCACGTGCACCTTGAGTAGTCAGCACAGTACGTACACCATTGAATGGTATCAGCAACAGCCACTCAAGCCTCCTAAGTATGTGATGGAGCTTAAGAAAGATGGAAGCCACAGCACAGGTGATGGGATTCCTGATCGCTTCTCTGGATCCAGCTCTGGTGCTGATCGCTACCTTAGCATTTCCAACATCCAGCCTGAAGATGAAGCAATATACATCTGTGGTGTGGGTGATACAATTAAGGAACAATTTGTGTAAC";
const BASES: &[u8] = b"ACGT";
fn seq(s: &[u8]) -> OneHotSequence {
    OneHotSequence::from_bytes(s)
}
fn mutate(s: &mut [u8], p: usize) {
    s[p] = BASES[(BASES.iter().position(|&b| b == s[p]).unwrap() + 1) % 4];
}

#[test]
fn receptor_compression_and_held_out_specificity() {
    let mut builder = Builder::<32, &str>::new(BuildConfig {
        min_information_bits: 56.0,
        max_merge_positions: 3,
    });
    let mut training = Vec::new();
    for &a in BASES {
        for &b in BASES {
            for &c in BASES {
                let mut read = IGH.to_vec();
                read[10] = a;
                read[15] = b;
                read[20] = c;
                builder.add("IGH", &seq(&read));
                training.push(read);
            }
        }
    }
    let index = builder.build();
    let raw_windows = training.len() * (IGH.len() - 31);
    eprintln!(
        "IGH: {} training sequences, {} input windows, {} masks, {:.1}x compression",
        training.len(),
        raw_windows,
        index.mask_count(),
        raw_windows as f64 / index.mask_count() as f64
    );
    assert!(
        index.mask_count() <= IGH.len() - 31,
        "expected at most one mask per offset"
    );
    for read in &training {
        for fragment in read.windows(32) {
            assert!(index.find_matches(&seq(fragment), 0).contains_key("IGH"));
        }
    }
    let mut positives = 0;
    for read in &training {
        for fragment in read.windows(32) {
            let mut held_out = fragment.to_vec();
            // Positions outside all three training mutation sites, for every offset.
            mutate(&mut held_out, 0);
            mutate(&mut held_out, 31);
            assert!(index.find_matches(&seq(&held_out), 2).contains_key("IGH"));
            positives += 1;
        }
    }
    let mut negatives = 0;
    for (label, reference) in [("TRA", TRA), ("IGL", IGL)] {
        for fragment in reference.windows(32) {
            for p in 0..=32 {
                let mut read = fragment.to_vec();
                if p < 32 {
                    mutate(&mut read, p);
                }
                assert!(
                    !index.find_matches(&seq(&read), 2).contains_key("IGH"),
                    "false positive {label}: {}",
                    String::from_utf8_lossy(&read)
                );
                negatives += 1;
            }
        }
    }
    eprintln!("Held-out IGH fragments: {positives}; negative TRA/IGL fragments: {negatives}; false positives: 0");
}
