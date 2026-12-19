//! Public paired-read SNV contract. Proptest reports the minimized input on failure.
//! Keep any confirmed regression as a literal call to check_swaps.
use proptest::{prelude::*, test_runner::RngSeed};
use rust_htslib::bam::{
    self,
    header::HeaderRecord,
    record::{Cigar, CigarString},
};
use std::{fs, path::Path};
use wasp2_rust::{unified_make_reads, UnifiedConfig};

// Phase set, reversed genotype orientation, second ALT.
type Site = (u8, bool, bool);

fn write_pair(path: &Path, contig: &str) {
    let mut header = bam::Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", contig)
            .push_tag(b"LN", 500),
    );
    let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    let cigar = CigarString(vec![Cigar::Match(8)]);
    for flag in [99, 147] {
        let mut record = bam::Record::new();
        record.set(
            b"pair",
            Some(&cigar),
            b"AAAAAAAA",
            &[10, 11, 12, 13, 14, 15, 16, 17],
        );
        record.set_tid(0);
        record.set_mtid(0);
        record.set_pos(100);
        record.set_mpos(100);
        record.set_flags(flag);
        record.set_insert_size(if flag == 99 { 8 } else { -8 });
        writer.write(&record).unwrap();
    }
}

// Exhaust all per-site strings. Reject a string if any two sites in the
// same block imply opposite haplotypes. Never emit the unchanged fragment.
fn expected(sites: &[Site]) -> Vec<String> {
    let mut sequences = Vec::new();
    for mask in 1..(1 << sites.len()) {
        let alt = |i: usize| (mask >> i) & 1 != 0;
        let mut bases = [b'A'; 8];
        for (i, &(block, reversed, second)) in sites.iter().enumerate() {
            if (0..i).any(|j| sites[j].0 == block && (alt(j) ^ sites[j].1) != (alt(i) ^ reversed)) {
                break;
            }
            if alt(i) {
                bases[i + 1] = if second { b'G' } else { b'C' };
            }
            if i + 1 == sites.len() {
                sequences.push(String::from_utf8(bases.to_vec()).unwrap());
            }
        }
    }
    sequences.sort();
    sequences
}

fn check_swaps(sites: &[Site], threads: usize, contig: &str) {
    let dir = tempfile::tempdir().unwrap();
    let [bam, bed, one, two] =
        ["input.bam", "sites.bed", "one.fq", "two.fq"].map(|f| dir.path().join(f));
    write_pair(&bam, contig);
    let mut rows = String::new();
    for (i, &(block, reversed, second)) in sites.iter().enumerate() {
        let index = if second { 2 } else { 1 };
        let gt = if reversed {
            format!("{index}|0")
        } else {
            format!("0|{index}")
        };
        rows.push_str(&format!(
            "{contig}\t{}\t{}\tA\tC,G\t{gt}@{block}\n",
            101 + i,
            102 + i
        ));
    }
    fs::write(&bed, rows).unwrap();
    let config = UnifiedConfig {
        read_threads: threads,
        compress_output: false,
        pair_buffer_reserve: 1,
        channel_buffer: 4,
        ..Default::default()
    };
    unified_make_reads(
        bam.to_str().unwrap(),
        bed.to_str().unwrap(),
        one.to_str().unwrap(),
        two.to_str().unwrap(),
        &config,
    )
    .unwrap();
    let r1 = fs::read_to_string(one).unwrap();
    let r2 = fs::read_to_string(two).unwrap();
    let lines1 = r1.lines().collect::<Vec<_>>();
    let lines2 = r2.lines().collect::<Vec<_>>();
    let oracle = expected(sites);
    assert_eq!(lines1.len(), 4 * oracle.len());
    assert_eq!(lines2.len(), lines1.len());
    let mut observed = Vec::new();
    for (a, b) in lines1.chunks(4).zip(lines2.chunks(4)) {
        assert_eq!(a[3], "+,-./012");
        assert_eq!(b[3], "210/.-,+");
        let reverse: String = a[1]
            .chars()
            .rev()
            .map(|base| match base {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                _ => panic!("unexpected base"),
            })
            .collect();
        assert_eq!(b[1], reverse);
        observed.push(a[1].to_owned());
    }
    observed.sort();
    assert_eq!(observed, oracle);
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 250,
        rng_seed: RngSeed::Fixed(0x5741_5350),
        failure_persistence: None,
        ..ProptestConfig::default()
    })]
    #[test]
    fn paired_phase_sets(sites in prop::collection::vec((1u8..=3,any::<bool>(),any::<bool>()),1..=5)) {
        for threads in [1,4] {
            check_swaps(&sites,threads,"chr1");
        }
    }
}

#[test]
fn same_swaps_on_renamed_contig() {
    let sites = [(2, true, true), (1, false, false), (2, false, false)];
    for contig in ["chr1", "scaffold_20"] {
        check_swaps(&sites, 1, contig);
    }
}
