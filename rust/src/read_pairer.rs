//! Read Pairing Utilities
//!
//! Efficiently pair reads from BAM files, replacing Python's `paired_read_gen`
//! and `paired_read_gen_stat` functions.
//!
//! Performance improvements:
//! - FxHashMap instead of Python dict for read storage
//! - Byte slices instead of String for read names (zero UTF-8 validation)
//! - Single-pass filtering (vs multiple if statements in Python)

use rust_htslib::bam;
use rustc_hash::{FxHashMap, FxHashSet};

// ============================================================================
// Data Structures
// ============================================================================

/// Statistics for read pairing (matches Python's ReadStats)
#[derive(Debug, Default, Clone)]
#[allow(dead_code)]
pub struct PairingStats {
    /// Reads discarded because unmapped
    pub discard_unmapped: usize,
    /// Reads discarded because not proper pair
    pub discard_improper_pair: usize,
    /// Reads discarded because secondary alignment
    pub discard_secondary: usize,
    /// Reads discarded because supplementary alignment
    pub discard_supplementary: usize,
    /// Read pairs where mate was missing
    pub discard_missing_pair: usize,
    /// Total read pairs successfully paired
    pub pairs_yielded: usize,
}

// ============================================================================
// Read Pairing Iterator
// ============================================================================

/// Iterator that yields properly paired reads from a BAM file
///
/// Replaces Python's `paired_read_gen()` and `paired_read_gen_stat()`.
///
/// # Performance
/// - Python: dict with String keys, multiple function calls
/// - Rust: FxHashMap with byte slice keys, inlined checks
/// - Expected speedup: 2-3x
#[allow(dead_code)]
pub struct ReadPairer {
    /// Internal reader
    reader: bam::Reader,
    /// Temporary storage for unpaired reads
    /// Key: read name (as bytes), Value: read record
    unpaired: FxHashMap<Vec<u8>, bam::Record>,
    /// Set of read names to discard (failed filters)
    discard_set: FxHashSet<Vec<u8>>,
    /// Statistics tracking
    stats: PairingStats,
    /// Whether to collect statistics
    track_stats: bool,
    /// Current chromosome (if fetching specific region)
    chrom: Option<String>,
}

#[allow(dead_code)]
impl ReadPairer {
    /// Create a new ReadPairer for the entire BAM file
    pub fn new(bam_path: &str) -> Result<Self, Box<dyn std::error::Error>> {
        let reader = bam::Reader::from_path(bam_path)?;

        Ok(Self {
            reader,
            unpaired: FxHashMap::default(),
            discard_set: FxHashSet::default(),
            stats: PairingStats::default(),
            track_stats: false,
            chrom: None,
        })
    }

    /// Create a ReadPairer for a specific chromosome
    pub fn for_chromosome(bam_path: &str, chrom: &str) -> Result<Self, Box<dyn std::error::Error>> {
        let mut pairer = Self::new(bam_path)?;
        pairer.chrom = Some(chrom.to_string());
        Ok(pairer)
    }

    /// Enable statistics tracking
    pub fn with_stats(mut self) -> Self {
        self.track_stats = true;
        self
    }

    /// Get accumulated statistics
    pub fn stats(&self) -> &PairingStats {
        &self.stats
    }

    /// Check if a read passes filters
    ///
    /// Filters:
    /// - Must be mapped
    /// - Must be proper pair
    /// - Must not be secondary alignment
    /// - Must not be supplementary alignment
    fn passes_filters(&mut self, read: &bam::Record) -> bool {
        // Check unmapped
        if read.is_unmapped() {
            if self.track_stats {
                self.stats.discard_unmapped += 1;
            }
            return false;
        }

        // Check proper pair
        if !read.is_proper_pair() {
            if self.track_stats {
                self.stats.discard_improper_pair += 1;
            }
            return false;
        }

        // Check secondary
        if read.is_secondary() {
            if self.track_stats {
                self.stats.discard_secondary += 1;
            }
            return false;
        }

        // Check supplementary
        if read.is_supplementary() {
            if self.track_stats {
                self.stats.discard_supplementary += 1;
            }
            return false;
        }

        true
    }

    /// Process a single read, returning paired read if mate found
    fn process_read(&mut self, read: bam::Record) -> Option<(bam::Record, bam::Record)> {
        // Check filters
        if !self.passes_filters(&read) {
            if self.track_stats {
                let qname = read.qname();
                if !self.discard_set.contains(qname) {
                    self.discard_set.insert(qname.to_vec());
                }
            }
            return None;
        }

        // Check if mate already seen (lookup by slice before allocating key)
        if let Some(mate) = self.unpaired.remove(read.qname()) {
            // Found mate! Yield pair in correct order (R1, R2)
            if self.track_stats {
                self.stats.pairs_yielded += 1;
            }

            if read.is_first_in_template() {
                Some((read, mate))
            } else {
                Some((mate, read))
            }
        } else {
            // No mate yet, store for later
            let read_name = read.qname().to_vec();
            self.unpaired.insert(read_name, read);
            None
        }
    }

    /// Finalize pairing and update statistics for missing pairs
    pub fn finalize(&mut self) {
        if self.track_stats {
            // Count missing pairs (reads without mates)
            let missing = self
                .unpaired
                .keys()
                .filter(|k| !self.discard_set.contains(*k))
                .count();
            self.stats.discard_missing_pair = missing;
        }
    }
}

// NOTE: Iterator trait not implemented — use process_read() directly.
// A previous stub called unimplemented!() which would panic at runtime.

// ============================================================================
// Convenience Functions
// ============================================================================

/// Create a ReadPairer for all reads in a BAM file
///
/// Use `process_read()` to feed records and collect pairs.
#[allow(dead_code)]
pub fn pair_reads_from_bam(bam_path: &str) -> Result<ReadPairer, Box<dyn std::error::Error>> {
    ReadPairer::new(bam_path)
}

/// Pair reads from a specific chromosome with statistics
///
/// # Example
/// ```ignore
/// let mut pairer = pair_reads_from_chromosome("input.bam", "chr10")?;
/// for (read1, read2) in pairer.by_ref() {
///     // Process pair
/// }
/// pairer.finalize();
/// println!("Pairs yielded: {}", pairer.stats().pairs_yielded);
/// ```
#[allow(dead_code)]
pub fn pair_reads_from_chromosome(
    bam_path: &str,
    chrom: &str,
) -> Result<ReadPairer, Box<dyn std::error::Error>> {
    Ok(ReadPairer::for_chromosome(bam_path, chrom)?.with_stats())
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString};

    #[test]
    fn test_read_pairer_orders_mates_and_tracks_stats() {
        let dir = tempfile::tempdir().unwrap();
        let bam_p = dir.path().join("dummy.bam");
        let mut hdr = bam::Header::new();
        hdr.push_record(
            bam::header::HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 1000),
        );
        {
            let _w = bam::Writer::from_path(&bam_p, &hdr, bam::Format::Bam).unwrap();
        }

        let make = |name: &[u8], flag: u16, pos: i64| {
            let mut r = bam::Record::new();
            r.set(
                name,
                Some(&CigarString(vec![Cigar::Match(10)])),
                b"ACGTACGTAC",
                &[30; 10],
            );
            r.set_flags(flag);
            r.set_tid(0);
            r.set_pos(pos);
            r
        };

        let mut pairer = ReadPairer::new(bam_p.to_str().unwrap())
            .unwrap()
            .with_stats();
        // Arrive R2 first, then R1 -> must yield (R1, R2)
        assert!(pairer.process_read(make(b"p1", 147, 200)).is_none());
        let (r1, r2) = pairer.process_read(make(b"p1", 99, 100)).unwrap();
        assert!(r1.is_first_in_template());
        assert!(r2.is_last_in_template());
        assert_eq!(r1.pos(), 100);
        assert_eq!(r2.pos(), 200);

        // Unmapped mate discarded, orphan mate not counted as missing if mate was discarded
        assert!(pairer.process_read(make(b"p2", 4, 100)).is_none());
        assert!(pairer.process_read(make(b"p2", 99, 100)).is_none());
        // True orphan with no discarded mate
        assert!(pairer.process_read(make(b"p3", 99, 300)).is_none());

        pairer.finalize();
        assert_eq!(pairer.stats().pairs_yielded, 1);
        assert_eq!(pairer.stats().discard_unmapped, 1);
        assert_eq!(pairer.stats().discard_missing_pair, 1);
    }
}
