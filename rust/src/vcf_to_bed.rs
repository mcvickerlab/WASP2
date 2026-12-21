//! VCF to BED conversion using noodles
//!
//! Replaces bcftools subprocess with pure Rust implementation for VCF files.
//! BCF files fall back to bcftools due to noodles API complexity.
//!
//! # Performance
//! Expected 5-6x speedup over bcftools subprocess due to:
//! - No process spawn overhead
//! - No pipe overhead
//! - Streaming output with large buffers
//!
//! # Output Format (matches bcftools query)
//! ```text
//! chrom  start  end  ref  alt  genotype
//! chr1   12345  12346  A   G    A|G
//! ```

use anyhow::{Context, Result};
use noodles_bgzf as bgzf;
use noodles_vcf as vcf;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

// ============================================================================
// Configuration
// ============================================================================

/// Configuration for VCF → BED conversion
#[derive(Debug, Clone)]
pub struct VcfToBedConfig {
    /// Sample names to extract (None = all samples)
    pub samples: Option<Vec<String>>,
    /// Only output heterozygous sites
    pub het_only: bool,
    /// Include indels (not just SNPs)
    pub include_indels: bool,
    /// Maximum indel length (abs(len(ref) - len(alt)))
    pub max_indel_len: usize,
    /// Include genotype column in output
    pub include_genotypes: bool,
    /// Only keep biallelic sites (exactly one ALT allele); DEFAULT true (drops
    /// multi-allelic sites, matching bcftools -m2 -M2). Set false to retain per-ALT rows.
    pub biallelic_only: bool,
}

impl Default for VcfToBedConfig {
    fn default() -> Self {
        Self {
            samples: None,
            het_only: true,
            include_indels: false,
            max_indel_len: 10,
            include_genotypes: true,
            biallelic_only: true,
        }
    }
}

// ============================================================================
// Main Entry Point
// ============================================================================

/// Convert VCF to BED format
///
/// Auto-detects VCF vs BCF from file extension.
/// Supports plain VCF and gzipped VCF (.vcf.gz) - BCF returns error.
///
/// # Arguments
/// * `vcf_path` - Input VCF file
/// * `bed_path` - Output BED file
/// * `config` - Conversion configuration
///
/// # Returns
/// Number of variants written, or error for unsupported formats
pub fn vcf_to_bed<P: AsRef<Path>>(
    vcf_path: P,
    bed_path: P,
    config: &VcfToBedConfig,
) -> Result<usize> {
    let vcf_path = vcf_path.as_ref();
    let path_str = vcf_path.to_string_lossy().to_lowercase();

    // Determine format from extension
    let is_bcf = path_str.ends_with(".bcf") || path_str.ends_with(".bcf.gz");
    let is_gzipped = path_str.ends_with(".gz") || path_str.ends_with(".bgz");

    eprintln!(
        "  VCF to BED: {} (bcf={}, gzip={})",
        vcf_path.display(),
        is_bcf,
        is_gzipped
    );

    if is_bcf {
        // BCF not supported in Rust - caller should fall back to bcftools
        return Err(anyhow::anyhow!(
            "BCF format not supported in Rust, use bcftools fallback"
        ));
    }

    if is_gzipped {
        vcf_to_bed_vcf_gz(vcf_path, bed_path.as_ref(), config)
    } else {
        vcf_to_bed_vcf_plain(vcf_path, bed_path.as_ref(), config)
    }
}

// ============================================================================
// Plain VCF (uncompressed)
// ============================================================================

fn vcf_to_bed_vcf_plain(
    vcf_path: &Path,
    bed_path: &Path,
    config: &VcfToBedConfig,
) -> Result<usize> {
    let file = File::open(vcf_path).context("Failed to open VCF file")?;
    let reader = BufReader::with_capacity(1024 * 1024, file);

    vcf_to_bed_from_reader(reader, bed_path, config)
}

// ============================================================================
// Gzipped VCF (.vcf.gz, .vcf.bgz)
// ============================================================================

fn vcf_to_bed_vcf_gz(vcf_path: &Path, bed_path: &Path, config: &VcfToBedConfig) -> Result<usize> {
    // Try BGZF first (standard for indexed VCF), fall back to standard gzip
    vcf_to_bed_vcf_bgzf(vcf_path, bed_path, config).or_else(|_| {
        let file = File::open(vcf_path).context("Failed to open VCF.gz file for gzip fallback")?;
        let decoder = flate2::read::GzDecoder::new(file);
        let buf_reader = BufReader::with_capacity(1024 * 1024, decoder);
        vcf_to_bed_from_reader(buf_reader, bed_path, config)
    })
}

fn vcf_to_bed_vcf_bgzf(vcf_path: &Path, bed_path: &Path, config: &VcfToBedConfig) -> Result<usize> {
    let file = File::open(vcf_path).context("Failed to open VCF.gz file")?;
    let reader = bgzf::Reader::new(file);
    let buf_reader = BufReader::with_capacity(1024 * 1024, reader);
    vcf_to_bed_from_reader(buf_reader, bed_path, config)
}

// ============================================================================
// Generic VCF Reader (works with plain and gzipped)
// ============================================================================

fn vcf_to_bed_from_reader<R: BufRead>(
    reader: R,
    bed_path: &Path,
    config: &VcfToBedConfig,
) -> Result<usize> {
    let mut vcf_reader = vcf::io::Reader::new(reader);

    let header = vcf_reader
        .read_header()
        .context("Failed to read VCF header")?;

    let sample_indices = get_sample_indices_from_header(&header, &config.samples)?;

    eprintln!(
        "  Processing {} samples: {:?}",
        sample_indices.len(),
        config.samples.as_ref().unwrap_or(&vec!["all".to_string()])
    );

    let out_file = File::create(bed_path).context("Failed to create output BED file")?;
    let mut writer = BufWriter::with_capacity(1024 * 1024, out_file);

    let mut variant_count = 0;
    let mut total_records = 0;

    let is_identity_samples = sample_indices.iter().enumerate().all(|(i, &idx)| i == idx);
    let max_sample_idx = sample_indices.iter().copied().max();
    let mut record = vcf::Record::default();
    let mut genotypes: Vec<(smallvec::SmallVec<[Option<usize>; 2]>, bool)> =
        Vec::with_capacity(sample_indices.len());
    let mut int_buf = itoa::Buffer::new();

    while vcf_reader
        .read_record(&mut record)
        .context("Failed to read VCF record")?
        != 0
    {
        total_records += 1;

        if let Some(count) = process_vcf_record(
            &record,
            &sample_indices,
            is_identity_samples,
            max_sample_idx,
            config,
            &mut genotypes,
            &mut int_buf,
            &mut writer,
        )? {
            variant_count += count;
        }
    }

    writer.flush()?;
    eprintln!("  Processed {total_records} records, wrote {variant_count} variants to BED");

    Ok(variant_count)
}

// ============================================================================
// Record Processing (VCF)
// ============================================================================

#[inline]
fn parse_raw_gt_field(
    sample_src: &str,
    gt_col_idx: usize,
) -> (smallvec::SmallVec<[Option<usize>; 2]>, bool) {
    if sample_src.is_empty() {
        return (smallvec::SmallVec::new(), false);
    }
    let gt_raw = if gt_col_idx == 0 {
        sample_src.split(':').next()
    } else {
        sample_src.split(':').nth(gt_col_idx)
    };
    let Some(gt_clean) = gt_raw else {
        return (smallvec::SmallVec::new(), false);
    };
    if gt_clean == "." {
        return (smallvec::SmallVec::new(), false);
    }
    // Fast path for the common 3-byte diploid VCF genotypes.
    match gt_clean.as_bytes() {
        [b'0', b'|', b'1'] => (smallvec::smallvec![Some(0), Some(1)], true),
        [b'1', b'|', b'0'] => (smallvec::smallvec![Some(1), Some(0)], true),
        [b'0', b'|', b'0'] => (smallvec::smallvec![Some(0), Some(0)], true),
        [b'1', b'|', b'1'] => (smallvec::smallvec![Some(1), Some(1)], true),
        [b'0', b'/', b'1'] => (smallvec::smallvec![Some(0), Some(1)], false),
        [b'1', b'/', b'0'] => (smallvec::smallvec![Some(1), Some(0)], false),
        [b'0', b'/', b'0'] => (smallvec::smallvec![Some(0), Some(0)], false),
        [b'1', b'/', b'1'] => (smallvec::smallvec![Some(1), Some(1)], false),
        [b'.', b'/', b'.'] => (smallvec::smallvec![None, None], false),
        [b'.', b'|', b'.'] => (smallvec::smallvec![None, None], true),
        _ => {
            let is_phased = gt_clean.contains('|');
            let alleles: smallvec::SmallVec<[Option<usize>; 2]> =
                gt_clean.split(['|', '/']).map(|s| s.parse().ok()).collect();
            (alleles, is_phased)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn process_vcf_record<W: Write>(
    record: &vcf::Record,
    sample_indices: &[usize],
    is_identity_samples: bool,
    max_sample_idx: Option<usize>,
    config: &VcfToBedConfig,
    genotypes: &mut Vec<(smallvec::SmallVec<[Option<usize>; 2]>, bool)>,
    int_buf: &mut itoa::Buffer,
    writer: &mut W,
) -> Result<Option<usize>> {
    use vcf::variant::record::samples::keys::key::GENOTYPE as GT_KEY;
    use vcf::variant::record::AlternateBases;

    // Borrow reference bases directly (&str, zero allocation)
    let ref_allele = record.reference_bases();

    // Borrow ALT alleles into SmallVec (zero heap allocation for <= 4 ALTs)
    let alt_bases = record.alternate_bases();
    let mut alt_alleles: smallvec::SmallVec<[&str; 4]> = smallvec::SmallVec::new();
    for alt in alt_bases.iter().flatten() {
        alt_alleles.push(alt);
    }

    if alt_alleles.is_empty() {
        return Ok(None); // No valid ALT alleles
    }

    // Biallelic-only filter (equivalent to bcftools -m2 -M2): drop multi-allelic sites.
    if config.biallelic_only && alt_alleles.len() > 1 {
        return Ok(None);
    }

    // Early filter: skip records where no ALT allele meets SNP/indel length criteria
    // BEFORE parsing any sample genotypes.
    let ref_len = ref_allele.len();
    let any_eligible_alt = alt_alleles.iter().any(|alt| {
        let is_snp = ref_len == 1 && alt.len() == 1;
        is_snp || (config.include_indels && ref_len.abs_diff(alt.len()) <= config.max_indel_len)
    });
    if !any_eligible_alt {
        return Ok(None);
    }

    // Get chromosome and position
    let chrom = record.reference_sequence_name();
    let pos = match record.variant_start() {
        Some(Ok(p)) => p.get(), // 1-based
        _ => return Ok(None),
    };
    let pos0 = pos - 1; // 0-based for BED
    let end = pos0 + ref_len;

    // Special case: when not filtering by het and not including genotypes,
    // output all variants regardless of sample genotypes (like bcftools --drop-genotypes)
    if !config.het_only && !config.include_genotypes {
        let mut written = 0;
        for &alt_allele in &alt_alleles {
            let is_snp = ref_len == 1 && alt_allele.len() == 1;
            if !is_snp
                && (!config.include_indels
                    || ref_len.abs_diff(alt_allele.len()) > config.max_indel_len)
            {
                continue;
            }
            writer.write_all(chrom.as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(pos0).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(end).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(ref_allele.as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(alt_allele.as_bytes())?;
            writer.write_all(b"\n")?;
            written += 1;
        }
        return Ok(Some(written));
    }

    // Single-pass sample genotype extraction directly from raw FORMAT/sample slices
    // (eliminates O(N^2) `samples.iter().nth(idx)` and `format!("{gt:?}")` allocations).
    genotypes.clear();
    let samples = record.samples();
    let gt_col_idx = samples.keys().iter().position(|k| k == GT_KEY);
    if let Some(gt_col) = gt_col_idx {
        if is_identity_samples {
            for sample in samples.iter().take(sample_indices.len()) {
                genotypes.push(parse_raw_gt_field(sample.as_ref(), gt_col));
            }
            while genotypes.len() < sample_indices.len() {
                genotypes.push((smallvec::SmallVec::new(), false));
            }
        } else if let Some(max_idx) = max_sample_idx {
            let raw_samples: smallvec::SmallVec<[_; 16]> =
                samples.iter().take(max_idx + 1).collect();
            for &idx in sample_indices {
                if let Some(sample) = raw_samples.get(idx) {
                    genotypes.push(parse_raw_gt_field(sample.as_ref(), gt_col));
                } else {
                    genotypes.push((smallvec::SmallVec::new(), false));
                }
            }
        }
    } else {
        for _ in 0..sample_indices.len() {
            genotypes.push((smallvec::SmallVec::new(), false));
        }
    }

    // Match archive bcftools selection: a single sample must be heterozygous;
    // multiple selected samples use AC in 1..=2N-1, including opposite homozygotes.
    if config.het_only {
        let selected = if genotypes.len() == 1 {
            let alleles = &genotypes[0].0;
            !alleles.is_empty()
                && alleles.iter().all(Option::is_some)
                && alleles[1..].iter().any(|a| a != &alleles[0])
        } else {
            let alternate_count = genotypes
                .iter()
                .flat_map(|(alleles, _)| alleles.iter().flatten())
                .filter(|&&allele| allele > 0)
                .count();
            alternate_count > 0 && alternate_count < 2 * genotypes.len()
        };
        if !selected {
            return Ok(None);
        }
    }

    let mut written = 0;
    for (alt_idx, &alt_allele) in alt_alleles.iter().enumerate() {
        if config.het_only && alt_alleles.len() > 1 {
            let alt_index = alt_idx + 1;
            if !genotypes
                .iter()
                .any(|(alleles, _)| alleles.contains(&Some(alt_index)))
            {
                continue;
            }
        }
        let is_snp = ref_len == 1 && alt_allele.len() == 1;
        if !is_snp
            && (!config.include_indels || ref_len.abs_diff(alt_allele.len()) > config.max_indel_len)
        {
            continue;
        }
        writer.write_all(chrom.as_bytes())?;
        writer.write_all(b"\t")?;
        writer.write_all(int_buf.format(pos0).as_bytes())?;
        writer.write_all(b"\t")?;
        writer.write_all(int_buf.format(end).as_bytes())?;
        writer.write_all(b"\t")?;
        writer.write_all(ref_allele.as_bytes())?;
        writer.write_all(b"\t")?;
        writer.write_all(alt_allele.as_bytes())?;
        if config.include_genotypes {
            for (alleles, phased) in genotypes.iter() {
                writer.write_all(b"\t")?;
                if alleles.is_empty() {
                    writer.write_all(b".")?;
                } else {
                    let sep = if *phased { b"|" } else { b"/" };
                    for (j, allele) in alleles.iter().enumerate() {
                        if j > 0 {
                            writer.write_all(sep)?;
                        }
                        match allele {
                            Some(v) => writer.write_all(int_buf.format(*v).as_bytes())?,
                            None => writer.write_all(b".")?,
                        }
                    }
                }
            }
        }
        writer.write_all(b"\n")?;
        written += 1;
    }

    Ok(Some(written))
}

// ============================================================================
// Sample Index Lookup
// ============================================================================

fn get_sample_indices_from_header(
    header: &vcf::Header,
    requested: &Option<Vec<String>>,
) -> Result<Vec<usize>> {
    let sample_names = header.sample_names();

    match requested {
        Some(names) => {
            let mut indices = Vec::with_capacity(names.len());
            for name in names {
                let idx = sample_names.iter().position(|s| s == name).ok_or_else(|| {
                    anyhow::anyhow!(
                        "Sample '{}' not found in VCF. Available: {:?}",
                        name,
                        sample_names.iter().take(5).collect::<Vec<_>>()
                    )
                })?;
                indices.push(idx);
            }
            Ok(indices)
        }
        None => Ok((0..sample_names.len()).collect()),
    }
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write as IoWrite;
    use tempfile::NamedTempFile;

    fn create_test_vcf() -> NamedTempFile {
        let mut vcf = NamedTempFile::new().unwrap();
        writeln!(vcf, "##fileformat=VCFv4.2").unwrap();
        writeln!(vcf, "##contig=<ID=chr1,length=1000000>").unwrap();
        writeln!(
            vcf,
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        )
        .unwrap();
        writeln!(
            vcf,
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1"
        )
        .unwrap();
        writeln!(vcf, "chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0|1").unwrap();
        writeln!(vcf, "chr1\t200\t.\tC\tT\t.\t.\t.\tGT\t1|1").unwrap(); // HomAlt - should be filtered
        writeln!(vcf, "chr1\t300\t.\tG\tA\t.\t.\t.\tGT\t0|1").unwrap();
        writeln!(vcf, "chr1\t400\t.\tAT\tA\t.\t.\t.\tGT\t0|1").unwrap(); // Deletion - skipped by default
        vcf.flush().unwrap();
        vcf
    }

    #[test]
    fn test_selected_sample_site_filter_and_ordered_genotypes() {
        let mut vcf = NamedTempFile::new().unwrap();
        writeln!(vcf, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB").unwrap();
        let calls = [
            ("0/0", "0|1"),
            ("0|1", "0/0"),
            ("0/0", "1|1"),
            ("1/1", "1|1"),
            ("0/.", "./1"),
            ("1", "1"),
            ("0/0", "0/0"),
            ("./.", "0|1"),
            ("1/1", "./."),
        ];
        for (i, (a, b)) in calls.iter().enumerate() {
            writeln!(vcf, "chr1\t{}\t.\tA\tG\t.\tPASS\t.\tGT\t{a}\t{b}", i + 1).unwrap();
        }
        vcf.flush().unwrap();
        // Archive uses --min-ac 1 --max-ac (2 * selected_samples - 1).
        let expected_positions = [1, 2, 3, 5, 6, 8, 9];
        for names in [["A", "B"], ["B", "A"]] {
            for include_genotypes in [false, true] {
                let output = NamedTempFile::new().unwrap();
                let config = VcfToBedConfig {
                    samples: Some(names.iter().map(|s| s.to_string()).collect()),
                    include_genotypes,
                    ..Default::default()
                };
                assert_eq!(
                    vcf_to_bed(vcf.path(), output.path(), &config).unwrap(),
                    expected_positions.len()
                );
                let text = std::fs::read_to_string(output.path()).unwrap();
                for (line, &position) in text.lines().zip(&expected_positions) {
                    let columns: Vec<_> = line.split('\t').collect();
                    assert_eq!(columns[2], position.to_string());
                    assert_eq!(columns.len(), if include_genotypes { 7 } else { 5 });
                    if include_genotypes {
                        let (a, b) = calls[position - 1];
                        let expected = if names[0] == "A" { [a, b] } else { [b, a] };
                        assert_eq!(&columns[5..], &expected);
                    }
                }
            }
        }
    }

    #[test]
    fn test_vcf_to_bed_het_only() {
        let vcf = create_test_vcf();
        let bed = NamedTempFile::new().unwrap();

        let config = VcfToBedConfig {
            samples: Some(vec!["SAMPLE1".to_string()]),
            het_only: true,
            include_indels: false,
            max_indel_len: 10,
            include_genotypes: true,
            biallelic_only: false,
        };

        let count = vcf_to_bed(vcf.path(), bed.path(), &config).unwrap();

        // Should have 2 het SNPs (pos 100 and 300), skipping homalt at 200 and indel at 400
        assert_eq!(count, 2);

        // Read output
        let content = std::fs::read_to_string(bed.path()).unwrap();
        let lines: Vec<&str> = content.lines().collect();

        assert_eq!(lines.len(), 2);
        assert!(lines[0].starts_with("chr1\t99\t100\tA\tG"));
        assert!(lines[1].starts_with("chr1\t299\t300\tG\tA"));
    }

    #[test]
    fn test_vcf_to_bed_with_indels() {
        let vcf = create_test_vcf();
        let bed = NamedTempFile::new().unwrap();

        let config = VcfToBedConfig {
            samples: Some(vec!["SAMPLE1".to_string()]),
            het_only: true,
            include_indels: true,
            max_indel_len: 10,
            include_genotypes: true,
            biallelic_only: false,
        };

        let count = vcf_to_bed(vcf.path(), bed.path(), &config).unwrap();

        // Should have 3 het variants (2 SNPs + 1 deletion)
        assert_eq!(count, 3);
    }

    #[test]
    fn test_vcf_to_bed_all_genotypes() {
        let vcf = create_test_vcf();
        let bed = NamedTempFile::new().unwrap();

        let config = VcfToBedConfig {
            samples: Some(vec!["SAMPLE1".to_string()]),
            het_only: false, // Include all genotypes
            include_indels: false,
            max_indel_len: 10,
            include_genotypes: true,
            biallelic_only: false,
        };

        let count = vcf_to_bed(vcf.path(), bed.path(), &config).unwrap();

        // Should have 3 SNPs (het at 100, homalt at 200, het at 300)
        assert_eq!(count, 3);
    }

    /// Test that multi-allelic heterozygous sites are properly included
    /// This was the root cause of the 2,167 missing variants in WASP2-Rust
    #[test]
    fn test_vcf_to_bed_multiallelic() {
        let mut vcf = NamedTempFile::new().unwrap();
        writeln!(vcf, "##fileformat=VCFv4.2").unwrap();
        writeln!(vcf, "##contig=<ID=chr1,length=1000000>").unwrap();
        writeln!(
            vcf,
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        )
        .unwrap();
        writeln!(
            vcf,
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1"
        )
        .unwrap();
        // Biallelic het (baseline)
        writeln!(vcf, "chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0|1").unwrap();
        // Multi-allelic: C -> A,T with het for first ALT (0|1 = het C/A)
        writeln!(vcf, "chr1\t200\t.\tC\tA,T\t.\t.\t.\tGT\t0|1").unwrap();
        // Multi-allelic: G -> A,C with het for second ALT (0|2 = het G/C)
        writeln!(vcf, "chr1\t300\t.\tG\tA,C\t.\t.\t.\tGT\t0|2").unwrap();
        // Multi-allelic: het between two ALTs (1|2 = het A/T)
        writeln!(vcf, "chr1\t400\t.\tT\tA,G\t.\t.\t.\tGT\t1|2").unwrap();
        // Multi-allelic: hom ref (0|0) - should be filtered by het_only
        writeln!(vcf, "chr1\t500\t.\tA\tG,C\t.\t.\t.\tGT\t0|0").unwrap();
        vcf.flush().unwrap();

        let bed = NamedTempFile::new().unwrap();

        let config = VcfToBedConfig {
            samples: Some(vec!["SAMPLE1".to_string()]),
            het_only: true,
            include_indels: false,
            max_indel_len: 10,
            include_genotypes: true,
            biallelic_only: true, // default policy: drop multi-allelic sites
        };

        let count = vcf_to_bed(vcf.path(), bed.path(), &config).unwrap();

        // Under biallelic_only=true (default policy) only the biallelic het at pos 100
        // survives; every multi-allelic site (200/300/400/500) is dropped at the gate.
        // Total: 1 het entry.
        assert_eq!(count, 1);

        // Read output and verify
        let content = std::fs::read_to_string(bed.path()).unwrap();
        let lines: Vec<&str> = content.lines().collect();
        assert_eq!(lines.len(), 1);

        // The biallelic het at pos 100 is retained ...
        assert!(
            lines.iter().any(|l| l.contains("chr1\t99\t100\tA\tG")),
            "Biallelic het at pos 100 should be retained"
        );
        // ... and every multi-allelic site is dropped.
        assert!(
            !lines
                .iter()
                .any(|l| l.contains("\t199\t200\t") || l.contains("\t299\t300\t")),
            "Multi-allelic sites must be dropped under biallelic_only default"
        );
    }

    /// With biallelic_only=false (opt back in), multi-allelic sites still emit one row per het ALT.
    #[test]
    fn test_vcf_to_bed_include_multiallelic() {
        let mut vcf = NamedTempFile::new().unwrap();
        writeln!(vcf, "##fileformat=VCFv4.2").unwrap();
        writeln!(vcf, "##contig=<ID=chr1,length=1000000>").unwrap();
        writeln!(
            vcf,
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        )
        .unwrap();
        writeln!(
            vcf,
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1"
        )
        .unwrap();
        writeln!(vcf, "chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0|1").unwrap();
        writeln!(vcf, "chr1\t200\t.\tC\tA,T\t.\t.\t.\tGT\t0|1").unwrap();
        writeln!(vcf, "chr1\t300\t.\tG\tA,C\t.\t.\t.\tGT\t0|2").unwrap();
        writeln!(vcf, "chr1\t400\t.\tT\tA,G\t.\t.\t.\tGT\t1|2").unwrap();
        writeln!(vcf, "chr1\t500\t.\tA\tG,C\t.\t.\t.\tGT\t0|0").unwrap();
        vcf.flush().unwrap();

        let bed = NamedTempFile::new().unwrap();

        let config = VcfToBedConfig {
            samples: Some(vec!["SAMPLE1".to_string()]),
            het_only: true,
            include_indels: false,
            max_indel_len: 10,
            include_genotypes: true,
            biallelic_only: false, // opt back into multi-allelic inclusion
        };

        let count = vcf_to_bed(vcf.path(), bed.path(), &config).unwrap();

        // pos100:1 + pos200(0|1->A):1 + pos300(0|2->C):1 + pos400(1|2->A,G):2 = 5
        assert_eq!(count, 5);

        let content = std::fs::read_to_string(bed.path()).unwrap();
        let lines: Vec<&str> = content.lines().collect();
        assert_eq!(lines.len(), 5);
        assert!(
            lines.iter().any(|l| l.contains("chr1\t199\t200\tC\tA")),
            "Missing multi-allelic het 0|1 for A"
        );
        assert!(
            lines.iter().any(|l| l.contains("chr1\t299\t300\tG\tC")),
            "Missing multi-allelic het 0|2 for C"
        );
    }

    #[test]
    fn test_vcf_to_bed_non_first_gt_column_and_missing_genotypes() {
        let mut vcf = NamedTempFile::new().unwrap();
        writeln!(vcf, "##fileformat=VCFv4.2").unwrap();
        writeln!(vcf, "##contig=<ID=chr1,length=1000>").unwrap();
        writeln!(
            vcf,
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
        )
        .unwrap();
        writeln!(
            vcf,
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        )
        .unwrap();
        writeln!(
            vcf,
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">"
        )
        .unwrap();
        writeln!(
            vcf,
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3"
        )
        .unwrap();
        // GT is second column (index 1)
        writeln!(
            vcf,
            "chr1\t10\t.\tA\tG\t.\tPASS\t.\tDP:GT:GQ\t20:0|1:99\t15:.:0\t30:0/0:80"
        )
        .unwrap();
        writeln!(
            vcf,
            "chr1\t20\t.\tC\tT\t.\tPASS\t.\tDP:GT:GQ\t20:1|1:99\t15:1|1:99\t30:1|1:99"
        )
        .unwrap();
        writeln!(
            vcf,
            "chr1\t30\t.\tG\tA\t.\tPASS\t.\tDP:GQ\t20:99\t15:99\t30:99"
        )
        .unwrap();
        vcf.flush().unwrap();

        let bed = NamedTempFile::new().unwrap();
        let config = VcfToBedConfig {
            samples: Some(vec!["S3".into(), "S2".into(), "S1".into()]),
            het_only: true,
            include_indels: false,
            max_indel_len: 10,
            include_genotypes: true,
            biallelic_only: true,
        };
        let count = vcf_to_bed(vcf.path(), bed.path(), &config).unwrap();
        assert_eq!(count, 1);
        let content = std::fs::read_to_string(bed.path()).unwrap();
        assert_eq!(content, "chr1\t9\t10\tA\tG\t0/0\t.\t0|1\n");
    }
}
