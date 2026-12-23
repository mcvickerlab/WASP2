#![forbid(unsafe_code)]
//! Native `#![forbid(unsafe_code)]` Competitor FASTA Fetcher, Streaming Coordinate BAM Merger,
//! and Single-Pass FASTQ Supplement Scanner (`Stage 9R.0b`).
//!
//! Replaces unsafe `rust_htslib::faidx` (`Vec::from_raw_parts` without null/length validation),
//! `pysam.FastaFile.fetch` Python loops, and multi-pass `pysam.merge` + `pysam.sort` + `pysam.index`
//! disk round-trips with `0`-ULP lossless safe-Rust primitives.

use pyo3::exceptions::{PyFileNotFoundError, PyIOError, PyPermissionError, PyValueError};
use pyo3::prelude::*;
use rust_htslib::bam::{self, Read as BamRead};
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

fn map_io_err(e: io::Error) -> PyErr {
    if e.kind() == io::ErrorKind::PermissionDenied {
        PyPermissionError::new_err(e.to_string())
    } else if e.kind() == io::ErrorKind::NotFound {
        PyFileNotFoundError::new_err(e.to_string())
    } else {
        PyIOError::new_err(e.to_string())
    }
}

#[derive(Clone, Copy, Debug)]
pub struct FaiRecord {
    pub length: usize,
    pub offset: u64,
    pub line_bases: usize,
    pub line_width: usize,
}

/// Thread-safe, `#![forbid(unsafe_code)]` indexed uncompressed FASTA reader using `pread` (`FileExt::read_exact_at`).
pub struct SafeIndexedFasta {
    file: File,
    records: FxHashMap<String, FaiRecord>,
    contig_lengths: FxHashMap<String, i64>,
}

impl SafeIndexedFasta {
    pub fn open<P: AsRef<Path>>(fasta_path: P) -> io::Result<Self> {
        let p = fasta_path.as_ref();
        let low = p.to_string_lossy().to_ascii_lowercase();
        if low.ends_with(".gz") || low.ends_with(".bgz") {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "SafeIndexedFasta requires uncompressed FASTA, got compressed path: {}",
                    p.display()
                ),
            ));
        }

        let mut fai_os = p.as_os_str().to_os_string();
        fai_os.push(".fai");
        let fai_path = PathBuf::from(fai_os);

        let file = File::open(p)?;
        let file_len = file.metadata()?.len();

        // Guard against gzip/BGZF files renamed to `.fa`:
        if file_len >= 2 {
            let mut magic = [0_u8; 2];
            read_exact_at_portable(&file, &mut magic, 0)?;
            if magic == [0x1f, 0x8b] {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "SafeIndexedFasta detected gzip/BGZF magic in {}",
                        p.display()
                    ),
                ));
            }
        }

        let fai_file = File::open(&fai_path)?;
        let reader = BufReader::new(fai_file);
        let mut records: FxHashMap<String, FaiRecord> = FxHashMap::default();
        let mut contig_lengths: FxHashMap<String, i64> = FxHashMap::default();

        for line_res in reader.lines() {
            let line = line_res?;
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if cols.len() < 5 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Malformed .fai row in {}: {trimmed:?}", fai_path.display()),
                ));
            }
            let name = cols[0].to_owned();
            let length = cols[1].parse::<usize>().map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Invalid .fai length: {e}"),
                )
            })?;
            let offset = cols[2].parse::<u64>().map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Invalid .fai offset: {e}"),
                )
            })?;
            let line_bases = cols[3].parse::<usize>().map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Invalid .fai line_bases: {e}"),
                )
            })?;
            let line_width = cols[4].parse::<usize>().map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Invalid .fai line_width: {e}"),
                )
            })?;
            let single_line_eof = length <= line_bases
                && line_width == line_bases
                && offset.saturating_add(length as u64) == file_len;
            if line_bases == 0
                || line_width < line_bases
                || (line_width == line_bases && !single_line_eof)
                || (line_width - line_bases) > 2
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "Invalid .fai geometry for {name}: line_bases={line_bases}, line_width={line_width}"
                    ),
                ));
            }
            if length > 0 {
                let last = length - 1;
                let byte_last = offset
                    .checked_add(
                        ((last / line_bases) as u64)
                            .saturating_mul(line_width as u64)
                            .saturating_add((last % line_bases) as u64),
                    )
                    .ok_or_else(|| {
                        io::Error::new(io::ErrorKind::InvalidData, "Overflow in .fai byte_last")
                    })?;
                if byte_last >= file_len {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "Stale or truncated FASTA {}: contig {name} byte_last={byte_last} >= file_len={file_len}",
                            p.display()
                        ),
                    ));
                }
            }
            contig_lengths.insert(name.clone(), length as i64);
            records.insert(
                name,
                FaiRecord {
                    length,
                    offset,
                    line_bases,
                    line_width,
                },
            );
        }

        if records.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Empty FASTA index: {}", fai_path.display()),
            ));
        }

        Ok(Self {
            file,
            records,
            contig_lengths,
        })
    }

    #[inline]
    pub fn contig_lengths(&self) -> &FxHashMap<String, i64> {
        &self.contig_lengths
    }

    /// Returns `(dev, ino, len_bytes, mtime_ns)` directly from the open file descriptor.
    pub fn file_identity(&self) -> io::Result<(u64, u64, u64, i64)> {
        let meta = self.file.metadata()?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let mtime_ns = meta
                .mtime()
                .saturating_mul(1_000_000_000)
                .saturating_add(meta.mtime_nsec());
            Ok((meta.dev(), meta.ino(), meta.len(), mtime_ns))
        }
        #[cfg(not(unix))]
        {
            Ok((0, 0, meta.len(), 0))
        }
    }

    /// Fetch `[lo0, hi0)` (0-based half-open, clamped to `[0, rec.length]`) as uppercase ASCII bytes.
    /// Uses `last = hi - 1` so exact contig-end fetches without trailing newline never read past EOF.
    pub fn fetch_upper(&self, chrom: &str, lo0: usize, hi0: usize) -> io::Result<Vec<u8>> {
        let rec = self.records.get(chrom).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("Contig {chrom:?} not found in FASTA index"),
            )
        })?;
        let hi = hi0.min(rec.length);
        let lo = lo0.min(hi);
        if lo >= hi {
            return Ok(Vec::new());
        }
        let expected_bases = hi - lo;
        let first = lo;
        let last = hi - 1;
        let byte_start = rec.offset
            + ((first / rec.line_bases) as u64) * (rec.line_width as u64)
            + ((first % rec.line_bases) as u64);
        let byte_last = rec.offset
            + ((last / rec.line_bases) as u64) * (rec.line_width as u64)
            + ((last % rec.line_bases) as u64);
        let raw_len = (byte_last - byte_start + 1) as usize;

        let mut raw_buf = vec![0_u8; raw_len];
        read_exact_at_portable(&self.file, &mut raw_buf, byte_start)?;

        raw_buf.retain(|&b| b != b'\n' && b != b'\r');
        raw_buf.make_ascii_uppercase();
        if raw_buf.len() != expected_bases {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTA newline misalignment on {chrom}:{lo}..{hi}: expected {expected_bases} bases, got {}",
                    raw_buf.len()
                ),
            ));
        }
        Ok(raw_buf)
    }
}

#[cfg(unix)]
fn read_exact_at_portable(file: &File, buf: &mut [u8], offset: u64) -> io::Result<()> {
    use std::os::unix::fs::FileExt;
    file.read_exact_at(buf, offset)
}

#[cfg(not(unix))]
fn read_exact_at_portable(file: &File, buf: &mut [u8], offset: u64) -> io::Result<()> {
    use std::io::{Read, Seek, SeekFrom};
    let mut clone_f = file.try_clone()?;
    clone_f.seek(SeekFrom::Start(offset))?;
    clone_f.read_exact(buf)
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct FastaCacheKey {
    dev: u64,
    ino: u64,
    size: u64,
    mtime_sec: i64,
    mtime_nsec: i64,
    fai_size: u64,
    fai_mtime_sec: i64,
    fai_mtime_nsec: i64,
}

fn fasta_cache() -> &'static Mutex<FxHashMap<FastaCacheKey, Arc<SafeIndexedFasta>>> {
    static CACHE: OnceLock<Mutex<FxHashMap<FastaCacheKey, Arc<SafeIndexedFasta>>>> =
        OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(FxHashMap::default()))
}

pub fn get_or_open_safe_fasta(fasta_path: &Path) -> io::Result<Arc<SafeIndexedFasta>> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let mut fai_os = fasta_path.as_os_str().to_os_string();
        fai_os.push(".fai");
        let fai_path = PathBuf::from(fai_os);
        let md = fs::metadata(fasta_path)?;
        let md_fai = fs::metadata(&fai_path)?;
        let key = FastaCacheKey {
            dev: md.dev(),
            ino: md.ino(),
            size: md.len(),
            mtime_sec: md.mtime(),
            mtime_nsec: md.mtime_nsec(),
            fai_size: md_fai.len(),
            fai_mtime_sec: md_fai.mtime(),
            fai_mtime_nsec: md_fai.mtime_nsec(),
        };
        if let Ok(guard) = fasta_cache().lock() {
            if let Some(existing) = guard.get(&key) {
                return Ok(Arc::clone(existing));
            }
        }
        let opened = Arc::new(SafeIndexedFasta::open(fasta_path)?);
        if let Ok(mut guard) = fasta_cache().lock() {
            guard.insert(key, Arc::clone(&opened));
        }
        Ok(opened)
    }
    #[cfg(not(unix))]
    {
        Ok(Arc::new(SafeIndexedFasta::open(fasta_path)?))
    }
}

/// Batch-fetch `(chrom, lo0, hi0)` uppercase ASCII slices from an indexed uncompressed FASTA.
#[pyfunction]
pub fn fetch_fasta_windows_batch_py(
    fasta_path: &str,
    intervals: Vec<(String, usize, usize)>,
) -> PyResult<Vec<String>> {
    let fa = get_or_open_safe_fasta(Path::new(fasta_path)).map_err(map_io_err)?;
    let mut out = Vec::with_capacity(intervals.len());
    for (ch, lo0, hi0) in intervals {
        let bytes = fa.fetch_upper(&ch, lo0, hi0).map_err(map_io_err)?;
        let s = String::from_utf8(bytes)
            .map_err(|e| PyValueError::new_err(format!("Non-ASCII FASTA bytes: {e}")))?;
        out.push(s);
    }
    Ok(out)
}

/// Merge, clamp (`±pad_bp`), cap (`max_windows` in alphabetical contig order matching `87c36a3`),
/// and fetch uppercase FASTA decoy windows + `"chrom:start1-end1"` labels in a single native call.
#[pyfunction]
#[pyo3(signature = (fasta_path, raw_intervals, pad_bp=180, max_windows=64))]
pub fn merge_and_fetch_decoy_windows_py(
    fasta_path: &str,
    raw_intervals: Vec<(String, i64, i64)>,
    pad_bp: i64,
    max_windows: usize,
) -> PyResult<(bool, Vec<String>, Vec<String>)> {
    if raw_intervals.is_empty() {
        return Ok((false, Vec::new(), Vec::new()));
    }
    let fa = get_or_open_safe_fasta(Path::new(fasta_path)).map_err(map_io_err)?;
    let contig_lengths = fa.contig_lengths();

    let mut by_ch: BTreeMap<String, Vec<(i64, i64)>> = BTreeMap::new();
    for (ch, lo, hi) in raw_intervals {
        if let Some(&c_len) = contig_lengths.get(&ch) {
            if c_len > 0 {
                let p_lo = (lo - pad_bp).max(0).min(c_len);
                let p_hi = (hi + pad_bp).max(0).min(c_len);
                if p_hi > p_lo {
                    by_ch.entry(ch).or_default().push((p_lo, p_hi));
                }
            }
        }
    }

    let mut seqs = Vec::with_capacity(max_windows.min(16));
    let mut labels = Vec::with_capacity(max_windows.min(16));
    let mut saturated = false;

    for (ch, mut ivs) in by_ch {
        ivs.sort_unstable();
        let mut merged: Vec<(i64, i64)> = Vec::with_capacity(ivs.len());
        for (lo, hi) in ivs {
            if let Some(last) = merged.last_mut() {
                if lo <= last.1 {
                    if hi > last.1 {
                        last.1 = hi;
                    }
                    continue;
                }
            }
            merged.push((lo, hi));
        }
        for (lo, hi) in merged {
            if seqs.len() >= max_windows {
                saturated = true;
                break;
            }
            let bytes = fa
                .fetch_upper(&ch, lo as usize, hi as usize)
                .map_err(map_io_err)?;
            let s = String::from_utf8(bytes)
                .map_err(|e| PyValueError::new_err(format!("Non-ASCII FASTA bytes: {e}")))?;
            seqs.push(s);
            labels.push(format!("{ch}:{}-{hi}", lo + 1));
        }
        if saturated {
            break;
        }
    }
    Ok((saturated, seqs, labels))
}

/// Exact `samtools sort` coordinate key (`bam_sort.c:bam1_lt`):
/// - Mapped records (`tid >= 0`) precede unmapped (`tid < 0`, mapped to `u32::MAX`),
/// - Within a contig, ordered by `(pos.max(-1) + 1) as u64`, then `is_reverse()`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct SamtoolsCoordKey {
    pub tid_key: u32,
    pub pos_plus1: u64,
    pub is_rev: bool,
}

impl SamtoolsCoordKey {
    #[inline]
    pub fn from_record(rec: &bam::Record) -> Self {
        let tid = rec.tid();
        let tid_key = if tid >= 0 { tid as u32 } else { u32::MAX };
        let pos_plus1 = (rec.pos().max(-1) + 1) as u64;
        Self {
            tid_key,
            pos_plus1,
            is_rev: rec.is_reverse(),
        }
    }
}

fn build_stamped_bam_header(template: &bam::HeaderView, prov_comment: Option<&str>) -> bam::Header {
    let raw_text = String::from_utf8_lossy(template.as_bytes());
    let mut hdr = if raw_text.contains("SO:unsorted") || raw_text.contains("SO:queryname") {
        let fixed = raw_text
            .replace("SO:unsorted", "SO:coordinate")
            .replace("SO:queryname", "SO:coordinate");
        let tmp_hv = bam::HeaderView::from_bytes(fixed.as_bytes());
        bam::Header::from_template(&tmp_hv)
    } else {
        bam::Header::from_template(template)
    };
    if !raw_text.starts_with("@HD\t") {
        let mut hd = bam::header::HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6");
        hd.push_tag(b"SO", "coordinate");
        hdr.push_record(&hd);
    }
    if let Some(co) = prov_comment {
        if !co.is_empty() {
            hdr.push_comment(co.as_bytes());
        }
    }
    hdr
}

fn build_bai_or_csi_index(
    bam_path: &Path,
    template: &bam::HeaderView,
    threads: usize,
) -> io::Result<()> {
    let mut max_contig_len: u64 = 0;
    for tid in 0..template.target_count() {
        if let Some(len) = template.target_len(tid) {
            max_contig_len = max_contig_len.max(len);
        }
    }
    let idx_type = if max_contig_len > (1_u64 << 29) {
        bam::index::Type::Csi(14)
    } else {
        bam::index::Type::Bai
    };
    bam::index::build(bam_path, None, idx_type, threads.max(1) as u32).map_err(|e| {
        io::Error::other(format!(
            "Failed to build BAM index on {}: {e}",
            bam_path.display()
        ))
    })
}

/// Streaming coordinate BAM merger + `@CO` provenance stamper + BAI/CSI indexer (`Stage 9R.0b O3`).
///
/// Streams already-coordinate-sorted `keep_bam_path` while k-way merging the sorted small
/// `extra_bam_paths` (`indel_kept.bam`, `snv_kept.bam`) + unaccepted `supp_fallback_bam_path`
/// records directly into `out_bam_path`, eliminating intermediate `keep_stamped.bam` and
/// `merged_unsorted.bam` disk writes. Falls back automatically to full in-memory sort if
/// `keep_bam_path` ever contains an out-of-order record.
#[pyfunction]
#[pyo3(signature = (keep_bam_path, extra_bam_paths, out_bam_path, prov_comment, supp_fallback_bam_path=None, accepted_qnames=Vec::new(), build_index=true, threads=1))]
pub fn merge_sorted_bams_and_index_py(
    keep_bam_path: &str,
    extra_bam_paths: Vec<String>,
    out_bam_path: &str,
    prov_comment: &str,
    supp_fallback_bam_path: Option<&str>,
    accepted_qnames: Vec<String>,
    build_index: bool,
    threads: usize,
) -> PyResult<()> {
    let n_threads = threads.max(1);
    let acc_set: FxHashSet<Vec<u8>> = accepted_qnames
        .into_iter()
        .map(String::into_bytes)
        .collect();

    // Load & sort all small extra streams (`supp_fallback` unaccepted + `indel_kept` + `snv_kept`):
    let mut extra_recs: Vec<(SamtoolsCoordKey, usize, bam::Record)> = Vec::new();
    let mut seq_ord: usize = 0;

    if let Some(sfb) = supp_fallback_bam_path {
        if Path::new(sfb).is_file() {
            let mut r_sfb = bam::Reader::from_path(sfb)
                .map_err(|e| PyIOError::new_err(format!("Failed to open {sfb}: {e}")))?;
            if n_threads > 1 {
                let _ = r_sfb.set_threads(n_threads);
            }
            let mut rec = bam::Record::new();
            while let Some(res) = r_sfb.read(&mut rec) {
                res.map_err(|e| PyIOError::new_err(e.to_string()))?;
                if !acc_set.contains(rec.qname()) {
                    let k = SamtoolsCoordKey::from_record(&rec);
                    let owned = std::mem::replace(&mut rec, bam::Record::new());
                    extra_recs.push((k, seq_ord, owned));
                    seq_ord += 1;
                }
            }
        }
    }

    for ep in &extra_bam_paths {
        if Path::new(ep).is_file() {
            let mut r_ep = bam::Reader::from_path(ep)
                .map_err(|e| PyIOError::new_err(format!("Failed to open {ep}: {e}")))?;
            if n_threads > 1 {
                let _ = r_ep.set_threads(n_threads);
            }
            for res in r_ep.records() {
                let rec = res.map_err(|e| PyIOError::new_err(e.to_string()))?;
                let k = SamtoolsCoordKey::from_record(&rec);
                extra_recs.push((k, seq_ord, rec));
                seq_ord += 1;
            }
        }
    }
    extra_recs.sort_by_key(|a| (a.0, a.1));

    let mut keep_reader = bam::Reader::from_path(keep_bam_path)
        .map_err(|e| PyIOError::new_err(format!("Failed to open {keep_bam_path}: {e}")))?;
    if n_threads > 1 {
        let _ = keep_reader.set_threads(n_threads);
    }
    let template_view = keep_reader.header().clone();
    let out_hdr = build_stamped_bam_header(&template_view, Some(prov_comment));
    let out_p = Path::new(out_bam_path);

    let mut w_raw = bam::Writer::from_path(out_p, &out_hdr, bam::Format::Bam)
        .map_err(|e| PyIOError::new_err(format!("Failed to create {out_bam_path}: {e}")))?;
    if n_threads > 1 {
        let _ = w_raw.set_threads(n_threads);
    }
    let mut writer_opt = Some(w_raw);

    let mut extra_idx = 0usize;
    let mut prev_keep_key: Option<SamtoolsCoordKey> = None;
    let mut keep_unsorted_fallback: Option<Vec<(SamtoolsCoordKey, usize, bam::Record)>> = None;
    let mut rec = bam::Record::new();

    while let Some(res) = keep_reader.read(&mut rec) {
        res.map_err(|e| PyIOError::new_err(e.to_string()))?;
        let k_keep = SamtoolsCoordKey::from_record(&rec);
        if let Some(prev_k) = prev_keep_key {
            if k_keep < prev_k {
                // Input `keep_bam` was not coordinate-sorted! Collect remaining and sort cleanly.
                drop(writer_opt.take());
                let _ = fs::remove_file(out_p);
                let mut all_recs: Vec<(SamtoolsCoordKey, usize, bam::Record)> = Vec::new();
                let mut r_all = bam::Reader::from_path(keep_bam_path)
                    .map_err(|e| PyIOError::new_err(e.to_string()))?;
                let mut ord2 = 0usize;
                for r2 in r_all.records() {
                    let rc2 = r2.map_err(|e| PyIOError::new_err(e.to_string()))?;
                    all_recs.push((SamtoolsCoordKey::from_record(&rc2), ord2, rc2));
                    ord2 += 1;
                }
                for (ek, _, erc) in extra_recs.drain(..) {
                    all_recs.push((ek, ord2, erc));
                    ord2 += 1;
                }
                all_recs.sort_by_key(|a| (a.0, a.1));
                keep_unsorted_fallback = Some(all_recs);
                break;
            }
        }
        prev_keep_key = Some(k_keep);

        if let Some(writer) = writer_opt.as_mut() {
            while extra_idx < extra_recs.len() && extra_recs[extra_idx].0 < k_keep {
                writer
                    .write(&extra_recs[extra_idx].2)
                    .map_err(|e| PyIOError::new_err(e.to_string()))?;
                extra_idx += 1;
            }
            writer
                .write(&rec)
                .map_err(|e| PyIOError::new_err(e.to_string()))?;
        }
    }

    if let Some(sorted_all) = keep_unsorted_fallback {
        let mut w2 = bam::Writer::from_path(out_p, &out_hdr, bam::Format::Bam)
            .map_err(|e| PyIOError::new_err(e.to_string()))?;
        if n_threads > 1 {
            let _ = w2.set_threads(n_threads);
        }
        for (_, _, r_i) in sorted_all {
            w2.write(&r_i)
                .map_err(|e| PyIOError::new_err(e.to_string()))?;
        }
        drop(w2);
    } else if let Some(mut writer) = writer_opt.take() {
        while extra_idx < extra_recs.len() {
            writer
                .write(&extra_recs[extra_idx].2)
                .map_err(|e| PyIOError::new_err(e.to_string()))?;
            extra_idx += 1;
        }
        drop(writer);
    }

    if build_index {
        build_bai_or_csi_index(out_p, &template_view, n_threads).map_err(map_io_err)?;
    }
    Ok(())
}

/// Sort and merge small BAM files (`remap_keep_bam`) in memory in Rust without spawning `samtools`.
#[pyfunction]
#[pyo3(signature = (in_bam_paths, out_bam_path, build_index=false, threads=1))]
pub fn sort_and_merge_small_bams_py(
    in_bam_paths: Vec<String>,
    out_bam_path: &str,
    build_index: bool,
    threads: usize,
) -> PyResult<()> {
    if in_bam_paths.is_empty() {
        return Err(PyValueError::new_err("in_bam_paths must not be empty"));
    }
    let n_threads = threads.max(1);
    let first_r = bam::Reader::from_path(&in_bam_paths[0])
        .map_err(|e| PyIOError::new_err(format!("Failed to open {}: {e}", in_bam_paths[0])))?;
    let tpl_view = first_r.header().clone();
    drop(first_r);

    let mut recs: Vec<(SamtoolsCoordKey, usize, bam::Record)> = Vec::new();
    let mut ord = 0usize;
    for p in &in_bam_paths {
        let mut r = bam::Reader::from_path(p)
            .map_err(|e| PyIOError::new_err(format!("Failed to open {p}: {e}")))?;
        if n_threads > 1 {
            let _ = r.set_threads(n_threads);
        }
        for res in r.records() {
            let rec = res.map_err(|e| PyIOError::new_err(e.to_string()))?;
            recs.push((SamtoolsCoordKey::from_record(&rec), ord, rec));
            ord += 1;
        }
    }
    recs.sort_by_key(|a| (a.0, a.1));

    let hdr = build_stamped_bam_header(&tpl_view, None);
    let out_p = Path::new(out_bam_path);
    let mut writer = bam::Writer::from_path(out_p, &hdr, bam::Format::Bam)
        .map_err(|e| PyIOError::new_err(e.to_string()))?;
    if n_threads > 1 {
        let _ = writer.set_threads(n_threads);
    }
    for (_, _, rec) in recs {
        writer
            .write(&rec)
            .map_err(|e| PyIOError::new_err(e.to_string()))?;
    }
    drop(writer);
    if build_index {
        build_bai_or_csi_index(out_p, &tpl_view, n_threads).map_err(map_io_err)?;
    }
    Ok(())
}

fn open_fastq_bufread(path: &Path) -> io::Result<Box<dyn BufRead + Send>> {
    let f = File::open(path)?;
    let low = path.to_string_lossy().to_ascii_lowercase();
    if low.ends_with(".gz") || low.ends_with(".bgz") {
        Ok(Box::new(BufReader::with_capacity(
            1024 * 1024,
            flate2::read::MultiGzDecoder::new(f),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1024 * 1024, f)))
    }
}

#[inline]
fn parse_fastq_qname(header_line: &[u8]) -> &[u8] {
    let s = if header_line.first() == Some(&b'@') {
        &header_line[1..]
    } else {
        header_line
    };
    let end = s
        .iter()
        .position(|&b| b == b' ' || b == b'\t' || b == b'\r' || b == b'\n')
        .unwrap_or(s.len());
    let tok = &s[..end];
    if tok.len() > 2 && (tok.ends_with(b"/1") || tok.ends_with(b"/2")) {
        &tok[..tok.len() - 2]
    } else {
        tok
    }
}

const STREAM_PATCH_V2_BATCH_PAIRS: usize = 262_144;

type RescuedPatchTuple = (
    String,
    usize,
    String,
    i64,
    i64,
    i64,
    i64,
    bool,
    i64,
    usize,
    usize,
);

#[allow(clippy::too_many_arguments)]
pub(crate) fn stream_patch_v2_and_write_candidates_chunked(
    fq1_path: &Path,
    fq2_path: &Path,
    s0_wanted_qnames: &[String],
    skip_for_patch_qnames: Vec<String>,
    s0_proper_pair_as_map: &FxHashMap<String, i32>,
    index: &crate::patch_matcher::CsrSyncmerPatchIndex,
    candidate_tsv_out: &Path,
    bam_spliced_qnames: Vec<String>,
    threads: usize,
    batch_size: usize,
) -> Result<(usize, f64, Vec<RescuedPatchTuple>, Vec<String>), String> {
    let s0_set: FxHashSet<Vec<u8>> = s0_wanted_qnames
        .iter()
        .map(|s| s.as_bytes().to_vec())
        .collect();
    let skip_set: FxHashSet<Vec<u8>> = skip_for_patch_qnames
        .into_iter()
        .map(String::into_bytes)
        .collect();
    let spliced_set: FxHashSet<String> = bam_spliced_qnames.into_iter().collect();

    let mut final_wanted: BTreeMap<String, ()> = BTreeMap::new();
    for qn_s in s0_wanted_qnames {
        if !spliced_set.contains(qn_s) {
            final_wanted.insert(qn_s.clone(), ());
        }
    }

    let mut r1 = open_fastq_bufread(fq1_path).map_err(|e| e.to_string())?;
    let mut r2 = open_fastq_bufread(fq2_path).map_err(|e| e.to_string())?;

    let mut retained_raw: FxHashMap<String, (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>)> =
        FxHashMap::default();
    let eff_batch = batch_size.max(1);
    let init_cap = eff_batch.min(STREAM_PATCH_V2_BATCH_PAIRS);
    let mut batch_pairs: Vec<(String, Vec<u8>, Vec<u8>, Option<i32>)> =
        Vec::with_capacity(init_cap);
    let mut batch_quals: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(init_cap);

    let mut queried_uncap_count = 0_usize;
    let mut match_wall_s = 0.0_f64;
    let mut rescued_tuples: Vec<RescuedPatchTuple> = Vec::new();

    let flush_batch = |bp: &mut Vec<(String, Vec<u8>, Vec<u8>, Option<i32>)>,
                       bq: &mut Vec<(Vec<u8>, Vec<u8>)>,
                       ret_raw: &mut FxHashMap<String, (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>)>,
                       fin_want: &mut BTreeMap<String, ()>,
                       resc_out: &mut Vec<RescuedPatchTuple>,
                       tot_queried: &mut usize,
                       tot_wall_s: &mut f64|
     -> Result<(), String> {
        if bp.is_empty() {
            return Ok(());
        }
        *tot_queried += bp.len();
        let t_b = std::time::Instant::now();
        let (rescued_batch, _ambig) =
            crate::patch_matcher::match_uncaptured_pairs_csr(index, bp, threads)?;
        *tot_wall_s += t_b.elapsed().as_secs_f64();

        if !rescued_batch.is_empty() {
            let rescued_qns_in_batch: FxHashSet<&str> =
                rescued_batch.iter().map(|r| r.qname.as_str()).collect();
            for ((qn_b, rs1, rs2, _), (rq1, rq2)) in bp.drain(..).zip(bq.drain(..)) {
                if rescued_qns_in_batch.contains(qn_b.as_str()) {
                    ret_raw.insert(qn_b, (rs1, rq1, rs2, rq2));
                }
            }
            for r in rescued_batch {
                if !s0_set.contains(r.qname.as_bytes()) && !spliced_set.contains(&r.qname) {
                    fin_want.insert(r.qname.clone(), ());
                }
                resc_out.push((
                    r.qname,
                    r.cluster_index as usize,
                    r.chrom,
                    r.m1_pos0 as i64,
                    r.m1_delta_ins as i64,
                    r.m2_pos0 as i64,
                    r.m2_delta_ins as i64,
                    r.r1_rev,
                    r.focal_pos0 as i64,
                    r.ref_len,
                    r.alt_len,
                ));
            }
        } else {
            bp.clear();
            bq.clear();
        }
        Ok(())
    };

    let (mut h1, mut s1, mut p1, mut q1) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut h2, mut s2, mut p2, mut q2) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());

    loop {
        h1.clear();
        h2.clear();
        let n1 = r1.read_until(b'\n', &mut h1).map_err(|e| e.to_string())?;
        let n2 = r2.read_until(b'\n', &mut h2).map_err(|e| e.to_string())?;
        if n1 == 0 || n2 == 0 {
            break;
        }
        s1.clear();
        p1.clear();
        q1.clear();
        s2.clear();
        p2.clear();
        q2.clear();
        r1.read_until(b'\n', &mut s1).map_err(|e| e.to_string())?;
        r1.read_until(b'\n', &mut p1).map_err(|e| e.to_string())?;
        r1.read_until(b'\n', &mut q1).map_err(|e| e.to_string())?;
        r2.read_until(b'\n', &mut s2).map_err(|e| e.to_string())?;
        r2.read_until(b'\n', &mut p2).map_err(|e| e.to_string())?;
        r2.read_until(b'\n', &mut q2).map_err(|e| e.to_string())?;

        let qn_bytes = parse_fastq_qname(&h1);
        if qn_bytes.is_empty() {
            continue;
        }
        let in_s0 = s0_set.contains(qn_bytes);
        let in_skip = skip_set.contains(qn_bytes);
        if !in_s0 && in_skip {
            continue;
        }

        while s1.last().is_some_and(|b| *b == b'\n' || *b == b'\r') {
            s1.pop();
        }
        while q1.last().is_some_and(|b| *b == b'\n' || *b == b'\r') {
            q1.pop();
        }
        while s2.last().is_some_and(|b| *b == b'\n' || *b == b'\r') {
            s2.pop();
        }
        while q2.last().is_some_and(|b| *b == b'\n' || *b == b'\r') {
            q2.pop();
        }

        let qn_cow = String::from_utf8_lossy(qn_bytes);
        let qn_ref: &str = qn_cow.as_ref();
        let need_retain = in_s0 || retained_raw.contains_key(qn_ref);
        let s0_as = if !in_skip {
            s0_proper_pair_as_map.get(qn_ref).copied()
        } else {
            None
        };
        let l1 = s1.len();
        let l2 = s2.len();
        let tot_len = l1 + l2;
        // Exact O(1) pre-gate matching `match_uncaptured_pairs_csr`:
        // lengths outside [25, 320] or perfect off-target s0_as >= l1 + l2 always return (None, false).
        let fast_rejected_by_patch = !in_skip
            && (l1 < 25
                || l2 < 25
                || l1 > 320
                || l2 > 320
                || s0_as.is_some_and(|a| a >= tot_len as i32));

        if !need_retain && fast_rejected_by_patch {
            queried_uncap_count += 1;
            continue;
        }

        s1.make_ascii_uppercase();
        s2.make_ascii_uppercase();

        if need_retain {
            retained_raw.insert(
                qn_ref.to_owned(),
                (s1.clone(), q1.clone(), s2.clone(), q2.clone()),
            );
        }
        if !in_skip {
            if fast_rejected_by_patch {
                queried_uncap_count += 1;
            } else {
                batch_pairs.push((qn_cow.into_owned(), s1.clone(), s2.clone(), s0_as));
                batch_quals.push((q1.clone(), q2.clone()));
                if batch_pairs.len() >= eff_batch {
                    flush_batch(
                        &mut batch_pairs,
                        &mut batch_quals,
                        &mut retained_raw,
                        &mut final_wanted,
                        &mut rescued_tuples,
                        &mut queried_uncap_count,
                        &mut match_wall_s,
                    )?;
                }
            }
        }
    }

    flush_batch(
        &mut batch_pairs,
        &mut batch_quals,
        &mut retained_raw,
        &mut final_wanted,
        &mut rescued_tuples,
        &mut queried_uncap_count,
        &mut match_wall_s,
    )?;

    let mut missing_qnames = Vec::new();
    let out_f = File::create(candidate_tsv_out).map_err(|e| e.to_string())?;
    let mut writer = BufWriter::with_capacity(512 * 1024, out_f);
    for qn_w in final_wanted.keys() {
        if let Some((rs1, rq1, rs2, rq2)) = retained_raw.get(qn_w) {
            writer
                .write_all(qn_w.as_bytes())
                .map_err(|e| e.to_string())?;
            writer.write_all(b"\t").map_err(|e| e.to_string())?;
            writer.write_all(rs1).map_err(|e| e.to_string())?;
            writer.write_all(b"\t").map_err(|e| e.to_string())?;
            writer.write_all(rq1).map_err(|e| e.to_string())?;
            writer.write_all(b"\t").map_err(|e| e.to_string())?;
            writer.write_all(rs2).map_err(|e| e.to_string())?;
            writer.write_all(b"\t").map_err(|e| e.to_string())?;
            writer.write_all(rq2).map_err(|e| e.to_string())?;
            writer.write_all(b"\n").map_err(|e| e.to_string())?;
        } else {
            missing_qnames.push(qn_w.clone());
        }
    }
    writer.flush().map_err(|e| e.to_string())?;

    Ok((
        queried_uncap_count,
        match_wall_s,
        rescued_tuples,
        missing_qnames,
    ))
}

/// Single-pass streaming FASTQ reader (`O4`) for `focal-patch-v2`:
/// Builds `CsrSyncmerPatchIndex` upfront and streams `(fq1, fq2)` in bounded `262,144`-pair chunks
/// directly through `match_uncaptured_pairs_csr` across Rayon threads (zero `PyList` round-trip,
/// retaining raw sequences/qualities in memory ONLY for `s0_wanted_qnames` and `rescued` pairs),
/// producing bit-identical `candidate_indel_fastq.tsv` and `rescued_tuples` in `< 1.5 GiB` Rust RAM.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn fast_single_pass_patch_v2_and_candidates_py(
    fq1_path: &str,
    fq2_path: &str,
    s0_wanted_qnames: Vec<String>,
    skip_for_patch_qnames: Vec<String>,
    s0_proper_pair_as_map: FxHashMap<String, i32>,
    csr_contigs: &Bound<'_, pyo3::types::PyList>,
    candidate_tsv_out: &str,
    bam_spliced_qnames: Vec<String>,
    threads: usize,
) -> PyResult<(usize, f64, Vec<RescuedPatchTuple>, Vec<String>)> {
    let contigs = crate::patch_matcher::extract_patch_contigs_from_pylist(csr_contigs)?;
    let py = csr_contigs.py();
    py.detach(|| {
        let index = crate::patch_matcher::CsrSyncmerPatchIndex::build(contigs);
        stream_patch_v2_and_write_candidates_chunked(
            Path::new(fq1_path),
            Path::new(fq2_path),
            &s0_wanted_qnames,
            skip_for_patch_qnames,
            &s0_proper_pair_as_map,
            &index,
            Path::new(candidate_tsv_out),
            bam_spliced_qnames,
            threads,
            STREAM_PATCH_V2_BATCH_PAIRS,
        )
    })
    .map_err(PyValueError::new_err)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn safe_indexed_fasta_handles_multiline_lowercase_crlf_and_eof_without_trailing_newline() {
        let td = tempfile::tempdir().unwrap();
        let fa_p = td.path().join("test.fa");
        let fai_p = td.path().join("test.fa.fai");

        // chr1: 14 bp across 5-base CRLF lines; chr2: 8 bp at exact EOF with NO trailing newline!
        let content = b">chr1\r\nacgta\r\nCGTNn\r\nacgt\r\n>chr2\nTTggCCaa";
        fs::write(&fa_p, content).unwrap();
        // chr1 offset = 7, line_bases = 5, line_width = 7
        // chr2 header starts at 7 + 7 + 7 + 6 = 27 -> ">chr2\n" is 6 bytes -> offset = 33, line_bases = 8, line_width = 9
        let fai = "chr1\t14\t7\t5\t7\nchr2\t8\t33\t8\t9\n";
        fs::write(&fai_p, fai).unwrap();

        let reader = SafeIndexedFasta::open(&fa_p).unwrap();
        assert_eq!(
            reader.fetch_upper("chr1", 0, 14).unwrap(),
            b"ACGTACGTNNACGT"
        );
        assert_eq!(reader.fetch_upper("chr1", 3, 11).unwrap(), b"TACGTNNA");
        assert_eq!(reader.fetch_upper("chr2", 0, 8).unwrap(), b"TTGGCCAA");
        assert_eq!(reader.fetch_upper("chr2", 5, 100).unwrap(), b"CAA");
        assert_eq!(reader.fetch_upper("chr2", 8, 12).unwrap(), b"");
    }

    #[test]
    fn safe_indexed_fasta_rejects_gzip_and_truncated_fai() {
        let td = tempfile::tempdir().unwrap();
        let gz_fa = td.path().join(" disguised.fa");
        let gz_fai = td.path().join(" disguised.fa.fai");
        fs::write(&gz_fa, [0x1f, 0x8b, 0x08, 0x00, 0x01, 0x02]).unwrap();
        fs::write(&gz_fai, "chr1\t2\t0\t2\t3\n").unwrap();
        assert!(SafeIndexedFasta::open(&gz_fa).is_err());

        let tr_fa = td.path().join("trunc.fa");
        let tr_fai = td.path().join("trunc.fa.fai");
        fs::write(&tr_fa, b">chr1\nACGT\n").unwrap();
        fs::write(&tr_fai, "chr1\t100\t6\t50\t51\n").unwrap();
        assert!(SafeIndexedFasta::open(&tr_fa).is_err());
    }

    #[test]
    fn streaming_bam_merge_and_bai_index_preserves_exact_coordinate_order() {
        let td = tempfile::tempdir().unwrap();
        let mut hdr = bam::Header::new();
        let mut sq1 = bam::header::HeaderRecord::new(b"SQ");
        sq1.push_tag(b"SN", "chr1");
        sq1.push_tag(b"LN", 100_000);
        hdr.push_record(&sq1);

        let keep_p = td.path().join("keep.bam");
        let ind_p = td.path().join("indel.bam");
        let out_p = td.path().join("merged.bam");

        {
            let mut wk = bam::Writer::from_path(&keep_p, &hdr, bam::Format::Bam).unwrap();
            for pos in [100_i64, 500, 900] {
                let mut r = bam::Record::new();
                r.set(b"k", None, b"ACGTACGTAC", &[30; 10]);
                r.set_tid(0);
                r.set_pos(pos);
                wk.write(&r).unwrap();
            }
        }
        {
            let mut wi = bam::Writer::from_path(&ind_p, &hdr, bam::Format::Bam).unwrap();
            for pos in [700_i64, 50, 500] {
                let mut r = bam::Record::new();
                r.set(b"i", None, b"ACGTACGTAC", &[30; 10]);
                r.set_tid(0);
                r.set_pos(pos);
                wi.write(&r).unwrap();
            }
        }

        merge_sorted_bams_and_index_py(
            keep_p.to_str().unwrap(),
            vec![ind_p.to_str().unwrap().to_owned()],
            out_p.to_str().unwrap(),
            "wasp2_combinatorics_provenance:{\"ok\":true}",
            None,
            Vec::new(),
            true,
            2,
        )
        .unwrap();

        let mut ir = bam::IndexedReader::from_path(&out_p).unwrap();
        ir.fetch(("chr1", 0, 1_000)).unwrap();
        let positions: Vec<i64> = ir.records().map(|r| r.unwrap().pos()).collect();
        assert_eq!(positions, vec![50, 100, 500, 500, 700, 900]);
    }

    #[test]
    fn stream_patch_v2_chunked_is_bit_identical_across_batch_sizes() {
        use crate::patch_matcher::{CsrSyncmerPatchIndex, PatchContigEntry};

        let mut base = b"TGCA".repeat(100);
        for (i, b) in base.iter_mut().enumerate() {
            *b = match (i * 7 + 3) % 4 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            };
        }
        base[175] = b'R';
        base[215] = b'Y';
        let mut alt_seq = base[..190].to_vec();
        alt_seq.extend_from_slice(b"GATCGTAGCTAGCTAG");
        alt_seq.extend_from_slice(&base[191..]);

        let index = CsrSyncmerPatchIndex::build(vec![
            PatchContigEntry {
                contig_id: 0,
                cluster_index: 0,
                is_alt: false,
                chrom: "chr1".into(),
                win_lo0: 1000,
                focal_pos0: 1190,
                ref_len: 1,
                alt_len: 16,
                cap_lo_rel: 170,
                cap_hi_rel: 211,
                coord_segments: Vec::new(),
                seq: base.clone(),
            },
            PatchContigEntry {
                contig_id: 1,
                cluster_index: 0,
                is_alt: true,
                chrom: "chr1".into(),
                win_lo0: 1000,
                focal_pos0: 1190,
                ref_len: 1,
                alt_len: 16,
                cap_lo_rel: 170,
                cap_hi_rel: 226,
                coord_segments: Vec::new(),
                seq: alt_seq.clone(),
            },
        ]);

        let revcomp = |s: &[u8]| -> Vec<u8> {
            s.iter()
                .rev()
                .map(|b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    _ => b'N',
                })
                .collect()
        };

        let mut r1_alt = alt_seq[170..224].to_vec();
        r1_alt[5] = b'G';
        let mut r2_alt_f = alt_seq[182..236].to_vec();
        r2_alt_f[230 - 182] = b'T';
        let r2_alt = revcomp(&r2_alt_f);

        let r1_bg = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC".to_vec();
        let r2_bg = b"TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATG".to_vec();

        let td = tempfile::tempdir().unwrap();
        let fq1 = td.path().join("r1.fq");
        let fq2 = td.path().join("r2.fq");
        let mut f1_bytes = Vec::new();
        let mut f2_bytes = Vec::new();
        let records: Vec<(&str, &[u8], &[u8], u8)> = vec![
            ("s0_captured_1", &r1_bg, &r2_bg, b'I'),
            ("skip_clean_1", &r1_bg, &r2_bg, b'H'),
            ("uncap_noise_1", &r1_bg, &r2_bg, b'G'),
            ("rescued_alt_1", &r1_alt, &r2_alt, b'J'),
            ("uncap_noise_2", &r1_bg, &r2_bg, b'F'),
            ("spliced_rescued_skip_tsv", &r1_alt, &r2_alt, b'E'),
            ("rescued_alt_2", &r1_alt, &r2_alt, b'K'),
            ("s0_captured_2", &r1_bg, &r2_bg, b'L'),
            ("rescued_alt_1", &r1_alt, &r2_alt, b'M'), // duplicate QNAME across batches -> final quality 'M'!
        ];
        for (qn, s1, s2, qch) in &records {
            let q1 = vec![*qch; s1.len()];
            let q2 = vec![*qch; s2.len()];
            f1_bytes.extend_from_slice(format!("@{qn} extra\n").as_bytes());
            f1_bytes.extend_from_slice(s1);
            f1_bytes.extend_from_slice(b"\n+\n");
            f1_bytes.extend_from_slice(&q1);
            f1_bytes.extend_from_slice(b"\n");
            f2_bytes.extend_from_slice(format!("@{qn} extra\n").as_bytes());
            f2_bytes.extend_from_slice(s2);
            f2_bytes.extend_from_slice(b"\n+\n");
            f2_bytes.extend_from_slice(&q2);
            f2_bytes.extend_from_slice(b"\n");
        }
        fs::write(&fq1, &f1_bytes).unwrap();
        fs::write(&fq2, &f2_bytes).unwrap();

        let s0_wanted = vec![
            "s0_captured_1".to_owned(),
            "s0_captured_2".to_owned(),
            "missing_in_fq".to_owned(),
        ];
        let skip_base = vec![
            "s0_captured_1".to_owned(),
            "s0_captured_2".to_owned(),
            "skip_clean_1".to_owned(),
        ];
        let spliced_base = vec!["spliced_rescued_skip_tsv".to_owned()];
        let mut s0_as_map = FxHashMap::default();
        s0_as_map.insert("rescued_alt_1".to_owned(), 60_i32);

        let ref_tsv = td.path().join("cand_all.tsv");
        let (ref_qcnt, _w, ref_resc, ref_miss) = stream_patch_v2_and_write_candidates_chunked(
            &fq1,
            &fq2,
            &s0_wanted,
            skip_base.clone(),
            &s0_as_map,
            &index,
            &ref_tsv,
            spliced_base.clone(),
            2,
            usize::MAX,
        )
        .unwrap();
        let ref_tsv_bytes = fs::read(&ref_tsv).unwrap();
        assert_eq!(ref_qcnt, 6);
        assert_eq!(ref_resc.len(), 4);
        assert_eq!(ref_miss, vec!["missing_in_fq".to_owned()]);

        for bsz in [1_usize, 2, 3, 5, 262_144] {
            let tsv_b = td.path().join(format!("cand_{bsz}.tsv"));
            let (qcnt, _wb, resc, miss) = stream_patch_v2_and_write_candidates_chunked(
                &fq1,
                &fq2,
                &s0_wanted,
                skip_base.clone(),
                &s0_as_map,
                &index,
                &tsv_b,
                spliced_base.clone(),
                2,
                bsz,
            )
            .unwrap();
            assert_eq!(
                qcnt, ref_qcnt,
                "queried_uncap_count mismatch at batch_size={bsz}"
            );
            assert_eq!(
                resc, ref_resc,
                "rescued_tuples mismatch at batch_size={bsz}"
            );
            assert_eq!(
                miss, ref_miss,
                "missing_qnames mismatch at batch_size={bsz}"
            );
            assert_eq!(
                fs::read(&tsv_b).unwrap(),
                ref_tsv_bytes,
                "candidate_indel_fastq.tsv byte mismatch at batch_size={bsz}"
            );
        }
    }

    #[test]
    fn stream_patch_v2_pregate_preserves_counts_retained_updates_and_multithread_bit_identity() {
        use crate::patch_matcher::{CsrSyncmerPatchIndex, PatchContigEntry};

        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
        let index = CsrSyncmerPatchIndex::build(vec![PatchContigEntry {
            contig_id: 0,
            cluster_index: 0,
            is_alt: false,
            chrom: "chr1".into(),
            win_lo0: 1000,
            focal_pos0: 1025,
            ref_len: 1,
            alt_len: 1,
            cap_lo_rel: 10,
            cap_hi_rel: 50,
            coord_segments: Vec::new(),
            seq: seq.clone(),
        }]);

        let td = tempfile::tempdir().unwrap();
        let fq1 = td.path().join("r1.fq");
        let fq2 = td.path().join("r2.fq");
        let short_seq = b"ACGTACGTAC"; // < 25bp fast-rejected
        let normal_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGT"; // 32bp
        let mut f1 = Vec::new();
        let mut f2 = Vec::new();
        for (qn, s, qch) in [
            ("short_read", short_seq.as_slice(), b'I'),
            ("perfect_s0_only", normal_seq.as_slice(), b'J'),
            ("s0_wanted_and_high_as", normal_seq.as_slice(), b'K'),
        ] {
            let q = vec![qch; s.len()];
            f1.extend_from_slice(format!("@{qn}/1\n").as_bytes());
            f1.extend_from_slice(s);
            f1.extend_from_slice(b"\n+\n");
            f1.extend_from_slice(&q);
            f1.extend_from_slice(b"\n");
            f2.extend_from_slice(format!("@{qn}/2\n").as_bytes());
            f2.extend_from_slice(s);
            f2.extend_from_slice(b"\n+\n");
            f2.extend_from_slice(&q);
            f2.extend_from_slice(b"\n");
        }
        fs::write(&fq1, &f1).unwrap();
        fs::write(&fq2, &f2).unwrap();

        let s0_wanted = vec!["s0_wanted_and_high_as".to_owned()];
        let mut s0_as_map = FxHashMap::default();
        s0_as_map.insert("perfect_s0_only".to_owned(), 64_i32); // == tot_len
        s0_as_map.insert("s0_wanted_and_high_as".to_owned(), 64_i32);

        let out_1t = td.path().join("out_1t.tsv");
        let out_4t = td.path().join("out_4t.tsv");
        let (q1, _, r1, m1) = stream_patch_v2_and_write_candidates_chunked(
            &fq1,
            &fq2,
            &s0_wanted,
            Vec::new(),
            &s0_as_map,
            &index,
            &out_1t,
            Vec::new(),
            1,
            2,
        )
        .unwrap();
        let (q4, _, r4, m4) = stream_patch_v2_and_write_candidates_chunked(
            &fq1,
            &fq2,
            &s0_wanted,
            Vec::new(),
            &s0_as_map,
            &index,
            &out_4t,
            Vec::new(),
            4,
            2,
        )
        .unwrap();

        // All 3 unskipped pairs count toward queried_uncap_count; s0_wanted still retained in TSV!
        assert_eq!(q1, 3);
        assert_eq!((q1, &r1, &m1), (q4, &r4, &m4));
        assert!(m1.is_empty());
        let b1 = fs::read(&out_1t).unwrap();
        let b4 = fs::read(&out_4t).unwrap();
        assert_eq!(b1, b4);
        assert!(std::str::from_utf8(&b1)
            .unwrap()
            .starts_with("s0_wanted_and_high_as\t"));
    }
}
