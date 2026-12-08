use pyo3::prelude::*;
use rust_htslib::bam::{self, Read, Writer};
use rustc_hash::{FxHashMap, FxHashSet};
use std::io::{BufRead, BufReader};

/// Mate identity is retained so duplicate alignments cannot complete a pair.
struct BufferedRead {
    first_in_template: bool,
    tid: i32,
    pos: i64,
    mtid: i32,
    mpos: i64,
}

#[derive(Default)]
struct OriginalPair {
    tids: [Option<i32>; 2],
    read_group: Option<Vec<u8>>,
    seen: bool,
    ambiguous: bool,
}

/// Reference IDs are local to a BAM header. Reject ambiguous dictionaries rather
/// than choosing one occurrence of a reference name.
fn reference_dictionary(header: &bam::HeaderView) -> PyResult<FxHashMap<Vec<u8>, (i32, u64)>> {
    let mut refs = FxHashMap::default();
    for (tid, name) in header.target_names().iter().enumerate() {
        let length = header.target_len(tid as u32).unwrap_or(0);
        if name.is_empty()
            || length == 0
            || refs.insert(name.to_vec(), (tid as i32, length)).is_some()
        {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "BAM reference names must be unique and have positive lengths",
            ));
        }
    }
    Ok(refs)
}

/// The remapped QNAME does not encode RG, so colliding original QNAMEs cannot
/// safely be disambiguated. Store only compact original-header IDs per mate.
fn original_identities(
    path: &str,
    threads: usize,
) -> PyResult<(
    FxHashMap<Vec<u8>, OriginalPair>,
    FxHashMap<Vec<u8>, (i32, u64)>,
)> {
    let mut reader = bam::Reader::from_path(path).map_err(|e| {
        pyo3::exceptions::PyIOError::new_err(format!("Failed to open to_remap BAM: {e}"))
    })?;
    if threads > 1 {
        let _ = reader.set_threads(threads);
    }
    let refs = reference_dictionary(reader.header())?;
    let target_count = reader.header().target_count() as i32;
    let mut pairs: FxHashMap<Vec<u8>, OriginalPair> = FxHashMap::default();
    for record in reader.records() {
        let record = record.map_err(|e| {
            pyo3::exceptions::PyIOError::new_err(format!("Failed to read to_remap BAM: {e}"))
        })?;
        if record.is_secondary() || record.is_supplementary() {
            continue;
        }
        let pair = pairs.entry(record.qname().to_vec()).or_default();
        let rg = match record.aux(b"RG") {
            Ok(bam::record::Aux::String(value)) => Some(value.as_bytes().to_vec()),
            Err(rust_htslib::errors::Error::BamAuxTagNotFound) => None,
            _ => {
                pair.ambiguous = true;
                None
            }
        };
        if pair.seen && pair.read_group != rg {
            pair.ambiguous = true;
        }
        if !pair.seen {
            pair.read_group = rg;
            pair.seen = true;
        }
        if record.is_unmapped()
            || !record.is_paired()
            || record.is_first_in_template() == record.is_last_in_template()
            || record.tid() < 0
            || record.tid() >= target_count
        {
            pair.ambiguous = true;
            continue;
        }
        let mate = usize::from(!record.is_first_in_template());
        if pair.tids[mate].replace(record.tid()).is_some() {
            pair.ambiguous = true;
        }
    }
    Ok((pairs, refs))
}

#[derive(Default)]
struct OriginalSingle {
    tid: Option<i32>,
    read_group: Option<Vec<u8>>,
    seen: bool,
    ambiguous: bool,
}

fn detect_bam_is_paired(path: &str) -> PyResult<bool> {
    let mut reader = bam::Reader::from_path(path).map_err(|e| {
        pyo3::exceptions::PyIOError::new_err(format!("Failed to open to_remap BAM: {e}"))
    })?;
    let mut rec = bam::Record::new();
    while let Some(res) = reader.read(&mut rec) {
        let () = res.map_err(|e| {
            pyo3::exceptions::PyIOError::new_err(format!("Failed to read to_remap BAM: {e}"))
        })?;
        if rec.is_secondary() || rec.is_supplementary() {
            continue;
        }
        return Ok(rec.is_paired());
    }
    Ok(true)
}

fn original_single_identities(
    path: &str,
    threads: usize,
) -> PyResult<(
    FxHashMap<Vec<u8>, OriginalSingle>,
    FxHashMap<Vec<u8>, (i32, u64)>,
)> {
    let mut reader = bam::Reader::from_path(path).map_err(|e| {
        pyo3::exceptions::PyIOError::new_err(format!("Failed to open to_remap BAM: {e}"))
    })?;
    if threads > 1 {
        let _ = reader.set_threads(threads);
    }
    let refs = reference_dictionary(reader.header())?;
    let target_count = reader.header().target_count() as i32;
    let mut singles: FxHashMap<Vec<u8>, OriginalSingle> = FxHashMap::default();
    for record in reader.records() {
        let record = record.map_err(|e| {
            pyo3::exceptions::PyIOError::new_err(format!("Failed to read to_remap BAM: {e}"))
        })?;
        if record.is_secondary() || record.is_supplementary() {
            continue;
        }
        let entry = singles.entry(record.qname().to_vec()).or_default();
        let rg = match record.aux(b"RG") {
            Ok(bam::record::Aux::String(value)) => Some(value.as_bytes().to_vec()),
            Err(rust_htslib::errors::Error::BamAuxTagNotFound) => None,
            _ => {
                entry.ambiguous = true;
                None
            }
        };
        if entry.seen && entry.read_group != rg {
            entry.ambiguous = true;
        }
        if !entry.seen {
            entry.read_group = rg;
            entry.seen = true;
        }
        if record.is_unmapped()
            || record.is_paired()
            || record.tid() < 0
            || record.tid() >= target_count
        {
            entry.ambiguous = true;
            continue;
        }
        if entry.tid.replace(record.tid()).is_some() {
            entry.ambiguous = true;
        }
    }
    Ok((singles, refs))
}

fn filter_bam_wasp_single(
    to_remap_bam: String,
    remapped_bam: String,
    remap_keep_bam: String,
    keep_read_file: Option<String>,
    threads: usize,
    same_locus_slop: i64,
    expected_map: Option<FxHashMap<Vec<u8>, (i64, i64)>>,
) -> PyResult<(u64, u64, u64)> {
    let (original_singles, original_refs) = original_single_identities(&to_remap_bam, threads)?;

    let mut keep_set: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut pos_map: FxHashMap<Vec<u8>, (i64, i64)> = FxHashMap::default(); // (pos1, slop)
    let mut remaining: FxHashMap<Vec<u8>, i64> = FxHashMap::default();
    let mut seen_copies: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut removed_moved: u64 = 0;

    let mut remapped_reader = bam::Reader::from_path(&remapped_bam).map_err(|e| {
        PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to open remapped BAM: {e}"))
    })?;
    if threads > 1 {
        let _ = remapped_reader.set_threads(threads);
    }

    let remapped_refs = reference_dictionary(remapped_reader.header())?;
    let mut canonical_tids = vec![None; remapped_reader.header().target_count() as usize];
    for (name, (tid, length)) in remapped_refs {
        if let Some(&(original_tid, original_length)) = original_refs.get(&name) {
            if length == original_length {
                canonical_tids[tid as usize] = Some(original_tid);
            }
        }
    }
    let canonical_tid = |tid: i32| -> Option<i32> {
        usize::try_from(tid)
            .ok()
            .and_then(|idx| canonical_tids.get(idx))
            .copied()
            .flatten()
    };

    for rec_res in remapped_reader.records() {
        let rec = match rec_res {
            Ok(r) => r,
            Err(_) => continue,
        };
        if rec.is_secondary() || rec.is_supplementary() {
            continue;
        }
        if rec.is_unmapped() || rec.is_paired() {
            continue;
        }

        let qname = rec.qname();
        let wasp_info = match parse_wasp_name(qname) {
            Some(info) => info,
            None => continue,
        };
        let name = wasp_info.orig_name;
        let total = wasp_info.total_seqs;
        if total <= 0 {
            continue;
        }

        // Duplicate primary alignment for the exact same swapped child QNAME fails closed
        if !seen_copies.insert(qname.to_vec()) {
            if keep_set.remove(name) {
                removed_moved += 1;
            }
            continue;
        }

        let dyn_slop = if same_locus_slop > 0 {
            same_locus_slop
        } else {
            wasp_info.delta1
        }
        .max(0);

        if !pos_map.contains_key(name) {
            let owned = name.to_vec();
            pos_map.insert(owned.clone(), (wasp_info.pos1, dyn_slop));
            remaining.insert(owned.clone(), total);
            keep_set.insert(owned);
        } else if !keep_set.contains(name) {
            continue;
        }

        if let Some(rem) = remaining.get_mut(name) {
            *rem -= 1;
        }

        let contig_matches = original_singles.get(name).is_some_and(|orig| {
            !orig.ambiguous && orig.tid.is_some() && canonical_tid(rec.tid()) == orig.tid
        });
        if !contig_matches {
            keep_set.remove(name);
            removed_moved += 1;
            continue;
        }

        let rec_pos = rec.pos();
        if let Some(&(exp_pos1, slop)) = pos_map.get(name) {
            let matches = expected_map
                .as_ref()
                .and_then(|m| m.get(qname))
                .map(|(e1, _)| rec_pos == *e1)
                .unwrap_or_else(|| (rec_pos - exp_pos1).abs() <= slop);
            if !matches {
                keep_set.remove(name);
                removed_moved += 1;
                continue;
            }
        }
    }

    let missing_count = remaining.values().filter(|&&count| count != 0).count() as u64;
    if missing_count > 0 {
        for (name, &count) in &remaining {
            if count != 0 {
                keep_set.remove(name);
            }
        }
    }

    if let Some(path) = keep_read_file.as_ref() {
        let mut file = std::fs::File::create(path).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Failed to create keep_read_file: {e}"
            ))
        })?;
        for name in keep_set.iter() {
            use std::io::Write;
            file.write_all(name)
                .and_then(|_| file.write_all(b"\n"))
                .map_err(|e| {
                    PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                        "Failed to write keep_read_file: {e}"
                    ))
                })?;
        }
    }

    let mut to_reader = bam::Reader::from_path(&to_remap_bam).map_err(|e| {
        PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to open to_remap BAM: {e}"))
    })?;
    if threads > 1 {
        let _ = to_reader.set_threads(threads);
    }
    let header = bam::Header::from_template(to_reader.header());
    let mut writer =
        Writer::from_path(&remap_keep_bam, &header, bam::Format::Bam).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Failed to create remap_keep_bam: {e}"
            ))
        })?;
    if threads > 1 {
        let _ = writer.set_threads(threads);
    }

    let mut kept_written: u64 = 0;
    for rec_res in to_reader.records() {
        let rec = match rec_res {
            Ok(r) => r,
            Err(_) => continue,
        };
        if rec.is_secondary() || rec.is_supplementary() {
            continue;
        }
        if keep_set.contains(rec.qname()) {
            writer.write(&rec).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Write failed: {e}"))
            })?;
            kept_written += 1;
        }
    }

    Ok((kept_written, removed_moved, missing_count))
}

fn eligible_remapped_read(read: &bam::Record) -> bool {
    !read.is_unmapped()
        && read.is_proper_pair()
        && !read.is_secondary()
        && !read.is_supplementary()
        && (read.is_first_in_template() != read.is_last_in_template())
}

struct ExpectedPos {
    pos1: i64,
    pos2: i64,
    slop: i64,
}

/// Minimal parsed WASP name components needed for filtering.
///
/// Supports:
/// - Old format: `{name}_WASP_{pos1}_{pos2}_{seq}_{total}`
/// - New format: `{name}_WASP_{pos1}_{pos2}_{seq}_{total}_{trim_combo}_{total_combos}`
/// - New+delta:  `{name}_WASP_{pos1}_{pos2}_{seq}_{total}_{trim_combo}_{total_combos}_{d1}_{d2}`
#[derive(Debug, Clone, Copy)]
struct WaspNameInfo<'a> {
    orig_name: &'a [u8],
    pos1: i64,
    pos2: i64,
    total_seqs: i64,
    /// Expected position shift tolerance per mate (absolute delta of indels)
    delta1: i64,
    delta2: i64,
}

fn parse_i64_ascii(bytes: &[u8]) -> Option<i64> {
    if bytes.is_empty() {
        return None;
    }
    let mut idx = 0;
    let mut neg = false;
    if bytes[0] == b'-' {
        neg = true;
        idx = 1;
    } else if bytes[0] == b'+' {
        idx = 1;
    }
    if idx >= bytes.len() {
        return None;
    }
    let mut val: i64 = 0;
    let mut seen_digit = false;
    for &b in &bytes[idx..] {
        if !b.is_ascii_digit() {
            break;
        }
        seen_digit = true;
        val = val.checked_mul(10)? + (b - b'0') as i64;
    }
    if !seen_digit {
        return None;
    }
    Some(if neg { -val } else { val })
}

/// Parse WASP-encoded name into components
/// Supports both old format: {name}_WASP_{pos1}_{pos2}_{seq}_{total}
/// And new format: {name}_WASP_{pos1}_{pos2}_{seq}_{total}_{trim_combo}_{total_combos}
fn parse_wasp_name(qname: &[u8]) -> Option<WaspNameInfo<'_>> {
    let split_idx = qname.windows(6).position(|w| w == b"_WASP_")?;

    let orig_name = &qname[..split_idx];
    let suffix = &qname[split_idx + 6..];
    let mut parts = suffix.split(|&b| b == b'_');

    let pos1 = parse_i64_ascii(parts.next()?)?;
    let pos2 = parse_i64_ascii(parts.next()?)?;
    // seq_num is not needed by the filter
    let _seq_num = parts.next()?;
    let total_seqs = parse_i64_ascii(parts.next()?)?;

    // Optional fields
    let _trim_combo = parts.next();
    let _total_combos = parts.next();
    let delta1 = parts
        .next()
        .and_then(parse_i64_ascii)
        .map(|v| v.abs())
        .unwrap_or(0);
    let delta2 = parts
        .next()
        .and_then(parse_i64_ascii)
        .map(|v| v.abs())
        .unwrap_or(0);

    Some(WaspNameInfo {
        orig_name,
        pos1,
        pos2,
        total_seqs,
        delta1,
        delta2,
    })
}

/// Check if remapped positions match expected positions (mate-order agnostic)
fn positions_match(rec_pos: i64, mate_pos: i64, exp_pos1: i64, exp_pos2: i64, slop: i64) -> bool {
    if slop < 0 {
        eprintln!("[WARN] positions_match: negative slop ({slop}), clamping to 0");
    }
    let slop = slop.max(0);
    if slop == 0 {
        (rec_pos == exp_pos1 && mate_pos == exp_pos2)
            || (rec_pos == exp_pos2 && mate_pos == exp_pos1)
    } else {
        let pos_diff1 = (rec_pos - exp_pos1).abs();
        let mate_diff1 = (mate_pos - exp_pos2).abs();
        let pos_diff2 = (rec_pos - exp_pos2).abs();
        let mate_diff2 = (mate_pos - exp_pos1).abs();

        (pos_diff1 <= slop && mate_diff1 <= slop) || (pos_diff2 <= slop && mate_diff2 <= slop)
    }
}

/// WASP-aware remap filter:
/// - Reads the remapped BAM with `_WASP_`-encoded names
/// - Buffers records until both mates of a pair arrive (like Python's paired_read_gen)
/// - Keeps pairs that returned to their original positions and saw all expected copies
/// - Writes a filtered BAM from the original `to_remap_bam` containing only kept read names
/// Returns (kept_reads, removed_moved, removed_missing)
#[pyfunction]
#[pyo3(signature = (to_remap_bam, remapped_bam, remap_keep_bam, keep_read_file=None, threads=1, same_locus_slop=0, expected_sidecar=None, is_paired=None))]
pub fn filter_bam_wasp(
    to_remap_bam: String,
    remapped_bam: String,
    remap_keep_bam: String,
    keep_read_file: Option<String>,
    threads: usize,
    same_locus_slop: i64,
    expected_sidecar: Option<String>,
    is_paired: Option<bool>,
) -> PyResult<(u64, u64, u64)> {
    // Allow env override when Python binding lacks expected_sidecar kwarg
    let expected_sidecar = expected_sidecar.or_else(|| {
        std::env::var("WASP2_EXPECTED_SIDECAR")
            .ok()
            .filter(|s| !s.is_empty())
    });

    // Optional sidecar of expected positions keyed by full qname.
    // Stored as bytes to avoid per-read UTF-8/String allocations in the hot loop.
    let expected_map: Option<FxHashMap<Vec<u8>, (i64, i64)>> =
        if let Some(sidecar_path) = expected_sidecar.as_ref() {
            let file = std::fs::File::open(sidecar_path).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to open sidecar {sidecar_path}: {e}"
                ))
            })?;
            let mut reader = BufReader::new(file);
            let mut buf: Vec<u8> = Vec::new();
            let mut map: FxHashMap<Vec<u8>, (i64, i64)> = FxHashMap::default();

            loop {
                buf.clear();
                let n = reader.read_until(b'\n', &mut buf).map_err(|e| {
                    PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                        "Failed to read sidecar {sidecar_path}: {e}"
                    ))
                })?;
                if n == 0 {
                    break;
                }
                if buf.ends_with(b"\n") {
                    buf.pop();
                    if buf.ends_with(b"\r") {
                        buf.pop();
                    }
                }

                let mut parts = buf.split(|&b| b == b'\t');
                let q = match parts.next() {
                    Some(v) if !v.is_empty() => v,
                    _ => continue,
                };
                let p1 = match parts.next().and_then(parse_i64_ascii) {
                    Some(v) => v,
                    None => continue,
                };
                let p2 = match parts.next().and_then(parse_i64_ascii) {
                    Some(v) => v,
                    None => continue,
                };
                // Keep compatibility with older sidecars: require at least 5 columns (q, p1, p2, ...)
                if parts.next().is_none() || parts.next().is_none() {
                    continue;
                }
                map.insert(q.to_vec(), (p1, p2));
            }
            Some(map)
        } else {
            None
        };

    let effective_paired = match is_paired {
        Some(flag) => flag,
        None => detect_bam_is_paired(&to_remap_bam)?,
    };
    if !effective_paired {
        return filter_bam_wasp_single(
            to_remap_bam,
            remapped_bam,
            remap_keep_bam,
            keep_read_file,
            threads,
            same_locus_slop,
            expected_map,
        );
    }

    let (original_pairs, original_refs) = original_identities(&to_remap_bam, threads)?;

    // Track expected positions and remaining remapped copies
    let mut keep_set: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut pos_map: FxHashMap<Vec<u8>, ExpectedPos> = FxHashMap::default();
    let mut remaining: FxHashMap<Vec<u8>, i64> = FxHashMap::default();
    let mut removed_moved: u64 = 0;

    // Buffer for incomplete pairs: keyed by full qname (with WASP suffix)
    // This mimics Python's paired_read_gen which buffers until both mates arrive
    let mut read_buffer: FxHashMap<Vec<u8>, BufferedRead> = FxHashMap::default();
    let mut completed_copies: FxHashSet<Vec<u8>> = FxHashSet::default();

    let mut remapped_reader = bam::Reader::from_path(&remapped_bam).map_err(|e| {
        PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to open remapped BAM: {e}"))
    })?;
    if threads > 1 {
        let _ = remapped_reader.set_threads(threads);
    }

    let remapped_refs = reference_dictionary(remapped_reader.header())?;
    let mut canonical_tids = vec![None; remapped_reader.header().target_count() as usize];
    for (name, (tid, length)) in remapped_refs {
        if let Some(&(original_tid, original_length)) = original_refs.get(&name) {
            if length == original_length {
                canonical_tids[tid as usize] = Some(original_tid);
            }
        }
    }
    let canonical_tid = |tid: i32| -> Option<i32> {
        usize::try_from(tid)
            .ok()
            .and_then(|idx| canonical_tids.get(idx))
            .copied()
            .flatten()
    };

    for rec_res in remapped_reader.records() {
        let rec = match rec_res {
            Ok(r) => r,
            Err(_) => continue,
        };
        if !eligible_remapped_read(&rec) {
            continue;
        }

        let qname = rec.qname();
        if completed_copies.contains(qname) {
            continue;
        }

        // Parse WASP name using the new function (handles both old and extended formats)
        let wasp_info = match parse_wasp_name(qname) {
            Some(info) => info,
            None => continue,
        };

        let name = wasp_info.orig_name;
        let pos1 = wasp_info.pos1;
        let pos2 = wasp_info.pos2;
        let total = wasp_info.total_seqs;
        if total <= 0 {
            continue;
        }
        let dyn_slop = if same_locus_slop > 0 {
            same_locus_slop
        } else {
            wasp_info.delta1.max(wasp_info.delta2)
        };

        // Buffer records until both mates arrive (like Python's paired_read_gen)
        let rec_pos = rec.pos();

        if let Some(first) = read_buffer.get(qname) {
            if first.first_in_template == rec.is_first_in_template() {
                continue;
            }
        } else {
            read_buffer.insert(
                qname.to_vec(),
                BufferedRead {
                    first_in_template: rec.is_first_in_template(),
                    tid: rec.tid(),
                    pos: rec.pos(),
                    mtid: rec.mtid(),
                    mpos: rec.mpos(),
                },
            );
            continue;
        }

        // Second mate arrived - now we have a complete pair, process it
        let first_read = read_buffer.remove(qname).unwrap();
        completed_copies.insert(qname.to_vec());

        // Initialize tracking for this original read name if not seen
        if !pos_map.contains_key(name) {
            let owned_name = name.to_vec();
            pos_map.insert(
                owned_name.clone(),
                ExpectedPos {
                    pos1,
                    pos2,
                    slop: dyn_slop,
                },
            );
            remaining.insert(owned_name.clone(), total);
            keep_set.insert(owned_name);
        } else if !keep_set.contains(name) {
            // Already marked as failed
            continue;
        }

        // Count down expected copies - once per PAIR (not per record)
        if let Some(rem) = remaining.get_mut(name) {
            *rem -= 1;
        }

        // Compare each actual alignment against its original mate's reference.
        // Never trust RNEXT/PNEXT as a substitute for the buffered alignment.
        let contigs_match = original_pairs.get(name).is_some_and(|original| {
            !original.ambiguous
                && original.tids.iter().all(Option::is_some)
                && canonical_tid(first_read.tid)
                    == original.tids[usize::from(!first_read.first_in_template)]
                && canonical_tid(rec.tid())
                    == original.tids[usize::from(!rec.is_first_in_template())]
        });
        let reciprocal = first_read.mtid == rec.tid()
            && rec.mtid() == first_read.tid
            && first_read.mpos == rec.pos()
            && rec.mpos() == first_read.pos;
        if !contigs_match || !reciprocal {
            keep_set.remove(name);
            removed_moved += 1;
            continue;
        }
        let mate_pos = first_read.pos;

        // Check if the remapped position matches original coordinates (mate order agnostic)
        // For indels, allow slop tolerance to handle micro-homology shifts
        if let Some(expect) = pos_map.get(name) {
            // Prefer expected positions from sidecar (variant-aware), else use slop
            let matches = expected_map
                .as_ref()
                .and_then(|m| m.get(qname))
                .map(|(e1, e2)| positions_match(rec_pos, mate_pos, *e1, *e2, 0))
                .unwrap_or_else(|| {
                    positions_match(rec_pos, mate_pos, expect.pos1, expect.pos2, expect.slop)
                });

            if !matches {
                keep_set.remove(name);
                removed_moved += 1;
                continue;
            }
        }

        // Retain position and failure state until EOF. A later copy must not
        // reinitialize a completed or rejected original read.
    }

    // Remove reads with missing counts (tracked separately from moved reads)
    let missing_count = remaining.values().filter(|&&count| count > 0).count() as u64;
    if missing_count > 0 {
        for (name, &count) in &remaining {
            if count > 0 {
                keep_set.remove(name);
            }
        }
    }

    // Persist keep list if requested
    if let Some(path) = keep_read_file.as_ref() {
        let mut file = std::fs::File::create(path).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Failed to create keep_read_file: {e}"
            ))
        })?;
        for name in keep_set.iter() {
            use std::io::Write;
            file.write_all(name)
                .and_then(|_| file.write_all(b"\n"))
                .map_err(|e| {
                    PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                        "Failed to write keep_read_file: {e}"
                    ))
                })?;
        }
    }

    // Write filtered BAM from original to_remap input
    let mut to_reader = bam::Reader::from_path(&to_remap_bam).map_err(|e| {
        PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to open to_remap BAM: {e}"))
    })?;
    if threads > 1 {
        let _ = to_reader.set_threads(threads);
    }
    let header = bam::Header::from_template(to_reader.header());
    let mut writer =
        Writer::from_path(&remap_keep_bam, &header, bam::Format::Bam).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Failed to create remap_keep_bam: {e}"
            ))
        })?;
    if threads > 1 {
        let _ = writer.set_threads(threads);
    }

    let mut kept_written: u64 = 0;
    for rec_res in to_reader.records() {
        let rec = match rec_res {
            Ok(r) => r,
            Err(_) => continue,
        };
        if keep_set.contains(rec.qname()) {
            writer.write(&rec).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Write failed: {e}"))
            })?;
            kept_written += 1;
        }
    }

    Ok((kept_written, removed_moved, missing_count))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_filter_requires_primary_proper_complementary_mates_and_unique_copies() {
        use bam::record::{Cigar, CigarString};
        let dir = tempfile::tempdir().unwrap();
        let mut header = bam::Header::new();
        header.push_record(
            bam::header::HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 1000),
        );
        let make = |name: &[u8], flag: u16| {
            let mut read = bam::Record::new();
            read.set(
                name,
                Some(&CigarString(vec![Cigar::Match(20)])),
                &[b'A'; 20],
                &[30; 20],
            );
            read.set_flags(flag);
            read.set_tid(0);
            read.set_mtid(0);
            let first = flag & 64 != 0;
            read.set_pos(if first { 100 } else { 200 });
            read.set_mpos(if first { 200 } else { 100 });
            read
        };
        let original = dir.path().join("original.bam");
        {
            let mut out = Writer::from_path(&original, &header, bam::Format::Bam).unwrap();
            for flag in [99, 147] {
                out.write(&make(b"read", flag)).unwrap();
            }
        }
        for (label, copies, expected) in [
            ("proper", vec![("1_1", 99), ("1_1", 147)], 2),
            ("improper", vec![("1_1", 97), ("1_1", 145)], 0),
            ("secondary", vec![("1_1", 99), ("1_1", 99 | 256)], 0),
            ("supplementary", vec![("1_1", 99), ("1_1", 99 | 2048)], 0),
            ("duplicate_mate", vec![("1_1", 99), ("1_1", 99)], 0),
            (
                "duplicate_copy",
                vec![("1_2", 99), ("1_2", 147), ("1_2", 99), ("1_2", 147)],
                0,
            ),
            (
                "all_copies",
                vec![("1_2", 99), ("1_2", 147), ("2_2", 99), ("2_2", 147)],
                2,
            ),
        ] {
            let remapped = dir.path().join(format!("{label}.bam"));
            {
                let mut out = Writer::from_path(&remapped, &header, bam::Format::Bam).unwrap();
                for (suffix, flag) in copies {
                    out.write(&make(
                        format!("read_WASP_100_200_{suffix}").as_bytes(),
                        flag,
                    ))
                    .unwrap();
                }
            }
            let output = dir.path().join(format!("{label}.kept.bam"));
            let result = filter_bam_wasp(
                original.to_str().unwrap().into(),
                remapped.to_str().unwrap().into(),
                output.to_str().unwrap().into(),
                None,
                1,
                0,
                None,
                None,
            )
            .unwrap();
            assert_eq!(result.0, expected, "{label}");
        }
    }

    #[test]
    fn test_parse_i64_ascii() {
        assert_eq!(parse_i64_ascii(b"123"), Some(123));
        assert_eq!(parse_i64_ascii(b"-123"), Some(-123));
        assert_eq!(parse_i64_ascii(b"+123"), Some(123));
        assert_eq!(parse_i64_ascii(b"123/1"), Some(123));
        assert_eq!(parse_i64_ascii(b"/1"), None);
        assert_eq!(parse_i64_ascii(b""), None);
        assert_eq!(parse_i64_ascii(b"abc"), None);
    }

    #[test]
    fn test_parse_wasp_name_old_format_with_mate_suffix() {
        let qname = b"readX_WASP_100_200_1_10/1";
        let info = parse_wasp_name(qname).unwrap();
        assert_eq!(info.orig_name, b"readX");
        assert_eq!(info.pos1, 100);
        assert_eq!(info.pos2, 200);
        assert_eq!(info.total_seqs, 10);
        assert_eq!(info.delta1, 0);
        assert_eq!(info.delta2, 0);
    }

    #[test]
    fn test_parse_wasp_name_extended_without_delta() {
        let qname = b"readX_WASP_100_200_1_10_5_6/1";
        let info = parse_wasp_name(qname).unwrap();
        assert_eq!(info.orig_name, b"readX");
        assert_eq!(info.pos1, 100);
        assert_eq!(info.pos2, 200);
        assert_eq!(info.total_seqs, 10);
        assert_eq!(info.delta1, 0);
        assert_eq!(info.delta2, 0);
    }

    #[test]
    fn test_positions_match_exact_forward() {
        assert!(positions_match(100, 200, 100, 200, 0));
    }

    #[test]
    fn test_positions_match_exact_swapped() {
        assert!(positions_match(200, 100, 100, 200, 0));
    }

    #[test]
    fn test_positions_match_exact_mismatch() {
        assert!(!positions_match(100, 201, 100, 200, 0));
    }

    #[test]
    fn test_positions_match_slop_within() {
        assert!(positions_match(101, 199, 100, 200, 2));
    }

    #[test]
    fn test_positions_match_slop_swapped_within() {
        assert!(positions_match(199, 101, 100, 200, 2));
    }

    #[test]
    fn test_positions_match_slop_at_boundary() {
        assert!(positions_match(102, 198, 100, 200, 2));
    }

    #[test]
    fn test_positions_match_slop_past_boundary() {
        assert!(!positions_match(103, 200, 100, 200, 2));
    }

    #[test]
    fn test_positions_match_slop_mixed_fail() {
        // One within slop, the other outside
        assert!(!positions_match(101, 210, 100, 200, 2));
    }

    #[test]
    fn test_positions_match_negative_positions() {
        assert!(positions_match(-5, 10, -5, 10, 0));
        assert!(positions_match(10, -5, -5, 10, 0));
    }

    #[test]
    fn test_positions_match_negative_slop_clamped() {
        // Negative slop is clamped to 0, so exact match is required
        assert!(positions_match(100, 200, 100, 200, -5));
        assert!(!positions_match(101, 200, 100, 200, -5));
    }

    #[test]
    fn test_parse_wasp_name_extended_with_delta() {
        let qname = b"readX_WASP_100_200_1_10_5_6_2_3/1";
        let info = parse_wasp_name(qname).unwrap();
        assert_eq!(info.orig_name, b"readX");
        assert_eq!(info.pos1, 100);
        assert_eq!(info.pos2, 200);
        assert_eq!(info.total_seqs, 10);
        assert_eq!(info.delta1, 2);
        assert_eq!(info.delta2, 3);
    }
}
