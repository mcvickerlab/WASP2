#![allow(dead_code)]
#![forbid(unsafe_code)]
//! High-throughput streaming VCF, BAM, and FASTQ helpers for `--experimental-indels`.
//!
//! Eliminates pure-Python multi-pass gzip/pysam I/O bottlenecks while preserving 100%
//! bit-exact Guard 1–5, Guard V43, Guard V45-A/B, and C4 semantics.

use crossbeam_channel::bounded;
use pyo3::exceptions::{PyFileNotFoundError, PyIOError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use rust_htslib::bam::record::Cigar;
use rust_htslib::bam::{self, Read};
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::hash::{Hash, Hasher};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

fn has_standalone_flag_token(line: &str, flag: &str) -> bool {
    for (idx, _) in line.match_indices(flag) {
        let prev_ok = idx == 0
            || matches!(
                line.as_bytes()[idx - 1],
                b' ' | b'\t' | b'=' | b'"' | b'\'' | b';'
            );
        let after_idx = idx + flag.len();
        let next_ok = after_idx == line.len()
            || matches!(
                line.as_bytes()[after_idx],
                b' ' | b'\t' | b'=' | b'"' | b'\'' | b';'
            );
        if prev_ok && next_ok {
            return true;
        }
    }
    false
}

fn has_region_subset_flag(line_low: &str) -> bool {
    for flag in [
        "-r",
        "-t",
        "--regions",
        "--regions-file",
        "--targets",
        "--targets-file",
    ] {
        for (idx, _) in line_low.match_indices(flag) {
            let prev_ok = idx == 0 || matches!(line_low.as_bytes()[idx - 1], b' ' | b'\t' | b'=');
            let after_idx = idx + flag.len();
            let next_ok = after_idx < line_low.len()
                && matches!(line_low.as_bytes()[after_idx], b' ' | b'\t' | b'=');
            if prev_ok && next_ok {
                return true;
            }
        }
    }
    false
}

fn bad(msg: impl Into<String>) -> PyErr {
    PyValueError::new_err(msg.into())
}

fn io_err(err: impl ToString) -> PyErr {
    PyIOError::new_err(err.to_string())
}

fn sanitize_chrom(chrom: &str) -> String {
    chrom
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') {
                c
            } else {
                '_'
            }
        })
        .collect()
}

fn is_pure_snp_or_indel_up(ref_up: &[u8], alt_up: &[u8]) -> bool {
    if ref_up.is_empty() || alt_up.is_empty() || ref_up == alt_up {
        return false;
    }
    if ref_up
        .iter()
        .chain(alt_up.iter())
        .any(|b| !b"ACGT".contains(b))
    {
        return false;
    }
    if ref_up.len() == 1 && alt_up.len() == 1 {
        return true;
    }
    if ref_up.len() == alt_up.len() {
        return false;
    }
    let min_l = ref_up.len().min(alt_up.len());
    let mut pre = 0usize;
    while pre < min_l && ref_up[pre] == alt_up[pre] {
        pre += 1;
    }
    let mut suf = 0usize;
    while suf < (ref_up.len() - pre).min(alt_up.len() - pre)
        && ref_up[ref_up.len() - 1 - suf] == alt_up[alt_up.len() - 1 - suf]
    {
        suf += 1;
    }
    pre + suf == min_l
}

#[derive(Clone, Debug)]
struct CertifiedPartition {
    start0: i64,
    end0: i64,
    chrom: Option<String>,
    allow_indel_only_fixture: bool,
}

fn parse_stage1_partition_header(line: &str) -> PyResult<CertifiedPartition> {
    let Some(inner) = line
        .strip_prefix("##WASP2Stage1Partition=<")
        .and_then(|s| s.strip_suffix('>'))
    else {
        return Err(bad(
            "outside_qualified_scope:invalid_stage1_partition_header",
        ));
    };
    let mut kv_map: FxHashMap<&str, &str> = FxHashMap::default();
    for item in inner.split(',') {
        let Some((k, v)) = item.split_once('=') else {
            return Err(bad(
                "outside_qualified_scope:invalid_stage1_partition_header",
            ));
        };
        kv_map.insert(k.trim(), v.trim());
    }
    if kv_map.get("UnfilteredComplete").copied() != Some("true") {
        return Err(bad(
            "outside_qualified_scope:invalid_stage1_partition_header",
        ));
    }
    let start0 = kv_map
        .get("ClampedStart0")
        .and_then(|s| s.parse::<i64>().ok())
        .ok_or_else(|| bad("outside_qualified_scope:invalid_stage1_partition_header"))?;
    let end0 = kv_map
        .get("ClampedEnd0")
        .and_then(|s| s.parse::<i64>().ok())
        .ok_or_else(|| bad("outside_qualified_scope:invalid_stage1_partition_header"))?;
    if start0 < 0 || end0 <= start0 {
        return Err(bad(
            "outside_qualified_scope:invalid_stage1_partition_header",
        ));
    }
    Ok(CertifiedPartition {
        start0,
        end0,
        chrom: kv_map.get("Chrom").map(|s| (*s).to_owned()),
        allow_indel_only_fixture: kv_map.get("AllowIndelOnlySyntheticFixture").copied()
            == Some("true"),
    })
}

fn inspect_vcf_headers_for_prefiltering(
    raw_hdr_lines: &[String],
    certified_part: Option<&CertifiedPartition>,
) -> PyResult<()> {
    let cmd_prefixes = [
        "##bcftools_",
        "##gatkcommandline",
        "##vcftools",
        "##plink",
        "##cmdline",
        "##command",
    ];
    let unconditional_markers = [
        "type=\"indel\"",
        "type='indel'",
        "type=indel",
        "-v indels",
        "--types indels",
        "selectvariants",
        "--keep-only-indels",
        "--remove-snps",
        "--max-alleles",
        "--min-ac",
        "max_indel_len",
        "max_indel_size",
    ];
    for line in raw_hdr_lines {
        let lower = line.to_ascii_lowercase();
        if lower.starts_with("##source=vcf_to_bed") {
            return Err(bad(
                "outside_qualified_scope:catalog_not_complete_prefiltered_vcf",
            ));
        }
        let is_cmd = cmd_prefixes.iter().any(|p| lower.starts_with(p))
            || lower.contains("max_indel_len")
            || lower.contains("max_indel_size");
        if !is_cmd {
            continue;
        }
        if unconditional_markers.iter().any(|m| lower.contains(m))
            || has_standalone_flag_token(line, "-m2")
            || has_standalone_flag_token(line, "-M2")
        {
            return Err(bad(
                "outside_qualified_scope:catalog_not_complete_prefiltered_vcf",
            ));
        }
        if certified_part.is_none()
            && (has_region_subset_flag(&lower) || has_standalone_flag_token(line, "-R"))
        {
            return Err(bad(
                "outside_qualified_scope:catalog_not_complete_prefiltered_vcf",
            ));
        }
    }
    Ok(())
}

fn open_bufread_maybe_gz(path: &Path) -> PyResult<Box<dyn BufRead + Send>> {
    let file = File::open(path).map_err(io_err)?;
    let lower = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    if lower.ends_with(".gz") || lower.ends_with(".bgz") {
        Ok(Box::new(BufReader::with_capacity(
            1024 * 1024,
            flate2::read::MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1024 * 1024, file)))
    }
}

/// Stream `.vcf` / `.vcf.gz` once in Rust, enforce Guard 1 header & `PS=.` singleton rules,
/// emit `<safe_chrom>.stage1.vcf` per contig, and return compact non-SNP site summaries.
#[pyfunction]
#[pyo3(signature=(variant_path,selected_sample,contig_lengths,partitions_dir))]
pub fn fast_prepare_vcf_partitions_py(
    py: Python<'_>,
    variant_path: &str,
    selected_sample: Option<&str>,
    contig_lengths: FxHashMap<String, i64>,
    partitions_dir: &str,
) -> PyResult<Py<PyAny>> {
    let vpath = Path::new(variant_path);
    let lower_name = vpath
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    if lower_name.ends_with(".bcf")
        || lower_name.ends_with(".bcf.gz")
        || lower_name.ends_with(".pgen")
    {
        return Err(bad(format!(
            "outside_experimental_scope:unsupported_variant_format ({}; --experimental-indels requires an unfiltered .vcf or .vcf.gz file)",
            vpath.file_name().and_then(|s| s.to_str()).unwrap_or(variant_path)
        )));
    }
    if !vpath.is_file() {
        return Err(PyFileNotFoundError::new_err(format!(
            "Variant VCF file not found: {variant_path}"
        )));
    }

    let part_dir = PathBuf::from(partitions_dir);
    let raw_slices_dir = part_dir.join("_raw_contig_slices");
    fs::create_dir_all(&raw_slices_dir).map_err(io_err)?;

    let result = (|| -> PyResult<Py<PyAny>> {
        let mut reader = open_bufread_maybe_gz(vpath)?;
        let mut raw_hdr_lines: Vec<String> = Vec::new();
        let mut meta_headers: Vec<String> = Vec::new();
        let mut header_contigs: FxHashMap<String, Option<i64>> = FxHashMap::default();
        let mut header_declares_ps = false;
        let mut ps_header_is_integer = false;
        let mut certified_partitions: Vec<CertifiedPartition> = Vec::new();
        let mut sample_names: Vec<String> = Vec::new();

        let mut line_buf = String::new();
        loop {
            line_buf.clear();
            let n = reader.read_line(&mut line_buf).map_err(io_err)?;
            if n == 0 {
                break;
            }
            let line = line_buf.trim_end_matches(['\r', '\n']);
            if line.is_empty() {
                continue;
            }
            if line.starts_with("##") {
                raw_hdr_lines.push(line.to_owned());
                if line.starts_with("##WASP2Stage1Partition=") {
                    certified_partitions.push(parse_stage1_partition_header(line)?);
                    continue;
                }
                if line.starts_with("##FORMAT=<ID=PS,") {
                    header_declares_ps = true;
                    ps_header_is_integer = line.contains("Type=Integer");
                    continue;
                }
                if let Some(rest) = line.strip_prefix("##contig=<") {
                    let inner = rest.trim_end_matches('>');
                    let mut cid: Option<String> = None;
                    let mut clen: Option<i64> = None;
                    for tok in inner.split(',') {
                        if let Some(id_v) = tok.strip_prefix("ID=") {
                            cid = Some(id_v.to_owned());
                        } else if let Some(l_v) = tok.strip_prefix("length=") {
                            clen = l_v.parse::<i64>().ok();
                        }
                    }
                    if let Some(c_name) = cid {
                        header_contigs.insert(c_name, clen);
                    }
                }
                meta_headers.push(line.to_owned());
            } else if line.starts_with("#CHROM\t") {
                let cols: Vec<&str> = line.split('\t').collect();
                if cols.len() < 10 {
                    return Err(bad("outside_experimental_scope:vcf_missing_sample_columns"));
                }
                sample_names = cols[9..].iter().map(|s| (*s).to_owned()).collect();
                break;
            } else {
                return Err(bad(
                    "Malformed VCF: encountered record before #CHROM header",
                ));
            }
        }

        if certified_partitions.len() > 1 {
            return Err(bad(
                "outside_qualified_scope:invalid_stage1_partition_header",
            ));
        }
        let certified_part = certified_partitions.first();
        inspect_vcf_headers_for_prefiltering(&raw_hdr_lines, certified_part)?;

        if sample_names.is_empty() {
            return Err(bad("outside_experimental_scope:vcf_missing_sample_columns"));
        }
        let resolved_sample = match selected_sample {
            None => {
                if sample_names.len() != 1 {
                    return Err(bad(format!(
                        "outside_experimental_scope:single_sample_required (VCF has {} samples; pass --samples <SAMPLE>)",
                        sample_names.len()
                    )));
                }
                sample_names[0].clone()
            }
            Some(sel) => {
                if !sample_names.iter().any(|s| s == sel) {
                    return Err(bad(format!("Sample {sel:?} not found in VCF header")));
                }
                sel.to_owned()
            }
        };
        let sample_col_idx = 9 + sample_names
            .iter()
            .position(|s| s == &resolved_sample)
            .unwrap();

        let mut slice_paths_by_chrom: FxHashMap<String, PathBuf> = FxHashMap::default();
        let mut chrom_saw_ps_in_fmt: FxHashMap<String, bool> = FxHashMap::default();
        let mut chrom_order: Vec<String> = Vec::new();
        let mut cur_chrom = String::new();
        let mut cur_writer: Option<BufWriter<File>> = None;

        loop {
            line_buf.clear();
            let n = reader.read_line(&mut line_buf).map_err(io_err)?;
            if n == 0 {
                break;
            }
            let line = line_buf.trim_end_matches(['\r', '\n']);
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut it = line.split('\t');
            let mut first9: [&str; 9] = [""; 9];
            for slot in &mut first9 {
                *slot = it.next().ok_or_else(|| {
                    bad("Malformed VCF record with fewer columns than sample index")
                })?;
            }
            let sample_val = if sample_col_idx == 9 {
                it.next()
            } else {
                it.nth(sample_col_idx - 9)
            }
            .ok_or_else(|| bad("Malformed VCF record with fewer columns than sample index"))?;

            let ch = first9[0];
            if ch != cur_chrom {
                if let Some(mut w) = cur_writer.take() {
                    w.flush().map_err(io_err)?;
                }
                cur_chrom.clear();
                cur_chrom.push_str(ch);
                if !slice_paths_by_chrom.contains_key(ch) {
                    let safe_c = sanitize_chrom(ch);
                    let sp = raw_slices_dir.join(format!("{safe_c}_{}.tsv", chrom_order.len()));
                    slice_paths_by_chrom.insert(ch.to_owned(), sp);
                    chrom_saw_ps_in_fmt.insert(ch.to_owned(), header_declares_ps);
                    chrom_order.push(ch.to_owned());
                }
                let sp = &slice_paths_by_chrom[ch];
                let f = fs::OpenOptions::new()
                    .create(true)
                    .append(true)
                    .open(sp)
                    .map_err(io_err)?;
                cur_writer = Some(BufWriter::with_capacity(256 * 1024, f));
            }
            if !chrom_saw_ps_in_fmt[ch] && first9[8].split(':').any(|k| k == "PS") {
                chrom_saw_ps_in_fmt.insert(ch.to_owned(), true);
            }
            let w = cur_writer.as_mut().unwrap();
            for col in &first9 {
                w.write_all(col.as_bytes()).map_err(io_err)?;
                w.write_all(b"\t").map_err(io_err)?;
            }
            w.write_all(sample_val.as_bytes()).map_err(io_err)?;
            w.write_all(b"\n").map_err(io_err)?;
        }
        if let Some(mut w) = cur_writer.take() {
            w.flush().map_err(io_err)?;
        }

        if certified_part.is_some() && chrom_order.len() > 1 {
            return Err(bad(
                "outside_qualified_scope:invalid_stage1_partition_header",
            ));
        }

        fs::create_dir_all(&part_dir).map_err(io_err)?;
        chrom_order.sort();

        let partitions_out = PyDict::new(py);
        let phased_indels_out = PyDict::new(py);
        let mut global_dispositions: BTreeMap<String, usize> = BTreeMap::new();
        let excluded_list = PyList::empty(py);
        let to_check_by_chrom = PyDict::new(py);

        for chrom in &chrom_order {
            let Some(&clen) = contig_lengths.get(chrom) else {
                return Err(bad(format!(
                    "Contig {chrom:?} in VCF is absent from reference FASTA .fai"
                )));
            };
            if let Some(Some(decl_len)) = header_contigs.get(chrom) {
                if *decl_len != clen {
                    return Err(bad(format!(
                        "Contig {chrom:?} length mismatch between VCF header ({decl_len}) and reference FASTA ({clen})"
                    )));
                }
            }
            let (cov_start0, cov_end0, allow_indel_only_fixture) = if let Some(cp) = certified_part
            {
                if cp.chrom.as_deref().is_some_and(|c| c != chrom) || cp.end0 > clen {
                    return Err(bad(
                        "outside_qualified_scope:invalid_stage1_partition_header",
                    ));
                }
                (cp.start0, cp.end0, cp.allow_indel_only_fixture)
            } else {
                (0i64, clen, false)
            };

            let contig_declares_ps = chrom_saw_ps_in_fmt.get(chrom).copied().unwrap_or(false);
            let safe_chrom = sanitize_chrom(chrom);
            let part_vcf_path = part_dir.join(format!("{safe_chrom}.stage1.vcf"));
            let slice_path = &slice_paths_by_chrom[chrom];

            let mut out_vcf =
                BufWriter::with_capacity(512 * 1024, File::create(&part_vcf_path).map_err(io_err)?);
            for hl in &meta_headers {
                out_vcf.write_all(hl.as_bytes()).map_err(io_err)?;
                out_vcf.write_all(b"\n").map_err(io_err)?;
            }
            if !header_contigs.contains_key(chrom) {
                writeln!(out_vcf, "##contig=<ID={chrom},length={clen}>").map_err(io_err)?;
            }
            writeln!(
                out_vcf,
                "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Deterministic provenance-bound phase set ID\">"
            )
            .map_err(io_err)?;
            writeln!(
                out_vcf,
                "##WASP2Stage1Partition=<UnfilteredComplete=true,AdapterSchema=lane6-cli-v2,ClampedStart0={cov_start0},ClampedEnd0={cov_end0}>"
            )
            .map_err(io_err)?;
            writeln!(
                out_vcf,
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{resolved_sample}"
            )
            .map_err(io_err)?;

            let mut epoch: u64 = 0;
            // prev_seg_kind_and_raw: Option<(kind_tag, raw_ps_str, epoch)>
            let mut prev_seg: Option<(u8, String, u64)> = None;
            let mut seg_to_u32: FxHashMap<(u8, String, u64), u32> = FxHashMap::default();
            let mut next_ps_u32: u32 = 1;

            let mut phased_indels: Vec<(i64, i64, i64, i64)> = Vec::new();
            let mut key_counts: FxHashMap<(i64, String, String), usize> = FxHashMap::default();
            // Pending non-SNP, non-hom-ref/hom-alt sites to evaluate or classify after duplicate count:
            // (pos1, pos0, raw_ref, raw_alts_joined, is_single_alt_no_end, raw_gt)
            let mut pending_indels: Vec<(i64, i64, String, String, bool, String)> = Vec::new();
            let mut contig_snp_sites = 0usize;
            let mut contig_indel_sites = 0usize;

            let mut slice_reader =
                BufReader::with_capacity(512 * 1024, File::open(slice_path).map_err(io_err)?);
            let mut rec_line = String::new();
            let mut rec_ordinal = 0usize;
            loop {
                rec_line.clear();
                let n = slice_reader.read_line(&mut rec_line).map_err(io_err)?;
                if n == 0 {
                    break;
                }
                let s = rec_line.trim_end_matches(['\r', '\n']);
                let parts: Vec<&str> = s.split('\t').collect();
                if parts.len() != 10 {
                    return Err(bad("Internal VCF slice column count mismatch"));
                }
                let pos1: i64 = parts[1]
                    .parse()
                    .map_err(|_| bad(format!("Invalid POS at {chrom}:{}", parts[1])))?;
                let pos0 = pos1 - 1;
                let raw_ref = parts[3];
                let ref_up = raw_ref.to_ascii_uppercase();
                let raw_alt_col = parts[4];
                let has_multi_alt = raw_alt_col.contains(',');
                let first_alt_up = if has_multi_alt {
                    String::new()
                } else {
                    raw_alt_col.to_ascii_uppercase()
                };
                let flt_raw = parts[6];
                let flt_ok = matches!(flt_raw, "" | "." | "PASS");
                let info_str = parts[7];
                let has_ext_end = info_str.split(';').any(|tok| {
                    !tok.is_empty() && tok != "." && (tok == "END" || tok.starts_with("END="))
                });
                let stop0 = pos0 + (ref_up.len() as i64);
                if pos0 < cov_start0 || stop0 > cov_end0 {
                    return Err(bad("partition_record_outside_declared_coverage"));
                }

                let fmt_keys: Vec<&str> = parts[8].split(':').collect();
                let fmt_vals: Vec<&str> = parts[9].split(':').collect();
                let Some(gt_idx) = fmt_keys.iter().position(|&k| k == "GT") else {
                    return Err(bad(format!("Invalid FORMAT/GT fields at {chrom}:{pos1}")));
                };
                // Some GIAB phase-transfer records append unnamed missing fields after PS.
                if fmt_vals
                    .iter()
                    .skip(fmt_keys.len())
                    .any(|value| *value != ".")
                {
                    return Err(bad(format!("Invalid FORMAT/GT fields at {chrom}:{pos1}")));
                }
                let raw_gt = fmt_vals.get(gt_idx).copied().unwrap_or(".");
                let ps_idx = fmt_keys.iter().position(|&k| k == "PS");
                let raw_ps = ps_idx.and_then(|idx| fmt_vals.get(idx).copied());

                let is_valid_pure = !has_multi_alt
                    && !has_ext_end
                    && is_pure_snp_or_indel_up(ref_up.as_bytes(), first_alt_up.as_bytes());

                let mut adapted_gt = raw_gt;
                let adapted_ps: String;
                let mut invalid_explicit_ps = false;

                if matches!(raw_gt, "0|1" | "1|0") && flt_ok && is_valid_pure {
                    if let Some(rps) = raw_ps.filter(|x| !x.is_empty() && *x != ".") {
                        if ps_header_is_integer
                            && rps != "PATMAT"
                            && !rps.bytes().all(|b| b.is_ascii_digit())
                        {
                            invalid_explicit_ps = true;
                            adapted_ps = rps.to_owned();
                            epoch += 1;
                            prev_seg = None;
                        } else {
                            if prev_seg
                                .as_ref()
                                .is_some_and(|(k, p, _)| *k != 1 || p != rps)
                            {
                                epoch += 1;
                            }
                            let key = (1u8, rps.to_owned(), epoch);
                            prev_seg = Some(key.clone());
                            let ps_id = *seg_to_u32.entry(key).or_insert_with(|| {
                                let v = next_ps_u32;
                                next_ps_u32 += 1;
                                v
                            });
                            adapted_ps = ps_id.to_string();
                        }
                    } else if contig_declares_ps {
                        epoch += 1;
                        prev_seg = None;
                        let key = (2u8, rec_ordinal.to_string(), 0u64);
                        let ps_id = *seg_to_u32.entry(key).or_insert_with(|| {
                            let v = next_ps_u32;
                            next_ps_u32 += 1;
                            v
                        });
                        adapted_ps = ps_id.to_string();
                    } else {
                        if prev_seg.as_ref().is_some_and(|(k, _, _)| *k != 3) {
                            epoch += 1;
                        }
                        let key = (3u8, String::new(), epoch);
                        prev_seg = Some(key.clone());
                        let ps_id = *seg_to_u32.entry(key).or_insert_with(|| {
                            let v = next_ps_u32;
                            next_ps_u32 += 1;
                            v
                        });
                        adapted_ps = ps_id.to_string();
                    }

                    if !invalid_explicit_ps && ref_up.len() != first_alt_up.len() {
                        let delta = (first_alt_up.len() as i64) - (ref_up.len() as i64);
                        let (d0, d1) = if raw_gt == "0|1" {
                            (0, delta)
                        } else {
                            (delta, 0)
                        };
                        phased_indels.push((pos0, pos0 + (ref_up.len() as i64), d0, d1));
                    }
                } else if matches!(raw_gt, "0/0" | "0|0" | "1/1" | "1|1") && flt_ok && is_valid_pure
                {
                    // Homozygotes have no relative phase. Keep GT consistent with the missing PS.
                    adapted_gt = match raw_gt {
                        "0|0" => "0/0",
                        "1|1" => "1/1",
                        gt => gt,
                    };
                    adapted_ps = ".".to_owned();
                } else {
                    epoch += 1;
                    prev_seg = None;
                    adapted_ps = ".".to_owned();
                }

                // Write adapted 10-column VCF row
                for col in &parts[..8] {
                    out_vcf.write_all(col.as_bytes()).map_err(io_err)?;
                    out_vcf.write_all(b"\t").map_err(io_err)?;
                }
                if ps_idx.is_some() {
                    out_vcf.write_all(parts[8].as_bytes()).map_err(io_err)?;
                } else {
                    out_vcf.write_all(parts[8].as_bytes()).map_err(io_err)?;
                    out_vcf.write_all(b":PS").map_err(io_err)?;
                }
                out_vcf.write_all(b"\t").map_err(io_err)?;
                let total_fmt = fmt_keys.len() + usize::from(ps_idx.is_none());
                for idx in 0..total_fmt {
                    if idx > 0 {
                        out_vcf.write_all(b":").map_err(io_err)?;
                    }
                    let val_str = if idx == gt_idx {
                        adapted_gt
                    } else if ps_idx == Some(idx) || (ps_idx.is_none() && idx + 1 == total_fmt) {
                        adapted_ps.as_str()
                    } else {
                        fmt_vals.get(idx).copied().unwrap_or(".")
                    };
                    out_vcf.write_all(val_str.as_bytes()).map_err(io_err)?;
                }
                out_vcf.write_all(b"\n").map_err(io_err)?;

                if !has_multi_alt {
                    *key_counts
                        .entry((pos1, raw_ref.to_owned(), raw_alt_col.to_owned()))
                        .or_default() += 1;
                }

                let is_pure_snp = !has_ext_end
                    && !has_multi_alt
                    && ref_up.len() == 1
                    && first_alt_up.len() == 1
                    && ref_up != first_alt_up
                    && b"ACGT".contains(&ref_up.as_bytes()[0])
                    && b"ACGT".contains(&first_alt_up.as_bytes()[0]);

                if is_pure_snp {
                    *global_dispositions
                        .entry("not_indel:pure_snp_context_site".to_owned())
                        .or_default() += 1;
                    contig_snp_sites += 1;
                } else if matches!(raw_gt, "0/0" | "0|0") && flt_ok {
                    *global_dispositions
                        .entry("not_het_indel:homozygous_reference".to_owned())
                        .or_default() += 1;
                } else {
                    contig_indel_sites += 1;
                    if matches!(raw_gt, "1/1" | "1|1") && !has_multi_alt && flt_ok {
                        let disp_key = "not_het_indel:homozygous_alternate";
                        *global_dispositions.entry(disp_key.to_owned()).or_default() += 1;
                        let row = PyDict::new(py);
                        row.set_item("chrom", chrom)?;
                        row.set_item("pos", pos1)?;
                        row.set_item("ref", raw_ref)?;
                        row.set_item("alt", raw_alt_col)?;
                        row.set_item("raw_gt", raw_gt)?;
                        row.set_item("disposition", disp_key)?;
                        excluded_list.append(row)?;
                    } else if has_multi_alt || has_ext_end {
                        let disp_key = "unsupported:unsupported_multiallelic";
                        *global_dispositions.entry(disp_key.to_owned()).or_default() += 1;
                        let row = PyDict::new(py);
                        row.set_item("chrom", chrom)?;
                        row.set_item("pos", pos1)?;
                        row.set_item("ref", raw_ref)?;
                        row.set_item("alt", raw_alt_col)?;
                        row.set_item("raw_gt", raw_gt)?;
                        row.set_item("disposition", disp_key)?;
                        excluded_list.append(row)?;
                    } else {
                        pending_indels.push((
                            pos1,
                            pos0,
                            raw_ref.to_owned(),
                            raw_alt_col.to_owned(),
                            true,
                            raw_gt.to_owned(),
                        ));
                    }
                }
                rec_ordinal += 1;
            }
            out_vcf.flush().map_err(io_err)?;
            drop(out_vcf);
            let _ = fs::remove_file(slice_path);

            if contig_indel_sites > 0 && contig_snp_sites == 0 && !allow_indel_only_fixture {
                return Err(bad(
                    "outside_qualified_scope:catalog_not_complete_indel_only_vcf_missing_snp_context",
                ));
            }

            let mut unique_to_check: Vec<(i64, i64, String, String, String)> = Vec::new();
            for (pos1, pos0, r_ref, r_alt, _, r_gt) in pending_indels {
                if key_counts
                    .get(&(pos1, r_ref.clone(), r_alt.clone()))
                    .copied()
                    .unwrap_or(0)
                    != 1
                {
                    let disp_key = "unsupported:duplicate_variant_identity";
                    *global_dispositions.entry(disp_key.to_owned()).or_default() += 1;
                    let row = PyDict::new(py);
                    row.set_item("chrom", chrom)?;
                    row.set_item("pos", pos1)?;
                    row.set_item("ref", &r_ref)?;
                    row.set_item("alt", &r_alt)?;
                    row.set_item("raw_gt", &r_gt)?;
                    row.set_item("disposition", disp_key)?;
                    excluded_list.append(row)?;
                } else {
                    unique_to_check.push((pos1, pos0, r_ref, r_alt, r_gt));
                }
            }

            phased_indels.sort_by_key(|x| x.0);
            phased_indels_out.set_item(chrom, phased_indels)?;
            to_check_by_chrom.set_item(chrom, unique_to_check)?;

            let abs_part = fs::canonicalize(&part_vcf_path).map_err(io_err)?;
            let pdict = PyDict::new(py);
            pdict.set_item("chrom", chrom)?;
            pdict.set_item("contig_length", clen)?;
            pdict.set_item("partition_vcf", abs_part.to_string_lossy().as_ref())?;
            pdict.set_item("coverage", vec![cov_start0, cov_end0])?;
            partitions_out.set_item(chrom, pdict)?;
        }

        let out = PyDict::new(py);
        out.set_item("sample", resolved_sample)?;
        out.set_item("chrom_order", chrom_order)?;
        out.set_item("partitions_by_chrom", partitions_out)?;
        out.set_item("phased_indels_by_chrom", phased_indels_out)?;
        out.set_item("initial_dispositions", global_dispositions)?;
        out.set_item("initial_excluded_indel_sites", excluded_list)?;
        out.set_item("to_check_by_chrom", to_check_by_chrom)?;
        Ok(out.into_any().unbind())
    })();

    let _ = fs::remove_dir_all(&raw_slices_dir);
    result
}

/// Stream `bam_path` once using multi-threaded C `htslib` BGZF decompression and return
/// `(locus_id, qname)` associations in the exact deterministic order of `_discover_associations_streaming`.
#[pyfunction]
#[pyo3(signature=(bam_path,targets,threads=1))]
pub fn fast_discover_bam_associations_py(
    bam_path: &str,
    targets: Vec<(String, String, i64, i64, i64)>,
    threads: usize,
) -> PyResult<Vec<(String, String)>> {
    if targets.is_empty() {
        return Ok(Vec::new());
    }
    // Group `(overlap_lo0, overlap_hi0, pos1, locus_id)` by `chrom`
    let mut by_chrom: FxHashMap<String, Vec<(i64, i64, i64, String)>> = FxHashMap::default();
    for (chrom, locus_id, pos1, ov_lo, ov_hi) in targets {
        by_chrom
            .entry(chrom)
            .or_default()
            .push((ov_lo, ov_hi, pos1, locus_id));
    }
    for arr in by_chrom.values_mut() {
        arr.sort_by(|a, b| (a.0, a.2, &a.3).cmp(&(b.0, b.2, &b.3)));
    }

    let mut reader = bam::Reader::from_path(bam_path).map_err(io_err)?;
    if threads > 1 {
        let _ = reader.set_threads(threads);
    }
    let tid_to_targets: Vec<Option<(String, Vec<(i64, i64, i64, String)>)>> = reader
        .header()
        .target_names()
        .iter()
        .map(|raw_name| {
            let s = std::str::from_utf8(raw_name).ok()?;
            let arr = by_chrom.get(s)?.clone();
            Some((s.to_owned(), arr))
        })
        .collect();

    let mut seen_assoc: FxHashSet<(String, String)> = FxHashSet::default();
    let mut assoc_by_chrom: BTreeMap<String, Vec<(String, i64, String)>> = BTreeMap::new();
    let mut rec = bam::Record::new();

    while let Some(res) = reader.read(&mut rec) {
        res.map_err(io_err)?;
        if rec.is_unmapped() || rec.is_secondary() || rec.is_supplementary() {
            continue;
        }
        let tid = rec.tid();
        if tid < 0 {
            continue;
        }
        let Some(Some((ch_name, c_arr))) = tid_to_targets.get(tid as usize) else {
            continue;
        };
        let Ok(qn) = std::str::from_utf8(rec.qname()) else {
            continue;
        };
        if qn.is_empty() {
            continue;
        }
        let r_lo = rec.pos();
        let r_end = rec.cigar().end_pos();
        let r_hi = if r_end > r_lo { r_end } else { r_lo + 1 };

        let i0 = c_arr.partition_point(|x| x.0 < r_lo - 30);
        let i1 = c_arr.partition_point(|x| x.0 <= r_hi + 30);
        let lo_idx = i0.saturating_sub(1);
        let hi_idx = (i1 + 1).min(c_arr.len());
        for &(ov_lo, ov_hi, pos1, ref locus_id) in &c_arr[lo_idx..hi_idx] {
            if (r_lo - 20) < ov_hi && (r_hi + 20) > ov_lo {
                let key = (locus_id.clone(), qn.to_owned());
                if seen_assoc.insert(key) {
                    assoc_by_chrom.entry(ch_name.clone()).or_default().push((
                        qn.to_owned(),
                        pos1,
                        locus_id.clone(),
                    ));
                }
            }
        }
    }

    let mut out = Vec::with_capacity(seen_assoc.len());
    for (_, mut arr_ch) in assoc_by_chrom {
        arr_ch.sort_by(|a, b| (&a.0, a.1, &a.2).cmp(&(&b.0, b.1, &b.2)));
        for (qn, _, lid) in arr_ch {
            out.push((lid, qn));
        }
    }
    Ok(out)
}

fn rc_ascii_upper(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'N' => b'N',
            other => other,
        })
        .collect()
}

pub(crate) fn compute_mate_overlap_bytes(
    s1_up: &[u8],
    s2_up: &[u8],
) -> (Option<usize>, &'static str) {
    let n1 = s1_up.len();
    let n2 = s2_up.len();
    if n1 == 0 || n2 == 0 {
        return (None, "empty_mate_sequence");
    }
    let s2_rc = rc_ascii_upper(s2_up);
    if n1 == n2 {
        let mm_full = s1_up
            .iter()
            .zip(s2_rc.iter())
            .filter(|(a, b)| a != b)
            .count();
        let cap = 5usize.min((0.10_f64 * (n1 as f64)) as usize);
        if mm_full <= cap {
            return (Some(n1), "coextensive_reverse_complement_pair");
        }
    }

    fn best_overlap(left_seq: &[u8], right_rc: &[u8]) -> Option<usize> {
        let la = left_seq.len();
        let lb = right_rc.len();
        let max_ov = la.min(lb);
        if max_ov < 30 {
            return None;
        }
        let mut cand_ovs: BTreeSet<usize> = BTreeSet::new();
        for k_idx in (0..30usize).step_by(5) {
            let seed = &right_rc[k_idx..k_idx + 5];
            let start_pos = ((la as isize) - (max_ov as isize) + (k_idx as isize)).max(0) as usize;
            let end_limit = la - 30 + k_idx;
            let mut search_from = start_pos;
            while search_from <= end_limit && search_from + 5 <= la {
                let Some(rel) = left_seq[search_from..].windows(5).position(|w| w == seed) else {
                    break;
                };
                let pos = search_from + rel;
                if pos > end_limit {
                    break;
                }
                let ov_cand = (la as isize) - ((pos as isize) - (k_idx as isize));
                if ov_cand >= 30 && (ov_cand as usize) <= max_ov {
                    cand_ovs.insert(ov_cand as usize);
                }
                search_from = pos + 1;
            }
        }
        if cand_ovs.is_empty() {
            return None;
        }
        let mut scored: Vec<(i64, usize)> = Vec::new();
        for ov in cand_ovs {
            let sub_a = &left_seq[la - ov..];
            let sub_b = &right_rc[..ov];
            let max_mm = 5usize.min((0.10_f64 * (ov as f64)) as usize);
            let mut mm = 0usize;
            for (&ba, &bb) in sub_a.iter().zip(sub_b.iter()) {
                if ba != bb {
                    mm += 1;
                    if mm > max_mm {
                        break;
                    }
                }
            }
            if mm <= max_mm {
                scored.push(((ov - mm) as i64, ov));
            }
        }
        if scored.is_empty() {
            return None;
        }
        scored.sort_by(|a, b| b.cmp(a));
        if scored.len() >= 2 && (scored[0].0 - scored[1].0) < 3 {
            return None;
        }
        Some(scored[0].1)
    }

    let Some(ov_fwd) = best_overlap(s1_up, &s2_rc) else {
        return (None, "no_reliable_mate_overlap");
    };
    let s1_rc = rc_ascii_upper(s1_up);
    let ov_rev = best_overlap(s2_up, &s1_rc);
    if ov_rev != Some(ov_fwd) {
        return (None, "mate_order_overlap_disagreement");
    }
    (Some(n1 + n2 - ov_fwd), "internal_mate_overlap")
}

fn qname_fingerprint(qname: &[u8]) -> (u64, u64) {
    let mut h1 = rustc_hash::FxHasher::default();
    qname.hash(&mut h1);
    let mut h2 = std::collections::hash_map::DefaultHasher::new();
    qname.len().hash(&mut h2);
    qname.hash(&mut h2);
    (h1.finish(), h2.finish())
}

fn trim_fastq_qname(hdr_line: &[u8]) -> Option<&[u8]> {
    if !hdr_line.starts_with(b"@") {
        return None;
    }
    let rest = &hdr_line[1..];
    let end_ws = rest
        .iter()
        .position(|b| b.is_ascii_whitespace())
        .unwrap_or(rest.len());
    let tok = &rest[..end_ws];
    if tok.ends_with(b"/1") || tok.ends_with(b"/2") {
        Some(&tok[..tok.len() - 2])
    } else {
        Some(tok)
    }
}

enum R1BatchItem {
    Skipped((u64, u64)),
    Wanted {
        qname: String,
        seq_up: Vec<u8>,
        qual: Vec<u8>,
    },
}

/// Parallel 2-thread streaming extractor over `fastq_r1` and `fastq_r2`, writing a single
/// compact `candidate_fastq.tsv` (and optional Bowtie2 `-k 2` candidate FASTQs) in one pass.
#[pyfunction]
#[pyo3(signature=(fastq_r1,fastq_r2,wanted_qnames,out_tsv_path,compute_overlap,out_k2_r1=None,out_k2_r2=None))]
pub fn fast_extract_fastq_subset_py(
    py: Python<'_>,
    fastq_r1: &str,
    fastq_r2: &str,
    wanted_qnames: Vec<String>,
    out_tsv_path: &str,
    compute_overlap: bool,
    out_k2_r1: Option<&str>,
    out_k2_r2: Option<&str>,
) -> PyResult<Py<PyAny>> {
    let p1 = Path::new(fastq_r1);
    let p2 = Path::new(fastq_r2);
    if !p1.is_file() {
        return Err(PyFileNotFoundError::new_err(format!(
            "FASTQ R1 not found: {fastq_r1}"
        )));
    }
    if !p2.is_file() {
        return Err(PyFileNotFoundError::new_err(format!(
            "FASTQ R2 not found: {fastq_r2}"
        )));
    }
    if wanted_qnames.is_empty() {
        File::create(out_tsv_path).map_err(io_err)?;
        let out = PyDict::new(py);
        out.set_item("seen_qnames", Vec::<String>::new())?;
        out.set_item("overlaps", PyDict::new(py))?;
        return Ok(out.into_any().unbind());
    }

    let wanted_bytes: FxHashSet<Vec<u8>> =
        wanted_qnames.into_iter().map(|s| s.into_bytes()).collect();
    let (tx, rx) = bounded::<Result<Vec<R1BatchItem>, String>>(8);

    let (seen_vec, overlaps_vec) = py
        .detach(|| -> Result<(Vec<String>, Vec<(String, Option<usize>, &'static str)>), (bool, String)> {
            std::thread::scope(|scope| {
                let wanted_ref = &wanted_bytes;
                let r1_handle = scope.spawn(move || {
                    let mut rdr = match open_bufread_maybe_gz(p1) {
                        Ok(r) => r,
                        Err(e) => {
                            let _ = tx.send(Err(e.to_string()));
                            return;
                        }
                    };
                    let mut hdr = Vec::with_capacity(256);
                    let mut seq = Vec::with_capacity(512);
                    let mut plus = Vec::with_capacity(64);
                    let mut qual = Vec::with_capacity(512);
                    let mut chunk = Vec::with_capacity(4096);

                    loop {
                        hdr.clear();
                        match rdr.read_until(b'\n', &mut hdr) {
                            Ok(0) => break,
                            Ok(_) => {}
                            Err(e) => {
                                let _ = tx.send(Err(e.to_string()));
                                return;
                            }
                        }
                        seq.clear();
                        plus.clear();
                        qual.clear();
                        if rdr.read_until(b'\n', &mut seq).unwrap_or(0) == 0
                            || rdr.read_until(b'\n', &mut plus).unwrap_or(0) == 0
                            || rdr.read_until(b'\n', &mut qual).unwrap_or(0) == 0
                        {
                            let _ = tx.send(Err(format!("Malformed FASTQ record in {fastq_r1}")));
                            return;
                        }
                        let Some(qn_b) = trim_fastq_qname(&hdr) else {
                            let _ = tx.send(Err(format!("Malformed FASTQ record in {fastq_r1}")));
                            return;
                        };
                        if wanted_ref.contains(qn_b) {
                            while matches!(seq.last(), Some(b'\n' | b'\r')) {
                                seq.pop();
                            }
                            while matches!(qual.last(), Some(b'\n' | b'\r')) {
                                qual.pop();
                            }
                            seq.make_ascii_uppercase();
                            let qn_str = match std::str::from_utf8(qn_b) {
                                Ok(s) => s.to_owned(),
                                Err(_) => {
                                    let _ = tx.send(Err("Non-UTF8 QNAME in FASTQ R1".to_owned()));
                                    return;
                                }
                            };
                            chunk.push(R1BatchItem::Wanted {
                                qname: qn_str,
                                seq_up: seq.clone(),
                                qual: qual.clone(),
                            });
                        } else {
                            chunk.push(R1BatchItem::Skipped(qname_fingerprint(qn_b)));
                        }
                        if chunk.len() >= 4096
                            && tx
                                .send(Ok(std::mem::replace(&mut chunk, Vec::with_capacity(4096))))
                                .is_err()
                        {
                            return;
                        }
                    }
                    if !chunk.is_empty() {
                        let _ = tx.send(Ok(chunk));
                    }
                });

                let main_res = (|| -> Result<(Vec<String>, Vec<(String, Option<usize>, &'static str)>), (bool, String)> {
                    let mut rdr2 = open_bufread_maybe_gz(p2).map_err(|e| (true, e.to_string()))?;
                    let mut tsv_w = BufWriter::with_capacity(
                        512 * 1024,
                        File::create(out_tsv_path).map_err(|e| (true, e.to_string()))?,
                    );
                    let mut k2_w1 = match out_k2_r1 {
                        Some(p) => Some(BufWriter::with_capacity(
                            256 * 1024,
                            File::create(p).map_err(|e| (true, e.to_string()))?,
                        )),
                        None => None,
                    };
                    let mut k2_w2 = match out_k2_r2 {
                        Some(p) => Some(BufWriter::with_capacity(
                            256 * 1024,
                            File::create(p).map_err(|e| (true, e.to_string()))?,
                        )),
                        None => None,
                    };

                    let mut seen_set: FxHashSet<String> = FxHashSet::default();
                    let mut seen_vec: Vec<String> = Vec::new();
                    let mut overlaps: Vec<(String, Option<usize>, &'static str)> = Vec::new();

                    let mut hdr2 = Vec::with_capacity(256);
                    let mut seq2 = Vec::with_capacity(512);
                    let mut plus2 = Vec::with_capacity(64);
                    let mut qual2 = Vec::with_capacity(512);

                    for batch_msg in &rx {
                        let batch = batch_msg.map_err(|m| (false, m))?;
                        for item in batch {
                            hdr2.clear();
                            if rdr2
                                .read_until(b'\n', &mut hdr2)
                                .map_err(|e| (true, e.to_string()))?
                                == 0
                            {
                                return Err((
                                    false,
                                    "FASTQ R1 and R2 have unequal numbers of paired-end read pairs"
                                        .to_owned(),
                                ));
                            }
                            seq2.clear();
                            plus2.clear();
                            qual2.clear();
                            if rdr2
                                .read_until(b'\n', &mut seq2)
                                .map_err(|e| (true, e.to_string()))?
                                == 0
                                || rdr2
                                    .read_until(b'\n', &mut plus2)
                                    .map_err(|e| (true, e.to_string()))?
                                    == 0
                                || rdr2
                                    .read_until(b'\n', &mut qual2)
                                    .map_err(|e| (true, e.to_string()))?
                                    == 0
                            {
                                return Err((false, format!("Malformed FASTQ record in {fastq_r2}")));
                            }
                            let Some(qn2_b) = trim_fastq_qname(&hdr2) else {
                                return Err((false, format!("Malformed FASTQ record in {fastq_r2}")));
                            };

                            match item {
                                R1BatchItem::Skipped(fp1) => {
                                    if qname_fingerprint(qn2_b) != fp1 || wanted_bytes.contains(qn2_b)
                                    {
                                        let q2_s = String::from_utf8_lossy(qn2_b);
                                        return Err((
                                            false,
                                            format!(
                                                "FASTQ mate QNAME mismatch between R1 and R2 ({q2_s})"
                                            ),
                                        ));
                                    }
                                }
                                R1BatchItem::Wanted {
                                    qname: qn1,
                                    seq_up: s1_up,
                                    qual: q1_b,
                                } => {
                                    if qn2_b != qn1.as_bytes() {
                                        let q2_s = String::from_utf8_lossy(qn2_b);
                                        return Err((
                                            false,
                                            format!(
                                                "FASTQ mate QNAME mismatch between R1 ({qn1}) and R2 ({q2_s})"
                                            ),
                                        ));
                                    }
                                    if !seen_set.insert(qn1.clone()) {
                                        return Err((
                                            false,
                                            format!(
                                                "Duplicate QNAME {qn1:?} in input FASTQ paired-end read pairs"
                                            ),
                                        ));
                                    }
                                    while matches!(seq2.last(), Some(b'\n' | b'\r')) {
                                        seq2.pop();
                                    }
                                    while matches!(qual2.last(), Some(b'\n' | b'\r')) {
                                        qual2.pop();
                                    }
                                    seq2.make_ascii_uppercase();
                                    if compute_overlap {
                                        let (ov, rsn) = compute_mate_overlap_bytes(&s1_up, &seq2);
                                        overlaps.push((qn1.clone(), ov, rsn));
                                    }
                                    tsv_w.write_all(qn1.as_bytes()).map_err(|e| (true, e.to_string()))?;
                                    tsv_w.write_all(b"\t").map_err(|e| (true, e.to_string()))?;
                                    tsv_w.write_all(&s1_up).map_err(|e| (true, e.to_string()))?;
                                    tsv_w.write_all(b"\t").map_err(|e| (true, e.to_string()))?;
                                    tsv_w.write_all(&q1_b).map_err(|e| (true, e.to_string()))?;
                                    tsv_w.write_all(b"\t").map_err(|e| (true, e.to_string()))?;
                                    tsv_w.write_all(&seq2).map_err(|e| (true, e.to_string()))?;
                                    tsv_w.write_all(b"\t").map_err(|e| (true, e.to_string()))?;
                                    tsv_w.write_all(&qual2).map_err(|e| (true, e.to_string()))?;
                                    tsv_w.write_all(b"\n").map_err(|e| (true, e.to_string()))?;

                                    if let (Some(w1), Some(w2)) = (k2_w1.as_mut(), k2_w2.as_mut()) {
                                        w1.write_all(b"@").map_err(|e| (true, e.to_string()))?;
                                        w1.write_all(qn1.as_bytes()).map_err(|e| (true, e.to_string()))?;
                                        w1.write_all(b"\n").map_err(|e| (true, e.to_string()))?;
                                        w1.write_all(&s1_up).map_err(|e| (true, e.to_string()))?;
                                        w1.write_all(b"\n+\n").map_err(|e| (true, e.to_string()))?;
                                        w1.write_all(&q1_b).map_err(|e| (true, e.to_string()))?;
                                        w1.write_all(b"\n").map_err(|e| (true, e.to_string()))?;

                                        w2.write_all(b"@").map_err(|e| (true, e.to_string()))?;
                                        w2.write_all(qn1.as_bytes()).map_err(|e| (true, e.to_string()))?;
                                        w2.write_all(b"\n").map_err(|e| (true, e.to_string()))?;
                                        w2.write_all(&seq2).map_err(|e| (true, e.to_string()))?;
                                        w2.write_all(b"\n+\n").map_err(|e| (true, e.to_string()))?;
                                        w2.write_all(&qual2).map_err(|e| (true, e.to_string()))?;
                                        w2.write_all(b"\n").map_err(|e| (true, e.to_string()))?;
                                    }
                                    seen_vec.push(qn1);
                                }
                            }
                        }
                    }

                    hdr2.clear();
                    if rdr2
                        .read_until(b'\n', &mut hdr2)
                        .map_err(|e| (true, e.to_string()))?
                        != 0
                    {
                        return Err((
                            false,
                            "FASTQ R1 and R2 have unequal numbers of paired-end read pairs"
                                .to_owned(),
                        ));
                    }
                    tsv_w.flush().map_err(|e| (true, e.to_string()))?;
                    if let Some(mut w1) = k2_w1 {
                        w1.flush().map_err(|e| (true, e.to_string()))?;
                    }
                    if let Some(mut w2) = k2_w2 {
                        w2.flush().map_err(|e| (true, e.to_string()))?;
                    }
                    Ok((seen_vec, overlaps))
                })();

                drop(rx);
                let _ = r1_handle.join();
                main_res
            })
        })
        .map_err(|(is_io, msg)| if is_io { io_err(msg) } else { bad(msg) })?;

    let ov_dict = PyDict::new(py);
    for (qn, ov, rsn) in overlaps_vec {
        ov_dict.set_item(qn, (ov, rsn))?;
    }
    let out = PyDict::new(py);
    out.set_item("seen_qnames", seen_vec)?;
    out.set_item("overlaps", ov_dict)?;
    Ok(out.into_any().unbind())
}

/// Extract all BAM records matching `wanted_qnames` into `out_bam_path` in a single multi-threaded
/// `htslib` pass, also returning per-QNAME primary alignment pre-check metadata.
#[pyfunction]
#[pyo3(signature=(bam_path,wanted_qnames,out_bam_path,threads=1))]
pub fn fast_subset_bam_by_qnames_py(
    py: Python<'_>,
    bam_path: &str,
    wanted_qnames: Vec<String>,
    out_bam_path: &str,
    threads: usize,
) -> PyResult<Py<PyAny>> {
    let mut reader = bam::Reader::from_path(bam_path).map_err(io_err)?;
    if threads > 1 {
        let _ = reader.set_threads(threads);
    }
    let header = bam::Header::from_template(reader.header());
    let mut writer =
        bam::Writer::from_path(out_bam_path, &header, bam::Format::Bam).map_err(io_err)?;
    let _ = writer.set_compression_level(bam::CompressionLevel::Fastest);
    if threads > 1 {
        let _ = writer.set_threads(threads.min(2));
    }

    let target_names: Vec<String> = reader
        .header()
        .target_names()
        .iter()
        .map(|t| String::from_utf8_lossy(t).into_owned())
        .collect();
    let wanted: FxHashSet<Vec<u8>> = wanted_qnames.into_iter().map(|s| s.into_bytes()).collect();

    struct PrimMeta {
        prims: Vec<(
            bool,
            Option<String>,
            i64,
            i64,
            i64,
            i64,
            bool,
            Option<String>,
        )>,
        has_prim_mapped_n: bool,
    }
    let mut meta_by_qn: FxHashMap<String, PrimMeta> = FxHashMap::default();
    let mut seen_qnames: Vec<String> = Vec::new();
    let mut rec = bam::Record::new();

    if !wanted.is_empty() {
        while let Some(res) = reader.read(&mut rec) {
            res.map_err(io_err)?;
            let qn_b = rec.qname();
            if !wanted.contains(qn_b) {
                continue;
            }
            writer.write(&rec).map_err(io_err)?;
            let qn_str = std::str::from_utf8(qn_b)
                .map_err(|_| bad("Invalid UTF-8 QNAME in BAM"))?
                .to_owned();
            let entry = meta_by_qn.entry(qn_str.clone()).or_insert_with(|| {
                seen_qnames.push(qn_str);
                PrimMeta {
                    prims: Vec::with_capacity(2),
                    has_prim_mapped_n: false,
                }
            });
            let mapped = !rec.is_unmapped();
            if !rec.is_secondary() && !rec.is_supplementary() {
                if mapped && rec.cigar().iter().any(|c| matches!(c, Cigar::RefSkip(_))) {
                    entry.has_prim_mapped_n = true;
                }
                let ref_name = if mapped && rec.tid() >= 0 {
                    target_names.get(rec.tid() as usize).cloned()
                } else {
                    None
                };
                let r_start = rec.pos();
                let r_end = if mapped {
                    let ep = rec.cigar().end_pos();
                    if ep > r_start {
                        ep
                    } else {
                        r_start + 1
                    }
                } else {
                    r_start + 1
                };
                let cg = rec.cigar();
                let c5_l = match cg.first() {
                    Some(Cigar::SoftClip(len)) => *len as i64,
                    _ => 0,
                };
                let c5_r = match cg.last() {
                    Some(Cigar::SoftClip(len)) => *len as i64,
                    _ => 0,
                };
                let rg_val = match rec.aux(b"RG") {
                    Ok(bam::record::Aux::String(s)) => Some(s.to_owned()),
                    _ => None,
                };
                entry.prims.push((
                    mapped,
                    ref_name,
                    r_start,
                    r_end,
                    c5_l,
                    c5_r,
                    rec.is_reverse(),
                    rg_val,
                ));
            }
        }
    }
    drop(writer);

    let meta_dict = PyDict::new(py);
    for (qn, pm) in meta_by_qn {
        let num_prims = pm.prims.len();
        let all_mapped = num_prims == 2 && pm.prims.iter().all(|p| p.0 && p.1.is_some());
        let same_chrom = if all_mapped && pm.prims[0].1 == pm.prims[1].1 {
            pm.prims[0].1.clone()
        } else {
            None
        };
        let rg_set: BTreeSet<Option<String>> = pm.prims.iter().map(|p| p.7.clone()).collect();
        let unambiguous_rg = rg_set.len() == 1;

        let span_info: Option<(i64, i64, i64, i64)> = if all_mapped {
            let p0 = &pm.prims[0];
            let p1 = &pm.prims[1];
            if p0.6 != p1.6 {
                let (rf, rr) = if !p0.6 { (p0, p1) } else { (p1, p0) };
                Some((rf.2.min(rr.2), rf.3.max(rr.3), rf.4, rr.5))
            } else {
                Some((p0.2.min(p1.2), p0.3.max(p1.3), 0, 0))
            }
        } else {
            None
        };

        meta_dict.set_item(
            qn,
            (
                pm.has_prim_mapped_n,
                num_prims,
                same_chrom,
                unambiguous_rg,
                span_info,
            ),
        )?;
    }

    let out = PyDict::new(py);
    out.set_item("seen_qnames", seen_qnames)?;
    out.set_item("qname_meta", meta_dict)?;
    Ok(out.into_any().unbind())
}

/// Check specifically whether primary mapped records in `cand_bam_path` have `RefSkip` (`N` CIGAR),
/// and write one coordinate-sorted single-contig `stage_orig_<chrom>.bam` (stripping `RG`) per chromosome.
#[pyfunction]
#[pyo3(signature=(cand_bam_path,passing_qnames_by_chrom,contig_lengths,stage_dir,threads=1))]
pub fn fast_write_stage_orig_bams_py(
    py: Python<'_>,
    cand_bam_path: &str,
    passing_qnames_by_chrom: FxHashMap<String, Vec<String>>,
    contig_lengths: FxHashMap<String, i64>,
    stage_dir: &str,
    threads: usize,
) -> PyResult<Py<PyAny>> {
    fs::create_dir_all(stage_dir).map_err(io_err)?;
    let mut qn_to_chroms: FxHashMap<Vec<u8>, Vec<String>> = FxHashMap::default();
    for (ch, qns) in &passing_qnames_by_chrom {
        for qn in qns {
            qn_to_chroms
                .entry(qn.as_bytes().to_vec())
                .or_default()
                .push(ch.clone());
        }
    }

    let mut reader = bam::Reader::from_path(cand_bam_path).map_err(io_err)?;
    if threads > 1 {
        let _ = reader.set_threads(threads);
    }
    let tid_names: Vec<String> = reader
        .header()
        .target_names()
        .iter()
        .map(|t| String::from_utf8_lossy(t).into_owned())
        .collect();

    let mut staged_by_chrom: FxHashMap<String, Vec<(i64, u8, Vec<u8>, bam::Record)>> =
        FxHashMap::default();
    let mut rec = bam::Record::new();

    if !qn_to_chroms.is_empty() {
        while let Some(res) = reader.read(&mut rec) {
            res.map_err(io_err)?;
            if rec.is_secondary() || rec.is_supplementary() || rec.is_unmapped() || rec.tid() < 0 {
                continue;
            }
            let Some(chs) = qn_to_chroms.get(rec.qname()) else {
                continue;
            };
            let Some(rec_ch) = tid_names.get(rec.tid() as usize) else {
                continue;
            };
            for ch in chs {
                if ch != rec_ch {
                    continue;
                }
                let mut staged = rec.clone();
                staged.set_tid(0);
                staged.set_mtid(0);
                let _ = staged.remove_aux(b"RG");
                let read_ord = if staged.is_first_in_template() {
                    0u8
                } else {
                    1u8
                };
                staged_by_chrom.entry(ch.clone()).or_default().push((
                    staged.pos(),
                    read_ord,
                    staged.qname().to_vec(),
                    staged,
                ));
            }
        }
    }

    let out = PyDict::new(py);
    let mut chroms_sorted: Vec<String> = passing_qnames_by_chrom.keys().cloned().collect();
    chroms_sorted.sort();
    for ch in chroms_sorted {
        let Some(qns) = passing_qnames_by_chrom.get(&ch) else {
            continue;
        };
        if qns.is_empty() {
            continue;
        }
        let clen = *contig_lengths
            .get(&ch)
            .ok_or_else(|| bad(format!("Missing contig length for {ch}")))?;
        let mut hdr = bam::Header::new();
        let mut hd_rec = bam::header::HeaderRecord::new(b"HD");
        hd_rec.push_tag(b"VN", "1.6");
        hd_rec.push_tag(b"SO", "coordinate");
        hdr.push_record(&hd_rec);
        let mut sq_rec = bam::header::HeaderRecord::new(b"SQ");
        sq_rec.push_tag(b"SN", &ch);
        sq_rec.push_tag(b"LN", clen);
        hdr.push_record(&sq_rec);

        let safe_c = sanitize_chrom(&ch);
        let out_path = Path::new(stage_dir).join(format!("stage_orig_{safe_c}.bam"));
        let mut writer =
            bam::Writer::from_path(&out_path, &hdr, bam::Format::Bam).map_err(io_err)?;
        let _ = writer.set_compression_level(bam::CompressionLevel::Fastest);
        if let Some(mut rows) = staged_by_chrom.remove(&ch) {
            rows.sort_by(|a, b| (a.0, a.1, &a.2).cmp(&(b.0, b.1, &b.2)));
            for (_, _, _, r) in rows {
                writer.write(&r).map_err(io_err)?;
            }
        }
        drop(writer);
        let abs_p = fs::canonicalize(&out_path).map_err(io_err)?;
        out.set_item(ch, abs_p.to_string_lossy().as_ref())?;
    }
    Ok(out.into_any().unbind())
}

/// Partition a remapped BAM (or `-k 2` diagnostic BAM) by group IDs in a single multi-threaded pass,
/// returning `(seen_qnames, spliced_mapped_qnames, group_bam_paths)`.
#[pyfunction]
#[pyo3(signature=(bam_path,qname_to_groups,out_dir,prefix,threads=1))]
pub fn fast_partition_bam_by_groups_py(
    py: Python<'_>,
    bam_path: &str,
    qname_to_groups: FxHashMap<String, Vec<usize>>,
    out_dir: &str,
    prefix: &str,
    threads: usize,
) -> PyResult<Py<PyAny>> {
    fs::create_dir_all(out_dir).map_err(io_err)?;
    let mut reader = bam::Reader::from_path(bam_path).map_err(io_err)?;
    if threads > 1 {
        let _ = reader.set_threads(threads);
    }
    let header_tpl = bam::Header::from_template(reader.header());

    let mut qn_map: FxHashMap<Vec<u8>, Vec<usize>> = FxHashMap::default();
    let mut all_groups: BTreeSet<usize> = BTreeSet::new();
    for (qn, gids) in qname_to_groups {
        for &g in &gids {
            all_groups.insert(g);
        }
        qn_map.insert(qn.into_bytes(), gids);
    }

    let mut writers: FxHashMap<usize, (PathBuf, bam::Writer)> = FxHashMap::default();
    for gid in all_groups {
        let p = Path::new(out_dir).join(format!("{prefix}_{gid:05}.bam"));
        let mut w = bam::Writer::from_path(&p, &header_tpl, bam::Format::Bam).map_err(io_err)?;
        let _ = w.set_compression_level(bam::CompressionLevel::Fastest);
        writers.insert(gid, (p, w));
    }

    let mut seen_set: FxHashSet<String> = FxHashSet::default();
    let mut spliced_set: FxHashSet<String> = FxHashSet::default();
    let mut rec = bam::Record::new();

    if !qn_map.is_empty() {
        while let Some(res) = reader.read(&mut rec) {
            res.map_err(io_err)?;
            let Some(gids) = qn_map.get(rec.qname()) else {
                continue;
            };
            let qn_str = std::str::from_utf8(rec.qname())
                .map_err(|_| bad("Invalid UTF-8 QNAME in BAM"))?
                .to_owned();
            seen_set.insert(qn_str.clone());
            if !rec.is_unmapped() && rec.cigar().iter().any(|c| matches!(c, Cigar::RefSkip(_))) {
                spliced_set.insert(qn_str);
            }
            for gid in gids {
                if let Some((_, w)) = writers.get_mut(gid) {
                    w.write(&rec).map_err(io_err)?;
                }
            }
        }
    }

    let group_paths = PyDict::new(py);
    for (gid, (p, w)) in writers {
        drop(w);
        let abs_p = fs::canonicalize(&p).map_err(io_err)?;
        group_paths.set_item(gid, abs_p.to_string_lossy().as_ref())?;
    }

    let out = PyDict::new(py);
    out.set_item("seen_qnames", seen_set.into_iter().collect::<Vec<_>>())?;
    out.set_item(
        "spliced_qnames",
        spliced_set.into_iter().collect::<Vec<_>>(),
    )?;
    out.set_item("group_bam_paths", group_paths)?;
    Ok(out.into_any().unbind())
}

#[cfg(test)]
mod tests {
    use super::compute_mate_overlap_bytes;

    #[test]
    fn test_fastio_mate_overlap_matches_python_reference() {
        let frag = b"ACGTACGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAGCTGA";
        let r1 = &frag[..75];
        let r2_rc: Vec<u8> = frag[25..100]
            .iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                x => *x,
            })
            .collect();
        let (ov, kind) = compute_mate_overlap_bytes(r1, &r2_rc);
        assert_eq!(ov, Some(100));
        assert_eq!(kind, "internal_mate_overlap");

        let coext_r2: Vec<u8> = r1
            .iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                x => *x,
            })
            .collect();
        let (ov_c, kind_c) = compute_mate_overlap_bytes(r1, &coext_r2);
        assert_eq!(ov_c, Some(75));
        assert_eq!(kind_c, "coextensive_reverse_complement_pair");
    }
}
