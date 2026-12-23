//! Direct fragment evidence. Coordinates nominate reads, sequence
//! distinguishes alleles. Evaluate homologous alternatives on equal backgrounds.
use pyo3::{
    exceptions::{PyIOError, PyValueError},
    PyResult,
};
use rust_htslib::{bam, bam::record::Aux, bam::Read};
use rustc_hash::FxHashMap;

const DECODE_BASE: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
const BAM_CMATCH: u32 = 0;
const BAM_CDEL: u32 = 2;
const BAM_CREF_SKIP: u32 = 3;
const BAM_CSOFT_CLIP: u32 = 4;
const BAM_CHARD_CLIP: u32 = 5;
const BAM_CEQUAL: u32 = 7;
const BAM_CDIFF: u32 = 8;

pub(super) type Site = (String, u32, String, String, Vec<(String, String)>);
pub(super) type Vote = (usize, String, String, String, String);
pub(super) type ResultRows = (Vec<[u64; 5]>, Vec<Vote>);
const SLOP: i64 = 64;
const MIN_ANCHOR: usize = 12;
const BAD: usize = 999;

struct Template {
    seq: Vec<u8>,
    left: i64,
    right: i64,
}
#[derive(Clone, Copy, PartialEq, Debug)]
enum Evidence {
    Ref,
    Alt,
    Partial,
    Both,
    Other,
    Weak,
    Conflict,
    Malformed,
}
use super::Allele;
use Evidence::*;

impl From<Allele> for Evidence {
    fn from(call: Allele) -> Self {
        match call {
            Allele::Ref => Ref,
            Allele::Alt => Alt,
            Allele::Other => Other,
        }
    }
}

/// Use the joint counter's order-independent reduction for standalone SNVs.
/// A binary call takes precedence over OTHER. REF plus ALT stays unresolved
/// even if another record for the same end subsequently repeats either call.
pub(crate) struct FragmentVote(Evidence);

impl FragmentVote {
    pub(crate) fn new(call: Allele) -> Self {
        Self(call.into())
    }

    pub(crate) fn invalid_mate() -> Self {
        Self(Malformed)
    }

    pub(crate) fn has_invalid_mate(&self) -> bool {
        self.0 == Malformed
    }

    pub(crate) fn observe(&mut self, call: Allele) {
        self.0 = merge(self.0, call.into());
    }

    pub(crate) fn resolve(self) -> Option<Allele> {
        match self.0 {
            Ref => Some(Allele::Ref),
            Alt => Some(Allele::Alt),
            Other => Some(Allele::Other),
            _ => None,
        }
    }
}

impl Evidence {
    fn label(self) -> (&'static str, &'static str) {
        match self {
            Ref => ("REF", "direct_context"),
            Alt => ("ALT", "direct_context"),
            Both => ("AMBIGUOUS", "compatible_with_both"),
            Partial => ("INSUFFICIENT", "no_usable_focal_coverage"),
            Other => ("OTHER", "neither_template"),
            Weak => ("AMBIGUOUS", "weak_separation"),
            Malformed => ("INSUFFICIENT", "invalid_mate_identity"),
            Conflict => ("AMBIGUOUS", "conflicting_mates"),
        }
    }
}
fn merge(a: Evidence, b: Evidence) -> Evidence {
    match (a, b) {
        (Malformed, _) | (_, Malformed) => Malformed,
        (Conflict, _) | (_, Conflict) | (Alt, Ref) | (Ref, Alt) => Conflict,
        (Ref, _) | (_, Ref) => Ref,
        (Alt, _) | (_, Alt) => Alt,
        (Other, _) | (_, Other) => Other,
        (Weak, _) | (_, Weak) => Weak,
        (Both, _) | (_, Both) => Both,
        _ => Partial,
    }
}
fn templates(r: &str, a: &str, flanks: &[(String, String)]) -> PyResult<[Vec<Template>; 2]> {
    let valid = |s: &str| s.bytes().all(|x| b"ACGT".contains(&x));
    if flanks.is_empty()
        || flanks.len() > 64
        || r.is_empty()
        || a.is_empty()
        || !valid(r)
        || !valid(a)
        || r.len() == a.len()
        || r.as_bytes()[0] != a.as_bytes()[0]
        || flanks
            .iter()
            .any(|(l, h)| l.len() < MIN_ANCHOR || h.len() < MIN_ANCHOR || !valid(l) || !valid(h))
    {
        return Err(PyValueError::new_err("expected anchored biallelic indel and 1..64 ACGT background pairs with flanking context"));
    }
    Ok([r, a].map(|allele| {
        flanks
            .iter()
            .map(|(l, h)| Template {
                seq: format!("{l}{allele}{h}").into_bytes(),
                left: l.len() as i64,
                right: (l.len() + allele.len()) as i64,
            })
            .collect()
    }))
}
// An ungapped window on the edited haplotype can span multiple genomic
// gaps. Search all offsets equally for either allele, including shifted repeats.
// A match elsewhere in the window can block evidence, but cannot cast a vote.
struct TemplateMatch {
    distance: usize,
    covers: bool,
    left: i64,
    right: i64,
}

fn score(
    t: &[Template],
    q: &[u8],
    prefix_valid: &[u16; 513],
    total_valid: u16,
    relative: i64,
) -> TemplateMatch {
    let mut best = BAD;
    let mut covers = false;
    let (mut left, mut right) = (0, 0);
    let q_len = q.len();
    let q_len_i64 = q_len as i64;
    for h in t {
        let center = h.left + relative;
        let lo = (center - SLOP).max(0);
        let hi = (center + SLOP).min(h.seq.len() as i64 - q_len_i64);
        let mut limit = best.min(3);
        for i in lo..=hi {
            let s = &h.seq[i as usize..i as usize + q_len];
            let mut d = 0;
            for (&x, &y) in q.iter().zip(s) {
                if x != 0 && x != y {
                    d += 1;
                    if d > limit {
                        break;
                    }
                }
            }
            if d > best {
                continue;
            }
            let left_k = (h.left - i).clamp(0, q_len_i64) as usize;
            let right_k = (h.right - i).clamp(0, q_len_i64) as usize;
            let outside = (prefix_valid[left_k] + (total_valid - prefix_valid[right_k])) as usize;
            let inside = i < h.right && i + q_len_i64 > h.left && outside >= MIN_ANCHOR;
            if d < best {
                best = d;
                limit = best.min(3);
                covers = inside;
                left = h.left - i;
                right = i + q_len_i64 - h.right;
            } else if d == best {
                covers &= inside;
                left = left.max(h.left - i);
                right = right.max(i + q_len_i64 - h.right);
            }
        }
    }
    TemplateMatch {
        distance: best,
        covers,
        left,
        right,
    }
}
fn observe(z: &bam::Record, pos: i64, t: &[Vec<Template>; 2], minq: u8) -> Evidence {
    let raw_cigar = z.raw_cigar();
    let mut aligned: u32 = 0;
    let mut end_pos: i64 = z.pos();
    for &raw in raw_cigar {
        let len = raw >> 4;
        match raw & 0b1111 {
            BAM_CREF_SKIP => return Partial,
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                aligned += len;
                end_pos += len as i64;
            }
            BAM_CDEL => {
                end_pos += len as i64;
            }
            _ => {}
        }
    }
    let seq_len = z.seq_len();
    let qual = z.qual();
    if aligned < MIN_ANCHOR as u32 || seq_len > 512 || qual.len() != seq_len {
        return Partial;
    }
    let leading_soft = match (raw_cigar.first().copied(), raw_cigar.get(1).copied()) {
        (Some(a), Some(b)) if (a & 0b1111) == BAM_CHARD_CLIP && (b & 0b1111) == BAM_CSOFT_CLIP => {
            (b >> 4) as i64
        }
        (Some(a), _) if (a & 0b1111) == BAM_CSOFT_CLIP => (a >> 4) as i64,
        _ => 0,
    };
    let delta = z.pos() - leading_soft - pos;

    // Decode 4-bit BAM sequence into stack buffer while masking low-qual/non-ACGT
    // bases and building prefix_valid counts in a single pass.
    let mut q_arr = [0u8; 512];
    let mut prefix_valid = [0u16; 513];
    let encoded = z.seq().encoded;
    let mut valid_count: u16 = 0;
    for (idx, &v) in qual.iter().enumerate() {
        let packed = encoded[idx >> 1];
        let nibble = if (idx & 1) == 0 {
            packed >> 4
        } else {
            packed & 0x0F
        };
        let b = DECODE_BASE[nibble as usize];
        let keep = matches!(b, b'A' | b'C' | b'G' | b'T') && v >= minq && (minq == 0 || v != 255);
        if keep {
            q_arr[idx] = b;
            valid_count += 1;
        }
        prefix_valid[idx + 1] = valid_count;
    }
    if (valid_count as usize) < MIN_ANCHOR {
        return Partial;
    }
    let q = &q_arr[..seq_len];
    let [reference, alternate] = t
        .each_ref()
        .map(|h| score(h, q, &prefix_valid, valid_count, delta));
    let (r, a) = (reference.distance, alternate.distance);
    if r == BAD || a == BAD {
        return Partial;
    }
    let (best, worst, matched, call) = if r < a {
        (r, a, &reference, Ref)
    } else {
        (a, r, &alternate, Alt)
    };
    if best > 2 {
        return if z.pos() <= pos && end_pos > pos {
            Other
        } else {
            Partial
        };
    }
    if a == r {
        return if alternate.covers || reference.covers {
            Both
        } else {
            Partial
        };
    }
    if !matched.covers {
        return Partial;
    }
    // A clipped base may be part of the insertion. Use the flanks actually
    // matched on the haplotype, independent of how the CIGAR placed the gap.
    // Require enough context to compare the longer query on the shorter
    // template from either end, on every background and tied placement.
    let [ref_len, alt_len] = t.each_ref().map(|h| h[0].right - h[0].left);
    let gap = (ref_len - alt_len).abs();
    let matched_len = if r < a { ref_len } else { alt_len };
    if seq_len as i64 - matched_len + ref_len.max(alt_len) > 512
        || t.iter().flatten().any(|h| {
            h.left < matched.left + gap || h.seq.len() as i64 - h.right < matched.right + gap
        })
    {
        return Partial;
    }
    if best > 0 && worst - best < 2 {
        return Weak;
    }
    call
}
fn io(e: impl ToString) -> pyo3::PyErr {
    PyIOError::new_err(e.to_string())
}
pub(super) fn count(path: &str, sites: Vec<Site>, minq: u8, trace: bool) -> PyResult<ResultRows> {
    let mut out = Vec::new();
    let counts = visit(
        path,
        sites,
        minq,
        None,
        false,
        trace,
        |idx, _, rg, name, state| {
            let (label, reason) = state.label();
            out.push((idx, rg, name, label.to_owned(), reason.to_owned()));
        },
    )?;
    Ok((counts, out))
}

pub(super) type CellVote = (usize, usize, String, String, String, String);

pub(super) fn fragments(
    path: &str,
    sites: Vec<Site>,
    minq: u8,
    cells: Option<&std::collections::HashMap<String, usize>>,
) -> PyResult<Vec<CellVote>> {
    let mut out = Vec::new();
    visit(
        path,
        sites,
        minq,
        cells,
        true,
        true,
        |idx, cell, rg, name, state| {
            let (label, reason) = state.label();
            out.push((idx, cell, rg, name, label.to_owned(), reason.to_owned()));
        },
    )?;
    Ok(out)
}

fn record_eligible(record: &bam::Record, indel: bool, single_cell: bool) -> bool {
    if indel {
        return !record.is_unmapped()
            && !record.is_secondary()
            && !record.is_supplementary()
            && !record.is_duplicate()
            && !record.is_quality_check_failed();
    }
    super::snv_eligible(record, single_cell)
}

fn visit(
    path: &str,
    sites: Vec<Site>,
    minq: u8,
    cells: Option<&std::collections::HashMap<String, usize>>,
    direct_bam: bool,
    need_emit: bool,
    mut emit: impl FnMut(usize, usize, String, String, Evidence),
) -> PyResult<Vec<[u64; 5]>> {
    let mut reader = bam::IndexedReader::from_path(path).map_err(io)?;
    let mut counts = vec![[0_u64; 5]; sites.len()];
    let mut z = bam::Record::new();
    let mut key_buf: Vec<u8> = Vec::with_capacity(104);
    let mut by_fragment: FxHashMap<Box<[u8]>, Evidence> = FxHashMap::default();
    let mut sorted_fragments: Vec<(Box<[u8]>, Evidence)> = Vec::new();

    for (idx, (chrom, p, r, a, flanks)) in sites.into_iter().enumerate() {
        // Joint SNVs use the CIGAR projection, never the indel window scorer.
        let t = if direct_bam && r.len() == 1 && a.len() == 1 {
            if r == a
                || !flanks.is_empty()
                || ![&r, &a].iter().all(|b| b"ACGT".contains(&b.as_bytes()[0]))
            {
                return Err(PyValueError::new_err("invalid direct SNV"));
            }
            None
        } else {
            Some(templates(&r, &a, &flanks)?)
        };
        let pad = if t.is_some() { SLOP } else { 0 };
        let tid = reader
            .header()
            .tid(chrom.as_bytes())
            .ok_or_else(|| PyValueError::new_err(format!("missing BAM reference {chrom}")))?;
        let len = reader.header().target_len(tid).unwrap_or(0) as i64;
        let pos = i64::from(p) - 1;
        if pos < 0 || pos + r.len() as i64 > len {
            return Err(PyValueError::new_err("invalid focal coordinates"));
        }
        reader
            .fetch((
                tid,
                (pos - pad).max(0),
                (pos + r.len() as i64 + pad).min(len),
            ))
            .map_err(io)?;
        by_fragment.clear();
        let ref_byte = r.as_bytes()[0];
        let alt_byte = a.as_bytes()[0];
        while let Some(rec) = reader.read(&mut z) {
            rec.map_err(io)?;
            if !record_eligible(&z, t.is_some(), cells.is_some()) {
                continue;
            }
            if direct_bam
                && (z.aux(b"WI").is_ok() || z.aux(b"WA").is_ok() || super::record_ws_is_zero(&z))
            {
                return Err(PyValueError::new_err(
                    "WASP2-tagged alignment lacks valid BAM provenance",
                ));
            }
            let cell = if let Some(map) = cells {
                match z.aux(b"CB") {
                    Ok(Aux::String(cb)) => match map.get(cb) {
                        Some(&c) => c,
                        None => continue,
                    },
                    _ => continue,
                }
            } else {
                0
            };
            let (rg, name) = super::fragment_key_parts(&z)?;
            let v = if super::invalid_mate_identity(&z) {
                Malformed
            } else if let Some(templates) = &t {
                observe(&z, pos, templates, minq)
            } else {
                let Some(i) = crate::cigar_utils::find_query_position(&z, pos) else {
                    continue;
                };
                if i >= z.seq_len() || z.qual()[i] < minq || (minq > 0 && z.qual()[i] == 255) {
                    Partial
                } else {
                    match z.seq()[i] {
                        b if b == ref_byte => Ref,
                        b if b == alt_byte => Alt,
                        _ => Other,
                    }
                }
            };
            // Pack big-endian cell index + RG + NUL + QNAME:
            // - Big-endian u64 preserves integer sort order for `cell`
            // - NUL terminates `rg` (which never contains NUL), preserving `(rg, name)` sort order
            // - Enables zero-allocation `&[u8]` lookups in `FxHashMap<Box<[u8]>, Evidence>`
            key_buf.clear();
            key_buf.extend_from_slice(&(cell as u64).to_be_bytes());
            key_buf.extend_from_slice(rg.as_bytes());
            key_buf.push(0);
            key_buf.extend_from_slice(name.as_bytes());
            if let Some(state) = by_fragment.get_mut(key_buf.as_slice()) {
                *state = merge(*state, v);
            } else {
                by_fragment.insert(Box::from(key_buf.as_slice()), merge(Partial, v));
            }
        }
        if need_emit {
            sorted_fragments.clear();
            sorted_fragments.extend(by_fragment.drain());
            sorted_fragments.sort_unstable_by(|a, b| a.0.cmp(&b.0));
            for (packed, state) in sorted_fragments.drain(..) {
                counts[idx][match state {
                    Ref => 0,
                    Alt => 1,
                    Both | Weak | Conflict => 2,
                    Other => 3,
                    Partial | Malformed => 4,
                }] += 1;
                let cell = u64::from_be_bytes(packed[..8].try_into().unwrap_or([0; 8])) as usize;
                let rest = &packed[8..];
                let sep = rest.iter().position(|&b| b == 0).unwrap_or(0);
                let rg = String::from_utf8_lossy(&rest[..sep]).into_owned();
                let name = String::from_utf8_lossy(&rest[sep + 1..]).into_owned();
                emit(idx, cell, rg, name, state);
            }
        } else {
            for (_, state) in by_fragment.drain() {
                counts[idx][match state {
                    Ref => 0,
                    Alt => 1,
                    Both | Weak | Conflict => 2,
                    Other => 3,
                    Partial | Malformed => 4,
                }] += 1;
            }
        }
    }
    Ok(counts)
}
