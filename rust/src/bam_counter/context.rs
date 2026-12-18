//! Direct fragment evidence. Coordinates nominate reads, sequence
//! distinguishes alleles. Evaluate homologous alternatives on equal backgrounds.
use pyo3::{
    exceptions::{PyIOError, PyValueError},
    PyResult,
};
use rust_htslib::{
    bam,
    bam::record::{Aux, Cigar},
    bam::Read,
};
use std::collections::BTreeMap;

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

fn score(t: &[Template], q: &[u8], relative: i64) -> TemplateMatch {
    let mut best = BAD;
    let mut covers = false;
    let (mut left, mut right) = (0, 0);
    for h in t {
        let center = h.left + relative;
        let lo = (center - SLOP).max(0);
        let hi = (center + SLOP).min(h.seq.len() as i64 - q.len() as i64);
        for i in lo..=hi {
            let s = &h.seq[i as usize..i as usize + q.len()];
            let mut d = 0;
            for (&x, &y) in q.iter().zip(s) {
                if x != 0 && x != y {
                    d += 1;
                    if d > best.min(3) {
                        break;
                    }
                }
            }
            if d > best {
                continue;
            }
            let outside = q
                .iter()
                .enumerate()
                .filter(|(k, x)| {
                    let p = i + *k as i64;
                    **x != 0 && (p < h.left || p >= h.right)
                })
                .count();
            let inside = i < h.right && i + q.len() as i64 > h.left && outside >= MIN_ANCHOR;
            if d < best {
                best = d;
                covers = inside;
                left = h.left - i;
                right = i + q.len() as i64 - h.right;
            } else if d == best {
                covers &= inside;
                left = left.max(h.left - i);
                right = right.max(i + q.len() as i64 - h.right);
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
    let c = z.cigar();
    if c.iter().any(|x| matches!(x, Cigar::RefSkip(_))) {
        return Partial;
    }
    let aligned: u32 = c
        .iter()
        .map(|x| match x {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => *n,
            _ => 0,
        })
        .sum();
    let mut q = z.seq().as_bytes();
    let delta = z.pos() - c.leading_softclips() - pos;
    if aligned < MIN_ANCHOR as u32 || q.len() > 512 || z.qual().len() != q.len() {
        return Partial;
    }
    for (x, &v) in q.iter_mut().zip(z.qual()) {
        if !b"ACGT".contains(x) || v < minq || (minq != 0 && v == 255) {
            *x = 0;
        }
    }
    if q.iter().filter(|&&x| x != 0).count() < MIN_ANCHOR {
        return Partial;
    }
    let [reference, alternate] = t.each_ref().map(|h| score(h, &q, delta));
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
        return if z.pos() <= pos && c.end_pos() > pos {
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
    if q.len() as i64 - matched_len + ref_len.max(alt_len) > 512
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
    let counts = visit(path, sites, minq, None, false, |idx, _, rg, name, state| {
        if trace {
            let (label, reason) = state.label();
            out.push((idx, rg, name, label.to_owned(), reason.to_owned()));
        }
    })?;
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
    mut emit: impl FnMut(usize, usize, String, String, Evidence),
) -> PyResult<Vec<[u64; 5]>> {
    let mut reader = bam::IndexedReader::from_path(path).map_err(io)?;
    let mut counts = vec![[0_u64; 5]; sites.len()];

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
        let mut by_fragment = BTreeMap::new();
        for rec in reader.records() {
            let z = rec.map_err(io)?;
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
                    Ok(Aux::String(cb)) if map.contains_key(cb) => map[cb],
                    _ => continue,
                }
            } else {
                0
            };
            let (rg, name) = super::fragment_key(&z)?;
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
                        b if b == r.as_bytes()[0] => Ref,
                        b if b == a.as_bytes()[0] => Alt,
                        _ => Other,
                    }
                }
            };
            let state = by_fragment.entry((cell, rg, name)).or_insert(Partial);
            *state = merge(*state, v);
        }
        for ((cell, rg, name), state) in by_fragment {
            counts[idx][match state {
                Ref => 0,
                Alt => 1,
                Both | Weak | Conflict => 2,
                Other => 3,
                Partial | Malformed => 4,
            }] += 1;
            emit(idx, cell, rg, name, state);
        }
    }
    Ok(counts)
}
