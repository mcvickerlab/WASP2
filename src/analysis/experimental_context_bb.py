"""Experimental context-aware Beta-Binomial allelic imbalance calibration.

EXPERIMENTAL — opt-in empirical calibration workflow; standard Beta-Binomial remains the default.

Provides opt-in context-aware null centering and predictive Beta-Binomial
overdispersion calibration (`wasp2-analyze find-imbalance --experimental-context-calibration`)
for biallelic short/medium indels (`1-20 bp`) and canonical `1:1` SNPs while
keeping default `wasp2-analyze` (`rust/src/analysis.rs`) 100% unchanged:

  - Deterministic GRCh38 / reference-backed repeat-architecture annotator
    matching the scoped indel motif rules (`1-5 bp` indels: `1..=6 bp` motifs in `+-64 bp`)
    and `v44` extended scope (`6-20 bp` indels: `1..=20 bp` motifs in `+-128 bp`).
  - Mode A (`matched-control`): independent matched-control (`gDNA` or ChIP `Input`)
    hierarchical Empirical-Bayes stratum null means `mu0_ref(c)`, `deff`-adjusted
    effective sample size `N_eff,ctrl`, Tarone Fisher-weighted locus-bootstrap
    `UCB95` control baseline overdispersion `rho_ctrl_ucb95(c)`, and optional
    external SNV dispersion anchoring (`--anchor-dispersion-counts`) or centered
    indel dispersion MLE.
  - Mode B (`loco-in-assay`): Leave-One-Chromosome-Out (`LOCO`) cross-fitted
    symmetric trimmed + Huber Empirical-Bayes stratum null calibration with
    strict zero-in-contig-leakage minimum-contig / minimum-stratum-count guards.
  - Strictly preserves WASP2's `mu = mu_REF` (`ref_count` polarity) convention
    and conventional Benjamini-Hochberg `FDP = false_discoveries / max(discoveries, 1)`.
"""

from __future__ import annotations

import collections
import csv
import gzip
import hashlib
import json
import math
import sys
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd
import pysam
from numpy.typing import NDArray
from scipy.optimize import minimize_scalar
from scipy.special import expit, logit
from scipy.stats import chi2

from wasp2.cli import is_quiet

from .as_analysis import RHO_EPSILON, beta_binomial_logpmf, clamp_rho, prepare_inference_counts

UTC = timezone.utc

SCHEMA_CONTEXT_CALIBRATION_AUDIT_V1 = "wasp2.experimental-context-calibration.audit.v1"
EXPERIMENTAL_BANNER = "EXPERIMENTAL — opt-in empirical calibration workflow; standard Beta-Binomial remains the default"

CalibrationMode = Literal["matched-control", "loco-in-assay"]

CALIBRATION_MODES: tuple[str, ...] = ("matched-control", "loco-in-assay")
TRACT_BINS_5: tuple[str, ...] = ("<10", "10-14", "15-19", "20-29", ">=30")
REPEAT_COARSE_CONTEXTS: tuple[tuple[str, str], ...] = (
    ("deletion", "repeat"),
    ("insertion", "repeat"),
)
ALL_COARSE_INDEL_CONTEXTS: tuple[tuple[str, str], ...] = (
    ("deletion", "nonrepeat"),
    ("insertion", "nonrepeat"),
    ("deletion", "repeat"),
    ("insertion", "repeat"),
)
ACGT_SET = frozenset("ACGT")

_METADATA_COLUMNS = frozenset(
    {
        "chrom",
        "pos0",
        "start",
        "pos",
        "end",
        "stop",
        "ref",
        "alt",
        "GT",
        "genotype",
        "ref_count",
        "alt_count",
        "other_count",
        "total_count",
        "N",
        "sample",
        "donor_id",
        "vcf_sample",
    }
)

RESULT_COLUMNS: tuple[str, ...] = (
    "region",
    "ref_count",
    "alt_count",
    "N",
    "snp_count",
    "null_ll",
    "alt_ll",
    "mu",
    "lrt",
    "pval",
    "fdr_pval",
    "mu0_ref",
    "rho_pred",
    "imbalance_direction",
    "context_stratum",
    "subcontext",
    "l_tract_longer_bp",
)


@dataclass(frozen=True)
class VariantContextFeatures:
    """Deterministic sequence and repeat-architecture annotation for one biallelic site."""

    chrom: str
    pos: int
    raw_ref: str
    raw_alt: str
    variant_class: str  # "snp", "indel_1_5bp", "indel_6_20bp"
    canonical_pos0: int
    canonical_ref: str
    canonical_alt: str
    direction: str  # "snp", "deletion", "insertion"
    indel_len_bp: int
    subcontext: str  # "snp", "nonrepeat", "repeat"
    is_repeat: bool
    is_copy_number_repeat_indel: bool
    motif_period_bp: int
    motif: str
    motif_class: str
    motif_group: str  # "snp", "nonrepeat", "repeat_adjacent_non_copy", "1_2bp", "3_plus_bp"
    l_tract_ref_bp: int
    l_tract_alt_bp: int
    l_tract_longer_bp: int
    tract_bin_5: str

    @property
    def coarse_key(self) -> str:
        if self.variant_class == "snp":
            return "snp"
        return f"{self.direction}|{self.subcontext}"

    @property
    def tract_key(self) -> str:
        if self.variant_class == "snp":
            return "snp"
        if not self.is_repeat:
            return self.coarse_key
        if not self.is_copy_number_repeat_indel:
            return f"{self.coarse_key}|repeat_adjacent_non_copy"
        return f"{self.coarse_key}|{self.tract_bin_5}|copy=True"

    @property
    def fine_stratum_key(self) -> str:
        if self.variant_class == "snp":
            return "snp"
        if not self.is_repeat:
            return self.coarse_key
        if not self.is_copy_number_repeat_indel:
            return f"{self.coarse_key}|repeat_adjacent_non_copy"
        return f"{self.coarse_key}|{self.tract_bin_5}|{self.motif_group}|copy=True"


@dataclass(frozen=True)
class AnnotatedCountRow:
    """Validated and repeat-annotated allele count observation."""

    chrom: str
    pos: int
    ref: str
    alt: str
    ref_count: int
    alt_count: int
    region: str
    donor_id: str | None
    raw_gt: str | None
    gt_num: int | None
    features: VariantContextFeatures

    @property
    def depth(self) -> int:
        return self.ref_count + self.alt_count

    @property
    def block10k_id(self) -> str:
        return f"{self.chrom}:{self.features.canonical_pos0 // 10_000}"

    @property
    def canonical_locus_id(self) -> str:
        return (
            f"{self.chrom}:{self.features.canonical_pos0}:"
            f"{self.features.canonical_ref}:{self.features.canonical_alt}"
        )


@dataclass(frozen=True)
class StratumPrediction:
    """Calibrated null reference baseline and estimation-uncertainty metadata for one site."""

    mu0_ref: float
    v_ctrl_norm: float
    rho_ctrl_ucb95: float
    n_eff_stratum: float
    stratum_key: str
    fallback_triggered: bool


def _emit_experimental_calibration_banner() -> None:
    if is_quiet():
        return
    sys.stderr.write(f"WARNING: {EXPERIMENTAL_BANNER}\n")
    sys.stderr.flush()


def sha256_file(path: str | Path) -> str:
    """Compute SHA-256 hex digest of a file."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def default_context_calibration_audit_path(out_file: str | Path) -> Path:
    """Derive `<out>.context_calibration_audit.json` sidecar path from `out_file`."""
    target = Path(out_file)
    stem = target.stem if target.suffix == ".tsv" else target.name
    return target.parent / f"{stem}.context_calibration_audit.json"


def classify_tract_bin_5(length_bp: int) -> str:
    """Bin uninterrupted longer-allele repeat tract length into the 5 canonical strata."""
    if length_bp < 10:
        return "<10"
    if length_bp <= 14:
        return "10-14"
    if length_bp <= 19:
        return "15-19"
    if length_bp <= 29:
        return "20-29"
    return ">=30"


def _is_primitive_motif(motif: str) -> bool:
    p = len(motif)
    return all(not (p % d == 0 and motif == motif[:d] * (p // d)) for d in range(1, p))


def _span_overlaps_3x_repeat(
    win_seq: str, anchor_idx: int, allele_len: int, max_period: int
) -> bool:
    lo_t = anchor_idx
    hi_t = anchor_idx + allele_len
    n = len(win_seq)
    for p in range(1, max_period + 1):
        span = 3 * p
        if n < span:
            continue
        s_min = max(0, lo_t - (span - 1))
        s_max = min(hi_t, n - span)
        for s in range(s_min, s_max + 1):
            motif = win_seq[s : s + p]
            if (
                all(ch in ACGT_SET for ch in motif)
                and win_seq[s + p : s + 2 * p] == motif
                and win_seq[s + 2 * p : s + 3 * p] == motif
            ):
                return True
    return False


def validate_indexed_reference_fasta(reference: str | Path) -> tuple[Path, dict[str, int]]:
    """Validate that reference FASTA and its `.fai` index exist without implicit creation."""
    ref_path = Path(reference)
    if not ref_path.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {ref_path}")
    fai_path = Path(f"{ref_path}.fai")
    if not fai_path.is_file():
        raise ValueError(
            f"outside_experimental_scope:reference_index_required_no_implicit_creation ({fai_path})"
        )
    if str(ref_path).lower().endswith((".gz", ".bgz")) and not Path(f"{ref_path}.gzi").is_file():
        raise ValueError(
            f"outside_experimental_scope:reference_gzi_index_required ({ref_path}.gzi)"
        )
    contig_lengths: dict[str, int] = {}
    for line in fai_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) >= 2:
            contig_lengths[fields[0]] = int(fields[1])
    if not contig_lengths:
        raise ValueError(f"outside_experimental_scope:empty_reference_fai ({fai_path})")
    return ref_path, contig_lengths


class RepeatContextAnnotator:
    """Deterministic reference-backed SNP and 1-20 bp indel repeat-architecture annotator."""

    def __init__(self, reference: str | Path) -> None:
        ref_path, contig_lengths = validate_indexed_reference_fasta(reference)
        self.reference_path = ref_path
        self.contig_lengths = contig_lengths
        self._fa = pysam.FastaFile(str(ref_path))
        self._cache: dict[tuple[str, int, str, str], VariantContextFeatures] = {}

    def close(self) -> None:
        self._fa.close()

    def _left_normalize_indel(
        self, chrom: str, clen: int, pos0: int, ref_u: str, alt_u: str
    ) -> tuple[int, str, str]:
        p = pos0
        r = ref_u
        a = alt_u
        while r and a and r[-1] == a[-1]:
            r = r[:-1]
            a = a[:-1]
        while r and a and r[0] == a[0]:
            r = r[1:]
            a = a[1:]
            p += 1
        if bool(r) == bool(a):
            raise ValueError(
                f"outside_experimental_scope:complex_or_mnv_variant_unsupported ({chrom}:{pos0 + 1}:{ref_u}>{alt_u})"
            )
        is_ins = not r
        tract = a if is_ins else r
        chunk_start = p
        chunk_buf = ""
        while p > 0:
            if p - 1 < chunk_start:
                new_start = max(0, chunk_start - 4096)
                chunk_buf = self._fa.fetch(chrom, new_start, chunk_start).upper() + chunk_buf
                chunk_start = new_start
            prev_base = chunk_buf[p - 1 - chunk_start]
            if prev_base == tract[-1]:
                tract = tract[-1] + tract[:-1]
                p -= 1
            else:
                break
        if p == 0:
            return (0, "", tract) if is_ins else (0, tract, "")
        if p - 1 < chunk_start:
            chunk_buf = self._fa.fetch(chrom, p - 1, p).upper()
            chunk_start = p - 1
        anchor = chunk_buf[p - 1 - chunk_start]
        if anchor not in ACGT_SET:
            raise ValueError(f"outside_experimental_scope:non_acgt_reference_anchor ({chrom}:{p})")
        return (p - 1, anchor, anchor + tract) if is_ins else (p - 1, anchor + tract, anchor)

    def annotate(self, chrom: str, pos: int, ref: str, alt: str) -> VariantContextFeatures:
        """Annotate 1-based `(chrom, pos, ref, alt)` against the indexed reference FASTA."""
        ref_u = ref.strip().upper()
        alt_u = alt.strip().upper()
        key = (chrom, int(pos), ref_u, alt_u)
        cached = self._cache.get(key)
        if cached is not None:
            return cached

        if pos < 1:
            raise ValueError(f"Position must be 1-based (>= 1); got {chrom}:{pos}")
        if chrom not in self.contig_lengths:
            raise ValueError(f"outside_experimental_scope:contig_not_in_reference ({chrom})")
        if not ref_u or not alt_u or ref_u == alt_u or "," in alt_u:
            raise ValueError(
                f"outside_experimental_scope:non_biallelic_alleles ({chrom}:{pos}:{ref}>{alt})"
            )
        if any(ch not in ACGT_SET for ch in ref_u) or any(ch not in ACGT_SET for ch in alt_u):
            raise ValueError(
                f"outside_experimental_scope:non_acgt_alleles ({chrom}:{pos}:{ref}>{alt})"
            )

        clen = self.contig_lengths[chrom]
        pos0 = int(pos) - 1
        if pos0 + len(ref_u) > clen:
            raise ValueError(
                f"outside_experimental_scope:variant_exceeds_contig_bounds ({chrom}:{pos})"
            )
        ref_obs = self._fa.fetch(chrom, pos0, pos0 + len(ref_u)).upper()
        if ref_obs != ref_u:
            raise ValueError(
                f"Reference allele mismatch at {chrom}:{pos}: expected {ref_u}, reference has {ref_obs}"
            )

        if len(ref_u) == 1 and len(alt_u) == 1:
            feat = VariantContextFeatures(
                chrom=chrom,
                pos=int(pos),
                raw_ref=ref_u,
                raw_alt=alt_u,
                variant_class="snp",
                canonical_pos0=pos0,
                canonical_ref=ref_u,
                canonical_alt=alt_u,
                direction="snp",
                indel_len_bp=0,
                subcontext="snp",
                is_repeat=False,
                is_copy_number_repeat_indel=False,
                motif_period_bp=0,
                motif="",
                motif_class="snp",
                motif_group="snp",
                l_tract_ref_bp=1,
                l_tract_alt_bp=1,
                l_tract_longer_bp=1,
                tract_bin_5="snp",
            )
            self._cache[key] = feat
            return feat

        if len(ref_u) == len(alt_u):
            raise ValueError(
                f"outside_experimental_scope:mnv_unsupported ({chrom}:{pos}:{ref_u}>{alt_u})"
            )

        np0, nref, nalt = self._left_normalize_indel(chrom, clen, pos0, ref_u, alt_u)
        del_len = max(0, len(nref) - len(nalt))
        ins_len = max(0, len(nalt) - len(nref))
        indel_len = abs(len(nalt) - len(nref))
        if indel_len < 1 or indel_len > 20:
            raise ValueError(
                f"outside_experimental_scope:indel_length_outside_1_20bp "
                f"({chrom}:{pos}:{ref_u}>{alt_u}, canonical_len={indel_len})"
            )

        is_deletion = len(nref) > len(nalt)
        direction = "deletion" if is_deletion else "insertion"
        variant_class = "indel_1_5bp" if indel_len <= 5 else "indel_6_20bp"

        scan_half = 64 if indel_len <= 5 else 128
        ext_half = 256 if indel_len <= 5 else 512
        max_period = 6 if indel_len <= 5 else 20

        lo = max(0, np0 - ext_half)
        hi = min(clen, np0 + len(nref) + ext_half)
        rw = self._fa.fetch(chrom, lo, hi).upper()
        anc = np0 - lo
        aw = rw[:anc] + nalt + rw[anc + len(nref) :]

        # Shift-equivalence span for baseline tract length on nonrepeats
        mlen = min(len(rw), len(aw))
        pre = 0
        while pre < mlen and rw[pre] == aw[pre]:
            pre += 1
        suf = 0
        while suf < (mlen - pre) and rw[len(rw) - 1 - suf] == aw[len(aw) - 1 - suf]:
            suf += 1
        equiv_start0 = lo + (len(rw) - del_len - suf)
        equiv_end0_ref = lo + pre + del_len
        equiv_ref_len = max(0, equiv_end0_ref - equiv_start0)
        equiv_alt_len = max(0, equiv_ref_len - del_len + ins_len)
        equiv_longer_len = max(equiv_ref_len, equiv_alt_len)

        unit = (
            (nref[1:] if len(nref) > 1 and nalt else nref)
            if is_deletion
            else (nalt[1:] if len(nalt) > 1 and nref else nalt)
        )
        p_unit = next(
            div
            for div in range(1, indel_len + 1)
            if indel_len % div == 0 and unit == unit[:div] * (indel_len // div)
        )

        g_lo = max(0, np0 - scan_half)
        g_hi = min(clen, np0 + len(nref) + scan_half + 1)
        rw_scan = rw[g_lo - lo : g_hi - lo]
        anc_scan = np0 - g_lo
        aw_scan = rw_scan[:anc_scan] + nalt + rw_scan[anc_scan + len(nref) :]
        shift = anc - anc_scan

        is_rep_scope = _span_overlaps_3x_repeat(
            rw_scan, anc_scan, len(nref), max_period
        ) or _span_overlaps_3x_repeat(aw_scan, anc_scan, len(nalt), max_period)

        hits_by_p: dict[int, tuple[int, int, int, str]] = {}
        if is_rep_scope:
            for p in range(1, max_period + 1):
                span = 3 * p
                best_for_p: tuple[int, int, int, str] | None = None
                for is_alt_win, w_scan, w_full, al_len in (
                    (False, rw_scan, rw, len(nref)),
                    (True, aw_scan, aw, len(nalt)),
                ):
                    if len(w_scan) < span:
                        continue
                    s_min = max(0, anc_scan - (span - 1))
                    s_max = min(anc_scan + al_len, len(w_scan) - span)
                    for s_sc in range(s_min, s_max + 1):
                        m = w_scan[s_sc : s_sc + p]
                        if any(ch not in ACGT_SET for ch in m) or not _is_primitive_motif(m):
                            continue
                        if (
                            w_scan[s_sc + p : s_sc + 2 * p] == m
                            and w_scan[s_sc + 2 * p : s_sc + 3 * p] == m
                        ):
                            s = s_sc + shift
                            l_idx = s
                            while l_idx > 0 and w_full[l_idx - 1] == w_full[l_idx - 1 + p]:
                                l_idx -= 1
                            r_idx = s + 3 * p
                            while r_idx < len(w_full) and w_full[r_idx] == w_full[r_idx - p]:
                                r_idx += 1
                            t_len = r_idx - l_idx
                            if p == p_unit:
                                if is_alt_win:
                                    l_alt = t_len
                                    l_ref = max(0, t_len - ins_len + del_len)
                                else:
                                    l_ref = t_len
                                    l_alt = max(0, t_len - del_len + ins_len)
                            else:
                                l_ref = t_len if not is_alt_win else max(0, t_len - ins_len)
                                l_alt = t_len if is_alt_win else max(0, t_len - del_len)
                            cand = (max(l_ref, l_alt), l_ref, l_alt, m)
                            if best_for_p is None or cand[0] > best_for_p[0]:
                                best_for_p = cand
                if best_for_p is not None:
                    hits_by_p[p] = best_for_p

        if not is_rep_scope or not hits_by_p:
            feat = VariantContextFeatures(
                chrom=chrom,
                pos=int(pos),
                raw_ref=ref_u,
                raw_alt=alt_u,
                variant_class=variant_class,
                canonical_pos0=np0,
                canonical_ref=nref,
                canonical_alt=nalt,
                direction=direction,
                indel_len_bp=indel_len,
                subcontext="nonrepeat",
                is_repeat=False,
                is_copy_number_repeat_indel=False,
                motif_period_bp=0,
                motif="",
                motif_class="nonrepeat",
                motif_group="nonrepeat",
                l_tract_ref_bp=equiv_ref_len,
                l_tract_alt_bp=equiv_alt_len,
                l_tract_longer_bp=equiv_longer_len,
                tract_bin_5=classify_tract_bin_5(equiv_longer_len),
            )
            self._cache[key] = feat
            return feat

        if p_unit in hits_by_p:
            p_sel = p_unit
            l_longer, l_ref, l_alt, motif = hits_by_p[p_sel]
            copy_num = True
        else:
            p_sel, (l_longer, l_ref, l_alt, motif) = max(
                hits_by_p.items(), key=lambda kv: (kv[1][0], -kv[0])
            )
            copy_num = False

        if p_sel == 1:
            mclass = "1bp_AT_homopolymer" if motif in ("A", "T") else "1bp_GC_homopolymer"
        elif p_sel == 2:
            mclass = "2bp_dinucleotide_STR"
        elif p_sel == 3:
            mclass = "3bp_trinucleotide_STR"
        elif p_sel <= 6:
            mclass = "4_6bp_STR"
        else:
            mclass = "7_20bp_VNTR"

        if not copy_num:
            mgroup = "repeat_adjacent_non_copy"
        elif p_sel in (1, 2):
            mgroup = "1_2bp"
        else:
            mgroup = "3_plus_bp"

        feat = VariantContextFeatures(
            chrom=chrom,
            pos=int(pos),
            raw_ref=ref_u,
            raw_alt=alt_u,
            variant_class=variant_class,
            canonical_pos0=np0,
            canonical_ref=nref,
            canonical_alt=nalt,
            direction=direction,
            indel_len_bp=indel_len,
            subcontext="repeat",
            is_repeat=True,
            is_copy_number_repeat_indel=copy_num,
            motif_period_bp=p_sel,
            motif=motif,
            motif_class=mclass,
            motif_group=mgroup,
            l_tract_ref_bp=l_ref,
            l_tract_alt_bp=l_alt,
            l_tract_longer_bp=l_longer,
            tract_bin_5=classify_tract_bin_5(l_longer),
        )
        self._cache[key] = feat
        return feat


def _parse_numeric_phased_gt(raw_gt: str | None) -> int | None:
    if raw_gt == "0|1":
        return 0
    if raw_gt == "1|0":
        return 1
    return None


def read_and_annotate_counts_tsv(
    tsv_path: str | Path,
    annotator: RepeatContextAnnotator,
    region_col: str | None = None,
    groupby: str | None = None,
    per_variant: bool = False,
) -> tuple[list[AnnotatedCountRow], str | None]:
    """Read a count TSV (plain or `.gz`), auto-detect region column, and annotate all rows."""
    if per_variant and (region_col is not None or groupby is not None):
        raise ValueError("per_variant cannot be combined with region_col or groupby: choose one.")
    path = Path(tsv_path)
    if not path.is_file():
        raise FileNotFoundError(f"Count TSV not found: {path}")

    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        rdr = csv.reader(handle, delimiter="\t")
        header = next(rdr, None)
        if not header:
            raise ValueError(f"Count TSV is empty: {path}")
        if len(set(header)) != len(header):
            raise ValueError(f"Count TSV contains duplicate column names: {path}")
        for req in ("chrom", "pos", "ref", "alt", "ref_count", "alt_count"):
            if req not in header:
                raise ValueError(f"Required column {req!r} is missing from count TSV: {path}")

        feature_cols = [col for col in header if col not in _METADATA_COLUMNS]
        eff_region_col = region_col
        if eff_region_col is None and not per_variant and feature_cols:
            eff_region_col = feature_cols[0]
        if groupby is not None:
            if eff_region_col is not None and groupby != eff_region_col and groupby in feature_cols:
                eff_region_col = groupby
        if eff_region_col is not None and eff_region_col not in header:
            raise ValueError(
                f"region_col {eff_region_col!r} not found in header columns {header!r}"
            )

        idx_chrom = header.index("chrom")
        idx_pos = header.index("pos")
        idx_ref = header.index("ref")
        idx_alt = header.index("alt")
        idx_rc = header.index("ref_count")
        idx_ac = header.index("alt_count")
        idx_gt = header.index("GT") if "GT" in header else None
        idx_reg = header.index(eff_region_col) if eff_region_col is not None else None
        idx_donor = (
            header.index("donor_id")
            if "donor_id" in header
            else (header.index("sample") if "sample" in header else None)
        )

        rows: list[AnnotatedCountRow] = []
        for offset, fields in enumerate(rdr):
            line_no = offset + 2
            if not fields:
                raise ValueError(f"Blank row at line {line_no} in {path}")
            if len(fields) != len(header):
                raise ValueError(
                    f"Line {line_no} has {len(fields)} fields; expected {len(header)} in {path}"
                )
            chrom = fields[idx_chrom].strip()
            pos = int(fields[idx_pos])
            ref = fields[idx_ref].strip()
            alt = fields[idx_alt].strip()
            rc = int(fields[idx_rc])
            ac = int(fields[idx_ac])
            if rc < 0 or ac < 0:
                raise ValueError(f"Negative allele count at line {line_no} in {path}")
            reg = fields[idx_reg].strip() if idx_reg is not None else f"{chrom}_{pos}"
            if not reg:
                raise ValueError(f"Empty region identifier at line {line_no} in {path}")
            raw_gt = fields[idx_gt].strip() if idx_gt is not None else None
            donor_id = fields[idx_donor].strip() if idx_donor is not None else None
            feat = annotator.annotate(chrom, pos, ref, alt)
            rows.append(
                AnnotatedCountRow(
                    chrom=chrom,
                    pos=pos,
                    ref=feat.raw_ref,
                    alt=feat.raw_alt,
                    ref_count=rc,
                    alt_count=ac,
                    region=reg,
                    donor_id=donor_id,
                    raw_gt=raw_gt,
                    gt_num=_parse_numeric_phased_gt(raw_gt),
                    features=feat,
                )
            )
    return rows, eff_region_col


def _deduplicate_rows(
    rows: list[AnnotatedCountRow], effective_phased: bool
) -> list[AnnotatedCountRow]:
    """Deduplicate observations matching `rust/src/analysis.rs::deduplicate_variants`."""
    seen: set[tuple[str, int, str, int, int, int, int | None]] = set()
    out: list[AnnotatedCountRow] = []
    for r in rows:
        key = (
            r.chrom,
            r.pos,
            r.region,
            r.ref_count,
            r.alt_count,
            r.depth,
            r.gt_num if effective_phased else None,
        )
        if key not in seen:
            seen.add(key)
            out.append(r)
    return out


def _resolve_effective_phased(rows: list[AnnotatedCountRow], requested_phased: bool) -> bool:
    """Match `rust/src/analysis.rs::effective_phased` table-wide phasing validation."""
    if not requested_phased or not rows:
        return False
    unique_raw = {r.raw_gt for r in rows}
    informative = any(r.raw_gt in ("0|1", "1|0") for r in rows)
    if len(unique_raw) <= 1 or not informative:
        return False
    for r in rows:
        if r.gt_num not in (0, 1):
            raise ValueError(
                f"Invalid GT {r.raw_gt!r} at {r.chrom}:{r.pos} for phased analysis; "
                "provide numeric phased genotypes (0|1 or 1|0) or run unphased."
            )
    return True


def _weighted_median(values: NDArray[np.float64], weights: NDArray[np.float64]) -> float:
    order = np.argsort(values, kind="mergesort")
    v_s = values[order]
    w_s = weights[order]
    cum = np.cumsum(w_s)
    cutoff = 0.5 * float(cum[-1])
    idx = int(np.searchsorted(cum, cutoff, side="left"))
    return float(v_s[min(idx, len(v_s) - 1)])


def _estimate_stratum_cell_stats(
    rows: list[AnnotatedCountRow],
    robust_loco: bool = False,
    trim_frac: float = 0.10,
    huber_c: float = 1.345,
) -> dict[str, Any]:
    """Estimate REF proportion `p_ref`, `deff`, and `n_eff = n_raw / deff` for one stratum cell.

    Uses two-way `(donor, block10k)` Cameron-Gelbach-Miller ratio variance when >=2 donors
    are present, or one-way `block10k` genomic-block ratio variance otherwise. When
    `robust_loco=True` (Mode B), applies symmetric two-sided `trim_frac` Z-score tail
    trimming across `depth >= 5` loci plus 4-step Huber IRLS (`c = 1.345`) with per-locus
    depth influence cap (`<= 50`) so true biological AI peaks cannot pull the baseline.
    """
    active = [r for r in rows if r.depth >= 1]
    if not active:
        return {
            "p_ref": 0.5,
            "n_raw": 0.0,
            "deff": 1.0,
            "n_eff": 0.0,
            "n_loci": 0,
            "n_blocks": 0,
        }

    rc_arr = np.asarray([r.ref_count for r in active], dtype=np.float64)
    n_arr = np.asarray([r.depth for r in active], dtype=np.float64)
    m = len(active)

    if not robust_loco:
        w_mult = np.ones(m, dtype=np.float64)
    else:
        cap_n = np.minimum(n_arr, 50.0)
        scale_mult = cap_n / n_arr
        ge5_idx = np.where(n_arr >= 5.0)[0]
        p_init = _weighted_median(rc_arr / n_arr, cap_n)
        p_init = float(np.clip(p_init, 0.05, 0.95))

        trim_keep = np.ones(m, dtype=np.float64)
        if ge5_idx.size >= 5:
            n_g = n_arr[ge5_idx]
            sd_g = np.sqrt(n_g * p_init * (1.0 - p_init) * (1.0 + (n_g - 1.0) * 0.01))
            z_g = (rc_arr[ge5_idx] - n_g * p_init) / np.maximum(sd_g, 1e-9)
            ord_g = np.argsort(z_g, kind="mergesort")
            k_cut = int(math.floor(trim_frac * ge5_idx.size))
            if k_cut > 0 and 2 * k_cut < ge5_idx.size:
                dropped = np.concatenate([ord_g[:k_cut], ord_g[-k_cut:]])
                trim_keep[ge5_idx[dropped]] = 0.0

        p_cur = p_init
        huber_w = np.ones(m, dtype=np.float64)
        for _ in range(4):
            p_safe = float(np.clip(p_cur, 0.02, 0.98))
            sd_all = np.sqrt(n_arr * p_safe * (1.0 - p_safe) * (1.0 + (n_arr - 1.0) * 0.01))
            z_all = (rc_arr - n_arr * p_safe) / np.maximum(sd_all, 1e-9)
            huber_w = np.where(
                n_arr < 5.0,
                1.0,
                np.where(np.abs(z_all) <= huber_c, 1.0, huber_c / np.maximum(np.abs(z_all), 1e-9)),
            )
            eff_w = scale_mult * trim_keep * huber_w
            tot_wn = float(np.sum(eff_w * n_arr))
            if tot_wn <= 0.0:
                break
            p_cur = float(np.sum(eff_w * rc_arr) / tot_wn)

        w_mult = scale_mult * trim_keep * huber_w
        if float(np.sum(w_mult * n_arr)) <= 0.0:
            w_mult = scale_mult

    eff_r = w_mult * rc_arr
    eff_n = w_mult * n_arr
    tot_n = float(np.sum(eff_n))
    if tot_n <= 0.0:
        return {
            "p_ref": 0.5,
            "n_raw": 0.0,
            "deff": 1.0,
            "n_eff": 0.0,
            "n_loci": m,
            "n_blocks": 0,
        }

    p_hat = float(np.sum(eff_r) / tot_n)
    p_var = max(p_hat * (1.0 - p_hat), 0.01 * 0.99)
    v_binom = p_var / tot_n

    donors = sorted({r.donor_id for r in active if r.donor_id})
    blocks = sorted({r.block10k_id for r in active})
    b_cnt = len(blocks)
    c_b = (b_cnt / float(b_cnt - 1)) if b_cnt > 1 else 1.0

    by_block: dict[str, float] = collections.defaultdict(float)
    for idx, r in enumerate(active):
        if w_mult[idx] <= 0.0:
            continue
        e_i = float(eff_r[idx] - p_hat * eff_n[idx])
        by_block[r.block10k_id] += e_i

    v_block = c_b * sum(v * v for v in by_block.values()) / (tot_n * tot_n)

    if len(donors) >= 2:
        d_cnt = len(donors)
        c_d = d_cnt / float(d_cnt - 1)
        by_donor: dict[str, float] = collections.defaultdict(float)
        by_db: dict[tuple[str, str], float] = collections.defaultdict(float)
        for idx, r in enumerate(active):
            if w_mult[idx] <= 0.0:
                continue
            d_key = r.donor_id or "_single"
            e_i = float(eff_r[idx] - p_hat * eff_n[idx])
            by_donor[d_key] += e_i
            by_db[(d_key, r.block10k_id)] += e_i
        v_donor = c_d * sum(v * v for v in by_donor.values()) / (tot_n * tot_n)
        v_inter = sum(v * v for v in by_db.values()) / (tot_n * tot_n)
        v_clust = max(v_donor + v_block - v_inter, v_donor, v_block, v_binom)
    else:
        v_clust = max(v_block, v_binom)

    deff = max(1.0, v_clust / max(v_binom, 1e-15))
    n_eff = tot_n / deff
    return {
        "p_ref": p_hat,
        "n_raw": tot_n,
        "deff": deff,
        "n_eff": n_eff,
        "n_loci": int(np.sum(w_mult > 0.0)),
        "n_blocks": b_cnt,
    }


def _fit_tarone_rho_ucb95(
    rows: list[AnnotatedCountRow],
    tract_p_map: dict[str, float],
    seed: int = 20261128,
    n_boot: int = 200,
) -> dict[str, float]:
    """Compute Tarone Fisher-weighted locus Method-of-Moments `rho_mom` and locus-bootstrap `UCB95`.

    Aggregates counts by canonical locus `(chrom, canonical_pos0, canonical_ref, canonical_alt)`
    across `n >= 2` control loci, centers each locus at its tract stratum baseline, and weights
    `(Z_i^2 - 1)` by `(n_i - 1)` (unbiased for `rho` with minimum variance at `rho -> 0`).
    Applies Fisher-information shrinkage `I / (I + 5000)` to the bootstrap `UCB95` increment so
    ultra-sparse `< 2x` control panels cannot hallucinate artificial overdispersion from `n = 2`
    Binomial noise while `>= 10x-30x` control panels retain full `UCB95` tail protection.
    """
    by_loc: dict[str, list[Any]] = {}
    for r in rows:
        if r.depth <= 0:
            continue
        lid = r.canonical_locus_id
        if lid not in by_loc:
            by_loc[lid] = [0, 0, r.features.tract_key]
        by_loc[lid][0] += r.ref_count
        by_loc[lid][1] += r.depth

    locs = [(int(v[0]), int(v[1]), str(v[2])) for v in by_loc.values() if int(v[1]) >= 2]
    if not locs:
        return {"rho_mom": 0.0, "rho_ucb95_raw": 0.0, "rho_ucb95": 0.0, "fisher_info_sum": 0.0}

    rc_v = np.asarray([x[0] for x in locs], dtype=np.float64)
    n_v = np.asarray([x[1] for x in locs], dtype=np.float64)
    p_v = np.clip(
        np.asarray([tract_p_map.get(x[2], 0.5) for x in locs], dtype=np.float64),
        0.05,
        0.95,
    )
    nm1 = n_v - 1.0
    nm1_sq = nm1 * nm1
    z2_m1 = ((rc_v - n_v * p_v) ** 2) / (n_v * p_v * (1.0 - p_v)) - 1.0
    terms = nm1 * z2_m1

    den_full = float(np.sum(nm1_sq))
    rho_mom = max(0.0, float(np.sum(terms)) / max(1.0, den_full))
    n_loc = float(len(locs))
    w_eb = (n_loc / (n_loc + 20.0)) * (den_full / (den_full + 5000.0))

    if len(locs) < 5 or den_full <= 0.0:
        shrunk_small = w_eb * rho_mom
        return {
            "rho_mom": rho_mom,
            "rho_ucb95_raw": rho_mom,
            "rho_ucb95": shrunk_small,
            "fisher_info_sum": den_full,
        }

    rng = np.random.default_rng(seed)
    idx_mat = rng.integers(0, len(locs), size=(n_boot, len(locs)))
    boot_num = np.sum(terms[idx_mat], axis=1)
    boot_den = np.maximum(1.0, np.sum(nm1_sq[idx_mat], axis=1))
    boot_rhos = np.maximum(0.0, boot_num / boot_den)
    ucb_raw = float(np.quantile(boot_rhos, 0.95))

    ucb_shrunk = w_eb * ucb_raw
    return {
        "rho_mom": rho_mom,
        "rho_ucb95_raw": ucb_raw,
        "rho_ucb95": ucb_shrunk,
        "fisher_info_sum": den_full,
    }


class HierarchicalContextNullModel:
    """Three-level Empirical-Bayes stratum null model in `mu_REF` probability space."""

    def __init__(
        self,
        *,
        coarse_stats: dict[str, dict[str, Any]],
        tract_stats: dict[str, dict[str, Any]],
        fine_stats: dict[str, dict[str, Any]],
        alpha_tb: dict[str, float],
        alpha_fine: dict[str, float],
        rho_ctrl_coarse: dict[str, dict[str, float]],
        rho_ctrl_tract: dict[str, dict[str, float]],
        kappa0: float,
        min_stratum_neff: float,
        global_fallback: bool,
        global_fallback_reason: str | None,
    ) -> None:
        self.coarse_stats = coarse_stats
        self.tract_stats = tract_stats
        self.fine_stats = fine_stats
        self.alpha_tb = alpha_tb
        self.alpha_fine = alpha_fine
        self.rho_ctrl_coarse = rho_ctrl_coarse
        self.rho_ctrl_tract = rho_ctrl_tract
        self.kappa0 = kappa0
        self.min_stratum_neff = min_stratum_neff
        self.global_fallback = global_fallback
        self.global_fallback_reason = global_fallback_reason

    @classmethod
    def fit(
        cls,
        rows: list[AnnotatedCountRow],
        *,
        robust_loco: bool = False,
        compute_ctrl_ucb95: bool = True,
        kappa0: float = 50.0,
        min_contigs: int = 1,
        min_stratum_neff: float = 25.0,
        trim_frac: float = 0.10,
        seed: int = 20261128,
    ) -> HierarchicalContextNullModel:
        indel_rows = [r for r in rows if r.features.variant_class != "snp" and r.depth >= 1]
        distinct_contigs = sorted({r.chrom for r in rows if r.depth >= 1})

        if len(distinct_contigs) < min_contigs:
            return cls(
                coarse_stats={},
                tract_stats={},
                fine_stats={},
                alpha_tb={"deletion|repeat": 50.0, "insertion|repeat": 50.0},
                alpha_fine={"deletion|repeat": 50.0, "insertion|repeat": 50.0},
                rho_ctrl_coarse={},
                rho_ctrl_tract={},
                kappa0=kappa0,
                min_stratum_neff=min_stratum_neff,
                global_fallback=True,
                global_fallback_reason=(
                    f"insufficient_training_contigs:{len(distinct_contigs)}_lt_{min_contigs}"
                ),
            )

        by_coarse: dict[str, list[AnnotatedCountRow]] = collections.defaultdict(list)
        by_tract: dict[str, list[AnnotatedCountRow]] = collections.defaultdict(list)
        by_fine: dict[str, list[AnnotatedCountRow]] = collections.defaultdict(list)

        for r in indel_rows:
            ck = r.features.coarse_key
            by_coarse[ck].append(r)
            if r.features.is_repeat:
                by_tract[r.features.tract_key].append(r)
                if r.features.is_copy_number_repeat_indel:
                    by_fine[r.features.fine_stratum_key].append(r)

        coarse_stats = {
            f"{d}|{s}": _estimate_stratum_cell_stats(
                by_coarse.get(f"{d}|{s}", []), robust_loco=robust_loco, trim_frac=trim_frac
            )
            for d, s in ALL_COARSE_INDEL_CONTEXTS
        }
        tract_stats = {
            tk: _estimate_stratum_cell_stats(trows, robust_loco=robust_loco, trim_frac=trim_frac)
            for tk, trows in by_tract.items()
        }
        fine_stats = {
            fk: _estimate_stratum_cell_stats(frows, robust_loco=robust_loco, trim_frac=trim_frac)
            for fk, frows in by_fine.items()
        }

        # Method-of-moments Empirical-Bayes shrinkage concentrations strictly on training cells
        alpha_tb: dict[str, float] = {}
        alpha_fine: dict[str, float] = {}
        for d, s in REPEAT_COARSE_CONTEXTS:
            ck = f"{d}|{s}"
            c_st = coarse_stats[ck]
            p_c = (
                (c_st["n_eff"] * c_st["p_ref"] + kappa0 * 0.5) / (c_st["n_eff"] + kappa0)
                if c_st["n_eff"] > 0.0
                else 0.5
            )
            p_var = max(p_c * (1.0 - p_c), 0.05)

            t_cells = [
                (v["p_ref"], v["n_eff"])
                for k, v in tract_stats.items()
                if k.startswith(ck + "|") and v["n_eff"] >= 10.0
            ]
            wt_t = sum(ne for _, ne in t_cells)
            if len(t_cells) >= 2 and wt_t > 0.0:
                ev_t = sum(ne * ((p_t - p_c) ** 2) for p_t, ne in t_cells) / wt_t
                sv_t = (len(t_cells) - 1.0) * p_var / wt_t
                a_tb = float(np.clip(p_var / max(5e-5, ev_t - sv_t) - 1.0, 15.0, 250.0))
            else:
                a_tb = 60.0
            alpha_tb[ck] = round(a_tb, 3)

            nv_f = 0.0
            wt_f = 0.0
            k_f = 0
            for fk, f_st in fine_stats.items():
                if not fk.startswith(ck + "|") or f_st["n_eff"] < 5.0:
                    continue
                parts = fk.split("|")
                tk = f"{parts[0]}|{parts[1]}|{parts[2]}|{parts[4]}"
                t_st = tract_stats.get(tk)
                if t_st is None or t_st["n_eff"] <= 0.0:
                    continue
                nv_f += f_st["n_eff"] * ((f_st["p_ref"] - t_st["p_ref"]) ** 2)
                wt_f += f_st["n_eff"]
                k_f += 1
            if k_f >= 2 and wt_f > 0.0:
                ev_f = nv_f / wt_f
                sv_f = max(1.0, k_f - len(TRACT_BINS_5)) * p_var / wt_f
                a_fn = float(np.clip(p_var / max(5e-5, ev_f - sv_f) - 1.0, 15.0, 250.0))
            else:
                a_fn = 60.0
            alpha_fine[ck] = round(a_fn, 3)

        rho_ctrl_coarse: dict[str, dict[str, float]] = {}
        rho_ctrl_tract: dict[str, dict[str, float]] = {}
        if compute_ctrl_ucb95:
            tract_p_lookup: dict[str, float] = {}
            for d, s in ALL_COARSE_INDEL_CONTEXTS:
                ck = f"{d}|{s}"
                c_st = coarse_stats[ck]
                mu_c = (c_st["n_eff"] * c_st["p_ref"] + kappa0 * 0.5) / (c_st["n_eff"] + kappa0)
                tract_p_lookup[ck] = mu_c
            for tk, t_st in tract_stats.items():
                ck = "|".join(tk.split("|")[:2])
                a_tb = alpha_tb[ck]
                mu_c = tract_p_lookup[ck]
                tract_p_lookup[tk] = (t_st["n_eff"] * t_st["p_ref"] + a_tb * mu_c) / (
                    t_st["n_eff"] + a_tb
                )

            for idx_c, (d, s) in enumerate(ALL_COARSE_INDEL_CONTEXTS):
                ck = f"{d}|{s}"
                rho_ctrl_coarse[ck] = _fit_tarone_rho_ucb95(
                    by_coarse.get(ck, []), tract_p_lookup, seed=seed + idx_c
                )
            for idx_t, (tk, trows) in enumerate(sorted(by_tract.items())):
                rho_ctrl_tract[tk] = _fit_tarone_rho_ucb95(
                    trows, tract_p_lookup, seed=seed + 100 + idx_t
                )

        return cls(
            coarse_stats=coarse_stats,
            tract_stats=tract_stats,
            fine_stats=fine_stats,
            alpha_tb=alpha_tb,
            alpha_fine=alpha_fine,
            rho_ctrl_coarse=rho_ctrl_coarse,
            rho_ctrl_tract=rho_ctrl_tract,
            kappa0=kappa0,
            min_stratum_neff=min_stratum_neff,
            global_fallback=False,
            global_fallback_reason=None,
        )

    def predict(self, feat: VariantContextFeatures) -> StratumPrediction:
        """Predict `mu0_ref`, normalized estimation variance `v_ctrl_norm`, and `rho_ctrl_ucb95`."""
        if feat.variant_class == "snp":
            return StratumPrediction(
                mu0_ref=0.5,
                v_ctrl_norm=0.0,
                rho_ctrl_ucb95=0.0,
                n_eff_stratum=float("inf"),
                stratum_key="snp",
                fallback_triggered=False,
            )

        if self.global_fallback:
            # Conservative neutral fallback: zero in-contig leakage, +/-3.5 pp prior SD (1/200 = 0.005)
            return StratumPrediction(
                mu0_ref=0.5,
                v_ctrl_norm=1.0 / 200.0,
                rho_ctrl_ucb95=0.0,
                n_eff_stratum=0.0,
                stratum_key=f"{feat.fine_stratum_key}|FALLBACK_NEUTRAL",
                fallback_triggered=True,
            )

        ck = feat.coarse_key
        c_st = self.coarse_stats.get(ck, {"p_ref": 0.5, "n_eff": 0.0})
        ne_c = float(c_st["n_eff"])
        sparse_fallback = ne_c < self.min_stratum_neff
        eff_kappa0 = self.kappa0 if not sparse_fallback else max(self.kappa0, 120.0)

        w_c = ne_c / (ne_c + eff_kappa0)
        mu_c = w_c * float(c_st["p_ref"]) + (1.0 - w_c) * 0.5
        v_c = 1.0 / (ne_c + eff_kappa0)
        if sparse_fallback:
            v_c += 1.0 / 250.0

        rc_coarse = self.rho_ctrl_coarse.get(ck, {}).get("rho_ucb95", 0.0)

        if not feat.is_repeat:
            return StratumPrediction(
                mu0_ref=float(np.clip(mu_c, 0.05, 0.95)),
                v_ctrl_norm=v_c,
                rho_ctrl_ucb95=rc_coarse,
                n_eff_stratum=ne_c,
                stratum_key=ck,
                fallback_triggered=sparse_fallback,
            )

        tk = feat.tract_key
        t_st = self.tract_stats.get(tk, {"p_ref": mu_c, "n_eff": 0.0})
        ne_t = float(t_st["n_eff"])
        a_tb = self.alpha_tb.get(ck, 60.0)
        w_t = ne_t / (ne_t + a_tb)
        mu_t = w_t * float(t_st["p_ref"]) + (1.0 - w_t) * mu_c
        v_t = (1.0 / (ne_t + a_tb)) + ((1.0 - w_t) ** 2) * v_c

        if tk in self.rho_ctrl_tract:
            t_info = self.rho_ctrl_tract[tk].get("fisher_info_sum", 0.0)
            t_ucb = self.rho_ctrl_tract[tk].get("rho_ucb95", rc_coarse)
            w_rt = t_info / (t_info + 25_000.0)
            rc_tract = rc_coarse + w_rt * (t_ucb - rc_coarse)
        else:
            rc_tract = rc_coarse

        if not feat.is_copy_number_repeat_indel:
            return StratumPrediction(
                mu0_ref=float(np.clip(mu_t, 0.05, 0.95)),
                v_ctrl_norm=v_t,
                rho_ctrl_ucb95=max(0.0, rc_tract),
                n_eff_stratum=ne_t,
                stratum_key=tk,
                fallback_triggered=sparse_fallback,
            )

        fk = feat.fine_stratum_key
        f_st = self.fine_stats.get(fk, {"p_ref": mu_t, "n_eff": 0.0})
        ne_f = float(f_st["n_eff"])
        a_fn = self.alpha_fine.get(ck, 60.0)
        w_f = ne_f / (ne_f + a_fn)
        mu_f = w_f * float(f_st["p_ref"]) + (1.0 - w_f) * mu_t
        v_f = (1.0 / (ne_f + a_fn)) + ((1.0 - w_f) ** 2) * v_t

        return StratumPrediction(
            mu0_ref=float(np.clip(mu_f, 0.05, 0.95)),
            v_ctrl_norm=v_f,
            rho_ctrl_ucb95=max(0.0, rc_tract),
            n_eff_stratum=ne_f,
            stratum_key=fk,
            fallback_triggered=sparse_fallback,
        )

    def summary_dict(self) -> dict[str, Any]:
        return {
            "global_fallback": self.global_fallback,
            "global_fallback_reason": self.global_fallback_reason,
            "kappa0": self.kappa0,
            "min_stratum_neff": self.min_stratum_neff,
            "alpha_tb": dict(self.alpha_tb),
            "alpha_fine": dict(self.alpha_fine),
            "coarse_strata": {
                k: {sk: round(sv, 6) if isinstance(sv, float) else sv for sk, sv in v.items()}
                for k, v in sorted(self.coarse_stats.items())
            },
            "tract_strata": {
                k: {sk: round(sv, 6) if isinstance(sv, float) else sv for sk, sv in v.items()}
                for k, v in sorted(self.tract_stats.items())
            },
            "fine_strata": {
                k: {sk: round(sv, 6) if isinstance(sv, float) else sv for sk, sv in v.items()}
                for k, v in sorted(self.fine_stats.items())
            },
            "rho_ctrl_coarse": {
                k: {sk: round(sv, 6) for sk, sv in v.items()}
                for k, v in sorted(self.rho_ctrl_coarse.items())
            },
        }


def compute_predictive_rho(
    raw_depth: int,
    rho_target: float,
    pred: StratumPrediction,
) -> float:
    """Compute exact `deff`-scaled predictive Beta-Binomial dispersion `rho_pred(N)`.

    Matches `Var(Y - N * mu0_hat) = N * mu0 * (1 - mu0) * [1 + (N - 1) * rho] + N^2 * v_ctrl`,
    giving `delta_rho(N) = (N / max(N - 1, 1)) * v_ctrl_norm`, combined with envelope
    `max(rho_target, rho_ctrl_ucb95)` so locus-level repeat overdispersion is never
    underestimated when `rho_target` is anchored on SNVs or low-dispersion global loci,
    without double-counting when `rho_target >= rho_ctrl_ucb95`.
    """
    if pred.stratum_key == "snp":
        return float(clamp_rho(rho_target))
    base_rho = max(float(rho_target), float(pred.rho_ctrl_ucb95))
    delta_rho = (float(raw_depth) / float(max(raw_depth - 1, 1))) * float(pred.v_ctrl_norm)
    return float(clamp_rho(base_rho + delta_rho))


def fit_centered_dispersion_single(
    ref_counts: NDArray[np.integer[Any]],
    alt_counts: NDArray[np.integer[Any]],
    mu0_ref: NDArray[np.float64] | float,
    pseudocount: int = 1,
) -> float:
    """Fit scalar Beta-Binomial dispersion `rho` centered at `mu0_ref` (`mu_REF` polarity)."""
    if ref_counts.size == 0:
        raise ValueError("Cannot fit dispersion without eligible observations")
    k_arr, n_arr = prepare_inference_counts(ref_counts, alt_counts, pseudocount=pseudocount)
    mu0_vec = np.clip(
        np.broadcast_to(np.asarray(mu0_ref, dtype=np.float64), k_arr.shape), 1e-6, 1.0 - 1e-6
    )

    def nll_obj(rho: float) -> float:
        rho_safe = float(clamp_rho(rho))
        conc = (1.0 - rho_safe) / rho_safe
        alpha = mu0_vec * conc
        beta = (1.0 - mu0_vec) * conc
        return float(-np.sum(beta_binomial_logpmf(k_arr, n_arr, alpha, beta)))

    res = minimize_scalar(nll_obj, bounds=(0.0, 1.0), method="bounded")
    return float(clamp_rho(float(res.x)))


def benjamini_hochberg_adjust(pvalues: NDArray[np.float64]) -> NDArray[np.float64]:
    """Exact conventional Benjamini-Hochberg (1995) step-up adjusted q-values."""
    p = np.asarray(pvalues, dtype=np.float64)
    m = p.shape[0]
    if m == 0:
        return np.empty(0, dtype=np.float64)
    order = np.argsort(p, kind="mergesort")
    scaled = p[order] * (float(m) / np.arange(1, m + 1, dtype=np.float64))
    adj_sorted = np.minimum(1.0, np.minimum.accumulate(scaled[::-1])[::-1])
    out = np.empty(m, dtype=np.float64)
    out[order] = adj_sorted
    return out


def _evaluate_region_lrt(
    region_rows: list[AnnotatedCountRow],
    preds: list[StratumPrediction],
    rho_targets: list[float],
    pseudocount: int,
    effective_phased: bool,
) -> dict[str, Any]:
    """Evaluate exact nested context-calibrated Beta-Binomial LRT for one region or locus."""
    m = len(region_rows)
    rc_raw = np.asarray([r.ref_count for r in region_rows], dtype=np.int64)
    ac_raw = np.asarray([r.alt_count for r in region_rows], dtype=np.int64)
    k_arr, n_arr = prepare_inference_counts(rc_raw, ac_raw, pseudocount=pseudocount)

    mu0_arr = np.asarray([p.mu0_ref for p in preds], dtype=np.float64)
    rho_pred_arr = np.asarray(
        [
            compute_predictive_rho(r.depth, rt, pr)
            for r, rt, pr in zip(region_rows, rho_targets, preds)
        ],
        dtype=np.float64,
    )
    conc_arr = (1.0 - rho_pred_arr) / rho_pred_arr

    null_ll = float(
        np.sum(beta_binomial_logpmf(k_arr, n_arr, mu0_arr * conc_arr, (1.0 - mu0_arr) * conc_arr))
    )

    if m == 1:
        k0 = k_arr[0]
        n0 = n_arr[0]
        c0 = float(conc_arr[0])

        def single_nll(prob: float) -> float:
            p_c = min(max(float(prob), RHO_EPSILON), 1.0 - RHO_EPSILON)
            return float(-beta_binomial_logpmf(k0, n0, p_c * c0, (1.0 - p_c) * c0))

        res = minimize_scalar(single_nll, bounds=(0.0, 1.0), method="bounded")
        mu_hat = float(res.x)
        alt_ll = float(-single_nll(mu_hat))
        if alt_ll < null_ll:
            alt_ll = null_ll
            mu_hat = float(mu0_arr[0])
        mu0_reg = float(mu0_arr[0])
    else:
        logit_mu0 = logit(np.clip(mu0_arr, 1e-6, 1.0 - 1e-6))
        if effective_phased:
            gt_raw = np.asarray([int(r.gt_num or 0) for r in region_rows], dtype=np.int64)
            gt_norm = (1 - gt_raw) if gt_raw[0] > 0 else gt_raw
            signs = np.where(gt_norm == 0, 1.0, -1.0)

            def phased_nll(eta: float) -> float:
                p_vec = np.clip(
                    expit(logit_mu0 + signs * float(eta)), RHO_EPSILON, 1.0 - RHO_EPSILON
                )
                return float(
                    -np.sum(
                        beta_binomial_logpmf(
                            k_arr, n_arr, p_vec * conc_arr, (1.0 - p_vec) * conc_arr
                        )
                    )
                )

            res = minimize_scalar(
                phased_nll,
                bounds=(-14.0, 14.0),
                method="bounded",
                options={"xatol": 1e-6, "maxiter": 500},
            )
            eta_hat = float(res.x)
            alt_ll = float(-phased_nll(eta_hat))
            oriented_mu0 = np.where(gt_norm == 0, mu0_arr, 1.0 - mu0_arr)
            tot_raw = float(np.sum(rc_raw + ac_raw))
            mu0_reg = (
                float(np.sum((rc_raw + ac_raw) * oriented_mu0) / tot_raw)
                if tot_raw > 0.0
                else float(oriented_mu0[0])
            )
        else:
            k_first, n_first, c_first, l0_first = (
                k_arr[0],
                n_arr[0],
                float(conc_arr[0]),
                float(logit_mu0[0]),
            )
            k_rest, n_rest, c_rest, l0_rest = (
                k_arr[1:],
                n_arr[1:],
                conc_arr[1:],
                logit_mu0[1:],
            )

            def unphased_nll(eta: float) -> float:
                p0 = min(max(float(expit(l0_first + float(eta))), RHO_EPSILON), 1.0 - RHO_EPSILON)
                ll0 = float(
                    beta_binomial_logpmf(k_first, n_first, p0 * c_first, (1.0 - p0) * c_first)
                )
                p_plus = np.clip(expit(l0_rest + float(eta)), RHO_EPSILON, 1.0 - RHO_EPSILON)
                p_minus = np.clip(expit(l0_rest - float(eta)), RHO_EPSILON, 1.0 - RHO_EPSILON)
                lp1 = np.asarray(
                    beta_binomial_logpmf(k_rest, n_rest, p_plus * c_rest, (1.0 - p_plus) * c_rest),
                    dtype=np.float64,
                )
                lp2 = np.asarray(
                    beta_binomial_logpmf(
                        k_rest, n_rest, p_minus * c_rest, (1.0 - p_minus) * c_rest
                    ),
                    dtype=np.float64,
                )
                ll_rest = float(np.sum(math.log(0.5) + np.logaddexp(lp1, lp2)))
                return -(ll0 + ll_rest)

            res = minimize_scalar(
                unphased_nll,
                bounds=(-14.0, 14.0),
                method="bounded",
                options={"xatol": 1e-6, "maxiter": 500},
            )
            eta_hat = float(res.x)
            alt_ll = float(-unphased_nll(eta_hat))
            mu0_reg = float(mu0_arr[0])

        if alt_ll < null_ll:
            alt_ll = null_ll
            eta_hat = 0.0
        mu_hat = float(expit(logit(min(max(mu0_reg, 1e-6), 1.0 - 1e-6)) + eta_hat))

    lrt = max(0.0, 2.0 * (alt_ll - null_ll))
    pval = float(chi2.sf(lrt, 1)) if lrt > 0.0 else 1.0

    if mu_hat < mu0_reg - 1e-12:
        imb_dir = "ALT"
    elif mu_hat > mu0_reg + 1e-12:
        imb_dir = "REF"
    else:
        imb_dir = "NEUTRAL"

    raw_ref_sum = int(np.sum(rc_raw))
    raw_alt_sum = int(np.sum(ac_raw))
    raw_n_sum = raw_ref_sum + raw_alt_sum
    subctx_set = {r.features.subcontext for r in region_rows}
    stratum_set = {p.stratum_key for p in preds}

    return {
        "region": region_rows[0].region,
        "ref_count": raw_ref_sum,
        "alt_count": raw_alt_sum,
        "N": raw_n_sum,
        "snp_count": m,
        "null_ll": null_ll,
        "alt_ll": alt_ll,
        "mu": mu_hat,
        "lrt": lrt,
        "pval": pval,
        "mu0_ref": mu0_reg,
        "rho_pred": float(np.mean(rho_pred_arr)),
        "imbalance_direction": imb_dir,
        "context_stratum": preds[0].stratum_key if len(stratum_set) == 1 else "mixed_region",
        "subcontext": region_rows[0].features.subcontext
        if len(subctx_set) == 1
        else "mixed_region",
        "l_tract_longer_bp": max(r.features.l_tract_longer_bp for r in region_rows),
        "fallback_triggered": any(p.fallback_triggered for p in preds),
    }


def _load_and_validate_anchor_snvs(
    anchor_path: str | Path,
    annotator: RepeatContextAnnotator,
    min_count: int,
) -> list[AnnotatedCountRow]:
    """Load `--anchor-dispersion-counts` and verify every row is a canonical 1:1 ACGT SNP."""
    rows, _ = read_and_annotate_counts_tsv(anchor_path, annotator, per_variant=True)
    for r in rows:
        if r.features.variant_class != "snp":
            raise ValueError(
                f"outside_experimental_scope:anchor_dispersion_counts_must_be_canonical_snps "
                f"({r.chrom}:{r.pos}:{r.ref}>{r.alt} is {r.features.variant_class})"
            )
    elig = [r for r in rows if r.depth >= min_count]
    deduped = _deduplicate_rows(elig, effective_phased=False)
    if not deduped:
        raise ValueError(
            f"No eligible canonical SNPs (N >= {min_count}) in anchor_dispersion_counts: {anchor_path}"
        )
    return deduped


def run_experimental_context_calibrated_analysis(
    count_file: str | Path,
    *,
    reference: str | Path,
    calibration_mode: str,
    matched_control_counts: str | Path | None = None,
    anchor_dispersion_counts: str | Path | None = None,
    min_count: int = 10,
    pseudocount: int = 1,
    phased: bool = False,
    model: str = "single",
    out_file: str | Path | None = None,
    region_col: str | None = None,
    groupby: str | None = None,
    per_variant: bool = False,
    fixed_family_fdr: bool = False,
    strict_loco_min_contigs: bool = False,
    audit_json_path: str | Path | None = None,
) -> dict[str, Any]:
    """Execute experimental context-aware Beta-Binomial calibration and write TSV + audit JSON."""
    if model != "single":
        raise ValueError(
            "outside_experimental_scope:linear_model_not_supported_with_context_calibration "
            "(use --model single)"
        )
    if min_count < 1:
        raise ValueError("min_count must be >= 1")
    if pseudocount < 0:
        raise ValueError("pseudocount must be >= 0")
    if calibration_mode not in CALIBRATION_MODES:
        raise ValueError(
            f"outside_experimental_scope:invalid_calibration_mode ({calibration_mode!r}; "
            f"expected one of {CALIBRATION_MODES})"
        )
    if calibration_mode == "matched-control" and matched_control_counts is None:
        raise ValueError(
            "outside_experimental_scope:matched_control_counts_required "
            "(--calibration-mode matched-control requires --matched-control-counts)"
        )
    if calibration_mode == "loco-in-assay" and matched_control_counts is not None:
        raise ValueError(
            "outside_experimental_scope:unexpected_matched_control_counts "
            "(--matched-control-counts cannot be combined with --calibration-mode loco-in-assay)"
        )
    if str(count_file).lower().endswith(".h5ad") or Path(count_file).is_dir():
        raise ValueError("outside_experimental_scope:single_cell_or_cohort_bundle_not_supported")

    _emit_experimental_calibration_banner()

    resolved_out = Path(out_file) if out_file is not None else (Path.cwd() / "ai_results.tsv")
    resolved_audit = (
        Path(audit_json_path)
        if audit_json_path is not None
        else default_context_calibration_audit_path(resolved_out)
    )

    annotator = RepeatContextAnnotator(reference)
    try:
        all_rows, eff_region_col = read_and_annotate_counts_tsv(
            count_file,
            annotator,
            region_col=region_col,
            groupby=groupby,
            per_variant=per_variant,
        )
        elig_raw = [r for r in all_rows if r.depth >= min_count]
        eff_phased = _resolve_effective_phased(elig_raw, phased)
        elig_rows = _deduplicate_rows(elig_raw, effective_phased=eff_phased)

        anchor_rows: list[AnnotatedCountRow] | None = None
        if anchor_dispersion_counts is not None:
            anchor_rows = _load_and_validate_anchor_snvs(
                anchor_dispersion_counts, annotator, min_count=min_count
            )

        # Group eligible rows by region preserving first-seen order
        elig_by_region: dict[str, list[AnnotatedCountRow]] = collections.OrderedDict()
        for r in elig_rows:
            elig_by_region.setdefault(r.region, []).append(r)

        # Validate single-contig membership per region for LOCO integrity
        for reg_name, r_list in elig_by_region.items():
            chroms_in_reg = {x.chrom for x in r_list}
            if len(chroms_in_reg) > 1:
                raise ValueError(
                    f"Region {reg_name!r} spans multiple chromosomes {sorted(chroms_in_reg)}; "
                    "cannot evaluate region-level allelic imbalance across chromosomes."
                )

        calibration_audit_details: dict[str, Any] = {}
        preds_by_region: dict[str, list[StratumPrediction]] = {}
        rho_targets_by_region: dict[str, list[float]] = {}

        if calibration_mode == "matched-control":
            assert matched_control_counts is not None
            ctrl_rows, _ = read_and_annotate_counts_tsv(
                matched_control_counts, annotator, per_variant=True
            )
            null_model = HierarchicalContextNullModel.fit(
                ctrl_rows,
                robust_loco=False,
                compute_ctrl_ucb95=True,
                kappa0=50.0,
                min_contigs=1,
                min_stratum_neff=25.0,
            )

            if anchor_rows is not None:
                rc_anc = np.asarray([r.ref_count for r in anchor_rows], dtype=np.int64)
                ac_anc = np.asarray([r.alt_count for r in anchor_rows], dtype=np.int64)
                rho_target_global = fit_centered_dispersion_single(
                    rc_anc, ac_anc, 0.5, pseudocount=pseudocount
                )
                disp_source = "external_anchor_snvs_mu0_0p5"
            elif elig_rows:
                rc_el = np.asarray([r.ref_count for r in elig_rows], dtype=np.int64)
                ac_el = np.asarray([r.alt_count for r in elig_rows], dtype=np.int64)
                mu0_el = np.asarray(
                    [null_model.predict(r.features).mu0_ref for r in elig_rows], dtype=np.float64
                )
                rho_target_global = fit_centered_dispersion_single(
                    rc_el, ac_el, mu0_el, pseudocount=pseudocount
                )
                disp_source = "centered_target_observations_mle"
            else:
                rho_target_global = RHO_EPSILON
                disp_source = "no_eligible_observations"

            for reg_name, r_list in elig_by_region.items():
                preds_by_region[reg_name] = [null_model.predict(r.features) for r in r_list]
                rho_targets_by_region[reg_name] = [rho_target_global] * len(r_list)

            calibration_audit_details = {
                "matched_control_counts_path": str(Path(matched_control_counts).resolve()),
                "matched_control_counts_sha256": sha256_file(matched_control_counts),
                "matched_control_total_rows": len(ctrl_rows),
                "matched_control_active_rows_ge1": sum(1 for r in ctrl_rows if r.depth >= 1),
                "dispersion_fit_source": disp_source,
                "fitted_rho_target_global": round(rho_target_global, 8),
                "null_model": null_model.summary_dict(),
            }

        else:
            # Mode B: Leave-One-Chromosome-Out (LOCO) cross-fitted calibration
            active_contigs = sorted({r.chrom for r in all_rows if r.depth >= 1})
            if strict_loco_min_contigs and len(active_contigs) < 3:
                raise ValueError(
                    "outside_experimental_scope:loco_requires_at_least_3_contigs "
                    f"(found {len(active_contigs)}: {active_contigs})"
                )

            target_contigs = sorted({r_list[0].chrom for r_list in elig_by_region.values()})
            loco_per_contig_summary: dict[str, Any] = {}
            any_fallback = False

            for chrom_k in target_contigs:
                train_rows = [r for r in all_rows if r.chrom != chrom_k and r.depth >= 1]
                other_contigs = sorted({r.chrom for r in train_rows})
                null_k = HierarchicalContextNullModel.fit(
                    train_rows,
                    robust_loco=True,
                    compute_ctrl_ucb95=False,
                    kappa0=50.0,
                    min_contigs=2,
                    min_stratum_neff=50.0,
                    trim_frac=0.10,
                )

                if anchor_rows is not None:
                    anc_other = [r for r in anchor_rows if r.chrom != chrom_k]
                    if anc_other:
                        rc_ao = np.asarray([r.ref_count for r in anc_other], dtype=np.int64)
                        ac_ao = np.asarray([r.alt_count for r in anc_other], dtype=np.int64)
                        rho_k = fit_centered_dispersion_single(
                            rc_ao, ac_ao, 0.5, pseudocount=pseudocount
                        )
                        disp_src_k = "loco_out_of_contig_anchor_snvs"
                    else:
                        # Zero out-of-contig anchor SNVs: conservative fixed prior, 0 in-contig leakage
                        rho_k = 0.020
                        disp_src_k = "loco_fallback_no_out_of_contig_anchor_snvs"
                        any_fallback = True
                else:
                    elig_other = [r for r in elig_rows if r.chrom != chrom_k]
                    if len(elig_other) >= 5 and len(other_contigs) >= 1:
                        rc_eo = np.asarray([r.ref_count for r in elig_other], dtype=np.int64)
                        ac_eo = np.asarray([r.alt_count for r in elig_other], dtype=np.int64)
                        mu0_eo = np.asarray(
                            [null_k.predict(r.features).mu0_ref for r in elig_other],
                            dtype=np.float64,
                        )
                        rho_k = fit_centered_dispersion_single(
                            rc_eo, ac_eo, mu0_eo, pseudocount=pseudocount
                        )
                        disp_src_k = "loco_out_of_contig_centered_mle"
                    else:
                        # Zero in-contig leakage fallback when single-contig or <5 out-of-contig loci
                        rho_k = 0.020
                        disp_src_k = "loco_fallback_conservative_prior_rho_0p02"
                        any_fallback = True

                if null_k.global_fallback:
                    any_fallback = True

                for reg_name, r_list in elig_by_region.items():
                    if r_list[0].chrom != chrom_k:
                        continue
                    p_list = [null_k.predict(r.features) for r in r_list]
                    if any(p.fallback_triggered for p in p_list):
                        any_fallback = True
                    preds_by_region[reg_name] = p_list
                    rho_targets_by_region[reg_name] = [rho_k] * len(r_list)

                loco_per_contig_summary[chrom_k] = {
                    "n_other_contigs": len(other_contigs),
                    "n_out_of_contig_active_rows": len(train_rows),
                    "dispersion_fit_source": disp_src_k,
                    "fitted_rho_out_of_contig": round(rho_k, 8),
                    "global_fallback": null_k.global_fallback,
                    "global_fallback_reason": null_k.global_fallback_reason,
                    "alpha_tb": dict(null_k.alpha_tb),
                    "alpha_fine": dict(null_k.alpha_fine),
                }

            calibration_audit_details = {
                "active_contigs_count": len(active_contigs),
                "tested_contigs_count": len(target_contigs),
                "in_contig_leakage_rows": 0,
                "loco_fallback_triggered": any_fallback,
                "per_contig_loco_fits": loco_per_contig_summary,
            }

        # Evaluate LRT across eligible regions
        tested_records: dict[str, dict[str, Any]] = {}
        for reg_name, r_list in elig_by_region.items():
            tested_records[reg_name] = _evaluate_region_lrt(
                r_list,
                preds_by_region[reg_name],
                rho_targets_by_region[reg_name],
                pseudocount=pseudocount,
                effective_phased=eff_phased,
            )

        out_records: list[dict[str, Any]] = []
        if not fixed_family_fdr:
            raw_list = list(tested_records.values())
            p_vec = np.asarray([rec["pval"] for rec in raw_list], dtype=np.float64)
            q_vec = benjamini_hochberg_adjust(p_vec)
            for rec, qv in zip(raw_list, q_vec):
                rec["fdr_pval"] = float(qv)
                out_records.append(rec)
        else:
            # Fixed-family hypothesis mode: retain ALL unique regions in input, setting pval=1.0 for < min_count
            all_dedup = _deduplicate_rows(all_rows, effective_phased=False)
            all_by_region: dict[str, list[AnnotatedCountRow]] = collections.OrderedDict()
            for r in all_dedup:
                all_by_region.setdefault(r.region, []).append(r)

            for reg_name, r_list in all_by_region.items():
                if reg_name in tested_records:
                    out_records.append(dict(tested_records[reg_name]))
                else:
                    rc_sum = sum(r.ref_count for r in r_list)
                    ac_sum = sum(r.alt_count for r in r_list)
                    sub_set = {r.features.subcontext for r in r_list}
                    out_records.append(
                        {
                            "region": reg_name,
                            "ref_count": rc_sum,
                            "alt_count": ac_sum,
                            "N": rc_sum + ac_sum,
                            "snp_count": len(r_list),
                            "null_ll": 0.0,
                            "alt_ll": 0.0,
                            "mu": 0.5,
                            "lrt": 0.0,
                            "pval": 1.0,
                            "mu0_ref": 0.5,
                            "rho_pred": float("nan"),
                            "imbalance_direction": "UNTESTED_LOW_COUNT",
                            "context_stratum": (
                                r_list[0].features.fine_stratum_key
                                if len(r_list) == 1
                                else "mixed_region"
                            ),
                            "subcontext": (
                                r_list[0].features.subcontext
                                if len(sub_set) == 1
                                else "mixed_region"
                            ),
                            "l_tract_longer_bp": max(r.features.l_tract_longer_bp for r in r_list),
                            "fallback_triggered": False,
                        }
                    )
            p_vec = np.asarray([rec["pval"] for rec in out_records], dtype=np.float64)
            q_vec = benjamini_hochberg_adjust(p_vec)
            for rec, qv in zip(out_records, q_vec):
                rec["fdr_pval"] = float(qv)

        df_out = pd.DataFrame(out_records)
        if df_out.empty:
            df_out = pd.DataFrame(columns=list(RESULT_COLUMNS))
        else:
            df_out = df_out.loc[:, list(RESULT_COLUMNS)].sort_values(
                by="fdr_pval", ascending=True, kind="mergesort"
            )

        resolved_out.parent.mkdir(parents=True, exist_ok=True)
        df_out.to_csv(resolved_out, sep="\t", header=True, index=False)

        variant_class_counts = collections.Counter(r.features.variant_class for r in all_rows)
        subcontext_counts = collections.Counter(r.features.subcontext for r in all_rows)
        n_q05 = int((df_out["fdr_pval"] <= 0.05).sum()) if not df_out.empty else 0
        n_q10 = int((df_out["fdr_pval"] <= 0.10).sum()) if not df_out.empty else 0

        audit_payload: dict[str, Any] = {
            "schema": SCHEMA_CONTEXT_CALIBRATION_AUDIT_V1,
            "experimental_banner": EXPERIMENTAL_BANNER,
            "utc_completed": datetime.now(UTC).isoformat(),
            "calibration_mode": calibration_mode,
            "fdr_procedure": "conventional_benjamini_hochberg_1995_step_up",
            "mfdr_used": False,
            "mu_polarity_convention": "mu_REF (ref_count / total; < mu0_ref indicates ALT-favored)",
            "inputs": {
                "count_file": str(Path(count_file).resolve()),
                "count_file_sha256": sha256_file(count_file),
                "reference_fasta": str(annotator.reference_path.resolve()),
                "anchor_dispersion_counts": (
                    str(Path(anchor_dispersion_counts).resolve())
                    if anchor_dispersion_counts is not None
                    else None
                ),
                "anchor_dispersion_counts_sha256": (
                    sha256_file(anchor_dispersion_counts)
                    if anchor_dispersion_counts is not None
                    else None
                ),
            },
            "parameters": {
                "min_count": min_count,
                "pseudocount": pseudocount,
                "requested_phased": bool(phased),
                "effective_phased": eff_phased,
                "model": model,
                "region_col": eff_region_col,
                "per_variant": per_variant,
                "fixed_family_fdr": fixed_family_fdr,
            },
            "summary": {
                "input_rows_total": len(all_rows),
                "eligible_rows_ge_min_count": len(elig_rows),
                "tested_regions": len(tested_records),
                "emitted_rows": int(df_out.shape[0]),
                "variant_class_counts": dict(sorted(variant_class_counts.items())),
                "subcontext_counts": dict(sorted(subcontext_counts.items())),
                "discoveries_q_le_0p05": n_q05,
                "discoveries_q_le_0p10": n_q10,
                "min_fdr_pval": (
                    round(float(df_out["fdr_pval"].min()), 8) if not df_out.empty else None
                ),
            },
            "calibration_details": calibration_audit_details,
            "outputs": {
                "results_tsv": str(resolved_out.resolve()),
                "results_tsv_sha256": sha256_file(resolved_out),
            },
        }
        resolved_audit.parent.mkdir(parents=True, exist_ok=True)
        resolved_audit.write_text(
            json.dumps(audit_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        return {
            "results": resolved_out,
            "audit_json": resolved_audit,
            "audit_payload": audit_payload,
            "dataframe": df_out,
        }
    finally:
        annotator.close()


def serialize_features_dict(feat: VariantContextFeatures) -> dict[str, Any]:
    """Return a JSON-serializable dictionary of `VariantContextFeatures`."""
    return asdict(feat)
