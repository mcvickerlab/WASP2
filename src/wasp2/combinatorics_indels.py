"""First-class WASP2 Indel & Joint Combinatorics Pipeline (`--variants {snv, indel, joint}`).

Implements the approved Stage 4.3 WASP2 architecture across all CLI stages:
  1) `wasp2-map make-reads <bam> <vcf> --variants {snv, indel, joint}`
  2) Standard aligner (`bwa mem` or `bowtie2`) on `<prefix>_swapped_alleles_r1/r2.fq`
  3) `wasp2-map filter-remapped <remapped.bam> --json <wasp_data_files.json> -o <wasp_filt.bam>`
  4) `wasp2-count count-variants <wasp_filt.bam> <vcf> --variants {snv, indel, joint}`

Scientific Handoff & Provenance Guarantees:
- Linear-reference alignments (`bwa mem` / `bowtie2`) supply off-target competitor genomic
  windows; final admission and allele assignment are performed on donor & focal-counterfactual
  haplotype paths in Rust (`combinatorics_cli.rs`), never by linear CIGAR/slop heuristics.
- Missing counterfactual query alignments or unenumerated `MAPQ == 0` multi-mappers in
  `remapped.bam` fail closed as `mapper_search_incomplete` (never silently converted to a pass).
- `filter-remapped` embeds `@CO\twasp2_combinatorics_provenance:<json>` in `<wasp_filt.bam>`
  and writes target-specific `WI`/`WA`/`WC`/`WP`/`WS` SAM tags onto original BAM records
  (preserving original sequences and measured Phred qualities unmodified).
- `count-variants` validates the `@CO` provenance header (reference SHA-256, VCF SHA-256,
  sample, constructor, background policy, and variant mode), enforces `<= 1` count per
  original paired-end fragment per target, and deduplicates original fragments across
  co-occurring variants within each genomic `--region` (`--dedup-scope auto` / `per-region`).
"""

from __future__ import annotations

import bisect
import collections
import gzip
import hashlib
import inspect
import json
import math
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import polars as pl
import pysam

from wasp2.alt_projection import AltProjectionIndex, discover_alt_file
from wasp2.cli import info, status, success, warning

SCHEMA_COMBINATORICS_BUNDLE_V1 = "wasp2.combinatorics.bundle.v1"
SCHEMA_COMBINATORICS_AUDIT_V1 = "wasp2.combinatorics.audit.v1"
BAM_HEADER_PROVENANCE_PREFIX = "wasp2_combinatorics_provenance:"

ALLOWED_VARIANT_MODES = ("snv", "indel", "joint")
ALLOWED_INDEL_CONSTRUCTORS = ("twin5p", "shared-footprint")
ALLOWED_BACKGROUND_POLICIES = ("marginalized", "robust-agreement", "maximized")
ALLOWED_ADMISSION_MODES = ("expanded-1b", "common-support-1a")
ALLOWED_DEDUP_SCOPES = ("auto", "per-region", "per-target")
ALLOWED_CAPTURE_SUPPLEMENTS = ("none", "focal-patch", "focal-patch-v2")
DEFAULT_INDEL_CAPTURE_SUPPLEMENT = "focal-patch-v2"

DEFAULT_MAX_INDEL_LEN = 20
MAX_SUPPORTED_INDEL_LEN = 20
DEFAULT_INDEL_INSERT_QUAL = 20
CLUSTER_MERGE_RADIUS_BP = 450
CLUSTER_REF_FLANK_BP = 600
DECOY_PAD_BP = 180
MAX_DECOY_PAIR_SPAN_BP = 1050
TARGET_SELF_DECOY_GUARD_BP = 60
MAX_DECOY_WINDOWS_PER_FRAGMENT = 64
MAX_DECOY_WINDOWS_UNCAPPED_9C1B = 4096
DEFAULT_V7A_REPEAT_COMPLETION = True
_LN_100 = math.log(100.0)
_PHRED_ADD33_TABLE = bytes(min(126, q + 33) for q in range(256))
_PHRED_SUB33_TABLE = bytes(max(0, b - 33) for b in range(256))
_bisect_left = bisect.bisect_left


def _encode_phred_quals(quals: list[int] | tuple[int, ...], *, clamp_93: bool = False) -> str:
    """Fast C-level Phred+33 ASCII encoding, 100% identical to chr(q + 33) loops."""
    if not quals:
        return ""
    try:
        if clamp_93:
            return bytes(quals).translate(_PHRED_ADD33_TABLE).decode("ascii")
        raw = bytes(quals)
        if max(raw) <= 93:
            return raw.translate(_PHRED_ADD33_TABLE).decode("ascii")
    except (TypeError, ValueError):
        pass
    if clamp_93:
        return "".join(chr(min(93, int(q)) + 33) for q in quals)
    return "".join(chr(int(q) + 33) for q in quals)


def _decode_phred_bytes(qual_b: bytes) -> list[int]:
    """Fast C-level Phred+33 ASCII decoding, 100% identical to [b - 33 for b in qual_b]."""
    if not qual_b:
        return []
    if min(qual_b) >= 33:
        return list(qual_b.translate(_PHRED_SUB33_TABLE))
    return [b - 33 for b in qual_b]


def _stage9_flags() -> dict[str, Any]:
    en_9c1a = os.environ.get("WASP2_STAGE9_ENABLE_9C1A", "1") == "1"
    en_9c1b = os.environ.get("WASP2_STAGE9_ENABLE_9C1B", "1") == "1"
    en_9c1c = os.environ.get("WASP2_STAGE9_ENABLE_9C1C", "1") == "1"
    en_9c2 = os.environ.get("WASP2_STAGE9_ENABLE_9C2", "1") == "1"
    en_9c3 = os.environ.get("WASP2_STAGE9_ENABLE_9C3", "1") == "1"
    default_flank = str(CLUSTER_REF_FLANK_BP)
    flank_bp = int(os.environ.get("WASP2_STAGE9_FLANK_BP", default_flank))
    return {
        "en_9c1a": en_9c1a,
        "en_9c1b": en_9c1b,
        "en_9c1c": en_9c1c,
        "en_9c2": en_9c2,
        "en_9c3": en_9c3,
        "flank_bp": flank_bp,
    }


_PHRED_PENALTY_LUT: tuple[float, ...] = tuple(
    math.log(1.0 - (10.0 ** (-max(2, min(60, q)) / 10.0)))
    - math.log((10.0 ** (-max(2, min(60, q)) / 10.0)) / 3.0)
    for q in range(94)
)


def _is_primary_mate_unenumerated_9c1c(rec: pysam.AlignedSegment, sec_cnt: int) -> bool:
    """Stage `9C.1c`: Exact `bwamem_extra.c` (`xa_drop_ratio = 0.80`) + `CE-BWA-4` Phred-tail
    enumeration detector for a mapped primary record `rec` with `sec_cnt` mapped secondary hits."""
    if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
        return False
    if sec_cnt > 64:
        return True
    if rec.has_tag("XA") or rec.has_tag("XB") or (1 <= sec_cnt <= 64):
        return False
    mapq = int(rec.mapping_quality)
    has_as_xs = rec.has_tag("AS") and rec.has_tag("XS")
    if has_as_xs:
        as_v = int(rec.get_tag("AS"))
        xs_v = int(rec.get_tag("XS"))
        if xs_v > 0 and xs_v >= as_v:
            return True
        xa_floor = int(0.80 * as_v)
        if mapq == 0:
            # In `bwamem_extra.c`, `XA:Z:` is omitted ONLY when `0` hits `>= 0.80 * AS` exist
            # (`xs_v < xa_floor`) OR when `> max_XA_hits` hits `>= 0.80 * AS` exist:
            return not (as_v >= 30 and xs_v < xa_floor)
        # `mapq > 0` and `xs_v < as_v` and `!XA`: protect against `CE-BWA-4` where `> 64` hits
        # score `xs_v >= 0.80 * as_v` separated only by low-Phred base(s) costing `< ln(100)` nats!
        if xs_v >= xa_floor:
            diff = as_v - xs_v
            if diff < 5:
                return True
            k_mis_lb = max(1, diff // 5)
            quals = rec.query_qualities
            if quals is None or len(quals) == 0:
                return k_mis_lb <= 2
            min_q = min(int(q) for q in quals)
            if min_q >= 20 and k_mis_lb >= 1:
                return False
            pens = sorted(_PHRED_PENALTY_LUT[min(93, max(0, int(q)))] for q in quals)
            if sum(pens[: min(len(pens), k_mis_lb)]) < _LN_100:
                return True
        return False
    return mapq == 0


RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc_seq(seq: str) -> str:
    """Return reverse complement of a nucleotide string."""
    return seq.translate(RC_TABLE)[::-1]


_LARGE_FILE_SHA256_CACHE: dict[tuple[int, int, int, int, int], str] = {}
_LARGE_SHA256_THRESHOLD_BYTES = 64 * 1024 * 1024


def sha256_file(path: str | Path) -> str:
    """Compute SHA-256 hex digest of a file.
    For multi-GB reference files (`>= 64 MiB`), caches across calls within/across stages
    strictly keyed on kernel `(st_dev, st_ino, st_size, st_mtime_ns, st_ctime_ns)` so any
    modification or replacement invalidates the cache immediately while small files are
    always hashed raw."""
    p = Path(path)
    st = os.stat(p)
    if st.st_size >= _LARGE_SHA256_THRESHOLD_BYTES:
        key = (
            int(st.st_dev),
            int(st.st_ino),
            int(st.st_size),
            int(st.st_mtime_ns),
            int(st.st_ctime_ns),
        )
        hit = _LARGE_FILE_SHA256_CACHE.get(key)
        if hit is not None:
            return hit
        sidecar = (
            Path(tempfile.gettempdir())
            / f"wasp2_ref_sha256_{st.st_dev}_{st.st_ino}_{st.st_size}_{st.st_mtime_ns}_{st.st_ctime_ns}.hex"
        )
        if sidecar.is_file():
            cached_hex = sidecar.read_text(encoding="ascii").strip()
            if len(cached_hex) == 64:
                _LARGE_FILE_SHA256_CACHE[key] = cached_hex
                return cached_hex
        with p.open("rb") as handle:
            hasher = hashlib.sha256()
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                hasher.update(chunk)
            digest = hasher.hexdigest()
        _LARGE_FILE_SHA256_CACHE[key] = digest
        try:
            sidecar.write_text(digest, encoding="ascii")
        except OSError:
            pass
        return digest
    with p.open("rb") as handle:
        hasher = hashlib.sha256()
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            hasher.update(chunk)
        return hasher.hexdigest()


def normalize_variant_mode(variants_mode: str | None) -> str:
    if variants_mode is None:
        return "snv"
    val = variants_mode.strip().lower()
    if val not in ALLOWED_VARIANT_MODES:
        raise ValueError(
            f"Unsupported --variants {variants_mode!r}; expected one of {ALLOWED_VARIANT_MODES}"
        )
    return val


def normalize_constructor(constructor: str | None) -> str:
    if constructor is None:
        return "twin5p"
    val = constructor.strip().lower().replace("_", "-")
    if val not in ALLOWED_INDEL_CONSTRUCTORS:
        raise ValueError(
            f"Unsupported --indel-constructor {constructor!r}; expected one of {ALLOWED_INDEL_CONSTRUCTORS}"
        )
    return val


def normalize_background_policy(policy: str | None) -> str:
    if policy is None:
        return "marginalized"
    val = policy.strip().lower().replace("_", "-")
    if val not in ALLOWED_BACKGROUND_POLICIES:
        raise ValueError(
            f"Unsupported --indel-background-policy {policy!r}; expected one of {ALLOWED_BACKGROUND_POLICIES}"
        )
    return val


def normalize_admission_mode(mode: str | None) -> str:
    if mode is None:
        return "expanded-1b"
    val = mode.strip().lower().replace("_", "-")
    if val not in ALLOWED_ADMISSION_MODES:
        raise ValueError(
            f"Unsupported --admission-mode {mode!r}; expected one of {ALLOWED_ADMISSION_MODES}"
        )
    return val


def normalize_dedup_scope(scope: str | None) -> str:
    if scope is None:
        return "auto"
    val = scope.strip().lower().replace("_", "-")
    if val not in ALLOWED_DEDUP_SCOPES:
        raise ValueError(
            f"Unsupported --dedup-scope {scope!r}; expected one of {ALLOWED_DEDUP_SCOPES}"
        )
    return val


def normalize_capture_supplement(supplement: str | None) -> str:
    if supplement is None:
        return DEFAULT_INDEL_CAPTURE_SUPPLEMENT
    val = supplement.strip().lower().replace("_", "-")
    if val not in ALLOWED_CAPTURE_SUPPLEMENTS:
        raise ValueError(
            f"Unsupported --indel-capture-supplement {supplement!r}; expected one of {ALLOWED_CAPTURE_SUPPLEMENTS}"
        )
    return val


def _open_fastq_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _extract_uncaptured_fastq_for_supplement(
    fq1_path: Path,
    fq2_path: Path,
    skip_qnames: set[str],
    out_r1: Path,
    out_r2: Path,
) -> int:
    written = 0
    with (
        _open_fastq_text(fq1_path) as f1,
        _open_fastq_text(fq2_path) as f2,
        out_r1.open("w", encoding="ascii") as w1,
        out_r2.open("w", encoding="ascii") as w2,
    ):
        while True:
            h1 = f1.readline()
            h2 = f2.readline()
            if not h1 or not h2:
                break
            s1 = f1.readline()
            f1.readline()
            q1 = f1.readline()
            s2 = f2.readline()
            f2.readline()
            q2 = f2.readline()
            toks = (h1[1:] if h1.startswith("@") else h1).split()
            if not toks:
                continue
            qn = toks[0]
            if qn.endswith(("/1", "/2")):
                qn = qn[:-2]
            if qn in skip_qnames:
                continue
            w1.write(f"@{qn}\n{s1.strip().upper()}\n+\n{q1.strip()}\n")
            w2.write(f"@{qn}\n{s2.strip().upper()}\n+\n{q2.strip()}\n")
            written += 1
    return written


def validate_max_indel_len(max_indel_len: int | None) -> int:
    val = DEFAULT_MAX_INDEL_LEN if max_indel_len is None else int(max_indel_len)
    if val < 1 or val > MAX_SUPPORTED_INDEL_LEN:
        raise ValueError(
            f"--max-indel-len must be in 1..={MAX_SUPPORTED_INDEL_LEN} bp (got {val}); "
            ">= 21 bp indels are rejected fail-closed."
        )
    return val


def validate_reference_fasta(reference: str | None) -> tuple[Path, dict[str, int]]:
    if reference is None or not str(reference).strip():
        raise ValueError(
            "--reference <indexed.fa> is required when --variants is 'indel' or 'joint'"
        )
    ref_path = Path(reference).resolve()
    if not ref_path.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {ref_path}")
    fai_path = Path(f"{ref_path}.fai")
    if not fai_path.is_file():
        raise ValueError(f"Reference FASTA index (.fai) required: {fai_path}")
    contig_lengths: dict[str, int] = {}
    for raw in fai_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        cols = line.split("\t")
        if len(cols) >= 2:
            contig_lengths[cols[0]] = int(cols[1])
    if not contig_lengths:
        raise ValueError(f"Empty FASTA index: {fai_path}")
    return ref_path, contig_lengths


def load_masked_snv_positions(
    mask_snvs_bed: str | Path | None,
) -> tuple[Path | None, set[tuple[str, int]]]:
    """Load optional 0-based BED of held-out truth-validating SNPs to IUPAC-mask symmetrically."""
    if mask_snvs_bed is None:
        return None, set()
    p = Path(mask_snvs_bed).resolve()
    if not p.is_file():
        raise FileNotFoundError(f"--mask-snvs-bed file not found: {p}")
    masked: set[tuple[str, int]] = set()
    for raw in p.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith(("#", "track", "browser")):
            continue
        cols = line.split("\t")
        if len(cols) < 3:
            raise ValueError(f"Malformed BED row in {p}: {raw!r}")
        ch, lo0, hi0 = cols[0], int(cols[1]), int(cols[2])
        for pos0 in range(lo0, hi0):
            masked.add((ch, pos0))
    return p, masked


def predict_observed_alt_fraction(true_theta: float, eta: float) -> float:
    """Forward capture-ratio observation model: `p_obs = (eta * theta) / ((1 - theta) + eta * theta)`."""
    if not (0.0 <= true_theta <= 1.0):
        raise ValueError(f"true_theta must be in [0, 1], got {true_theta}")
    if eta <= 0.0:
        raise ValueError(f"eta must be > 0, got {eta}")
    if true_theta == 0.0:
        return 0.0
    if true_theta == 1.0:
        return 1.0
    return (eta * true_theta) / ((1.0 - true_theta) + eta * true_theta)


def invert_observed_alt_fraction(p_obs: float, eta: float) -> float:
    """Inverse capture-ratio estimator: `theta_hat = p_obs / (p_obs + eta * (1 - p_obs))`."""
    if not (0.0 <= p_obs <= 1.0):
        raise ValueError(f"p_obs must be in [0, 1], got {p_obs}")
    if eta <= 0.0:
        raise ValueError(f"eta must be > 0, got {eta}")
    if p_obs == 0.0:
        return 0.0
    if p_obs == 1.0:
        return 1.0
    return p_obs / (p_obs + eta * (1.0 - p_obs))


def left_normalize_biallelic(
    ref_fasta: pysam.FastaFile,
    chrom: str,
    pos0: int,
    ref: str,
    alt: str,
) -> tuple[int, str, str]:
    """Left-normalize a biallelic variant (`Tan et al., 2015 vt normalize` algorithm)."""
    r = ref.upper()
    a = alt.upper()
    p = pos0
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r = r[:-1]
        a = a[:-1]
    while (not r or not a) or (len(r) > 1 and len(a) > 1 and r[-1] == a[-1]):
        if p == 0:
            break
        prev_base = ref_fasta.fetch(chrom, p - 1, p).upper()
        if not prev_base:
            break
        r = prev_base + r
        a = prev_base + a
        p -= 1
        while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
            r = r[:-1]
            a = a[:-1]
        if r[-1] != a[-1]:
            break
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        r = r[1:]
        a = a[1:]
        p += 1
    return p, r, a


def classify_repeat_subcontext(
    ref_fasta: pysam.FastaFile,
    chrom: str,
    contig_len: int,
    norm_pos0: int,
    norm_ref: str,
    norm_alt: str,
) -> str:
    """Classify canonical indel into `'repeat'` (tandem motif repeat >= 2 copies) vs `'nonrepeat'`."""
    ins_or_del = norm_alt[1:] if len(norm_alt) > len(norm_ref) else norm_ref[1:]
    d = len(ins_or_del)
    if d == 0:
        return "nonrepeat"
    unit = ins_or_del
    for ulen in range(1, d + 1):
        if d % ulen == 0 and ins_or_del == ins_or_del[:ulen] * (d // ulen):
            unit = ins_or_del[:ulen]
            break
    ulen = len(unit)
    anchor_end0 = norm_pos0 + len(norm_ref)
    flank_right = ref_fasta.fetch(
        chrom, norm_pos0 + 1, min(contig_len, anchor_end0 + max(24, 3 * d))
    ).upper()
    copies = 0
    idx = 0
    while idx + ulen <= len(flank_right) and flank_right[idx : idx + ulen] == unit:
        copies += 1
        idx += ulen
    if copies >= 1 and len(norm_alt) > len(norm_ref):
        return "repeat"
    if copies >= 2 and len(norm_ref) > len(norm_alt):
        return "repeat"
    if d >= 2 * ulen:
        return "repeat"
    return "nonrepeat"


def _indexed_window_expand_and_slice(
    clean_sites: list[dict[str, Any]],
    merged_spans: list[list[int]] | list[tuple[int, int]],
    contig_len: int,
    eff_flank_bp: int,
) -> list[tuple[int, int, list[dict[str, Any]]]]:
    """O(N + M log(N/M) + K) prefix-max s_hi + bisect sweep-line equivalent to double linear scan.

    Preserves 100% bitwise-identical (win_lo0, win_hi0, in_win) outputs across all pos0-sorted
    clean_sites, including variable-length deletions spanning downstream SNVs and chained
    boundary-straddling deletions at win_hi0.
    """
    n_sites = len(clean_sites)
    if n_sites == 0 or not merged_spans:
        return [
            (max(0, sp_lo - eff_flank_bp), min(contig_len, sp_hi + eff_flank_bp), [])
            for sp_lo, sp_hi in merged_spans
        ]

    pos0_arr: list[int] = [0] * n_sites
    end0_arr: list[int] = [0] * n_sites
    pref_max_end0: list[int] = [0] * n_sites
    running_max = -1
    for idx, s in enumerate(clean_sites):
        s_lo = int(s["pos0"])
        s_hi = s_lo + len(str(s["alleles"][0]))
        pos0_arr[idx] = s_lo
        end0_arr[idx] = s_hi
        if s_hi > running_max:
            running_max = s_hi
        pref_max_end0[idx] = running_max

    results: list[tuple[int, int, list[dict[str, Any]]]] = []
    mono_pref_idx = 0
    mono_pos_idx = 0
    prev_win_lo0_init = -1
    prev_win_lo0 = -1

    b_left = bisect.bisect_left
    b_right = bisect.bisect_right

    for sp_lo, sp_hi in merged_spans:
        win_lo0_init = max(0, sp_lo - eff_flank_bp)
        win_hi0 = min(contig_len, sp_hi + eff_flank_bp)

        pref_lo_hint = mono_pref_idx if win_lo0_init >= prev_win_lo0_init else 0
        i_lo = b_right(pref_max_end0, win_lo0_init, pref_lo_hint)
        mono_pref_idx = i_lo
        prev_win_lo0_init = win_lo0_init

        win_lo0 = win_lo0_init
        if i_lo < n_sites and pos0_arr[i_lo] < win_lo0:
            win_lo0 = pos0_arr[i_lo]

        search_lo = i_lo if win_hi0 >= win_lo0_init else 0
        while True:
            i_hi = b_right(pref_max_end0, win_hi0, search_lo)
            if i_hi < n_sites and pos0_arr[i_hi] < win_hi0:
                win_hi0 = end0_arr[i_hi]
                search_lo = i_hi + 1
            else:
                break

        pos_lo_hint = mono_pos_idx if win_lo0 >= prev_win_lo0 else 0
        left_idx = b_left(pos0_arr, win_lo0, pos_lo_hint)
        mono_pos_idx = left_idx
        prev_win_lo0 = win_lo0

        right_bound = b_right(pos0_arr, win_hi0, left_idx)
        in_win = [clean_sites[i] for i in range(left_idx, right_bound) if end0_arr[i] <= win_hi0]
        results.append((win_lo0, win_hi0, in_win))

    return results


def parse_vcf_for_combinatorics(
    *,
    variant_file: str | Path,
    ref_path: Path,
    contig_lengths: dict[str, int],
    selected_sample: str | None,
    max_indel_len: int,
    variants_mode: str,
    masked_snv_positions: set[tuple[str, int]] | None = None,
    require_phased: bool = False,
) -> dict[str, Any]:
    """Parse donor VCF into focal indel targets, clusters (with neighbor SNPs/indels), and pure SNVs."""
    masked_set = masked_snv_positions or set()
    vf = pysam.VariantFile(str(variant_file))
    vcf_samples = list(vf.header.samples)
    if not vcf_samples:
        raise ValueError(f"Variant file has no sample columns: {variant_file}")
    if selected_sample is None:
        if len(vcf_samples) != 1:
            raise ValueError(
                f"--samples is required when VCF contains multiple samples ({len(vcf_samples)} found)"
            )
        sample = vcf_samples[0]
    else:
        if selected_sample not in vcf_samples:
            raise ValueError(
                f"Sample {selected_sample!r} not found in VCF samples: {vcf_samples[:5]}"
            )
        sample = selected_sample

    fasta = pysam.FastaFile(str(ref_path))
    donor_sites_by_chrom: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    focal_indels: list[dict[str, Any]] = []
    excluded_indels: list[dict[str, Any]] = []
    all_phased_het_snvs: list[dict[str, Any]] = []
    gt_max_indel_intervals: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    seen_vcf_chroms: dict[str, None] = {}
    matched_any_contig = False

    for rec in vf.fetch():
        chrom = str(rec.chrom)
        seen_vcf_chroms.setdefault(chrom, None)
        if chrom not in contig_lengths:
            continue
        matched_any_contig = True
        srec = rec.samples[sample]
        gt = srec.get("GT")
        if gt is None or len(gt) != 2 or gt[0] is None or gt[1] is None:
            continue
        g0, g1 = int(gt[0]), int(gt[1])
        if g0 == 0 and g1 == 0:
            continue

        alleles = [str(a).upper() for a in (rec.alleles or ()) if a is not None]
        if len(alleles) < 2 or g0 >= len(alleles) or g1 >= len(alleles):
            continue
        if any("*" in a or "<" in a or "[" in a or "]" in a for a in alleles):
            continue

        pos1 = int(rec.pos)
        pos0 = pos1 - 1
        ref_al = alleles[0]
        al0 = alleles[g0]
        al1 = alleles[g1]
        is_phased = bool(srec.phased)
        raw_gt_sep = "|" if is_phased else "/"
        raw_gt = f"{g0}{raw_gt_sep}{g1}"
        ps_val = srec.get("PS")
        ps_opt: int | None = None
        if is_phased:
            ps_opt = int(ps_val) if isinstance(ps_val, int) and ps_val >= 0 else 1

        is_snv = len(ref_al) == 1 and len(al0) == 1 and len(al1) == 1
        max_delta = max(abs(len(al0) - len(ref_al)), abs(len(al1) - len(ref_al)))

        if max_delta > max_indel_len:
            gt_max_indel_intervals[chrom].append((max(0, pos0 - 8), pos0 + len(ref_al) + 8))
            if g0 != g1 and not is_snv:
                excluded_indels.append(
                    {
                        "chrom": chrom,
                        "pos": pos1,
                        "ref": ref_al,
                        "alt": ",".join(alleles[1:]),
                        "GT": raw_gt,
                        "indel_len": max_delta,
                        "disposition": f"outside_scope:indel_len_gt_{max_indel_len}bp",
                    }
                )
            continue

        is_masked = is_snv and ((chrom, pos0) in masked_set)
        # A neighboring heterozygote can influence a focal indel even in indel-only mode.
        if require_phased and g0 != g1 and not is_phased and not is_masked:
            fasta.close()
            vf.close()
            raise ValueError(
                f"--phased requires phased heterozygotes. Found {raw_gt} at "
                f"{chrom}:{pos1} for sample {sample}. Omit --phased for automatic handling."
            )
        if (
            variants_mode == "joint"
            and g0 != g1
            and is_snv
            and not is_phased
            and len(alleles) == 2
            and {g0, g1} == {0, 1}
            and not is_masked
        ):
            fasta.close()
            vf.close()
            raise ValueError(
                "--variants joint requires phased heterozygous SNVs (0|1 or 1|0). "
                f"Found unphased {raw_gt} at {chrom}:{pos1} for sample {sample}. "
                "Phase the VCF first, or run --variants snv and --variants indel separately."
            )
        is_biallelic_phased_snv = (
            g0 != g1 and is_snv and is_phased and len(alleles) == 2 and {g0, g1} == {0, 1}
        )
        lid_snv = f"{chrom}:{pos1}:{ref_al}:{alleles[1]}" if is_biallelic_phased_snv else ""

        site_entry: dict[str, Any] = {
            "chrom": chrom,
            "pos0": pos0,
            "pos1": pos1,
            "alleles": alleles,
            "gt0": g0,
            "gt1": g1,
            "is_phased": is_phased,
            "ps_opt": ps_opt if is_phased else None,
            "raw_gt": raw_gt,
            "is_snv": is_snv,
            "is_biallelic_phased_snv": is_biallelic_phased_snv,
            "is_masked_marker": is_masked,
            "is_focal_indel": False,
            "locus_id": lid_snv,
        }

        if g0 != g1 and is_snv:
            if variants_mode == "joint" and is_biallelic_phased_snv and not is_masked:
                all_phased_het_snvs.append(
                    {
                        "locus_id": lid_snv,
                        "chrom": chrom,
                        "pos0": pos0,
                        "pos1": pos1,
                        "ref": ref_al,
                        "alt": alleles[1],
                        "raw_gt": raw_gt,
                    }
                )
            donor_sites_by_chrom[chrom].append(site_entry)
            continue

        if g0 == g1:
            donor_sites_by_chrom[chrom].append(site_entry)
            continue

        if len(alleles) == 2 and {g0, g1} == {0, 1} and max_delta >= 1:
            np0, nref, nalt = left_normalize_biallelic(fasta, chrom, pos0, ref_al, alleles[1])
            canon_len = abs(len(nalt) - len(nref))
            if canon_len < 1 or canon_len > max_indel_len:
                excluded_indels.append(
                    {
                        "chrom": chrom,
                        "pos": pos1,
                        "ref": ref_al,
                        "alt": alleles[1],
                        "GT": raw_gt,
                        "indel_len": canon_len,
                        "disposition": "outside_scope:canonical_indel_len_out_of_range",
                    }
                )
                continue
            subctx = classify_repeat_subcontext(
                fasta, chrom, contig_lengths[chrom], np0, nref, nalt
            )
            lid = f"{chrom}:{pos1}:{ref_al}:{alleles[1]}"
            site_entry["is_focal_indel"] = True
            site_entry["locus_id"] = lid
            donor_sites_by_chrom[chrom].append(site_entry)
            focal_indels.append(
                {
                    "locus_id": lid,
                    "chrom": chrom,
                    "pos0": pos0,
                    "pos1": pos1,
                    "ref": ref_al,
                    "alt": alleles[1],
                    "GT": raw_gt,
                    "canonical_pos0": np0,
                    "canonical_ref": nref,
                    "canonical_alt": nalt,
                    "indel_len": canon_len,
                    "direction": "insertion" if len(nalt) > len(nref) else "deletion",
                    "subcontext": subctx,
                    "overlap_lo0": min(pos0, np0),
                    "overlap_hi0": max(pos0 + len(ref_al), np0 + len(nref)),
                }
            )
        else:
            donor_sites_by_chrom[chrom].append(site_entry)
            reason = (
                "excluded:multiallelic_indel_kept_as_background"
                if ({g0, g1} != {0, 1} or len(alleles) > 2)
                else "excluded:unphased_indel_kept_as_background"
            )
            excluded_indels.append(
                {
                    "chrom": chrom,
                    "pos": pos1,
                    "ref": ref_al,
                    "alt": ",".join(alleles[1:]),
                    "GT": raw_gt,
                    "indel_len": max_delta,
                    "disposition": reason,
                }
            )

    clusters: list[dict[str, Any]] = []
    cluster_focal_snvs: dict[str, dict[str, Any]] = {}
    dropped_focal_lids: set[str] = set()

    for chrom, raw_sites in donor_sites_by_chrom.items():
        raw_sites.sort(key=lambda s: (int(s["pos0"]), len(str(s["alleles"][0]))))
        clean_sites: list[dict[str, Any]] = []
        cursor0 = 0
        for s in raw_sites:
            s_lo = int(s["pos0"])
            s_hi = s_lo + len(str(s["alleles"][0]))
            if s_lo < cursor0:
                if s["is_focal_indel"] and clean_sites and not clean_sites[-1]["is_focal_indel"]:
                    clean_sites.pop()
                else:
                    if s["is_focal_indel"]:
                        dropped_focal_lids.add(str(s["locus_id"]))
                        excluded_indels.append(
                            {
                                "chrom": chrom,
                                "pos": s["pos1"],
                                "ref": s["alleles"][0],
                                "alt": ",".join(s["alleles"][1:]),
                                "GT": s["raw_gt"],
                                "indel_len": 0,
                                "disposition": "excluded:overlapping_reference_alleles",
                            }
                        )
                    continue
            clean_sites.append(s)
            cursor0 = s_hi

        focal_in_chrom = [s for s in clean_sites if s["is_focal_indel"]]
        if not focal_in_chrom:
            continue

        contig_len = contig_lengths[chrom]
        merged_spans: list[list[int]] = []
        for fs in focal_in_chrom:
            lo = max(0, int(fs["pos0"]) - CLUSTER_MERGE_RADIUS_BP)
            hi = min(
                contig_len,
                int(fs["pos0"]) + len(str(fs["alleles"][0])) + CLUSTER_MERGE_RADIUS_BP,
            )
            if not merged_spans or lo > merged_spans[-1][1]:
                merged_spans.append([lo, hi])
            else:
                merged_spans[-1][1] = max(merged_spans[-1][1], hi)

        eff_flank_bp = int(_stage9_flags()["flank_bp"])
        indexed_windows = _indexed_window_expand_and_slice(
            clean_sites, merged_spans, contig_len, eff_flank_bp
        )
        for (sp_lo, sp_hi), (win_lo0, win_hi0, in_win) in zip(merged_spans, indexed_windows):

            def _is_owned_by_span(
                site_obj: dict[str, Any], _sp_lo: int = sp_lo, _sp_hi: int = sp_hi
            ) -> bool:
                return (
                    bool(site_obj["is_focal_indel"])
                    and int(site_obj["pos0"]) >= _sp_lo
                    and int(site_obj["pos0"]) + len(str(site_obj["alleles"][0])) <= _sp_hi
                )

            unphased_owned = [s for s in in_win if _is_owned_by_span(s) and s["ps_opt"] is None]
            max_unphased_bg = max(0, 8 - max(0, len(unphased_owned) - 1))
            het_bg = [s for s in in_win if not _is_owned_by_span(s) and s["gt0"] != s["gt1"]]
            unphased_bg = [s for s in het_bg if s["ps_opt"] is None and not s["is_masked_marker"]]
            if len(unphased_bg) > max_unphased_bg:
                sp_mid = (sp_lo + sp_hi) // 2
                unphased_sorted = sorted(unphased_bg, key=lambda x: abs(int(x["pos0"]) - sp_mid))
                keep_unphased = {id(x) for x in unphased_sorted[:max_unphased_bg]}
                capped_in_win: list[dict[str, Any]] = []
                for s in in_win:
                    if (
                        s["ps_opt"] is not None
                        or s["is_masked_marker"]
                        or id(s) in keep_unphased
                        or _is_owned_by_span(s)
                    ):
                        capped_in_win.append(s)
                    elif s["is_snv"] and len(s["alleles"]) == 2:
                        capped_in_win.append({**s, "is_masked_marker": True})
                in_win = capped_in_win

            owned_focal_indels = [s for s in in_win if _is_owned_by_span(s)]
            if not owned_focal_indels:
                continue

            cid = f"{chrom}_{win_lo0}_{win_hi0}"
            ref_slice = ""

            # In `joint` mode, co-occurring phased biallelic SNVs with >= 24 bp inner flank inside
            # `[win_lo0 + 24, win_hi0 - 24]` are evaluated as target-specific focal targets too!
            rust_sites = []
            focal_lids_all: list[str] = []
            for s in in_win:
                is_joint_focal_snv = (
                    variants_mode == "joint"
                    and bool(s["is_biallelic_phased_snv"])
                    and not bool(s["is_masked_marker"])
                    and (win_lo0 + 24 <= int(s["pos0"]) <= win_hi0 - 25)
                )
                is_focal = _is_owned_by_span(s) or is_joint_focal_snv
                if is_joint_focal_snv:
                    cluster_focal_snvs[str(s["locus_id"])] = {
                        "locus_id": str(s["locus_id"]),
                        "chrom": chrom,
                        "pos0": int(s["pos0"]),
                        "pos1": int(s["pos1"]),
                        "ref": str(s["alleles"][0]),
                        "alt": str(s["alleles"][1]),
                        "GT": str(s["raw_gt"]),
                    }
                if is_focal:
                    focal_lids_all.append(str(s["locus_id"]))
                rust_sites.append(
                    (
                        int(s["pos0"]),
                        list(s["alleles"]),
                        int(s["gt0"]),
                        int(s["gt1"]),
                        int(s["ps_opt"]) if s["ps_opt"] is not None else None,
                        is_focal,
                        bool(s["is_masked_marker"]),
                        str(s["locus_id"]),
                    )
                )

            from wasp2.indel_capture_supplement import _compute_homologous_envelope_bounds

            env_bounds = [
                _compute_homologous_envelope_bounds(
                    fasta,
                    chrom,
                    contig_len,
                    int(s["pos0"]),
                    str(s["alleles"][0]),
                    str(s["alleles"][1]),
                )
                for s in owned_focal_indels
                if len(s["alleles"]) >= 2
            ]
            f_lo = (
                min(b[0] for b in env_bounds)
                if env_bounds
                else min(int(s["pos0"]) for s in owned_focal_indels)
            )
            f_hi = (
                max(b[1] for b in env_bounds)
                if env_bounds
                else max(int(s["pos0"]) + len(str(s["alleles"][0])) for s in owned_focal_indels)
            )
            clusters.append(
                {
                    "cluster_id": cid,
                    "chrom": chrom,
                    "window_start0": win_lo0,
                    "window_end0": win_hi0,
                    "capture_lo0": max(0, f_lo - 20),
                    "capture_hi0": min(contig_len, f_hi + 20),
                    "full_reference": ref_slice,
                    "sites": rust_sites,
                    "focal_locus_ids": focal_lids_all,
                }
            )

    if dropped_focal_lids:
        focal_indels = [f for f in focal_indels if f["locus_id"] not in dropped_focal_lids]

    if clusters:
        try:
            import wasp2_rust as _wr_fa

            if hasattr(_wr_fa, "fetch_fasta_windows_batch_py"):
                win_seqs = _wr_fa.fetch_fasta_windows_batch_py(
                    str(ref_path),
                    [
                        (str(cl["chrom"]), int(cl["window_start0"]), int(cl["window_end0"]))
                        for cl in clusters
                    ],
                )
                for cl, ws in zip(clusters, win_seqs):
                    cl["full_reference"] = ws
            else:
                for cl in clusters:
                    cl["full_reference"] = fasta.fetch(
                        str(cl["chrom"]), int(cl["window_start0"]), int(cl["window_end0"])
                    ).upper()
        except Exception:
            for cl in clusters:
                cl["full_reference"] = fasta.fetch(
                    str(cl["chrom"]), int(cl["window_start0"]), int(cl["window_end0"])
                ).upper()

    fasta.close()
    vf.close()
    if seen_vcf_chroms and not matched_any_contig:
        from wasp2.contigs import validate_contig_overlap

        validate_contig_overlap(
            f"reference FASTA ({ref_path.name})",
            contig_lengths.keys(),
            f"variant file ({Path(variant_file).name})",
            seen_vcf_chroms.keys(),
        )
    return {
        "sample": sample,
        "focal_indels": focal_indels,
        "cluster_focal_snvs": cluster_focal_snvs,
        "excluded_indels": excluded_indels,
        "phased_het_snvs": all_phased_het_snvs,
        "clusters": clusters,
        "gt_max_indel_intervals": dict(gt_max_indel_intervals),
    }


def _interval_overlaps_sorted(
    intervals: list[tuple[int, int, int]],
    q_lo0: int,
    q_hi0: int,
) -> list[int]:
    if not intervals or q_hi0 <= q_lo0:
        return []
    pos = _bisect_left(intervals, (q_lo0, -1, -1))
    hits: list[int] = []
    i = pos - 4 if pos > 4 else 0
    while i > 0 and intervals[i - 1][1] > q_lo0:
        i -= 1
    n_ivs = len(intervals)
    while i < n_ivs:
        iv = intervals[i]
        if iv[0] >= q_hi0:
            break
        if iv[1] > q_lo0:
            hits.append(iv[2])
        i += 1
    return hits


def _has_interval_overlap_sorted(
    intervals: list[tuple[int, int, int]] | None,
    q_lo0: int,
    q_hi0: int,
) -> bool:
    """Boolean-only equivalent of `bool(_interval_overlaps_sorted(intervals, q_lo0, q_hi0))`."""
    if not intervals or q_hi0 <= q_lo0:
        return False
    pos = _bisect_left(intervals, (q_lo0, -1, -1))
    i = pos - 4 if pos > 4 else 0
    while i > 0 and intervals[i - 1][1] > q_lo0:
        i -= 1
    n_ivs = len(intervals)
    while i < n_ivs:
        iv = intervals[i]
        if iv[0] >= q_hi0:
            return False
        if iv[1] > q_lo0:
            return True
        i += 1
    return False


def _emit_decoy_if_offtarget(
    out: list[tuple[str, int, int]],
    ch: str,
    raw_lo: int,
    raw_hi: int,
    span_lo: int,
    span_hi: int,
    has_cl: bool,
    cl_ch: str,
    win_lo0: int,
    win_hi0: int,
    guard_lo0: int,
    guard_hi0: int,
    en_9c1b: bool,
    is_paired_span: bool = False,
) -> None:
    if has_cl and ch == cl_ch:
        if en_9c1b:
            if raw_lo >= win_lo0 and raw_hi <= win_hi0:
                return
            if raw_hi <= guard_lo0:
                limit_hi = guard_lo0 - DECOY_PAD_BP
                if limit_hi < 0:
                    limit_hi = 0
                if limit_hi < span_hi:
                    span_hi = limit_hi
            elif raw_lo >= guard_hi0:
                limit_lo = guard_hi0 + DECOY_PAD_BP
                if limit_lo > span_lo:
                    span_lo = limit_lo
            else:
                return
        else:
            if not is_paired_span and raw_lo >= win_lo0 and raw_hi <= win_hi0:
                return
            if raw_hi <= guard_lo0:
                limit_hi = guard_lo0 - DECOY_PAD_BP
                if limit_hi < 0:
                    limit_hi = 0
                cap_hi = limit_hi if span_lo < limit_hi else raw_hi
                if cap_hi < span_hi:
                    span_hi = cap_hi
            elif raw_lo >= guard_hi0:
                limit_lo = guard_hi0 + DECOY_PAD_BP
                cap_lo = limit_lo if span_hi > limit_lo else raw_lo
                if cap_lo > span_lo:
                    span_lo = cap_lo
            else:
                return
    if span_hi > span_lo:
        lo_clamped = span_lo if span_lo > 0 else 0
        hi_clamped = span_hi if span_hi > span_lo + 1 else span_lo + 1
        out.append((ch, lo_clamped, hi_clamped))


def _extract_bam_decoy_intervals(
    rec: pysam.AlignedSegment,
    cl: dict[str, Any] | None = None,
    *,
    en_9c1b: bool | None = None,
) -> list[tuple[str, int, int]]:
    """Extract off-target pair-spanning genomic decoy intervals from `rec` (including `XA`/`SA`),
    ensuring long-insert pairs (`<= 1,050 bp` outer span) stay on a single merged decoy window
    while never overlapping the target focal indel locus `[capture_lo0 - 60, capture_hi0 + 60]`."""
    out: list[tuple[str, int, int]] = []
    has_cl = cl is not None
    if has_cl:
        cl_ch = str(cl["chrom"])
        win_lo0 = int(cl["window_start0"])
        win_hi0 = int(cl["window_end0"])
        guard_lo0 = max(0, int(cl["capture_lo0"]) - TARGET_SELF_DECOY_GUARD_BP)
        guard_hi0 = int(cl["capture_hi0"]) + TARGET_SELF_DECOY_GUARD_BP
    else:
        cl_ch = ""
        win_lo0 = -1
        win_hi0 = -1
        guard_lo0 = -1
        guard_hi0 = -1

    eff_9c1b = bool(_stage9_flags()["en_9c1b"]) if en_9c1b is None else en_9c1b

    qlen_raw = rec.infer_query_length() or rec.query_length or 100
    qlen = int(qlen_raw) if qlen_raw > 100 else 100
    if not rec.is_unmapped:
        ref_name = rec.reference_name
        if ref_name is not None:
            ch_r = str(ref_name)
            r0 = int(rec.reference_start)
            ref_end = rec.reference_end
            r1 = int(ref_end) if ref_end is not None else (r0 + qlen)
            if r1 <= r0:
                r1 = r0 + 1
            if (
                not rec.is_secondary
                and not rec.is_supplementary
                and rec.is_paired
                and not rec.mate_is_unmapped
                and rec.next_reference_name == ref_name
            ):
                m0_raw = rec.next_reference_start
                if (
                    m0_raw is not None
                    and m0_raw >= 0
                    and abs(m0_raw - r0) <= MAX_DECOY_PAIR_SPAN_BP
                ):
                    p_lo = r0 if r0 < m0_raw else m0_raw
                    m_end = m0_raw + qlen
                    p_hi = r1 if r1 > m_end else m_end
                    _emit_decoy_if_offtarget(
                        out,
                        ch_r,
                        p_lo,
                        p_hi,
                        p_lo,
                        p_hi,
                        has_cl,
                        cl_ch,
                        win_lo0,
                        win_hi0,
                        guard_lo0,
                        guard_hi0,
                        eff_9c1b,
                        True,
                    )
                else:
                    if rec.is_reverse:
                        s_lo = r1 - MAX_DECOY_PAIR_SPAN_BP
                        _emit_decoy_if_offtarget(
                            out,
                            ch_r,
                            r0,
                            r1,
                            s_lo if s_lo > 0 else 0,
                            r1,
                            has_cl,
                            cl_ch,
                            win_lo0,
                            win_hi0,
                            guard_lo0,
                            guard_hi0,
                            eff_9c1b,
                        )
                    else:
                        s_hi = r0 + MAX_DECOY_PAIR_SPAN_BP
                        _emit_decoy_if_offtarget(
                            out,
                            ch_r,
                            r0,
                            r1,
                            r0,
                            r1 if r1 > s_hi else s_hi,
                            has_cl,
                            cl_ch,
                            win_lo0,
                            win_hi0,
                            guard_lo0,
                            guard_hi0,
                            eff_9c1b,
                        )
            else:
                if rec.is_reverse:
                    s_lo = r1 - MAX_DECOY_PAIR_SPAN_BP
                    _emit_decoy_if_offtarget(
                        out,
                        ch_r,
                        r0,
                        r1,
                        s_lo if s_lo > 0 else 0,
                        r1,
                        has_cl,
                        cl_ch,
                        win_lo0,
                        win_hi0,
                        guard_lo0,
                        guard_hi0,
                        eff_9c1b,
                    )
                else:
                    s_hi = r0 + MAX_DECOY_PAIR_SPAN_BP
                    _emit_decoy_if_offtarget(
                        out,
                        ch_r,
                        r0,
                        r1,
                        r0,
                        r1 if r1 > s_hi else s_hi,
                        has_cl,
                        cl_ch,
                        win_lo0,
                        win_hi0,
                        guard_lo0,
                        guard_hi0,
                        eff_9c1b,
                    )

    try:
        xa_tag = rec.get_tag("XA")
    except KeyError:
        xa_tag = None
    if xa_tag is not None:
        for token in str(xa_tag).split(";"):
            if not token:
                continue
            parts = token.split(",")
            if len(parts) >= 2:
                ch = parts[0]
                p_field = parts[1]
                is_xa_rev = p_field.startswith("-")
                pos_raw = p_field.lstrip("+-")
                if pos_raw.isdigit():
                    p0 = int(pos_raw) - 1
                    if p0 < 0:
                        p0 = 0
                    p1 = p0 + qlen
                    if is_xa_rev:
                        s_lo = p1 - MAX_DECOY_PAIR_SPAN_BP
                        _emit_decoy_if_offtarget(
                            out,
                            ch,
                            p0,
                            p1,
                            s_lo if s_lo > 0 else 0,
                            p1,
                            has_cl,
                            cl_ch,
                            win_lo0,
                            win_hi0,
                            guard_lo0,
                            guard_hi0,
                            eff_9c1b,
                        )
                    else:
                        _emit_decoy_if_offtarget(
                            out,
                            ch,
                            p0,
                            p1,
                            p0,
                            p0 + MAX_DECOY_PAIR_SPAN_BP,
                            has_cl,
                            cl_ch,
                            win_lo0,
                            win_hi0,
                            guard_lo0,
                            guard_hi0,
                            eff_9c1b,
                        )
    try:
        sa_tag = rec.get_tag("SA")
    except KeyError:
        sa_tag = None
    if sa_tag is not None:
        for token in str(sa_tag).split(";"):
            if not token:
                continue
            parts = token.split(",")
            if len(parts) >= 2 and parts[1].isdigit():
                ch = parts[0]
                is_sa_rev = len(parts) >= 3 and parts[2] == "-"
                p0 = int(parts[1]) - 1
                if p0 < 0:
                    p0 = 0
                p1 = p0 + qlen
                if is_sa_rev:
                    s_lo = p1 - MAX_DECOY_PAIR_SPAN_BP
                    _emit_decoy_if_offtarget(
                        out,
                        ch,
                        p0,
                        p1,
                        s_lo if s_lo > 0 else 0,
                        p1,
                        has_cl,
                        cl_ch,
                        win_lo0,
                        win_hi0,
                        guard_lo0,
                        guard_hi0,
                        eff_9c1b,
                    )
                else:
                    _emit_decoy_if_offtarget(
                        out,
                        ch,
                        p0,
                        p1,
                        p0,
                        p0 + MAX_DECOY_PAIR_SPAN_BP,
                        has_cl,
                        cl_ch,
                        win_lo0,
                        win_hi0,
                        guard_lo0,
                        guard_hi0,
                        eff_9c1b,
                    )
    return out


def _record_has_unenumerated_multimapping(rec: pysam.AlignedSegment) -> bool:
    """Detect when a linear aligner suppressed multi-mapping paralogs (`8R.2d`:
    `MAPQ == 0 && !XA` OR exact `XS >= AS > 0 && !XA`)."""
    if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
        return False
    if rec.has_tag("XA"):
        return False
    mapq = int(rec.mapping_quality)
    if mapq == 0:
        return True
    if rec.has_tag("AS") and rec.has_tag("XS"):
        as_v = int(rec.get_tag("AS"))
        xs_v = int(rec.get_tag("XS"))
        if xs_v > 0 and xs_v >= as_v:
            return True
    return False


def _aligned_exon_blocks_with_clips(
    rec: pysam.AlignedSegment,
    cigar: list[tuple[int, int]] | None = None,
) -> tuple[list[tuple[int, int]], bool]:
    """Return aligned reference exon blocks (excluding CIGAR N introns) and whether CIGAR N is present."""
    if cigar is None:
        cigar = rec.cigartuples or []
    r0 = int(rec.reference_start)
    if not cigar:
        ref_end = rec.reference_end
        r1 = int(ref_end) if ref_end is not None else (r0 + max(1, rec.query_length))
        return ([(r0, r1)], False)
    if len(cigar) == 1:
        op0, len0 = cigar[0]
        if op0 == 0 or op0 == 7 or op0 == 8 or op0 == 2:
            return ([(r0, r0 + int(len0))], False)

    blocks: list[tuple[int, int]] = []
    cur_pos = r0
    blk_start: int | None = None
    has_cigar_n = False
    for op, length in cigar:
        if op == 0 or op == 2 or op == 7 or op == 8:
            if blk_start is None:
                blk_start = cur_pos
            cur_pos += length
        elif op == 3:
            has_cigar_n = True
            if blk_start is not None and cur_pos > blk_start:
                blocks.append((blk_start, cur_pos))
            blk_start = None
            cur_pos += length
    if blk_start is not None and cur_pos > blk_start:
        blocks.append((blk_start, cur_pos))
    if not blocks:
        ref_end = rec.reference_end
        r1 = int(ref_end) if ref_end is not None else (r0 + max(1, rec.query_length))
        blocks = [(r0, r1)]

    left_clip = cigar[0][1] if cigar[0][0] == 4 else 0
    right_clip = cigar[-1][1] if cigar[-1][0] == 4 else 0
    if left_clip > 0:
        b0, b1 = blocks[0]
        blocks[0] = (b0 - left_clip if b0 > left_clip else 0, b1)
    if right_clip > 0:
        b0, b1 = blocks[-1]
        blocks[-1] = (b0, b1 + right_clip)
    return (blocks, has_cigar_n)


def _detect_bam_is_paired(bam_path: Path) -> bool:
    """Detect whether a BAM file contains paired-end or single-end primary reads."""
    with pysam.AlignmentFile(str(bam_path), "rb") as in_bam:
        for rec in in_bam.fetch(until_eof=True):
            if rec.is_secondary or rec.is_supplementary:
                continue
            return bool(rec.is_paired)
    return True


def _extract_single_end_fastq_subset(
    fq1_path: Path,
    wanted_qnames: list[str],
    out_tsv: Path,
) -> dict[str, tuple[str, list[int], str, list[int]]]:
    """Stream a single-end FASTQ(.gz) and extract raw sequences/qualities for `wanted_qnames`."""
    wanted_set = set(wanted_qnames)
    extracted: dict[str, tuple[str, list[int], str, list[int]]] = {}
    opener = gzip.open if str(fq1_path).endswith(".gz") else open
    with (
        opener(fq1_path, "rt", encoding="ascii") as r1,
        out_tsv.open("w", encoding="ascii") as w_tsv,
    ):
        while True:
            hdr = r1.readline()
            if not hdr:
                break
            seq = r1.readline().strip().upper()
            _ = r1.readline()
            qual = r1.readline().strip()
            qn = hdr[1:].split()[0] if hdr.startswith("@") else hdr.split()[0]
            if qn.endswith(("/1", "/2")):
                qn = qn[:-2]
            if qn in wanted_set and qn not in extracted:
                extracted[qn] = (seq, _decode_phred_bytes(qual.encode("ascii")), "", [])
                w_tsv.write(f"{qn}\t{seq}\t{qual}\t\t\n")
    missing = sorted(wanted_set - set(extracted.keys()))
    if missing:
        raise ValueError(f"Missing {len(missing)} BAM QNAMEs in --fastq-r1 (e.g. {missing[0]!r})")
    return extracted


def run_combinatorics_make_reads(
    *,
    bam_file: str,
    variant_file: str,
    reference: str | None,
    variants_mode: str = "indel",
    samples: list[str] | None = None,
    out_dir: str | None = None,
    out_json: str | None = None,
    fastq_r1: str | None = None,
    fastq_r2: str | None = None,
    bam_unclipped_fallback: bool = False,
    indel_constructor: str = "twin5p",
    indel_background_policy: str = "marginalized",
    max_indel_len: int | None = None,
    insert_qual: int = DEFAULT_INDEL_INSERT_QUAL,
    max_seqs: int = 64,
    threads: int = 1,
    mask_snvs_bed: str | None = None,
    indel_capture_supplement: str | None = None,
    bwa_bin: str | None = None,
    is_paired: bool | None = None,
    is_phased: bool | None = None,
) -> dict[str, Any]:
    """Step 1 (`wasp2-map make-reads --variants {indel, joint}`): generate counterfactual FASTQ queries."""
    import wasp2_rust
    from mapping.intersect_variant_data import intersect_reads
    from mapping.make_remap_reads import write_remap_bam
    from wasp2.indel_capture_supplement import (
        SUPPLEMENT_VERSION,
        build_symmetric_focal_patch_fasta,
        is_lossless_clean_offtarget_proper_pair,
        supplement_uncaptured_fastq_pairs,
    )
    from wasp2.samples import normalize_names

    v_mode = normalize_variant_mode(variants_mode)
    if is_phased is False:
        raise ValueError(
            f"--unphased is unsupported with --variants {v_mode}. Omit the flag to use "
            "donor genotypes as supplied. Joint SNV targets require phased heterozygotes."
        )
    c_mode = normalize_constructor(indel_constructor)
    bg_mode = normalize_background_policy(indel_background_policy)
    explicit_supp = indel_capture_supplement is not None
    supp_mode = normalize_capture_supplement(indel_capture_supplement)
    eff_max_indel_len = validate_max_indel_len(max_indel_len)
    ref_path, contig_lengths = validate_reference_fasta(reference)
    raw_ref_input = str(Path(os.path.abspath(os.path.expanduser(str(reference)))))
    mask_bed_path, masked_snvs = load_masked_snv_positions(mask_snvs_bed)

    bam_path = Path(bam_file).resolve()
    if not bam_path.is_file():
        raise FileNotFoundError(f"BAM file not found: {bam_path}")
    variant_path = Path(variant_file).resolve()
    if not variant_path.is_file():
        raise FileNotFoundError(f"Variant file not found: {variant_path}")

    if is_paired is None:
        if fastq_r1 is not None and fastq_r2 is None:
            effective_is_paired = False
        elif fastq_r1 is not None and fastq_r2 is not None:
            effective_is_paired = True
        else:
            effective_is_paired = _detect_bam_is_paired(bam_path)
    else:
        effective_is_paired = bool(is_paired)

    if effective_is_paired:
        if fastq_r1 is None or fastq_r2 is None:
            if explicit_supp and supp_mode != "none":
                raise ValueError(
                    f"--indel-capture-supplement '{supp_mode}' requires --fastq-r1 and --fastq-r2 "
                    "(cannot use --bam-unclipped-fallback alone because unmapped/clipped mates come from raw FASTQ)."
                )
            supp_mode = "none"

        if (fastq_r1 is None or fastq_r2 is None) and not bam_unclipped_fallback:
            raise ValueError(
                "For paired-end --variants 'indel' or 'joint', provide --fastq-r1 and --fastq-r2 "
                "(recommended to preserve soft-clipped/unmapped mates), or explicitly pass "
                "--bam-unclipped-fallback to reconstruct unclipped paired templates from BAM."
            )
        if (fastq_r1 is None) != (fastq_r2 is None):
            raise ValueError(
                "Must provide BOTH --fastq-r1 and --fastq-r2 together for paired-end mode."
            )
    else:
        if fastq_r2 is not None:
            raise ValueError("Single-end --variants {indel, joint} does not accept --fastq-r2.")
        if explicit_supp and supp_mode != "none":
            raise ValueError(
                "--indel-capture-supplement is currently only supported for paired-end reads."
            )
        supp_mode = "none"
        if fastq_r1 is None and not bam_unclipped_fallback:
            raise ValueError(
                "For single-end --variants 'indel' or 'joint', provide --fastq-r1 "
                "(recommended to preserve soft-clipped/unmapped reads), or explicitly pass "
                "--bam-unclipped-fallback to reconstruct unclipped reads from BAM."
            )

    norm_samples = normalize_names(samples)
    selected_sample = None
    if norm_samples is not None:
        if len(norm_samples) != 1:
            raise ValueError(
                f"Indel/joint mode requires a single donor sample (got {norm_samples})"
            )
        selected_sample = norm_samples[0]

    status(
        f"Parsing VCF ({v_mode} mode, max indel {eff_max_indel_len} bp, "
        f"constructor={c_mode}, background={bg_mode})..."
    )
    parsed = parse_vcf_for_combinatorics(
        variant_file=variant_path,
        ref_path=ref_path,
        contig_lengths=contig_lengths,
        selected_sample=selected_sample,
        max_indel_len=eff_max_indel_len,
        variants_mode=v_mode,
        masked_snv_positions=masked_snvs,
        require_phased=is_phased is True,
    )
    from wasp2.contigs import validate_bam_contigs_against_names

    target_contigs = [t["chrom"] for t in parsed["focal_indels"]]
    if v_mode == "joint":
        target_contigs.extend(snv["chrom"] for snv in parsed["phased_het_snvs"])
    validate_bam_contigs_against_names(
        bam_path,
        target_contigs,
        right_label=f"variants ({variant_path.name})",
    )

    # Validate the selected donor before replacing an earlier run's state.
    resolved_out_dir = Path(out_dir).resolve() if out_dir is not None else bam_path.parent.resolve()
    resolved_out_dir.mkdir(parents=True, exist_ok=True)
    state_dir = resolved_out_dir / "combinatorics_indels_state"
    if state_dir.exists():
        shutil.rmtree(state_dir)
    state_dir.mkdir(parents=True, exist_ok=True)

    donor_sample: str = parsed["sample"]
    clusters: list[dict[str, Any]] = parsed["clusters"]
    focal_indels: list[dict[str, Any]] = parsed["focal_indels"]
    cluster_focal_snvs: dict[str, dict[str, Any]] = parsed["cluster_focal_snvs"]
    excluded_indels: list[dict[str, Any]] = parsed["excluded_indels"]
    phased_het_snvs: list[dict[str, Any]] = parsed["phased_het_snvs"]
    gt_max_iv_raw: dict[str, list[tuple[int, int]]] = parsed["gt_max_indel_intervals"]

    cluster_ivs_by_chrom: dict[str, list[tuple[int, int, int]]] = collections.defaultdict(list)
    for c_idx, cl in enumerate(clusters):
        cluster_ivs_by_chrom[cl["chrom"]].append(
            (int(cl["capture_lo0"]), int(cl["capture_hi0"]), c_idx)
        )
    for ch in cluster_ivs_by_chrom:
        cluster_ivs_by_chrom[ch].sort()

    gt_max_ivs_by_chrom: dict[str, list[tuple[int, int, int]]] = collections.defaultdict(list)
    for ch, ivs in gt_max_iv_raw.items():
        for k_i, (lo, hi) in enumerate(sorted(ivs)):
            gt_max_ivs_by_chrom[ch].append((lo, hi, k_i))

    focal_indel_ivs_by_chrom: dict[str, list[tuple[int, int, int]]] = collections.defaultdict(list)
    for f_i, fi in enumerate(focal_indels):
        focal_indel_ivs_by_chrom[str(fi["chrom"])].append(
            (max(0, int(fi["overlap_lo0"]) - 2), int(fi["overlap_hi0"]) + 2, f_i)
        )
    for ch in focal_indel_ivs_by_chrom:
        focal_indel_ivs_by_chrom[ch].sort()

    s9_flags = _stage9_flags()
    en_9c1a = bool(s9_flags["en_9c1a"])
    en_9c1b = bool(s9_flags["en_9c1b"])
    en_9c1c = bool(s9_flags["en_9c1c"])
    en_9c2 = bool(s9_flags["en_9c2"])
    en_9c3 = bool(s9_flags["en_9c3"])

    snv_ivs_by_chrom: dict[str, list[tuple[int, int, int]]] = collections.defaultdict(list)
    non_cluster_snv_ivs_by_chrom: dict[str, list[tuple[int, int, int]]] = collections.defaultdict(
        list
    )
    cluster_snv_ivs_by_chrom: dict[str, list[tuple[int, int, int]]] = collections.defaultdict(list)
    if v_mode == "joint":
        for s_idx, snv in enumerate(phased_het_snvs):
            iv_t = (int(snv["pos0"]), int(snv["pos0"]) + 1, s_idx)
            snv_ivs_by_chrom[snv["chrom"]].append(iv_t)
            if snv["locus_id"] in cluster_focal_snvs:
                cluster_snv_ivs_by_chrom[snv["chrom"]].append(iv_t)
            else:
                non_cluster_snv_ivs_by_chrom[snv["chrom"]].append(iv_t)
        for ch in snv_ivs_by_chrom:
            snv_ivs_by_chrom[ch].sort()
        for ch in non_cluster_snv_ivs_by_chrom:
            non_cluster_snv_ivs_by_chrom[ch].sort()
        for ch in cluster_snv_ivs_by_chrom:
            cluster_snv_ivs_by_chrom[ch].sort()

    qname_clusters: dict[str, set[int]] = collections.defaultdict(set)
    qname_gt_max: set[str] = set()
    qname_has_cigar_n: set[str] = set()
    qname_exon_hits_focal_indel: set[str] = set()
    qname_snv_hit: set[str] = set()
    qname_non_cluster_snv_hit: set[str] = set()
    qname_cluster_snv_hit: set[str] = set()
    orig_offtarget_hits_by_qn_cl: dict[tuple[str, int], list[tuple[str, int, int]]] = (
        collections.defaultdict(list)
    )
    orig_unenumerated_multimapper: set[str] = set()
    s0_prim_mates: dict[str, list[tuple[bool, bool, int, bool, bool, int]]] = (
        collections.defaultdict(list)
    )
    # Track mapped primary R1/R2 `(chrom, pos0, end0, is_rev, as_score, mate_no)` for `S0`-competitive CSR gating (`[HIGH-3a]`):
    s0_prim_as_geom: dict[str, list[tuple[str, int, int, bool, int, int]]] = (
        collections.defaultdict(list)
    )

    with pysam.AlignmentFile(str(bam_path), "rb") as in_bam:
        for rec in in_bam.fetch(until_eof=True):
            qn = rec.query_name
            if not qn:
                continue
            if supp_mode != "none" and not rec.is_secondary and not rec.is_supplementary:
                cigar_p = rec.cigartuples or []
                has_clip_or_indel = any(op in (1, 2, 3, 4, 5) for op, _ in cigar_p)
                has_nm0 = rec.has_tag("NM") and int(rec.get_tag("NM")) == 0
                mate_no = 1 if rec.is_read1 else (2 if rec.is_read2 else 0)
                s0_prim_mates[qn].append(
                    (
                        bool(rec.is_unmapped),
                        bool(rec.is_proper_pair),
                        int(rec.mapping_quality),
                        has_clip_or_indel,
                        has_nm0,
                        mate_no,
                    )
                )
                if (
                    supp_mode == "focal-patch-v2"
                    and not rec.is_unmapped
                    and rec.reference_name is not None
                    and mate_no in (1, 2)
                    and rec.has_tag("AS")
                ):
                    r0_p = int(rec.reference_start)
                    r1_p = (
                        int(rec.reference_end)
                        if rec.reference_end is not None
                        else (r0_p + max(1, rec.query_length))
                    )
                    s0_prim_as_geom[qn].append(
                        (
                            str(rec.reference_name),
                            r0_p,
                            r1_p,
                            bool(rec.is_reverse),
                            int(rec.get_tag("AS")),
                            mate_no,
                        )
                    )
            if rec.is_unmapped or rec.reference_name is None:
                continue
            ch = str(rec.reference_name)
            r0 = int(rec.reference_start)
            r1 = (
                int(rec.reference_end) if rec.reference_end is not None else (r0 + rec.query_length)
            )
            cigar = rec.cigartuples or []
            exon_blocks, has_cigar_n = _aligned_exon_blocks_with_clips(rec, cigar)
            if has_cigar_n:
                qname_has_cigar_n.add(qn)
            focal_ch_ivs = focal_indel_ivs_by_chrom.get(ch)
            if focal_ch_ivs:
                for blk_lo, blk_hi in exon_blocks:
                    if _has_interval_overlap_sorted(focal_ch_ivs, blk_lo, blk_hi):
                        qname_exon_hits_focal_indel.add(qn)
                        break

            if has_cigar_n:
                # Spliced RNA read (CIGAR N): check aligned exon blocks ONLY (never intron skips).
                # Intron-only skips stay untouched in keep.bam; aligned exon blocks overlapping a
                # focal indel trigger the fail-closed CIGAR N guard (`B3`), never linear flank swaps.
                c_hits: list[int] = []
                gt_ch_ivs = gt_max_ivs_by_chrom.get(ch)
                cl_ch_ivs = cluster_ivs_by_chrom.get(ch)
                for blk_lo, blk_hi in exon_blocks:
                    if gt_ch_ivs and _has_interval_overlap_sorted(gt_ch_ivs, blk_lo, blk_hi):
                        qname_gt_max.add(qn)
                    if focal_ch_ivs and _has_interval_overlap_sorted(focal_ch_ivs, blk_lo, blk_hi):
                        if cl_ch_ivs:
                            c_hits.extend(_interval_overlaps_sorted(cl_ch_ivs, blk_lo, blk_hi))
                for c_idx in set(c_hits):
                    qname_clusters[qn].add(c_idx)
                if v_mode == "joint":
                    snv_ch_ivs = snv_ivs_by_chrom.get(ch)
                    nc_snv_ch_ivs = non_cluster_snv_ivs_by_chrom.get(ch) if en_9c3 else None
                    cl_snv_ch_ivs = cluster_snv_ivs_by_chrom.get(ch) if en_9c3 else None
                    for blk_lo, blk_hi in exon_blocks:
                        if not c_hits and _has_interval_overlap_sorted(snv_ch_ivs, blk_lo, blk_hi):
                            qname_snv_hit.add(qn)
                        if en_9c3:
                            if _has_interval_overlap_sorted(nc_snv_ch_ivs, blk_lo, blk_hi):
                                qname_non_cluster_snv_hit.add(qn)
                            if _has_interval_overlap_sorted(cl_snv_ch_ivs, blk_lo, blk_hi):
                                qname_cluster_snv_hit.add(qn)
                continue

            left_clip = cigar[0][1] if cigar and cigar[0][0] == 4 else 0
            right_clip = cigar[-1][1] if cigar and cigar[-1][0] == 4 else 0
            reach_lo = r0 - left_clip if r0 > left_clip else 0
            reach_hi = r1 + right_clip
            if rec.is_paired and rec.mate_is_unmapped:
                if rec.is_reverse:
                    reach_lo = reach_lo - 500 if reach_lo > 500 else 0
                else:
                    reach_hi = reach_hi + 500
            elif (
                rec.is_paired
                and not rec.mate_is_unmapped
                and rec.next_reference_name == ch
                and rec.next_reference_start >= 0
                and abs(int(rec.next_reference_start) - r0) <= 1050
            ):
                m0 = int(rec.next_reference_start)
                if m0 < reach_lo:
                    reach_lo = m0
                m_end = m0 + max(1, rec.query_length)
                if m_end > reach_hi:
                    reach_hi = m_end

            gt_ch_ivs = gt_max_ivs_by_chrom.get(ch)
            if gt_ch_ivs and _has_interval_overlap_sorted(gt_ch_ivs, reach_lo, reach_hi):
                qname_gt_max.add(qn)
            cl_ch_ivs = cluster_ivs_by_chrom.get(ch)
            c_hits = _interval_overlaps_sorted(cl_ch_ivs, reach_lo, reach_hi) if cl_ch_ivs else []
            for c_idx in c_hits:
                qname_clusters[qn].add(c_idx)
            if v_mode == "joint":
                if not c_hits and _has_interval_overlap_sorted(snv_ivs_by_chrom.get(ch), r0, r1):
                    qname_snv_hit.add(qn)
                if en_9c3:
                    if _has_interval_overlap_sorted(non_cluster_snv_ivs_by_chrom.get(ch), r0, r1):
                        qname_non_cluster_snv_hit.add(qn)
                    if _has_interval_overlap_sorted(cluster_snv_ivs_by_chrom.get(ch), r0, r1):
                        qname_cluster_snv_hit.add(qn)

    # Spliced RNA fragment reconciliation: if either mate has CIGAR N and NEITHER mate has an
    # aligned exon block overlapping a focal indel (e.g., intron skips an intronic indel that falls
    # within the 450 bp cluster flank of an adjacent exon), release the fragment back to keep.bam!
    for qn_sp in list(qname_has_cigar_n):
        if qn_sp not in qname_exon_hits_focal_indel:
            qname_clusters.pop(qn_sp, None)

    dispositions: collections.Counter[str] = collections.Counter()
    indel_qname_to_clusters: dict[str, list[int]] = {}
    spliced_fail_closed_qnames: set[str] = set()
    for qn, c_set in sorted(qname_clusters.items()):
        if qn in qname_gt_max:
            dispositions["excluded:overlaps_gt_max_indel"] += 1
            continue
        if qn in qname_has_cigar_n:
            spliced_fail_closed_qnames.add(qn)
            dispositions["excluded:spliced_n_cigar_overlapping_indel"] += 1
            continue
        if len(c_set) > 1 and not en_9c3:
            dispositions["excluded:spans_multiple_distant_clusters"] += 1
            continue
        if len(c_set) > 1:
            dispositions["multi_cluster_evaluated_per_target"] += 1
        indel_qname_to_clusters[qn] = sorted(c_set)

    pure_snv_qnames: set[str] = {
        qn for qn in qname_snv_hit if qn not in qname_clusters and qn not in qname_gt_max
    }
    bridging_non_cluster_snv_qnames: set[str] = (
        {
            qn
            for qn in qname_non_cluster_snv_hit
            if qn in indel_qname_to_clusters
            and qn not in qname_gt_max
            and qn not in qname_cluster_snv_hit
        }
        if (v_mode == "joint" and en_9c3)
        else set()
    )
    snv_remap_qnames: set[str] = pure_snv_qnames | bridging_non_cluster_snv_qnames

    supplement_rescued_qnames: set[str] = set()
    supplement_anchors: dict[str, tuple[str, int, int, bool]] = {}
    supplement_bijective_anchors: dict[str, dict[str, Any]] = {}
    used_single_pass_patch_v2 = False
    if (
        supp_mode in ("focal-patch", "focal-patch-v2")
        and clusters
        and fastq_r1 is not None
        and fastq_r2 is not None
    ):
        clean_offtarget_skip = {
            qn
            for qn, pm in s0_prim_mates.items()
            if qn not in qname_clusters and is_lossless_clean_offtarget_proper_pair(pm)
        }
        skip_for_patch = set(qname_clusters.keys()) | qname_gt_max | clean_offtarget_skip
        if supp_mode == "focal-patch-v2" and hasattr(
            wasp2_rust, "fast_single_pass_patch_v2_and_candidates_py"
        ):
            from wasp2.indel_capture_supplement import (
                PatchSupplementResult,
                build_focal_patch_v2_fasta_and_csr_specs,
            )

            v2_spec = build_focal_patch_v2_fasta_and_csr_specs(
                clusters, ref_path, state_dir / "focal_patch_v2", build_bwa_index=False
            )

            def _s0_proper_pair_as_fast(qn_lookup: str) -> int | None:
                recs_g = s0_prim_as_geom.get(qn_lookup)
                if not recs_g or len(recs_g) < 2:
                    return None
                m1_g = next((x for x in recs_g if x[5] == 1), None)
                m2_g = next((x for x in recs_g if x[5] == 2), None)
                if m1_g is None or m2_g is None or m1_g[0] != m2_g[0] or m1_g[3] == m2_g[3]:
                    return None
                f_lo = m2_g[1] if m1_g[3] else m1_g[1]
                r_hi = m1_g[2] if m1_g[3] else m2_g[2]
                if f_lo <= r_hi and 25 <= (r_hi - f_lo) <= 1080:
                    return int(m1_g[4]) + int(m2_g[4])
                return None

            s0_as_dict = {
                qn_k: v_as
                for qn_k in s0_prim_as_geom
                if qn_k not in skip_for_patch
                for v_as in (_s0_proper_pair_as_fast(qn_k),)
                if v_as is not None
            }
            s0_prim_mates.clear()
            s0_prim_as_geom.clear()
            clean_offtarget_skip.clear()
            skip_for_patch_sorted = sorted(skip_for_patch)
            skip_for_patch.clear()
            s0_wanted_pre = sorted(indel_qname_to_clusters.keys())
            cand_tsv_early = state_dir / "candidate_indel_fastq.tsv"
            n_uncap_fq, csr_wall_s, resc_tuples, missing_early = (
                wasp2_rust.fast_single_pass_patch_v2_and_candidates_py(
                    str(Path(fastq_r1).resolve()),
                    str(Path(fastq_r2).resolve()),
                    s0_wanted_pre,
                    skip_for_patch_sorted,
                    s0_as_dict,
                    v2_spec["csr_contigs"],
                    str(cand_tsv_early),
                    [],
                    max(1, int(threads)),
                )
            )
            s0_as_dict.clear()
            del skip_for_patch_sorted
            if missing_early:
                raise ValueError(
                    f"Missing {len(missing_early)} BAM QNAMEs in --fastq-r1/--fastq-r2 (e.g. {missing_early[0]!r})"
                )
            resc_cl = {}
            resc_an = {}
            resc_bij = {}
            for qn_r, ci_r, ch_r, m1_p, m1_d, m2_p, m2_d, r1_rv, fp0, rlen, alen in resc_tuples:
                resc_cl[qn_r] = int(ci_r)
                resc_an[qn_r] = (str(ch_r), int(m1_p), int(m2_p), bool(r1_rv))
                resc_bij[qn_r] = {
                    "chrom": str(ch_r),
                    "m1_pos0": int(m1_p),
                    "m1_delta_ins": int(m1_d),
                    "m2_pos0": int(m2_p),
                    "m2_delta_ins": int(m2_d),
                    "r1_rev": bool(r1_rv),
                    "focal_pos0": int(fp0),
                    "ref_len": int(rlen),
                    "alt_len": int(alen),
                }
            sup_res = PatchSupplementResult(
                queried_pair_count=int(n_uncap_fq),
                rescued_qname_to_cluster=resc_cl,
                rescued_qname_anchor=resc_an,
                ambiguous_multi_cluster_qnames=set(),
                bwa_wall_seconds=float(csr_wall_s),
                rescued_qname_bijective_anchor=resc_bij,
            )
            used_single_pass_patch_v2 = True
        else:
            patch_in_r1 = state_dir / "supplement_uncaptured_r1.fq"
            patch_in_r2 = state_dir / "supplement_uncaptured_r2.fq"
            if hasattr(wasp2_rust, "fast_extract_uncaptured_fastq_for_supplement_py"):
                n_uncap_fq = int(
                    wasp2_rust.fast_extract_uncaptured_fastq_for_supplement_py(
                        str(Path(fastq_r1).resolve()),
                        str(Path(fastq_r2).resolve()),
                        sorted(skip_for_patch),
                        str(patch_in_r1),
                        str(patch_in_r2),
                    )
                )
            else:
                n_uncap_fq = _extract_uncaptured_fastq_for_supplement(
                    Path(fastq_r1).resolve(),
                    Path(fastq_r2).resolve(),
                    skip_for_patch,
                    patch_in_r1,
                    patch_in_r2,
                )
            if supp_mode == "focal-patch-v2" and hasattr(
                wasp2_rust, "match_focal_patch_v2_csr_batch_py"
            ):
                from wasp2.indel_capture_supplement import (
                    PatchSupplementResult,
                    build_focal_patch_v2_fasta_and_csr_specs,
                )

                v2_spec = build_focal_patch_v2_fasta_and_csr_specs(
                    clusters, ref_path, state_dir / "focal_patch_v2", build_bwa_index=False
                )

                def _s0_proper_pair_as(qn_lookup: str) -> int | None:
                    recs_g = s0_prim_as_geom.get(qn_lookup)
                    if not recs_g or len(recs_g) < 2:
                        return None
                    m1_g = next((x for x in recs_g if x[5] == 1), None)
                    m2_g = next((x for x in recs_g if x[5] == 2), None)
                    if m1_g is None or m2_g is None or m1_g[0] != m2_g[0] or m1_g[3] == m2_g[3]:
                        return None
                    f_lo = m2_g[1] if m1_g[3] else m1_g[1]
                    r_hi = m1_g[2] if m1_g[3] else m2_g[2]
                    if f_lo <= r_hi and 25 <= (r_hi - f_lo) <= 1080:
                        return int(m1_g[4]) + int(m2_g[4])
                    return None

                pairs_csr = []
                with (
                    patch_in_r1.open("r", encoding="ascii") as r1f,
                    patch_in_r2.open("r", encoding="ascii") as r2f,
                ):
                    while True:
                        h1 = r1f.readline()
                        if not h1:
                            break
                        s1_l = r1f.readline().strip()
                        _ = r1f.readline()
                        _ = r1f.readline()
                        _ = r2f.readline()
                        s2_l = r2f.readline().strip()
                        _ = r2f.readline()
                        _ = r2f.readline()
                        qn_u = h1[1:].split()[0]
                        if qn_u.endswith(("/1", "/2")):
                            qn_u = qn_u[:-2]
                        pairs_csr.append((qn_u, s1_l, s2_l, _s0_proper_pair_as(qn_u)))
                csr_out = wasp2_rust.match_focal_patch_v2_csr_batch_py(
                    v2_spec["csr_contigs"], pairs_csr, max(1, int(threads))
                )
                resc_cl = {}
                resc_an = {}
                resc_bij = {}
                for r_d in csr_out["rescued"]:
                    qn_r = str(r_d["qname"])
                    ci_r = int(r_d["cluster_index"])
                    resc_cl[qn_r] = ci_r
                    resc_an[qn_r] = (
                        str(r_d["chrom"]),
                        int(r_d["m1_pos0"]),
                        int(r_d["m2_pos0"]),
                        bool(r_d["r1_rev"]),
                    )
                    resc_bij[qn_r] = {
                        "chrom": str(r_d["chrom"]),
                        "m1_pos0": int(r_d["m1_pos0"]),
                        "m1_delta_ins": int(r_d["m1_delta_ins"]),
                        "m2_pos0": int(r_d["m2_pos0"]),
                        "m2_delta_ins": int(r_d["m2_delta_ins"]),
                        "r1_rev": bool(r_d["r1_rev"]),
                        "focal_pos0": int(r_d["focal_pos0"]),
                        "ref_len": int(r_d["ref_len"]),
                        "alt_len": int(r_d["alt_len"]),
                    }
                sup_res = PatchSupplementResult(
                    queried_pair_count=n_uncap_fq,
                    rescued_qname_to_cluster=resc_cl,
                    rescued_qname_anchor=resc_an,
                    ambiguous_multi_cluster_qnames=set(),
                    bwa_wall_seconds=float(csr_out["match_wall_s"]),
                    rescued_qname_bijective_anchor=resc_bij,
                )
            else:
                patch_spec = build_symmetric_focal_patch_fasta(
                    clusters,
                    ref_path,
                    state_dir / "focal_patch.fa",
                    bwa_bin=bwa_bin,
                )
                sup_res = supplement_uncaptured_fastq_pairs(
                    patch_spec,
                    patch_in_r1,
                    patch_in_r2,
                    n_uncap_fq,
                    threads=max(1, int(threads)),
                    bwa_bin=bwa_bin,
                )
            patch_in_r1.unlink(missing_ok=True)
            patch_in_r2.unlink(missing_ok=True)
        for _qn_amb in sup_res.ambiguous_multi_cluster_qnames:
            dispositions["excluded:supplement_spans_multiple_clusters"] += 1
        for qn_sup, c_idx_sup in sorted(sup_res.rescued_qname_to_cluster.items()):
            if qn_sup in qname_clusters or qn_sup in qname_gt_max:
                continue
            indel_qname_to_clusters[qn_sup] = [c_idx_sup]
            supplement_rescued_qnames.add(qn_sup)
            supplement_anchors[qn_sup] = sup_res.rescued_qname_anchor[qn_sup]
            if qn_sup in sup_res.rescued_qname_bijective_anchor:
                supplement_bijective_anchors[qn_sup] = sup_res.rescued_qname_bijective_anchor[
                    qn_sup
                ]
            dispositions["supplement_rescued_candidates"] += 1

    bam_prefix = bam_path.name.rsplit(".bam", 1)[0]
    keep_bam_path = state_dir / f"{bam_prefix}_keep.bam"
    indel_orig_bam_path = state_dir / f"{bam_prefix}_indel_to_remap.bam"
    snv_to_remap_bam_path = state_dir / f"{bam_prefix}_snv_to_remap.bam"
    supplement_fallback_bam_path = state_dir / f"{bam_prefix}_supplement_s0_fallback.bam"

    bam_reconstructed_pairs: dict[str, dict[int, tuple[str, list[int]]]] = collections.defaultdict(
        dict
    )
    bam_hardclipped_qnames: set[str] = set()
    bam_spliced_qnames: set[str] = set()
    orig_sec_counts: dict[tuple[str, int], int] = collections.Counter()
    orig_mapq0_no_xa: set[tuple[str, int]] = set()
    orig_prim_recs_for_9c1c: dict[tuple[str, int], pysam.AlignedSegment] = {}
    orig_split_or_disc: set[str] = set()
    supplement_aux_tags: dict[str, dict[str, str]] = collections.defaultdict(dict)

    with (
        pysam.AlignmentFile(str(bam_path), "rb") as in_bam,
        pysam.AlignmentFile(str(keep_bam_path), "wb", template=in_bam) as w_keep,
        pysam.AlignmentFile(str(indel_orig_bam_path), "wb", template=in_bam) as w_indel,
        pysam.AlignmentFile(str(snv_to_remap_bam_path), "wb", template=in_bam) as w_snv,
        pysam.AlignmentFile(str(supplement_fallback_bam_path), "wb", template=in_bam) as w_sup_fb,
    ):
        for rec in in_bam.fetch(until_eof=True):
            qn = rec.query_name or ""
            if qn in qname_gt_max or (qn in qname_clusters and qn not in indel_qname_to_clusters):
                continue
            mate_no_r = 1 if rec.is_read1 else (2 if rec.is_read2 else 0)
            if qn in supplement_rescued_qnames:
                if not rec.is_secondary and not rec.is_supplementary:
                    for aux_k in ("CB", "UB", "RG"):
                        if rec.has_tag(aux_k) and aux_k not in supplement_aux_tags[qn]:
                            supplement_aux_tags[qn][aux_k] = str(rec.get_tag(aux_k))
                    if en_9c1c and not rec.is_unmapped:
                        orig_prim_recs_for_9c1c[(qn, mate_no_r)] = rec
                cigar = rec.cigartuples or []
                if any(op == 3 for op, _ in cigar):
                    bam_spliced_qnames.add(qn)
                if rec.is_secondary and not rec.is_unmapped:
                    orig_sec_counts[(qn, mate_no_r)] += 1
                if not en_9c1c and _record_has_unenumerated_multimapping(rec):
                    orig_mapq0_no_xa.add((qn, mate_no_r))
                if not rec.is_secondary and not rec.is_supplementary and rec.has_tag("SA"):
                    orig_split_or_disc.add(qn)
                for c_idx_o in indel_qname_to_clusters[qn]:
                    cl = clusters[c_idx_o]
                    orig_offtarget_hits_by_qn_cl[(qn, c_idx_o)].extend(
                        _extract_bam_decoy_intervals(rec, cl, en_9c1b=en_9c1b)
                    )
                if qn in snv_remap_qnames:
                    w_snv.write(rec)
                elif not rec.is_secondary and not rec.is_supplementary and not rec.is_unmapped:
                    w_sup_fb.write(rec)
                continue
            if qn in indel_qname_to_clusters:
                w_indel.write(rec)
                if qn in bridging_non_cluster_snv_qnames:
                    w_snv.write(rec)
                if (
                    en_9c1c
                    and not rec.is_secondary
                    and not rec.is_supplementary
                    and not rec.is_unmapped
                ):
                    orig_prim_recs_for_9c1c[(qn, mate_no_r)] = rec
                cigar = rec.cigartuples or []
                if any(op == 3 for op, _ in cigar):
                    bam_spliced_qnames.add(qn)
                if rec.is_secondary and not rec.is_unmapped:
                    orig_sec_counts[(qn, mate_no_r)] += 1
                if not en_9c1c and _record_has_unenumerated_multimapping(rec):
                    orig_mapq0_no_xa.add((qn, mate_no_r))
                if not rec.is_secondary and not rec.is_supplementary and rec.has_tag("SA"):
                    orig_split_or_disc.add(qn)
                for c_idx_o in indel_qname_to_clusters[qn]:
                    cl = clusters[c_idx_o]
                    orig_offtarget_hits_by_qn_cl[(qn, c_idx_o)].extend(
                        _extract_bam_decoy_intervals(rec, cl, en_9c1b=en_9c1b)
                    )
                if fastq_r1 is None and not rec.is_secondary and not rec.is_supplementary:
                    if (
                        any(op == 5 for op, _ in cigar)
                        or rec.query_sequence is None
                        or rec.query_qualities is None
                    ):
                        bam_hardclipped_qnames.add(qn)
                    else:
                        seq_s = str(rec.query_sequence).upper()
                        qual_l = [int(q) for q in rec.query_qualities]
                        if rec.is_reverse:
                            seq_s = rc_seq(seq_s)
                            qual_l = list(reversed(qual_l))
                        mate_no = 1 if rec.is_read1 else (2 if rec.is_read2 else 0)
                        if effective_is_paired:
                            if mate_no in (1, 2):
                                bam_reconstructed_pairs[qn][mate_no] = (seq_s, qual_l)
                        else:
                            bam_reconstructed_pairs[qn][1] = (seq_s, qual_l)
            elif qn in snv_remap_qnames:
                w_snv.write(rec)
            else:
                if not rec.is_secondary and not rec.is_supplementary and not rec.is_unmapped:
                    w_keep.write(rec)

    if en_9c1c:
        for (qn_u, m_u), rec_p in orig_prim_recs_for_9c1c.items():
            if _is_primary_mate_unenumerated_9c1c(rec_p, orig_sec_counts.get((qn_u, m_u), 0)):
                orig_unenumerated_multimapper.add(qn_u)
        for (qn_u, _m_u), cnt_u in orig_sec_counts.items():
            if cnt_u > 64:
                orig_unenumerated_multimapper.add(qn_u)
    else:
        for qn_u, m_u in orig_mapq0_no_xa:
            if orig_sec_counts.get((qn_u, m_u), 0) == 0:
                orig_unenumerated_multimapper.add(qn_u)
        for (qn_u, _m_u), cnt_u in orig_sec_counts.items():
            if cnt_u > 64:
                orig_unenumerated_multimapper.add(qn_u)

    candidate_fq_tsv = state_dir / "candidate_indel_fastq.tsv"
    raw_pairs_by_qname: dict[str, tuple[str, list[int], str, list[int]]] = {}
    wanted_indel_qnames = sorted(
        qn for qn in indel_qname_to_clusters if qn not in bam_spliced_qnames
    )
    for _qn in bam_spliced_qnames:
        dispositions["excluded:spliced_n_cigar_at_indel"] += 1

    if not effective_is_paired:
        if fastq_r1 is not None:
            if wanted_indel_qnames:
                raw_pairs_by_qname = _extract_single_end_fastq_subset(
                    Path(fastq_r1).resolve(),
                    wanted_indel_qnames,
                    candidate_fq_tsv,
                )
            else:
                candidate_fq_tsv.write_text("", encoding="ascii")
        else:
            with candidate_fq_tsv.open("w", encoding="ascii") as w_tsv:
                for qn in wanted_indel_qnames:
                    if qn in bam_hardclipped_qnames:
                        dispositions["excluded:bam_fallback_hardclipped"] += 1
                        continue
                    mp = bam_reconstructed_pairs.get(qn, {})
                    if 1 not in mp:
                        dispositions["excluded:bam_fallback_missing_read"] += 1
                        continue
                    s1, q1 = mp[1]
                    raw_pairs_by_qname[qn] = (s1, q1, "", [])
                    q1_s = _encode_phred_quals(q1)
                    w_tsv.write(f"{qn}\t{s1}\t{q1_s}\t\t\n")
    elif fastq_r1 is not None and fastq_r2 is not None:
        fq1_path = Path(fastq_r1).resolve()
        fq2_path = Path(fastq_r2).resolve()
        if used_single_pass_patch_v2 and candidate_fq_tsv.is_file():
            wanted_set_now = set(wanted_indel_qnames)
            kept_tsv_lines: list[bytes] = []
            with candidate_fq_tsv.open("rb") as h:
                for raw_line in h:
                    line = raw_line.rstrip(b"\r\n")
                    if not line:
                        continue
                    qn_b, s1_b, q1_b, s2_b, q2_b = line.split(b"\t")
                    qn_s = qn_b.decode("ascii")
                    if qn_s not in wanted_set_now:
                        continue
                    if bam_spliced_qnames:
                        kept_tsv_lines.append(raw_line)
                    raw_pairs_by_qname[qn_s] = (
                        s1_b.decode("ascii").upper(),
                        _decode_phred_bytes(q1_b),
                        s2_b.decode("ascii").upper(),
                        _decode_phred_bytes(q2_b),
                    )
            if bam_spliced_qnames:
                with candidate_fq_tsv.open("wb") as wf_s:
                    wf_s.writelines(kept_tsv_lines)
        elif wanted_indel_qnames:
            fq_res = wasp2_rust.fast_extract_fastq_subset_py(
                str(fq1_path),
                str(fq2_path),
                wanted_indel_qnames,
                str(candidate_fq_tsv),
                False,
                None,
                None,
            )
            seen_fq = set(fq_res["seen_qnames"])
            missing_fq = sorted(set(wanted_indel_qnames) - seen_fq)
            if missing_fq:
                raise ValueError(
                    f"Missing {len(missing_fq)} BAM QNAMEs in --fastq-r1/--fastq-r2 (e.g. {missing_fq[0]!r})"
                )
            with candidate_fq_tsv.open("rb") as h:
                for raw_line in h:
                    line = raw_line.rstrip(b"\r\n")
                    if not line:
                        continue
                    qn_b, s1_b, q1_b, s2_b, q2_b = line.split(b"\t")
                    raw_pairs_by_qname[qn_b.decode("ascii")] = (
                        s1_b.decode("ascii").upper(),
                        _decode_phred_bytes(q1_b),
                        s2_b.decode("ascii").upper(),
                        _decode_phred_bytes(q2_b),
                    )
        else:
            candidate_fq_tsv.write_text("", encoding="ascii")
    else:
        with candidate_fq_tsv.open("w", encoding="ascii") as w_tsv:
            for qn in wanted_indel_qnames:
                if qn in bam_hardclipped_qnames:
                    dispositions["excluded:bam_fallback_hardclipped"] += 1
                    continue
                mp = bam_reconstructed_pairs.get(qn, {})
                if 1 not in mp or 2 not in mp:
                    dispositions["excluded:bam_fallback_missing_mate"] += 1
                    continue
                s1, q1 = mp[1]
                s2, q2 = mp[2]
                raw_pairs_by_qname[qn] = (s1, q1, s2, q2)
                q1_s = _encode_phred_quals(q1)
                q2_s = _encode_phred_quals(q2)
                w_tsv.write(f"{qn}\t{s1}\t{q1_s}\t{s2}\t{q2_s}\n")

    prep_inputs = [
        {
            "qname": qn,
            "cluster_index": c_idx_p,
            "r1_seq": s1,
            "r1_qual": q1,
            "r2_seq": s2,
            "r2_qual": q2,
            "cycle_len": max(len(s1), len(s2)),
        }
        for qn, (s1, q1, s2, q2) in sorted(raw_pairs_by_qname.items())
        for c_idx_p in indel_qname_to_clusters[qn]
    ]

    prep_extra_kw: dict[str, Any] = {}
    if en_9c1a or en_9c2:
        prep_extra_kw["engine_config"] = {
            "enable_9c1a_obs_cutoff_fix": en_9c1a,
            "enable_9c2_focal_distal_partition": en_9c2,
        }

    prep_outputs = (
        wasp2_rust.prepare_combinatorics_queries_batch_py(
            clusters,
            prep_inputs,
            constructor=c_mode,
            insert_qual=int(insert_qual),
            num_threads=max(1, int(threads)),
            **prep_extra_kw,
        )
        if prep_inputs
        else []
    )

    remap_fq1 = resolved_out_dir / f"{bam_prefix}_swapped_alleles_r1.fq"
    remap_fq2: Path | None = (
        resolved_out_dir / f"{bam_prefix}_swapped_alleles_r2.fq" if effective_is_paired else None
    )

    snv_queries_written = 0
    if v_mode == "joint" and snv_remap_qnames and phased_het_snvs:
        snv_bed = state_dir / "pure_snvs.bed"
        with snv_bed.open("w", encoding="utf-8") as w_bed:
            for snv in phased_het_snvs:
                w_bed.write(
                    f"{snv['chrom']}\t{snv['pos0']}\t{snv['pos1']}\t"
                    f"{snv['ref']}\t{snv['alt']}\t{snv['raw_gt']}\n"
                )
        snv_sorted_bam = state_dir / "pure_snv_sorted.bam"
        pysam.sort(
            "-@",
            str(max(1, int(threads))),
            "-o",
            str(snv_sorted_bam),
            str(snv_to_remap_bam_path),
        )
        snv_sorted_bam.replace(snv_to_remap_bam_path)
        pysam.index(str(snv_to_remap_bam_path))
        snv_intersect_bed = state_dir / "pure_snv_intersect.bed"
        intersect_reads(
            remap_bam=str(snv_to_remap_bam_path),
            vcf_bed=str(snv_bed),
            out_bed=str(snv_intersect_bed),
            num_samples=1,
        )
        snv_fq1 = state_dir / "pure_snv_r1.fq"
        snv_fq2 = state_dir / "pure_snv_r2.fq"
        wrb_params = inspect.signature(write_remap_bam).parameters
        if not effective_is_paired:
            if "is_paired" not in wrb_params:
                raise ValueError(
                    "Single-end --variants joint with pure-SNV reads requires single-end SNV support in write_remap_bam."
                )
            write_remap_bam(
                str(snv_to_remap_bam_path),
                str(snv_intersect_bed),
                str(snv_fq1),
                None,
                [donor_sample],
                include_indels=False,
                insert_qual=30,
                max_seqs=max_seqs,
                is_paired=False,
            )
            shutil.copyfile(snv_fq1, remap_fq1)
        else:
            write_remap_bam(
                str(snv_to_remap_bam_path),
                str(snv_intersect_bed),
                str(snv_fq1),
                str(snv_fq2),
                [donor_sample],
                include_indels=False,
                insert_qual=30,
                max_seqs=max_seqs,
            )
            shutil.copyfile(snv_fq1, remap_fq1)
            assert remap_fq2 is not None
            shutil.copyfile(snv_fq2, remap_fq2)
        with snv_fq1.open("rb") as h_cnt:
            snv_queries_written = sum(1 for _ in h_cnt) // 4
    else:
        remap_fq1.write_text("", encoding="ascii")
        if remap_fq2 is not None:
            remap_fq2.write_text("", encoding="ascii")

    bound_indel_fragments: list[dict[str, Any]] = []
    indel_queries_written = 0
    w1 = remap_fq1.open("a", encoding="ascii")
    w2 = remap_fq2.open("a", encoding="ascii") if remap_fq2 is not None else None
    try:
        for frag_idx, (p_in, row) in enumerate(zip(prep_inputs, prep_outputs)):
            qn = str(row["qname"])
            c_idx_cur = int(p_in["cluster_index"])
            qs = list(row["queries"])
            q_rnames: list[str] = []
            q_payloads: list[tuple[str, str]] = []
            for q_i, (r1_s, r1_q, r2_s, r2_q) in enumerate(qs):
                rn = f"wasp2i|{frag_idx}|{q_i}"
                q_rnames.append(rn)
                q_payloads.append((str(r1_s), str(r2_s)))
                q1_str = _encode_phred_quals(r1_q)
                w1.write(f"@{rn}\n{r1_s}\n+\n{q1_str}\n")
                if w2 is not None:
                    q2_str = _encode_phred_quals(r2_q)
                    w2.write(f"@{rn}\n{r2_s}\n+\n{q2_str}\n")
                indel_queries_written += 1
            obs_query_rname: str | None = None
            if qn in supplement_rescued_qnames or qn in orig_unenumerated_multimapper:
                obs_s1, obs_q1, obs_s2, obs_q2 = raw_pairs_by_qname[qn]
                obs_query_rname = f"wasp2o|{frag_idx}|0"
                oq1_str = _encode_phred_quals(obs_q1)
                w1.write(f"@{obs_query_rname}\n{obs_s1}\n+\n{oq1_str}\n")
                if w2 is not None:
                    oq2_str = _encode_phred_quals(obs_q2)
                    w2.write(f"@{obs_query_rname}\n{obs_s2}\n+\n{oq2_str}\n")
                indel_queries_written += 1
            dispositions["prepared_indel_fragments"] += 1
            entry_d: dict[str, Any] = {
                "frag_idx": frag_idx,
                "qname": qn,
                "cluster_index": c_idx_cur,
                "query_rnames": q_rnames,
                "query_sequences": q_payloads,
                "orig_offtarget_hits": orig_offtarget_hits_by_qn_cl.get((qn, c_idx_cur), []),
                "orig_unenumerated_multimapper": qn in orig_unenumerated_multimapper,
            }
            if qn in bridging_non_cluster_snv_qnames:
                entry_d["bridging_non_cluster_snv"] = True
            if qn in orig_split_or_disc:
                entry_d["orig_has_split_or_discordant"] = True
            if obs_query_rname is not None:
                entry_d["obs_query_rname"] = obs_query_rname
            if qn in supplement_rescued_qnames:
                entry_d["supplement_rescued"] = True
                anch = supplement_anchors[qn]
                entry_d["supplement_anchor"] = [anch[0], int(anch[1]), int(anch[2]), bool(anch[3])]
                if qn in supplement_bijective_anchors:
                    entry_d["supplement_bijective_anchor"] = supplement_bijective_anchors[qn]
                if supplement_aux_tags.get(qn):
                    entry_d["preserved_aux_tags"] = dict(sorted(supplement_aux_tags[qn].items()))
            bound_indel_fragments.append(entry_d)
    finally:
        w1.close()
        if w2 is not None:
            w2.close()

    resolved_json = (
        Path(out_json).resolve()
        if out_json is not None
        else (resolved_out_dir / f"{bam_prefix}_wasp_data_files.json")
    )
    audit_path = resolved_out_dir / f"{bam_prefix}.combinatorics_make_reads_audit.json"

    state_bin_path = state_dir / f"{bam_prefix}_wasp_state.bin"
    state_bin_bytes = gzip.compress(
        json.dumps(
            {
                "clusters": clusters,
                "bound_indel_fragments": bound_indel_fragments,
                "raw_pairs_by_qname": raw_pairs_by_qname,
            },
            separators=(",", ":"),
        ).encode("utf-8"),
        compresslevel=1,
    )
    state_bin_path.write_bytes(state_bin_bytes)
    state_bin_sha256 = hashlib.sha256(state_bin_bytes).hexdigest()

    bundle = {
        "schema": SCHEMA_COMBINATORICS_BUNDLE_V1,
        "phase_policy": "phased" if is_phased else "auto",
        "wasp_state_bin": str(state_bin_path),
        "wasp_state_bin_sha256": state_bin_sha256,
        "is_paired": bool(effective_is_paired),
        "spliced_rna_indel_scope": "exonic_unspliced_supported_spliced_junction_fail_closed_guard",
        "variants_mode": v_mode,
        "indel_constructor": c_mode,
        "indel_background_policy": bg_mode,
        "indel_capture_supplement": (
            "focal-patch-v2"
            if supp_mode == "focal-patch-v2"
            else (SUPPLEMENT_VERSION if supp_mode == "focal-patch" else "none")
        ),
        "recommended_remap_bwa_flags": ["-M", "-h", "64,64", "-L", "5,5"],
        "supplement_fallback_bam": str(supplement_fallback_bam_path)
        if supp_mode != "none"
        else None,
        "max_indel_len": eff_max_indel_len,
        "insert_qual": int(insert_qual),
        "bam_unclipped_fallback": bool(bam_unclipped_fallback and fastq_r1 is None),
        "sample": donor_sample,
        "bam_prefix": bam_prefix,
        "out_dir": str(resolved_out_dir),
        "bam_file": str(bam_path),
        "bam_sha256": sha256_file(bam_path),
        "variant_file": str(variant_path),
        "variant_sha256": sha256_file(variant_path),
        "reference_file": str(ref_path),
        "reference_input_file": raw_ref_input,
        "reference_sha256": sha256_file(ref_path),
        "mask_snvs_bed": str(mask_bed_path) if mask_bed_path is not None else None,
        "mask_snvs_bed_sha256": sha256_file(mask_bed_path) if mask_bed_path is not None else None,
        "keep_bam": str(keep_bam_path),
        "keep_bam_sha256": sha256_file(keep_bam_path),
        "indel_to_remap_bam": str(indel_orig_bam_path),
        "indel_to_remap_bam_sha256": sha256_file(indel_orig_bam_path),
        "snv_to_remap_bam": str(snv_to_remap_bam_path) if v_mode == "joint" else None,
        "pure_snv_pair_count": len(snv_remap_qnames),
        "candidate_fastq_tsv": str(candidate_fq_tsv),
        "candidate_fastq_sha256": sha256_file(candidate_fq_tsv),
        "remap_fq1": str(remap_fq1),
        "remap_fq1_sha256": sha256_file(remap_fq1),
        "remap_fq2": str(remap_fq2) if remap_fq2 is not None else None,
        "remap_fq2_sha256": sha256_file(remap_fq2) if remap_fq2 is not None else None,
        "focal_indels": focal_indels,
        "cluster_focal_snvs": cluster_focal_snvs,
        "excluded_indels": excluded_indels,
        "clusters": clusters,
        "bound_indel_fragments": bound_indel_fragments,
        "step1_dispositions": dict(sorted(dispositions.items())),
    }
    resolved_json.write_text(json.dumps(bundle, separators=(",", ":")) + "\n", encoding="utf-8")
    state_json_stamp = state_dir / f"{bam_prefix}_wasp_state.json_sha256"
    state_json_stamp.write_text(sha256_file(resolved_json), encoding="ascii")

    audit_payload = {
        "schema": SCHEMA_COMBINATORICS_AUDIT_V1,
        "stage": "make_reads",
        "spliced_rna_indel_scope": "exonic_unspliced_supported_spliced_junction_fail_closed_guard",
        "variants_mode": v_mode,
        "indel_constructor": c_mode,
        "indel_background_policy": bg_mode,
        "indel_capture_supplement": (
            "focal-patch-v2"
            if supp_mode == "focal-patch-v2"
            else (SUPPLEMENT_VERSION if supp_mode == "focal-patch" else "none")
        ),
        "recommended_remap_bwa_flags": ["-M", "-h", "64,64", "-L", "5,5"],
        "supplement_fallback_bam": str(supplement_fallback_bam_path)
        if supp_mode != "none"
        else None,
        "max_indel_len": eff_max_indel_len,
        "sample": donor_sample,
        "eligible_focal_indels": len(focal_indels),
        "cluster_focal_snvs": len(cluster_focal_snvs),
        "excluded_indel_sites": len(excluded_indels),
        "pure_snv_sites": len(phased_het_snvs) if v_mode == "joint" else 0,
        "indel_fragments_prepared": len(bound_indel_fragments),
        "pure_snv_fragments_prepared": len(pure_snv_qnames),
        "indel_queries_written": indel_queries_written,
        "snv_queries_written": snv_queries_written,
        "dispositions": dict(sorted(dispositions.items())),
    }
    audit_path.write_text(json.dumps(audit_payload, indent=2) + "\n", encoding="utf-8")
    if not (indel_queries_written or snv_queries_written) and (
        focal_indels or (v_mode == "joint" and phased_het_snvs)
    ):
        warning(
            f"No swapped reads were written. Check variant overlap and exclusions in {audit_path}."
        )

    info(
        f"Prepared {len(bound_indel_fragments)} indel fragments ({indel_queries_written} queries) "
        f"+ {len(pure_snv_qnames)} pure-SNV fragments ({snv_queries_written} queries)"
    )
    if remap_fq2 is not None:
        success(f"Wrote remap FASTQs: {remap_fq1} & {remap_fq2}")
    else:
        success(f"Wrote single-end remap FASTQ: {remap_fq1}")
    success(f"Wrote combinatorics bundle JSON: {resolved_json}")
    return bundle


def _extract_cluster_focal_specs(cl: dict[str, Any]) -> list[tuple[str, str, int, str]]:
    """Return `(locus_id, chrom, pos0, ref_allele)` for every focal target in `cl`."""
    specs: list[tuple[str, str, int, str]] = []
    cl_chrom = str(cl.get("chrom", ""))
    for site in cl.get("sites", []):
        if len(site) >= 8 and bool(site[5]):
            pos0 = int(site[0])
            alleles = site[1]
            lid = str(site[7])
            if alleles:
                specs.append((lid, cl_chrom, pos0, str(alleles[0])))
    if specs:
        return specs
    for lid in cl.get("focal_locus_ids", []):
        parts = str(lid).split(":")
        if len(parts) >= 4 and parts[1].isdigit():
            specs.append((str(lid), parts[0], int(parts[1]) - 1, parts[2]))
    return specs


def run_combinatorics_filter_remapped(
    *,
    remapped_bam: str,
    wasp_data_json: str,
    wasp_out_bam: str | None = None,
    remap_keep_bam: str | None = None,
    remap_keep_file: str | None = None,
    indel_constructor: str | None = None,
    indel_background_policy: str | None = None,
    emit_haplotype_inferred: bool = False,
    v7a_repeat_completion: bool | None = None,
    complete_repeat_searches: bool = False,
    bwa_index: str | None = None,
    alt_file: str | None = None,
    threads: int = 1,
) -> dict[str, Any]:
    """Step 2 (`wasp2-map filter-remapped`): evaluate SNV + indel remaps and emit unified `<wasp_filt.bam>`."""
    import wasp2_rust
    from mapping.filter_remap_reads import filt_remapped_reads

    json_path = Path(wasp_data_json).resolve()
    bundle = json.loads(json_path.read_text(encoding="utf-8"))
    if bundle.get("schema") != SCHEMA_COMBINATORICS_BUNDLE_V1:
        raise ValueError(f"Expected {SCHEMA_COMBINATORICS_BUNDLE_V1} in {json_path}")

    v_mode = str(bundle["variants_mode"])
    bundle_is_paired = bool(bundle.get("is_paired", True))
    c_mode = (
        normalize_constructor(indel_constructor)
        if indel_constructor is not None
        else str(bundle["indel_constructor"])
    )
    if c_mode != str(bundle["indel_constructor"]):
        raise ValueError(
            f"Constructor mismatch: make-reads used {bundle['indel_constructor']!r}, "
            f"filter-remapped received {c_mode!r}"
        )
    bg_mode = (
        normalize_background_policy(indel_background_policy)
        if indel_background_policy is not None
        else str(bundle["indel_background_policy"])
    )

    ref_path = Path(bundle["reference_file"])
    if not ref_path.is_file() or sha256_file(ref_path) != bundle["reference_sha256"]:
        raise ValueError("Reference FASTA SHA-256 mismatch against Step 1 bundle")
    alt_discovery_ref = ref_path
    raw_ref_input = bundle.get("reference_input_file")
    if raw_ref_input:
        candidate_ref = Path(str(raw_ref_input))
        if candidate_ref.is_file() and candidate_ref.resolve() == ref_path.resolve():
            alt_discovery_ref = candidate_ref
    resolved_alt_path = discover_alt_file(alt_discovery_ref, alt_file=alt_file)
    keep_bam = Path(bundle["keep_bam"])
    indel_orig_bam = Path(bundle["indel_to_remap_bam"])
    cand_fq_tsv = Path(bundle["candidate_fastq_tsv"])
    if sha256_file(cand_fq_tsv) != bundle["candidate_fastq_sha256"]:
        raise ValueError("Candidate FASTQ TSV SHA-256 mismatch against Step 1 bundle")

    remapped_bam_path = Path(remapped_bam).resolve()
    if not remapped_bam_path.is_file():
        raise FileNotFoundError(f"Remapped BAM not found: {remapped_bam_path}")

    resolved_out_bam = (
        Path(wasp_out_bam).resolve()
        if wasp_out_bam is not None
        else (Path(bundle["out_dir"]) / f"{bundle['bam_prefix']}_wasp_filt.bam").resolve()
    )
    resolved_out_bam.parent.mkdir(parents=True, exist_ok=True)

    state_bin_p_s = bundle.get("wasp_state_bin")
    state_bin_sha_s = bundle.get("wasp_state_bin_sha256")
    loaded_from_state_bin = False
    clusters: list[dict[str, Any]]
    bound_frags: list[dict[str, Any]]
    raw_pairs: dict[str, tuple[str, list[int], str, list[int]]] = {}
    if state_bin_p_s and state_bin_sha_s:
        sbp = Path(str(state_bin_p_s))
        sjs = sbp.parent / f"{bundle['bam_prefix']}_wasp_state.json_sha256"
        if (
            sbp.is_file()
            and sjs.is_file()
            and sjs.read_text(encoding="ascii").strip() == sha256_file(json_path)
        ):
            raw_sb = sbp.read_bytes()
            if hashlib.sha256(raw_sb).hexdigest() == str(state_bin_sha_s):
                sb_obj = json.loads(gzip.decompress(raw_sb).decode("utf-8"))
                clusters = [
                    {**cl, "sites": [tuple(s) for s in cl["sites"]]} for cl in sb_obj["clusters"]
                ]
                bound_frags = list(sb_obj["bound_indel_fragments"])
                raw_pairs = {
                    str(k): (str(v[0]), list(v[1]), str(v[2]), list(v[3]))
                    for k, v in sb_obj["raw_pairs_by_qname"].items()
                }
                loaded_from_state_bin = True
    if not loaded_from_state_bin:
        clusters = [{**cl, "sites": [tuple(s) for s in cl["sites"]]} for cl in bundle["clusters"]]
        bound_frags = list(bundle["bound_indel_fragments"])
        with cand_fq_tsv.open("rb") as h:
            for raw_line in h:
                line = raw_line.rstrip(b"\r\n")
                if not line:
                    continue
                qn_b, s1_b, q1_b, s2_b, q2_b = line.split(b"\t")
                raw_pairs[qn_b.decode("ascii")] = (
                    s1_b.decode("ascii").upper(),
                    _decode_phred_bytes(q1_b),
                    s2_b.decode("ascii").upper(),
                    _decode_phred_bytes(q2_b),
                )

    with tempfile.TemporaryDirectory(prefix="wasp2_comb_filt_") as td:
        tmp_dir = Path(td)
        snv_remapped_sub_bam = tmp_dir / "snv_remapped_sub.bam"
        snv_kept_bam = tmp_dir / "snv_kept.bam"
        indel_kept_bam = tmp_dir / "indel_kept.bam"

        s9_flags = _stage9_flags()
        en_9c1a = bool(s9_flags["en_9c1a"])
        en_9c1b = bool(s9_flags["en_9c1b"])
        en_9c1c = bool(s9_flags["en_9c1c"])
        en_9c2 = bool(s9_flags["en_9c2"])
        en_9c3 = bool(s9_flags["en_9c3"])
        eff_max_decoy_windows = (
            MAX_DECOY_WINDOWS_UNCAPPED_9C1B if en_9c1b else MAX_DECOY_WINDOWS_PER_FRAGMENT
        )

        offtarget_by_frag_idx: dict[int, list[tuple[str, int, int]]] = collections.defaultdict(list)
        seen_query_mates: dict[str, set[int]] = collections.defaultdict(set)
        mapped_query_mates: dict[str, set[int]] = collections.defaultdict(set)
        remap_unenumerated_by_frag_idx: set[int] = set()
        remap_both_unmapped_by_frag_idx: set[int] = set()
        remap_sec_counts: dict[tuple[str, int, int], int] = collections.Counter()
        remap_mapq0_no_xa: set[tuple[str, int, int]] = set()
        remap_prim_recs_for_9c1c: dict[tuple[str, int, int], pysam.AlignedSegment] = {}
        remap_obs_split_by_frag_idx: set[int] = set()
        remap_bwa_trace_by_frag_idx: dict[int, list[dict[str, Any]]] = collections.defaultdict(list)
        has_pure_snv = v_mode == "joint" and int(bundle.get("pure_snv_pair_count", 0)) > 0

        with (
            pysam.AlignmentFile(str(remapped_bam_path), "rb") as in_rem,
            pysam.AlignmentFile(str(snv_remapped_sub_bam), "wb", template=in_rem) as w_snv_rem,
        ):
            for rec in in_rem.fetch(until_eof=True):
                rn = rec.query_name or ""
                if rn.startswith(("wasp2i|", "wasp2o|")):
                    parts = rn.split("|")
                    if len(parts) >= 3 and parts[1].isdigit():
                        f_idx = int(parts[1])
                        m_no = 1 if rec.is_read1 else (2 if rec.is_read2 else 0)
                        if rec.is_secondary and not rec.is_unmapped:
                            remap_sec_counts[(rn, f_idx, m_no)] += 1
                        if not rec.is_secondary and not rec.is_supplementary:
                            if bundle_is_paired:
                                if rec.is_read1:
                                    seen_query_mates[rn].add(1)
                                    if not rec.is_unmapped:
                                        mapped_query_mates[rn].add(1)
                                elif rec.is_read2:
                                    seen_query_mates[rn].add(2)
                                    if not rec.is_unmapped:
                                        mapped_query_mates[rn].add(2)
                            else:
                                seen_query_mates[rn].add(1)
                                if not rec.is_unmapped:
                                    mapped_query_mates[rn].add(1)
                            if en_9c1c:
                                if not rec.is_unmapped:
                                    remap_prim_recs_for_9c1c[(rn, f_idx, m_no)] = rec
                            elif _record_has_unenumerated_multimapping(rec):
                                remap_mapq0_no_xa.add((rn, f_idx, m_no))
                            if rn.startswith("wasp2o|") and rec.has_tag("SA"):
                                remap_obs_split_by_frag_idx.add(f_idx)
                        if 0 <= f_idx < len(bound_frags):
                            cl = clusters[int(bound_frags[f_idx]["cluster_index"])]
                            if not rec.is_secondary and not rec.is_supplementary:
                                remap_bwa_trace_by_frag_idx[f_idx].append(
                                    {
                                        "query_rname": rn,
                                        "mate": 1 if rec.is_read1 else 2,
                                        "unmapped": bool(rec.is_unmapped),
                                        "chrom": rec.reference_name,
                                        "pos1": int(rec.reference_start) + 1
                                        if not rec.is_unmapped
                                        else None,
                                        "cigar": rec.cigarstring,
                                        "mapq": int(rec.mapping_quality),
                                        "AS": int(rec.get_tag("AS")) if rec.has_tag("AS") else None,
                                        "XS": int(rec.get_tag("XS")) if rec.has_tag("XS") else None,
                                        "XA": str(rec.get_tag("XA")) if rec.has_tag("XA") else None,
                                    }
                                )
                            offtarget_by_frag_idx[f_idx].extend(
                                _extract_bam_decoy_intervals(rec, cl, en_9c1b=en_9c1b)
                            )
                elif has_pure_snv:
                    w_snv_rem.write(rec)

        if en_9c1c:
            for (rn_u, f_idx_u, m_u), rec_p in remap_prim_recs_for_9c1c.items():
                if _is_primary_mate_unenumerated_9c1c(
                    rec_p, remap_sec_counts.get((rn_u, f_idx_u, m_u), 0)
                ):
                    remap_unenumerated_by_frag_idx.add(f_idx_u)
            for (_rn_u, f_idx_u, _m_u), cnt_u in remap_sec_counts.items():
                if cnt_u > 64:
                    remap_unenumerated_by_frag_idx.add(f_idx_u)
            for rn_seen, mates_seen in seen_query_mates.items():
                expected_mates = {1, 2} if bundle_is_paired else {1}
                if mates_seen == expected_mates and not mapped_query_mates.get(rn_seen):
                    parts_s = rn_seen.split("|")
                    if len(parts_s) >= 3 and parts_s[1].isdigit():
                        f_idx_um = int(parts_s[1])
                        remap_unenumerated_by_frag_idx.add(f_idx_um)
                        remap_both_unmapped_by_frag_idx.add(f_idx_um)
        else:
            for rn_u, f_idx_u, m_u in remap_mapq0_no_xa:
                if remap_sec_counts.get((rn_u, f_idx_u, m_u), 0) == 0:
                    remap_unenumerated_by_frag_idx.add(f_idx_u)
            for (_rn_u, f_idx_u, _m_u), cnt_u in remap_sec_counts.items():
                if cnt_u > 64:
                    remap_unenumerated_by_frag_idx.add(f_idx_u)

        has_fast_decoy_fetcher = hasattr(wasp2_rust, "merge_and_fetch_decoy_windows_py")
        fasta = None if has_fast_decoy_fetcher else pysam.FastaFile(str(ref_path))
        contig_lens = {} if fasta is None else dict(zip(fasta.references, fasta.lengths))
        alt_fasta: pysam.FastaFile | None = None
        alt_index: AltProjectionIndex | None = None
        alt_verified_lids_by_eval_idx: dict[int, frozenset[str]] = {}
        alt_all_loci_exempt_eval_idxs: set[int] = set()
        alt_rejection_counts: collections.Counter[str] = collections.Counter()
        alt_fragments_checked = 0
        if resolved_alt_path is not None:
            alt_fasta = fasta if fasta is not None else pysam.FastaFile(str(ref_path))
            alt_contig_lens = dict(zip(alt_fasta.references, alt_fasta.lengths))
            alt_index = AltProjectionIndex.from_alt_file(resolved_alt_path, alt_contig_lens)
        eval_inputs: list[dict[str, Any]] = []
        decoy_coords_by_frag_idx: dict[int, list[str]] = {}
        incomplete_reason_by_frag_idx: dict[int, str] = {}

        expected_mates_set = {1, 2} if bundle_is_paired else {1}
        focal_specs_by_cidx: dict[int, list[tuple[str, str, int, str]]] = {}

        try:
            for entry in bound_frags:
                f_idx = int(entry["frag_idx"])
                qn = str(entry["qname"])
                c_idx = int(entry["cluster_index"])
                s1, q1, s2, q2 = raw_pairs[qn]

                q_rnames = list(entry.get("query_rnames", []))
                obs_rn = entry.get("obs_query_rname")
                if obs_rn:
                    q_rnames.append(str(obs_rn))
                missing_query = any(
                    seen_query_mates.get(rn) != expected_mates_set for rn in q_rnames
                )
                raw_orig_unenum = bool(entry.get("orig_unenumerated_multimapper", False))
                rem_unenum = f_idx in remap_unenumerated_by_frag_idx
                # When `obs_rn` (`wasp2o|...`) was aligned in `remapped.bam`, `rem_unenum` checks full remap BWA enumeration (`-h 64,64`/`-a`):
                orig_unenum = False if (obs_rn and not missing_query) else raw_orig_unenum

                raw_hits = list(entry.get("orig_offtarget_hits", [])) + offtarget_by_frag_idx.get(
                    f_idx, []
                )
                use_unidir_decoys = has_fast_decoy_fetcher or hasattr(
                    wasp2_rust, "merge_and_clamp_decoy_intervals_py"
                )
                if has_fast_decoy_fetcher:
                    if raw_hits:
                        saturated, decoy_seqs, decoy_labels = (
                            wasp2_rust.merge_and_fetch_decoy_windows_py(
                                str(ref_path),
                                [
                                    (str(h_ch), int(h_lo), int(h_hi))
                                    for h_ch, h_lo, h_hi in raw_hits
                                ],
                                DECOY_PAD_BP,
                                eff_max_decoy_windows,
                            )
                        )
                    else:
                        saturated, decoy_seqs, decoy_labels = False, [], []
                elif use_unidir_decoys:
                    assert fasta is not None
                    saturated, merged_ivs = wasp2_rust.merge_and_clamp_decoy_intervals_py(
                        [(str(h_ch), int(h_lo), int(h_hi)) for h_ch, h_lo, h_hi in raw_hits],
                        contig_lens,
                        DECOY_PAD_BP,
                        eff_max_decoy_windows,
                    )
                    decoy_seqs = []
                    decoy_labels = []
                    for h_ch, lo, hi in merged_ivs:
                        decoy_seqs.append(fasta.fetch(h_ch, int(lo), int(hi)).upper())
                        decoy_labels.append(f"{h_ch}:{int(lo) + 1}-{int(hi)}")
                else:
                    assert fasta is not None
                    by_ch: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
                    for h_ch, h_lo, h_hi in raw_hits:
                        if h_ch in contig_lens:
                            c_len = contig_lens[h_ch]
                            by_ch[h_ch].append(
                                (
                                    max(0, int(h_lo) - DECOY_PAD_BP),
                                    min(c_len, int(h_hi) + DECOY_PAD_BP),
                                )
                            )
                    decoy_seqs = []
                    decoy_labels = []
                    saturated = False
                    for h_ch, ivs in sorted(by_ch.items()):
                        ivs.sort()
                        merged: list[list[int]] = []
                        for lo, hi in ivs:
                            if not merged or lo > merged[-1][1]:
                                merged.append([lo, hi])
                            else:
                                merged[-1][1] = max(merged[-1][1], hi)
                        for lo, hi in merged:
                            if len(decoy_labels) >= eff_max_decoy_windows:
                                saturated = True
                                break
                            w_seq = fasta.fetch(h_ch, lo, hi).upper()
                            decoy_seqs.append(w_seq)
                            decoy_seqs.append(rc_seq(w_seq))
                            decoy_labels.append(f"{h_ch}:{lo + 1}-{hi}")
                        if saturated:
                            break

                eval_idx = len(eval_inputs)
                if (
                    alt_index is not None
                    and alt_fasta is not None
                    and decoy_labels
                    and not saturated
                    and not missing_query
                ):
                    alt_fragments_checked += 1
                    focal_specs = focal_specs_by_cidx.get(c_idx)
                    if focal_specs is None:
                        focal_specs = _extract_cluster_focal_specs(clusters[c_idx])
                        focal_specs_by_cidx[c_idx] = focal_specs
                    verified_lids: list[str] = []
                    for f_lid, f_ch, f_pos0, f_ref in focal_specs:
                        ok_alt, alt_rsn = alt_index.verify_competitor_set(
                            decoy_labels=decoy_labels,
                            decoy_seqs=decoy_seqs,
                            raw_hits=raw_hits,
                            focal_chrom=f_ch,
                            focal_pos0=f_pos0,
                            focal_ref=f_ref,
                            fasta=alt_fasta,
                        )
                        if ok_alt:
                            verified_lids.append(f_lid)
                        else:
                            alt_rejection_counts[alt_rsn] += 1
                    if verified_lids:
                        alt_verified_lids_by_eval_idx[eval_idx] = frozenset(verified_lids)
                        if len(verified_lids) == len(focal_specs):
                            alt_all_loci_exempt_eval_idxs.add(eval_idx)

                decoy_coords_by_frag_idx[f_idx] = decoy_labels
                is_incomplete = missing_query or orig_unenum or rem_unenum or saturated
                if missing_query:
                    incomplete_reason_by_frag_idx[f_idx] = "missing_remapped_query_mates"
                elif f_idx in remap_both_unmapped_by_frag_idx:
                    incomplete_reason_by_frag_idx[f_idx] = "both_remapped_mates_unmapped"
                elif orig_unenum or rem_unenum:
                    incomplete_reason_by_frag_idx[f_idx] = "unenumerated_mapq0_multimapper"
                elif saturated:
                    incomplete_reason_by_frag_idx[f_idx] = "decoy_window_cap_exceeded"

                ev_item: dict[str, Any] = {
                    "qname": qn,
                    "cluster_index": c_idx,
                    "r1_seq": s1,
                    "r1_qual": q1,
                    "r2_seq": s2,
                    "r2_qual": q2,
                    "cycle_len": max(len(s1), len(s2)),
                    "decoy_windows": decoy_seqs,
                    "decoy_windows_are_unidirectional": use_unidir_decoys,
                    "mapper_search_incomplete": is_incomplete,
                }
                if bool(entry.get("orig_has_split_or_discordant", False)) or (
                    f_idx in remap_obs_split_by_frag_idx
                ):
                    ev_item["has_split_or_discordant_evidence"] = True
                eval_inputs.append(ev_item)
        finally:
            if alt_fasta is not None and alt_fasta is not fasta:
                alt_fasta.close()
            if fasta is not None:
                fasta.close()

        eff_v7a = (
            bool(v7a_repeat_completion)
            if v7a_repeat_completion is not None
            else DEFAULT_V7A_REPEAT_COMPLETION
        )
        if not bundle_is_paired:
            eff_v7a = False
        v7a_stats_meta: dict[str, Any] | None = None
        v7a_extra_decs_by_eval_idx: dict[int, list[str]] = {}
        if eff_v7a and eval_inputs and hasattr(wasp2_rust, "certify_repeat_incomplete_batch_py"):
            v7a_locs: list[int] = []
            v7a_reqs: list[tuple[dict[str, Any], dict[str, Any], str]] = []
            for idx_e, ev_d in enumerate(eval_inputs):
                f_idx_e = int(bound_frags[idx_e]["frag_idx"])
                # Corrupted/truncated `remapped.bam` missing query records (`missing_remapped_query_mates`)
                # MUST always fail closed. By contrast, `both_remapped_mates_unmapped` (`mates_seen == {1, 2}`
                # with SAM `0x4`, e.g., `50–54 bp` `focal-patch-v2` rescued insertion reads whose flanks are
                # `< 19 bp` BWA SMEM seed length) can be soundly certified by `V7a`'s exact whole-FASTA
                # `16-bp` disjoint-block scan (failing closed automatically if `< 48 bp` or high-copy).
                if (
                    ev_d["mapper_search_incomplete"]
                    and incomplete_reason_by_frag_idx.get(f_idx_e) != "missing_remapped_query_mates"
                ):
                    v7a_locs.append(idx_e)
                    v7a_reqs.append((clusters[int(ev_d["cluster_index"])], ev_d, c_mode))
            if v7a_reqs:
                v7a_cfg_kw: dict[str, Any] = {}
                if en_9c1a or en_9c2:
                    v7a_cfg_kw["engine_config"] = {
                        "enable_9c1a_obs_cutoff_fix": en_9c1a,
                        "enable_9c2_focal_distal_partition": en_9c2,
                    }
                cert_list, v7a_stats_meta = wasp2_rust.certify_repeat_incomplete_batch_py(
                    str(ref_path),
                    v7a_reqs,
                    int(bundle["insert_qual"]),
                    max(1, int(threads)),
                    **v7a_cfg_kw,
                )
                for idx_e, (cert_ok, extra_decs) in zip(v7a_locs, cert_list):
                    if not cert_ok:
                        continue
                    f_idx_e = int(bound_frags[idx_e]["frag_idx"])
                    d_cur = eval_inputs[idx_e]
                    v7a_extra_decs_by_eval_idx[idx_e] = list(extra_decs)
                    seen_d = set(d_cur["decoy_windows"])
                    d_cur["decoy_windows"] = list(d_cur["decoy_windows"]) + [
                        w for w in extra_decs if w not in seen_d
                    ]
                    d_cur["decoy_windows_are_unidirectional"] = True
                    d_cur["mapper_search_incomplete"] = False
                    incomplete_reason_by_frag_idx.pop(f_idx_e, None)

        v7b_second_pass_rescued = 0
        v7b_repeat_eval_idxs: set[int] = set()
        if complete_repeat_searches and eval_inputs:
            res_locs = [
                idx_e
                for idx_e, ev_d in enumerate(eval_inputs)
                if ev_d["mapper_search_incomplete"]
                and incomplete_reason_by_frag_idx.get(int(bound_frags[idx_e]["frag_idx"]))
                not in ("missing_remapped_query_mates", "both_remapped_mates_unmapped")
            ]
            if res_locs:
                bwa_exe = shutil.which("bwa") or "bwa"
                idx_prefix = (
                    str(Path(bwa_index).resolve()) if bwa_index is not None else str(ref_path)
                )
                if (
                    not Path(f"{idx_prefix}.bwt").is_file()
                    and not Path(f"{idx_prefix}.0123").is_file()
                ):
                    for sub_d in ("bwa-index", "bwa_index", "bwa"):
                        alt_bwa = ref_path.parent / sub_d / ref_path.name
                        if Path(f"{alt_bwa}.bwt").is_file() or Path(f"{alt_bwa}.0123").is_file():
                            idx_prefix = str(alt_bwa)
                            break
                if (
                    not Path(f"{idx_prefix}.bwt").is_file()
                    and not Path(f"{idx_prefix}.0123").is_file()
                ):
                    raise FileNotFoundError(
                        f"BWA index not found at {idx_prefix!r}; pass --bwa-index <prefix> with --complete-repeat-searches."
                    )
                v7b_fq1 = tmp_dir / "v7b_repeat_r1.fq"
                v7b_fq2 = tmp_dir / "v7b_repeat_r2.fq"
                v7b_sam = tmp_dir / "v7b_repeat.sam"
                with (
                    v7b_fq1.open("w", encoding="ascii") as w1_b,
                    v7b_fq2.open("w", encoding="ascii") as w2_b,
                ):
                    for idx_e in res_locs:
                        ent_b = bound_frags[idx_e]
                        ev_b = eval_inputs[idx_e]
                        s1_o, q1_o, s2_o, q2_o = raw_pairs[str(ev_b["qname"])]
                        oq1 = _encode_phred_quals(q1_o, clamp_93=True)
                        oq2 = _encode_phred_quals(q2_o, clamp_93=True)
                        w1_b.write(f"@v7bo|{idx_e}|0\n{s1_o}\n+\n{oq1}\n")
                        w2_b.write(f"@v7bo|{idx_e}|0\n{s2_o}\n+\n{oq2}\n")
                        for q_i, (cf_s1, cf_s2) in enumerate(ent_b.get("query_sequences", [])):
                            cq1 = "5" * len(cf_s1)
                            cq2 = "5" * len(cf_s2)
                            w1_b.write(f"@v7bi|{idx_e}|{q_i}\n{cf_s1}\n+\n{cq1}\n")
                            w2_b.write(f"@v7bi|{idx_e}|{q_i}\n{cf_s2}\n+\n{cq2}\n")
                with v7b_sam.open("wb") as os_sam:
                    subprocess.run(
                        [
                            bwa_exe,
                            "mem",
                            "-P",
                            "-a",
                            "-c",
                            "5000",
                            "-y",
                            "100",
                            "-L",
                            "5,5",
                            "-M",
                            "-t",
                            str(max(1, int(threads))),
                            idx_prefix,
                            str(v7b_fq1),
                            str(v7b_fq2),
                        ],
                        stdout=os_sam,
                        stderr=subprocess.DEVNULL,
                        check=True,
                    )
                v7b_counts: dict[tuple[str, int], int] = collections.Counter()
                v7b_hits_by_loc: dict[int, list[tuple[str, int, int]]] = collections.defaultdict(
                    list
                )
                with pysam.AlignmentFile(str(v7b_sam), "r") as sf_b:
                    for rec_b in sf_b.fetch(until_eof=True):
                        rn_b = rec_b.query_name or ""
                        parts_b = rn_b.split("|")
                        if len(parts_b) < 3 or not parts_b[1].isdigit():
                            continue
                        idx_loc = int(parts_b[1])
                        m_b = 1 if rec_b.is_read1 else 2
                        if not rec_b.is_unmapped:
                            v7b_counts[(rn_b, m_b)] += 1
                            cl_b = clusters[int(eval_inputs[idx_loc]["cluster_index"])]
                            v7b_hits_by_loc[idx_loc].extend(
                                _extract_bam_decoy_intervals(rec_b, cl_b, en_9c1b=en_9c1b)
                            )
                for idx_e in res_locs:
                    ent_b = bound_frags[idx_e]
                    f_idx_b = int(ent_b["frag_idx"])
                    n_cf = len(ent_b.get("query_sequences", []))
                    rns_check = [f"v7bo|{idx_e}|0"] + [f"v7bi|{idx_e}|{qi}" for qi in range(n_cf)]
                    # `[LOW-3]` Fix: Fail closed if ANY query mate has 0 mapped alignments OR >= 4500 hits:
                    sat_or_unmapped = any(
                        v7b_counts.get((rn_c, m_c), 0) == 0
                        or v7b_counts.get((rn_c, m_c), 0) >= 4500
                        for rn_c in rns_check
                        for m_c in (1, 2)
                    )
                    combined_hits = (
                        list(ent_b.get("orig_offtarget_hits", []))
                        + offtarget_by_frag_idx.get(f_idx_b, [])
                        + v7b_hits_by_loc.get(idx_e, [])
                    )
                    if combined_hits and has_fast_decoy_fetcher:
                        sat_dec, dec_s2, dec_l2 = wasp2_rust.merge_and_fetch_decoy_windows_py(
                            str(ref_path),
                            [(str(c), int(lo), int(hi)) for c, lo, hi in combined_hits],
                            DECOY_PAD_BP,
                            256,
                        )
                    elif combined_hits:
                        with pysam.FastaFile(str(ref_path)) as fa_fb:
                            clens_fb = dict(zip(fa_fb.references, fa_fb.lengths))
                            by_c_fb: dict[str, list[tuple[int, int]]] = collections.defaultdict(
                                list
                            )
                            for c_s, lo_s, hi_s in combined_hits:
                                if c_s in clens_fb:
                                    by_c_fb[str(c_s)].append(
                                        (
                                            max(0, int(lo_s) - DECOY_PAD_BP),
                                            min(clens_fb[c_s], int(hi_s) + DECOY_PAD_BP),
                                        )
                                    )
                            dec_s2 = []
                            dec_l2 = []
                            sat_dec = False
                            for c_s, iv_l in sorted(by_c_fb.items()):
                                iv_l.sort()
                                mg_fb: list[list[int]] = []
                                for lo_i, hi_i in iv_l:
                                    if not mg_fb or lo_i > mg_fb[-1][1]:
                                        mg_fb.append([lo_i, hi_i])
                                    else:
                                        mg_fb[-1][1] = max(mg_fb[-1][1], hi_i)
                                for lo_i, hi_i in mg_fb:
                                    if len(dec_l2) >= 256:
                                        sat_dec = True
                                        break
                                    dec_s2.append(fa_fb.fetch(c_s, lo_i, hi_i).upper())
                                    dec_l2.append(f"{c_s}:{lo_i + 1}-{hi_i}")
                                if sat_dec:
                                    break
                    else:
                        sat_dec, dec_s2, dec_l2 = (
                            False,
                            list(eval_inputs[idx_e]["decoy_windows"]),
                            decoy_coords_by_frag_idx.get(f_idx_b, []),
                        )
                    if not sat_or_unmapped and not sat_dec:
                        eval_inputs[idx_e]["decoy_windows"] = dec_s2
                        eval_inputs[idx_e]["decoy_windows_are_unidirectional"] = True
                        eval_inputs[idx_e]["mapper_search_incomplete"] = False
                        decoy_coords_by_frag_idx[f_idx_b] = dec_l2
                        incomplete_reason_by_frag_idx.pop(f_idx_b, None)
                        if v7b_hits_by_loc.get(idx_e):
                            v7b_repeat_eval_idxs.add(idx_e)
                        v7b_second_pass_rescued += 1

        alt_partial_eval_locs: list[tuple[int, frozenset[str]]] = []
        alt_partial_eval_inputs: list[dict[str, Any]] = []
        alt_exempt_lids_for_ledger: dict[int, frozenset[str]] = {}
        alt_fragments_all_loci_exempted = 0
        alt_fragments_partial_loci_exempted = 0
        if alt_index is not None and alt_verified_lids_by_eval_idx:
            for idx_e, verified_lids in sorted(alt_verified_lids_by_eval_idx.items()):
                if idx_e in v7b_repeat_eval_idxs:
                    # Never drop second-pass repeat-completion competitors.
                    continue
                f_idx_e = int(bound_frags[idx_e]["frag_idx"])
                ev_d = eval_inputs[idx_e]
                # Repeat-completion competitors from V7a have no `.alt` provenance and MUST NEVER be dropped.
                preserved_repeat_decoys = list(v7a_extra_decs_by_eval_idx.get(idx_e, []))
                if idx_e in alt_all_loci_exempt_eval_idxs:
                    ev_d["decoy_windows"] = preserved_repeat_decoys
                    if preserved_repeat_decoys:
                        ev_d["decoy_windows_are_unidirectional"] = True
                    decoy_coords_by_frag_idx[f_idx_e] = []
                    alt_fragments_all_loci_exempted += 1
                else:
                    ev_exempt = {
                        **ev_d,
                        "decoy_windows": preserved_repeat_decoys,
                        "decoy_windows_are_unidirectional": (
                            True
                            if preserved_repeat_decoys
                            else ev_d["decoy_windows_are_unidirectional"]
                        ),
                    }
                    alt_partial_eval_locs.append((idx_e, verified_lids))
                    alt_partial_eval_inputs.append(ev_exempt)
                    alt_exempt_lids_for_ledger[idx_e] = verified_lids
                    alt_fragments_partial_loci_exempted += 1

        eval_extra_kw: dict[str, Any] = {}
        if emit_haplotype_inferred or en_9c1a or en_9c2:
            eng_cfg_d: dict[str, Any] = {
                "enable_9c1a_obs_cutoff_fix": en_9c1a,
                "enable_9c2_focal_distal_partition": en_9c2,
            }
            if emit_haplotype_inferred:
                eng_cfg_d["enable_8e1_haplotype_inferred"] = True
                eng_cfg_d["phase_flip_floor"] = 0.02
            eval_extra_kw["engine_config"] = eng_cfg_d
        eval_rows = (
            wasp2_rust.evaluate_combinatorics_remap_batch_py(
                clusters,
                eval_inputs,
                constructor=c_mode,
                background_policy=bg_mode,
                insert_qual=int(bundle["insert_qual"]),
                num_threads=max(1, int(threads)),
                **eval_extra_kw,
            )
            if eval_inputs
            else []
        )
        if alt_partial_eval_inputs:
            alt_partial_rows = wasp2_rust.evaluate_combinatorics_remap_batch_py(
                clusters,
                alt_partial_eval_inputs,
                constructor=c_mode,
                background_policy=bg_mode,
                insert_qual=int(bundle["insert_qual"]),
                num_threads=max(1, int(threads)),
                **eval_extra_kw,
            )
            for (idx_e, verified_lids), p_obj in zip(alt_partial_eval_locs, alt_partial_rows):
                exempt_by_lid = {str(v["locus_id"]): v for v in p_obj["verdicts"]}
                eval_rows[idx_e]["verdicts"] = [
                    exempt_by_lid[str(v["locus_id"])]
                    if str(v["locus_id"]) in verified_lids and str(v["locus_id"]) in exempt_by_lid
                    else v
                    for v in eval_rows[idx_e]["verdicts"]
                ]

        accepted_by_qn_map: dict[str, dict[str, tuple[str, str]]] = collections.defaultdict(dict)
        inferred_by_qn_map: dict[str, dict[str, str]] = collections.defaultdict(dict)
        accepted_tags_by_qname: dict[str, tuple[str, str, str]] = {}
        inferred_tags_by_qname: dict[str, tuple[str, str]] = {}
        frag_ledger_rows: list[dict[str, Any]] = []
        filter_dispositions: collections.Counter[str] = collections.Counter(
            bundle.get("step1_dispositions", {})
        )
        filter_dispositions.pop("prepared_indel_fragments", None)

        for row_idx, r_obj in enumerate(eval_rows):
            f_idx = int(bound_frags[row_idx]["frag_idx"])
            qn = str(r_obj["qname"])
            verdicts = list(r_obj["verdicts"])
            acc_lids: list[str] = []
            acc_calls: list[str] = []
            acc_1a_flags: list[str] = []
            hi_lids: list[str] = []
            hi_calls: list[str] = []
            global_abort = False

            for v in verdicts:
                lid = str(v["locus_id"])
                acc_1b = bool(v["accepted_1b"])
                acc_1a = bool(v["accepted_1a"])
                call_s = str(v["call"])
                rsn = str(v["reason"])
                if emit_haplotype_inferred and bool(v.get("haplotype_inferred_accepted", False)):
                    hi_c = str(v.get("haplotype_inferred_call", "UNRESOLVED"))
                    if hi_c in ("REF", "ALT"):
                        hi_lids.append(lid)
                        hi_calls.append(hi_c)
                if rsn == "mapper_search_incomplete" and f_idx in incomplete_reason_by_frag_idx:
                    rsn = f"mapper_search_incomplete:{incomplete_reason_by_frag_idx[f_idx]}"
                frag_ledger_rows.append(
                    {
                        "qname": qn,
                        "locus_id": lid,
                        "constructor": c_mode,
                        "background_policy": bg_mode,
                        "accepted_1b": acc_1b,
                        "accepted_1a": acc_1a,
                        "call": call_s,
                        "reason": rsn,
                        "log_odds_alt_vs_ref": round(float(v["log_odds_alt_vs_ref"]), 4),
                        "best_ref_score": round(float(v["best_ref_score"]), 4)
                        if float(v["best_ref_score"]) > -1e100
                        else None,
                        "best_alt_score": round(float(v["best_alt_score"]), 4)
                        if float(v["best_alt_score"]) > -1e100
                        else None,
                        "best_obs_decoy_score": round(float(v["best_obs_decoy_score"]), 4)
                        if float(v["best_obs_decoy_score"]) > -1e100
                        else None,
                        "best_cf_decoy_score": round(float(v["best_cf_decoy_score"]), 4)
                        if float(v["best_cf_decoy_score"]) > -1e100
                        else None,
                        "decoy_loci": (
                            ""
                            if lid in alt_exempt_lids_for_ledger.get(row_idx, frozenset())
                            else ",".join(decoy_coords_by_frag_idx.get(f_idx, []))
                        ),
                        "bwa_query_alignments": remap_bwa_trace_by_frag_idx.get(f_idx, []),
                        "query_sequences": bound_frags[row_idx].get("query_sequences", []),
                    }
                )
                if acc_1b and call_s in ("REF", "ALT"):
                    acc_lids.append(lid)
                    acc_calls.append(call_s)
                    acc_1a_flags.append("1" if acc_1a else "0")
                    sub_lbl = "1A_and_1B" if acc_1a else "1B_only"
                    filter_dispositions[f"accepted:{call_s}:{sub_lbl}"] += 1
                else:
                    if rsn.startswith("mapper_search_incomplete") or (
                        not en_9c3 and rsn == "observed_decoy_competition"
                    ):
                        global_abort = True
                    filter_dispositions[f"not_accepted:{rsn}"] += 1

            if acc_lids and not global_abort:
                for lid_k, call_k, f1a_k in zip(acc_lids, acc_calls, acc_1a_flags):
                    accepted_by_qn_map[qn][lid_k] = (call_k, f1a_k)
            if emit_haplotype_inferred and hi_lids and not global_abort:
                for lid_h, call_h in zip(hi_lids, hi_calls):
                    inferred_by_qn_map[qn][lid_h] = call_h

        for qn_a, lmap in accepted_by_qn_map.items():
            lids_s = list(lmap.keys())
            accepted_tags_by_qname[qn_a] = (
                ",".join(lids_s),
                ",".join(lmap[k][0] for k in lids_s),
                ",".join(lmap[k][1] for k in lids_s),
            )
        for qn_h, hmap in inferred_by_qn_map.items():
            hlids = list(hmap.keys())
            inferred_tags_by_qname[qn_h] = (
                ",".join(hlids),
                ",".join(hmap[k] for k in hlids),
            )

        snv_passed_qnames: set[str] = set()
        snv_kept_raw = tmp_dir / "snv_kept_raw.bam"
        if has_pure_snv and bundle.get("snv_to_remap_bam"):
            snv_keep_txt = tmp_dir / "snv_keep_reads.txt"
            frr_kwargs: dict[str, Any] = {
                "keep_read_file": str(snv_keep_txt),
                "threads": max(1, int(threads)),
                "same_locus_slop": 0,
            }
            if (
                not bundle_is_paired
                and "is_paired" in inspect.signature(filt_remapped_reads).parameters
            ):
                frr_kwargs["is_paired"] = False
            filt_remapped_reads(
                str(bundle["snv_to_remap_bam"]),
                str(snv_remapped_sub_bam),
                str(snv_kept_raw),
                **frr_kwargs,
            )
            if snv_keep_txt.is_file():
                for line in snv_keep_txt.read_text(encoding="utf-8").splitlines():
                    qn_k = line.strip()
                    if qn_k:
                        snv_passed_qnames.add(qn_k)

        combinatorics_evaluated_qnames = {str(e["qname"]) for e in bound_frags}
        bridging_snv_qnames_set = {
            str(e["qname"]) for e in bound_frags if bool(e.get("bridging_non_cluster_snv", False))
        }

        # Build BAM header with embedded `@CO\twasp2_combinatorics_provenance:<json>`:
        prov_meta = {
            "schema": SCHEMA_COMBINATORICS_BUNDLE_V1,
            "variants_mode": v_mode,
            "indel_constructor": c_mode,
            "indel_background_policy": bg_mode,
            "indel_capture_supplement": str(bundle.get("indel_capture_supplement", "none")),
            "max_indel_len": int(bundle["max_indel_len"]),
            "sample": str(bundle["sample"]),
            "reference_sha256": str(bundle["reference_sha256"]),
            "variant_sha256": str(bundle["variant_sha256"]),
            "mask_snvs_bed_sha256": bundle.get("mask_snvs_bed_sha256"),
            "binary_variant": getattr(wasp2_rust, "__binary_variant__", "wasp2_rust"),
        }
        if emit_haplotype_inferred or en_9c3:
            prov_meta["emit_haplotype_inferred"] = bool(emit_haplotype_inferred)
        if complete_repeat_searches:
            prov_meta["repeat_search_completion_mode"] = "heuristic_bwa_mem_not_exhaustive"
        if eff_v7a:
            prov_meta["v7a_repeat_completion"] = True
        prov_comment = BAM_HEADER_PROVENANCE_PREFIX + json.dumps(
            prov_meta, separators=(",", ":"), sort_keys=True
        )

        prov_tag = f"{c_mode}:{bg_mode}"
        kept_qnames_all: set[str] = set(accepted_tags_by_qname)
        supp_entries_by_qn = {
            str(e["qname"]): e for e in bound_frags if bool(e.get("supplement_rescued", False))
        }
        with pysam.AlignmentFile(str(indel_orig_bam), "rb") as in_ind:
            hdr_dict = in_ind.header.to_dict()
            hdr_dict.setdefault("CO", []).append(prov_comment)
            stamped_header = pysam.AlignmentHeader.from_dict(hdr_dict)
            with pysam.AlignmentFile(
                str(indel_kept_bam), "wb", header=stamped_header
            ) as w_ind_kept:
                for rec in in_ind.fetch(until_eof=True):
                    qn = rec.query_name or ""
                    # `[MEDIUM-1]`: Keep `<wasp_filt.bam>` & `remap_keep_file` 100% invariant to `--emit-haplotype-inferred`
                    # (zero unaccepted reads injected into primary BAM; zero `--variants joint` duplicate records;
                    # non-reserved `WH:Z` / `WT:Z` user tags instead of standard SAM `HI:i`!):
                    if (
                        qn in accepted_tags_by_qname
                        and not rec.is_secondary
                        and not rec.is_supplementary
                    ):
                        wi_s, wa_s, wc_s = accepted_tags_by_qname[qn]
                        rec.set_tag("WI", wi_s, value_type="Z")
                        rec.set_tag("WA", wa_s, value_type="Z")
                        rec.set_tag("WC", wc_s, value_type="Z")
                        if qn in inferred_tags_by_qname:
                            wh_s, wt_s = inferred_tags_by_qname[qn]
                            rec.set_tag("WH", wh_s, value_type="Z")
                            rec.set_tag("WT", wt_s, value_type="Z")
                        rec.set_tag("WP", prov_tag, value_type="Z")
                        # Mark `WS:i:0` so pure-SNV `BamCounter` never counts unapproved cluster SNPs
                        # (unless `en_9c3` verified a non-cluster bridging SNV via `snv_passed_qnames`):
                        ws_flag = (
                            1
                            if (
                                en_9c3 and qn in bridging_snv_qnames_set and qn in snv_passed_qnames
                            )
                            else 0
                        )
                        rec.set_tag("WS", ws_flag, value_type="i")
                        w_ind_kept.write(rec)

                # Emit clean coordinate-anchored primary pair records ONLY for directly accepted supplement-rescued fragments:
                for qn_sup, e_sup in sorted(supp_entries_by_qn.items()):
                    if qn_sup not in accepted_tags_by_qname:
                        continue
                    wi_s, wa_s, wc_s = accepted_tags_by_qname[qn_sup]
                    ch_a, p1_a, p2_a, r1_rev_a = e_sup["supplement_anchor"]
                    tid_a = stamped_header.get_tid(str(ch_a))
                    if tid_a < 0:
                        continue
                    s1_raw, q1_raw, s2_raw, q2_raw = raw_pairs[qn_sup]
                    m1_seq = rc_seq(s1_raw) if r1_rev_a else s1_raw
                    m1_qual = list(reversed(q1_raw)) if r1_rev_a else list(q1_raw)
                    m2_rev = not bool(r1_rev_a)
                    m2_seq = rc_seq(s2_raw) if m2_rev else s2_raw
                    m2_qual = list(reversed(q2_raw)) if m2_rev else list(q2_raw)

                    from wasp2.indel_capture_supplement import build_rescued_grch38_cigar

                    bij_info = e_sup.get("supplement_bijective_anchor") or {}
                    m1_dins = int(bij_info.get("m1_delta_ins", 0))
                    m2_dins = int(bij_info.get("m2_delta_ins", 0))
                    f_pos0_b = int(bij_info.get("focal_pos0", int(p1_a)))
                    r_len_b = int(bij_info.get("ref_len", 1))
                    a_len_b = int(bij_info.get("alt_len", 1))
                    is_alt_win = "ALT" in wa_s.split(",")

                    t_contig_len = int(stamped_header.get_reference_length(ch_a))
                    m1_clamped, m1_cigar = build_rescued_grch38_cigar(
                        int(p1_a),
                        m1_dins,
                        len(m1_seq),
                        t_contig_len,
                        f_pos0_b,
                        r_len_b,
                        a_len_b,
                        is_alt_win,
                    )
                    m2_clamped, m2_cigar = build_rescued_grch38_cigar(
                        int(p2_a),
                        m2_dins,
                        len(m2_seq),
                        t_contig_len,
                        f_pos0_b,
                        r_len_b,
                        a_len_b,
                        is_alt_win,
                    )
                    for (
                        is_r1,
                        m_seq,
                        m_qual,
                        m_pos_clamped,
                        o_pos_clamped,
                        cigar_s,
                        m_dins,
                        is_rv,
                        o_rv,
                    ) in (
                        (
                            True,
                            m1_seq,
                            m1_qual,
                            m1_clamped,
                            m2_clamped,
                            m1_cigar,
                            m1_dins,
                            bool(r1_rev_a),
                            m2_rev,
                        ),
                        (
                            False,
                            m2_seq,
                            m2_qual,
                            m2_clamped,
                            m1_clamped,
                            m2_cigar,
                            m2_dins,
                            m2_rev,
                            bool(r1_rev_a),
                        ),
                    ):
                        seg = pysam.AlignedSegment(stamped_header)
                        seg.query_name = qn_sup
                        seg.query_sequence = m_seq
                        seg.flag = (
                            0x1
                            | 0x2
                            | (0x10 if is_rv else 0)
                            | (0x20 if o_rv else 0)
                            | (0x40 if is_r1 else 0x80)
                        )
                        seg.reference_id = tid_a
                        seg.reference_start = m_pos_clamped
                        seg.mapping_quality = 60
                        seg.cigarstring = cigar_s
                        seg.query_qualities = pysam.qualitystring_to_array(
                            _encode_phred_quals(m_qual, clamp_93=True)
                        )
                        seg.next_reference_id = tid_a
                        seg.next_reference_start = o_pos_clamped
                        seg.template_length = 0
                        for aux_k, aux_v in dict(e_sup.get("preserved_aux_tags", {})).items():
                            seg.set_tag(str(aux_k), str(aux_v), value_type="Z")
                        seg.set_tag("WI", wi_s, value_type="Z")
                        seg.set_tag("WA", wa_s, value_type="Z")
                        seg.set_tag("WC", wc_s, value_type="Z")
                        if qn_sup in inferred_tags_by_qname:
                            wh_s, wt_s = inferred_tags_by_qname[qn_sup]
                            seg.set_tag("WH", wh_s, value_type="Z")
                            seg.set_tag("WT", wt_s, value_type="Z")
                        seg.set_tag("WP", prov_tag, value_type="Z")
                        seg.set_tag(
                            "WR",
                            str(bundle.get("indel_capture_supplement", "local-indel-patch-v1")),
                            value_type="Z",
                        )
                        seg.set_tag("WE", int(m_dins), value_type="i")
                        seg.set_tag("WS", 0, value_type="i")
                        w_ind_kept.write(seg)

        sup_fb_path_s = bundle.get("supplement_fallback_bam")
        extra_bams_list: list[Path] = [indel_kept_bam]

        if has_pure_snv and bundle.get("snv_to_remap_bam") and snv_kept_raw.is_file():
            # `[HIGH-4]` Fix: Never emit a fragment from `snv_kept_raw` if it was evaluated by the
            # combinatorics indel pipeline (`qn in combinatorics_evaluated_qnames`)! Bridging fragments
            # (`qn in bridging_snv_qnames_set`) are ONLY emitted from `indel_kept_bam` with `WS:i:1`
            # when they pass BOTH combinatorics indel filtering AND `snv_passed_qnames`!
            if supp_entries_by_qn or combinatorics_evaluated_qnames:
                with (
                    pysam.AlignmentFile(str(snv_kept_raw), "rb") as r_sk,
                    pysam.AlignmentFile(str(snv_kept_bam), "wb", template=r_sk) as w_sk,
                ):
                    for rec in r_sk.fetch(until_eof=True):
                        qn_sk = rec.query_name or ""
                        if (
                            qn_sk not in accepted_tags_by_qname
                            and qn_sk not in combinatorics_evaluated_qnames
                        ):
                            w_sk.write(rec)
            else:
                snv_kept_raw.replace(snv_kept_bam)
            extra_bams_list.append(snv_kept_bam)
            for qn_k in snv_passed_qnames:
                if (
                    qn_k not in accepted_tags_by_qname
                    and qn_k not in combinatorics_evaluated_qnames
                ):
                    kept_qnames_all.add(qn_k)

        if remap_keep_file is not None:
            Path(remap_keep_file).write_text(
                "".join(f"{qn}\n" for qn in sorted(kept_qnames_all)), encoding="utf-8"
            )

        if remap_keep_bam is not None:
            if hasattr(wasp2_rust, "sort_and_merge_small_bams_py"):
                wasp2_rust.sort_and_merge_small_bams_py(
                    [str(p) for p in extra_bams_list],
                    str(remap_keep_bam),
                    False,
                    max(1, int(threads)),
                )
            else:
                unsorted_rk = tmp_dir / "remap_keep_unsorted.bam"
                pysam.merge(
                    "-f",
                    "-@",
                    str(max(1, int(threads))),
                    str(unsorted_rk),
                    *[str(p) for p in extra_bams_list],
                )
                pysam.sort(
                    "-@", str(max(1, int(threads))), "-o", str(remap_keep_bam), str(unsorted_rk)
                )

        if hasattr(wasp2_rust, "merge_sorted_bams_and_index_py"):
            wasp2_rust.merge_sorted_bams_and_index_py(
                str(keep_bam),
                [str(p) for p in extra_bams_list],
                str(resolved_out_bam),
                prov_comment,
                str(sup_fb_path_s) if (sup_fb_path_s and Path(sup_fb_path_s).is_file()) else None,
                sorted(accepted_tags_by_qname),
                True,
                max(1, int(threads)),
            )
        else:
            stamped_keep_bam = tmp_dir / "keep_stamped.bam"
            with pysam.AlignmentFile(str(keep_bam), "rb") as in_kp:
                kp_hdr = in_kp.header.to_dict()
                kp_hdr.setdefault("CO", []).append(prov_comment)
                with pysam.AlignmentFile(
                    str(stamped_keep_bam), "wb", header=pysam.AlignmentHeader.from_dict(kp_hdr)
                ) as w_kp:
                    for rec in in_kp.fetch(until_eof=True):
                        w_kp.write(rec)
                    if sup_fb_path_s and Path(sup_fb_path_s).is_file():
                        with pysam.AlignmentFile(str(sup_fb_path_s), "rb") as in_sfb:
                            for rec in in_sfb.fetch(until_eof=True):
                                rqn = rec.query_name or ""
                                if rqn not in accepted_tags_by_qname:
                                    w_kp.write(rec)
            bams_to_merge: list[Path] = [stamped_keep_bam, *extra_bams_list]
            unsorted_merged = tmp_dir / "merged_unsorted.bam"
            pysam.merge(
                "-f",
                "-@",
                str(max(1, int(threads))),
                str(unsorted_merged),
                *[str(p) for p in bams_to_merge],
            )
            pysam.sort(
                "-@", str(max(1, int(threads))), "-o", str(resolved_out_bam), str(unsorted_merged)
            )
            pysam.index(str(resolved_out_bam))
        if emit_haplotype_inferred:
            Path(f"{resolved_out_bam}.haplotype_inferred.json").write_text(
                json.dumps(
                    {"inferred_tags_by_qname": inferred_tags_by_qname}, indent=2, sort_keys=True
                )
                + "\n",
                encoding="utf-8",
            )

    out_stem = resolved_out_bam.stem if resolved_out_bam.suffix else resolved_out_bam.name
    frags_tsv = resolved_out_bam.parent / f"{out_stem}.indel_fragments.tsv"
    traces_jsonl = resolved_out_bam.parent / f"{out_stem}.indel_fragments_trace.jsonl"
    audit_json = resolved_out_bam.parent / f"{out_stem}.indel_filter_audit.json"

    tsv_chunks = [
        "qname\tlocus_id\tconstructor\tbackground_policy\taccepted_1b\taccepted_1a\t"
        "call\treason\tlog_odds_alt_vs_ref\tbest_ref_score\tbest_alt_score\tdecoy_loci\n"
    ]
    jsonl_chunks: list[str] = []
    _dumps_compact = json.dumps
    for r in frag_ledger_rows:
        br = f"{r['best_ref_score']:.4f}" if r["best_ref_score"] is not None else "NA"
        ba = f"{r['best_alt_score']:.4f}" if r["best_alt_score"] is not None else "NA"
        tsv_chunks.append(
            f"{r['qname']}\t{r['locus_id']}\t{r['constructor']}\t{r['background_policy']}\t"
            f"{str(r['accepted_1b']).lower()}\t{str(r['accepted_1a']).lower()}\t{r['call']}\t"
            f"{r['reason']}\t{r['log_odds_alt_vs_ref']:.4f}\t{br}\t{ba}\t{r['decoy_loci']}\n"
        )
        jsonl_chunks.append(_dumps_compact(r, separators=(",", ":"), sort_keys=True) + "\n")
    frags_tsv.write_text("".join(tsv_chunks), encoding="utf-8")
    traces_jsonl.write_text("".join(jsonl_chunks), encoding="utf-8")

    audit_payload = {
        "schema": SCHEMA_COMBINATORICS_AUDIT_V1,
        "stage": "filter_remapped",
        "variants_mode": v_mode,
        "indel_constructor": c_mode,
        "indel_background_policy": bg_mode,
        "provenance": prov_meta,
        "wasp_out_bam": str(resolved_out_bam),
        "indel_fragments_tsv": str(frags_tsv),
        "indel_fragments_trace_jsonl": str(traces_jsonl),
        "accepted_indel_fragments": len(accepted_tags_by_qname),
        "v7a_repeat_completion_enabled": eff_v7a,
        "v7a_repeat_completion_stats": v7a_stats_meta,
        "complete_repeat_searches_opt_in": bool(complete_repeat_searches),
        "complete_repeat_searches_rescued": v7b_second_pass_rescued,
        "dispositions": dict(sorted(filter_dispositions.items())),
    }
    if alt_index is not None:
        audit_payload["alt_contig_projection"] = {
            "alt_file": str(alt_index.alt_path),
            "file_corrupt": alt_index.file_corrupt,
            "valid_alt_contigs": alt_index.valid_alt_contig_count,
            "ambiguous_alt_contigs": alt_index.ambiguous_alt_contig_count,
            "fragments_checked": alt_fragments_checked,
            "fragments_all_loci_exempted": alt_fragments_all_loci_exempted,
            "fragments_partial_loci_exempted": alt_fragments_partial_loci_exempted,
            "rejection_reasons": dict(sorted(alt_rejection_counts.items())),
        }
    audit_json.write_text(json.dumps(audit_payload, indent=2) + "\n", encoding="utf-8")
    success(f"Wrote WASP filtered BAM ({v_mode} mode): {resolved_out_bam}")
    success(f"Wrote indel fragment ledger & trace: {frags_tsv}")
    return audit_payload


def _apply_offset_adjustment(
    ref_c: int, alt_c: int, eta: float
) -> tuple[float | None, float | None, float | None]:
    tot = ref_c + alt_c
    if tot == 0 or eta <= 0.0:
        return None, None, None
    p_obs = alt_c / tot
    th = invert_observed_alt_fraction(p_obs, eta)
    lo = min(
        invert_observed_alt_fraction(p_obs, eta * 1.10),
        invert_observed_alt_fraction(p_obs, eta * 0.90),
    )
    hi = max(
        invert_observed_alt_fraction(p_obs, eta * 1.10),
        invert_observed_alt_fraction(p_obs, eta * 0.90),
    )
    return round(th, 6), round(lo, 6), round(hi, 6)


def _resolve_eta_for_indel(
    offset_spec: str | None,
    constructor: str,
    direction: str,
) -> tuple[float | None, float | None]:
    if offset_spec is None:
        return None, None
    spec = offset_spec.strip()
    if spec.lower() in ("", "none", "null", "false"):
        return None, None
    try:
        val = float(spec)
        if val <= 0:
            raise ValueError("--emit-capture-offset numeric value must be > 0")
        return val, 0.0
    except ValueError as exc:
        if "must be > 0" in str(exc):
            raise

    p = Path(spec)
    if p.is_file():
        data = json.loads(p.read_text(encoding="utf-8"))
        arm_key = (
            "2A_twin5p__1B_expanded_admission"
            if constructor == "twin5p"
            else "2B_shared_footprint__1B_expanded_admission"
        )
        block = data.get("r100", data)
        if arm_key in block and direction in block[arm_key]:
            entry = block[arm_key][direction]
            se_v = (
                float(entry["se_log_eta"])
                if "se_log_eta" in entry and entry["se_log_eta"] is not None
                else None
            )
            return float(entry["eta_dev_frozen"]), se_v
    raise ValueError(
        f"Could not resolve --emit-capture-offset {offset_spec!r}; pass 'none', a positive float, "
        "or path to a calibrated Stage 4 JSON file."
    )


def _map_variants_to_bed_regions(
    variants_list: list[dict[str, Any]],
    region_file: str | None,
    use_region_names: bool,
) -> dict[tuple[str, int, str, str], list[str]] | None:
    if region_file is None:
        return None
    reg_path = Path(region_file).resolve()
    if not reg_path.is_file():
        raise FileNotFoundError(f"Region file not found: {reg_path}")
    out_map: dict[tuple[str, int, str, str], list[str]] = collections.defaultdict(list)
    if not variants_list:
        return out_map

    with tempfile.TemporaryDirectory(prefix="wasp2_comb_reg_") as td:
        tdir = Path(td)
        a_bed = tdir / "variants_a.bed"
        ab_bed = tdir / "intersect_ab.bed"
        with a_bed.open("w", encoding="utf-8") as wa:
            for v in variants_list:
                p0 = int(v["pos1"]) - 1
                p1 = p0 + len(str(v["ref"]))
                wa.write(f"{v['chrom']}\t{p0}\t{p1}\t{v['pos1']}\t{v['ref']}\t{v['alt']}\n")
        if shutil.which("bedtools") is None:
            raise FileNotFoundError(
                "bedtools is required for --region / --feature intersection but was not found on PATH. "
                "Install bedtools (e.g., `mamba install -c bioconda bedtools`)."
            )
        with ab_bed.open("w", encoding="utf-8") as wab:
            subprocess.run(
                ["bedtools", "intersect", "-a", str(a_bed), "-b", str(reg_path), "-wa", "-wb"],
                stdout=wab,
                check=True,
            )
        for line in ab_bed.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            ch, pos1_s, ref_a, alt_a = cols[0], cols[3], cols[4], cols[5]
            b_cols = cols[6:]
            reg_name = (
                b_cols[3]
                if (use_region_names and len(b_cols) >= 4 and b_cols[3] not in ("", "."))
                else f"{b_cols[0]}_{b_cols[1]}_{b_cols[2]}"
            )
            key = (ch, int(pos1_s), ref_a, alt_a)
            if reg_name not in out_map[key]:
                out_map[key].append(reg_name)
    return out_map


def _extract_and_validate_bam_provenance(
    bam_path: Path,
    expected_variants_mode: str,
    expected_ref_sha256: str,
    expected_vcf_sha256: str,
    expected_sample: str,
    expected_mask_sha256: str | None,
) -> dict[str, Any]:
    """Read and validate `@CO\twasp2_combinatorics_provenance:` from `<wasp_filt.bam>`."""
    found_prov: list[dict[str, Any]] = []
    with pysam.AlignmentFile(str(bam_path), "rb") as in_bam:
        hdr = in_bam.header.to_dict()
        for co in hdr.get("CO", []):
            if str(co).startswith(BAM_HEADER_PROVENANCE_PREFIX):
                payload_s = str(co)[len(BAM_HEADER_PROVENANCE_PREFIX) :]
                found_prov.append(json.loads(payload_s))

    if not found_prov:
        raise ValueError(
            f"BAM {bam_path} lacks required '{BAM_HEADER_PROVENANCE_PREFIX}' header metadata. "
            "Run `wasp2-map make-reads --variants {indel,joint}` followed by "
            "`wasp2-map filter-remapped` before counting."
        )

    prov = found_prov[-1]
    if prov.get("schema") != SCHEMA_COMBINATORICS_BUNDLE_V1:
        raise ValueError(f"Unsupported BAM provenance schema in {bam_path}: {prov.get('schema')!r}")
    if expected_variants_mode == "joint" and prov.get("variants_mode") != "joint":
        raise ValueError(
            f"Mode mismatch: `wasp2-count --variants joint` called on BAM filtered with "
            f"--variants {prov.get('variants_mode')!r}"
        )
    if prov.get("sample") != expected_sample:
        raise ValueError(
            f"Donor sample mismatch: BAM filtered for {prov.get('sample')!r}, "
            f"count-variants received {expected_sample!r}"
        )
    if prov.get("reference_sha256") != expected_ref_sha256:
        raise ValueError("Reference FASTA SHA-256 differs from filtered BAM provenance")
    if prov.get("variant_sha256") != expected_vcf_sha256:
        raise ValueError("Variant VCF SHA-256 differs from filtered BAM provenance")
    if prov.get("mask_snvs_bed_sha256") != expected_mask_sha256:
        raise ValueError("--mask-snvs-bed SHA-256 differs from filtered BAM provenance")
    return prov


def run_combinatorics_count_variants(
    *,
    bam_file: str,
    variant_file: str,
    reference: str | None = None,
    variants_mode: str = "indel",
    samples: list[str] | None = None,
    region_file: str | None = None,
    use_region_names: bool = False,
    out_file: str | None = None,
    admission_mode: str = "expanded-1b",
    emit_capture_offset: str | None = None,
    emit_haplotype_inferred: bool = False,
    max_indel_len: int | None = None,
    dedup_scope: str = "auto",
    mask_snvs_bed: str | None = None,
    biallelic_only: bool = True,
) -> dict[str, Any]:
    """Step 3 (`wasp2-count count-variants --variants {indel, joint}`): count alleles from `<wasp_filt.bam>`."""
    if not biallelic_only:
        raise ValueError(
            "Bulk allele counting requires biallelic variants; "
            "--include-multiallelic is not supported. Normalize and filter the input first."
        )
    from wasp2.samples import normalize_names

    v_mode = normalize_variant_mode(variants_mode)
    adm_mode = normalize_admission_mode(admission_mode)
    d_scope = normalize_dedup_scope(dedup_scope)
    eff_dedup = (
        ("per-region" if region_file is not None else "per-target")
        if d_scope == "auto"
        else d_scope
    )

    bam_path = Path(bam_file).resolve()
    if not bam_path.is_file():
        raise FileNotFoundError(f"BAM file not found: {bam_path}")
    variant_path = Path(variant_file).resolve()
    if not variant_path.is_file():
        raise FileNotFoundError(f"Variant file not found: {variant_path}")

    ref_path, contig_lengths = validate_reference_fasta(reference)
    mask_bed_path, masked_snvs = load_masked_snv_positions(mask_snvs_bed)
    ref_sha = sha256_file(ref_path)
    vcf_sha = sha256_file(variant_path)
    mask_sha = sha256_file(mask_bed_path) if mask_bed_path is not None else None

    norm_samples = normalize_names(samples)
    selected_sample = None
    if norm_samples is not None:
        if len(norm_samples) != 1:
            raise ValueError(
                f"Single donor sample required for {v_mode} counting (got {norm_samples})"
            )
        selected_sample = norm_samples[0]

    # Peek sample from VCF first so provenance check verifies exact donor sample identity:
    vf_peek = pysam.VariantFile(str(variant_path))
    vcf_samps = list(vf_peek.header.samples)
    vf_peek.close()
    resolved_sample = (
        selected_sample
        if selected_sample is not None
        else (vcf_samps[0] if len(vcf_samps) == 1 else "")
    )

    bam_prov = _extract_and_validate_bam_provenance(
        bam_path=bam_path,
        expected_variants_mode=v_mode,
        expected_ref_sha256=ref_sha,
        expected_vcf_sha256=vcf_sha,
        expected_sample=resolved_sample,
        expected_mask_sha256=mask_sha,
    )
    if emit_haplotype_inferred and not bool(bam_prov.get("emit_haplotype_inferred", False)):
        raise ValueError(
            "--emit-haplotype-inferred requires a filtered BAM produced with "
            "`wasp2-map filter-remapped --emit-haplotype-inferred` (missing emit_haplotype_inferred "
            "provenance in BAM @CO header)."
        )
    eff_emit_capture_offset = (
        None
        if (
            emit_capture_offset is not None
            and emit_capture_offset.strip().lower() in ("", "none", "null", "false")
        )
        else emit_capture_offset
    )
    eff_max_indel_len = (
        validate_max_indel_len(max_indel_len)
        if max_indel_len is not None
        else int(bam_prov["max_indel_len"])
    )
    if max_indel_len is not None and eff_max_indel_len != int(bam_prov["max_indel_len"]):
        raise ValueError(
            f"--max-indel-len mismatch: BAM filtered with {bam_prov['max_indel_len']}, "
            f"count-variants received {eff_max_indel_len}"
        )

    parsed = parse_vcf_for_combinatorics(
        variant_file=variant_path,
        ref_path=ref_path,
        contig_lengths=contig_lengths,
        selected_sample=resolved_sample,
        max_indel_len=eff_max_indel_len,
        variants_mode=str(bam_prov["variants_mode"]),
        masked_snv_positions=masked_snvs,
    )
    focal_indels: list[dict[str, Any]] = parsed["focal_indels"]
    cluster_focal_snvs: dict[str, dict[str, Any]] = parsed["cluster_focal_snvs"]
    phased_het_snvs: list[dict[str, Any]] = parsed["phased_het_snvs"]

    from wasp2.contigs import validate_bam_contigs_against_names

    target_contigs = [t["chrom"] for t in focal_indels]
    if v_mode == "joint":
        target_contigs.extend(snv["chrom"] for snv in phased_het_snvs)
    validate_bam_contigs_against_names(
        bam_path,
        target_contigs,
        right_label=f"variants ({variant_path.name})",
    )

    detected_constructor = str(bam_prov["indel_constructor"])
    detected_bg_policy = str(bam_prov["indel_background_policy"])

    # Build unified target catalog (`focal_indels` + `phased_het_snvs` when `v_mode == "joint"`):
    all_targets_by_lid: dict[str, dict[str, Any]] = {}
    for t in focal_indels:
        all_targets_by_lid[t["locus_id"]] = {**t, "variant_type": "indel"}
    if v_mode == "joint":
        for snv in phased_het_snvs:
            lid = snv["locus_id"]
            all_targets_by_lid[lid] = {
                "locus_id": lid,
                "chrom": snv["chrom"],
                "pos0": snv["pos0"],
                "pos1": snv["pos1"],
                "ref": snv["ref"],
                "alt": snv["alt"],
                "GT": snv["raw_gt"],
                "variant_type": "snv",
                "is_cluster_snv": lid in cluster_focal_snvs,
            }

    # Map targets to genomic regions if `--region` is provided:
    reg_map = _map_variants_to_bed_regions(
        list(all_targets_by_lid.values()), region_file, use_region_names
    )

    # Pure-SNV position lookup (`WS != 0` blocks unapproved cluster reads; under `en_9c3`,
    # pure-SNV reads outside `[capture_lo0, capture_hi0)` can count SNVs inside `[win_lo0, win_hi0)`):
    en_9c3_cnt = bool(_stage9_flags()["en_9c3"])
    pure_snvs_by_chrom_pos1: dict[tuple[str, int], dict[str, Any]] = {}
    if v_mode == "joint":
        for snv in phased_het_snvs:
            if en_9c3_cnt or snv["locus_id"] not in cluster_focal_snvs:
                pure_snvs_by_chrom_pos1[(snv["chrom"], int(snv["pos1"]))] = snv

    # Stream `<wasp_filt.bam>` once to harvest:
    #  1) `WI`/`WA`/`WC`-certified calls (for focal indels AND cluster-interior SNVs),
    #  2) Pure-SNV base observations on records WITHOUT `WS == 0` (`seen_pure_snv_qnames` deduplicated per fragment!).
    # Each physical fragment (`qname`) contributes AT MOST ONE observation per `(locus_id, qname)`!
    certified_frag_calls: dict[tuple[str, str], tuple[str, bool]] = {}
    pure_snv_frag_calls: dict[tuple[str, str], str] = {}

    import wasp2_rust

    if hasattr(wasp2_rust, "harvest_combinatorics_bam_tags_py"):
        pure_snv_specs = [
            (
                str(snv["chrom"]),
                int(snv["pos1"]),
                str(snv["locus_id"]),
                str(snv["ref"]),
                str(snv["alt"]),
            )
            for snv in pure_snvs_by_chrom_pos1.values()
        ]
        cert_list, snv_list = wasp2_rust.harvest_combinatorics_bam_tags_py(
            str(bam_path),
            list(all_targets_by_lid.keys()),
            pure_snv_specs,
            v_mode == "joint",
            4,
        )
        for lid, qn, call_s, is_1a in cert_list:
            certified_frag_calls[(str(lid), str(qn))] = (str(call_s), bool(is_1a))
        for lid, qn, call_s in snv_list:
            pure_snv_frag_calls[(str(lid), str(qn))] = str(call_s)
    else:
        with pysam.AlignmentFile(str(bam_path), "rb") as in_bam:
            for rec in in_bam.fetch(until_eof=True):
                if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                    continue
                qn = rec.query_name or ""
                if not qn:
                    continue
                if rec.has_tag("WI") and rec.has_tag("WA"):
                    wi_list = str(rec.get_tag("WI")).split(",")
                    wa_list = str(rec.get_tag("WA")).split(",")
                    wc_list = (
                        str(rec.get_tag("WC")).split(",")
                        if rec.has_tag("WC")
                        else ["0"] * len(wi_list)
                    )
                    for lid, call_s, c1a_s in zip(wi_list, wa_list, wc_list):
                        if call_s in ("REF", "ALT") and lid in all_targets_by_lid:
                            prev = certified_frag_calls.get((lid, qn))
                            if prev is None:
                                certified_frag_calls[(lid, qn)] = (call_s, c1a_s == "1")
                            else:
                                certified_frag_calls[(lid, qn)] = (
                                    prev[0],
                                    prev[1] or (c1a_s == "1"),
                                )

                # Pure-SNV pileup on records NOT barred by `WS == 0`:
                ws_val = int(rec.get_tag("WS")) if rec.has_tag("WS") else 1
                if (
                    v_mode == "joint"
                    and ws_val != 0
                    and rec.reference_name is not None
                    and rec.query_sequence
                ):
                    ch = str(rec.reference_name)
                    seq_s = str(rec.query_sequence).upper()
                    for qpos, rpos in rec.get_aligned_pairs(matches_only=True):
                        if qpos is None or rpos is None:
                            continue
                        snv_meta = pure_snvs_by_chrom_pos1.get((ch, int(rpos) + 1))
                        if snv_meta is not None:
                            lid = snv_meta["locus_id"]
                            if (lid, qn) not in pure_snv_frag_calls:
                                base = seq_s[int(qpos)]
                                if base == snv_meta["ref"]:
                                    pure_snv_frag_calls[(lid, qn)] = "REF"
                                elif base == snv_meta["alt"]:
                                    pure_snv_frag_calls[(lid, qn)] = "ALT"

    inferred_frag_calls: dict[tuple[str, str], str] = {}
    if emit_haplotype_inferred:
        hi_sidecar_json = Path(f"{bam_path}.haplotype_inferred.json")
        if hi_sidecar_json.is_file():
            hi_payload = json.loads(hi_sidecar_json.read_text(encoding="utf-8"))
            for qn_h, (wh_s, wt_s) in hi_payload.get("inferred_tags_by_qname", {}).items():
                for lid_h, call_h in zip(str(wh_s).split(","), str(wt_s).split(",")):
                    if call_h in ("REF", "ALT") and lid_h in all_targets_by_lid:
                        inferred_frag_calls[(lid_h, str(qn_h))] = call_h
        with pysam.AlignmentFile(str(bam_path), "rb") as in_hi:
            for rec in in_hi.fetch(until_eof=True):
                if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                    continue
                qn_h = rec.query_name or ""
                if qn_h and rec.has_tag("WH") and rec.has_tag("WT"):
                    for lid_h, call_h in zip(
                        str(rec.get_tag("WH")).split(","), str(rec.get_tag("WT")).split(",")
                    ):
                        if call_h in ("REF", "ALT") and lid_h in all_targets_by_lid:
                            inferred_frag_calls[(lid_h, qn_h)] = call_h

    # Combine candidate `(locus_id, qname) -> (call, is_1a)` observations:
    all_obs_by_lid: dict[str, list[tuple[str, str, bool]]] = collections.defaultdict(list)
    for (lid, qn), (call_s, is_1a) in sorted(certified_frag_calls.items()):
        all_obs_by_lid[lid].append((qn, call_s, is_1a))
    for (lid, qn), call_s in sorted(pure_snv_frag_calls.items()):
        if (lid, qn) not in certified_frag_calls:
            all_obs_by_lid[lid].append((qn, call_s, True))

    # Build output rows (with optional region-level fragment deduplication so 1 fragment = 1 count per region!):
    primary_rows: list[dict[str, Any]] = []
    per_target_1b: dict[str, tuple[int, int]] = {}
    per_target_1a: dict[str, tuple[int, int]] = {}
    region_dedup_dropped = 0

    # First compute per-target ungrouped 1B and 1A counts for the indel sidecar table:
    for t in focal_indels:
        lid = t["locus_id"]
        obs = all_obs_by_lid.get(lid, [])
        r1b = sum(1 for _, c, _ in obs if c == "REF")
        a1b = sum(1 for _, c, _ in obs if c == "ALT")
        r1a = sum(1 for _, c, ok1a in obs if ok1a and c == "REF")
        a1a = sum(1 for _, c, ok1a in obs if ok1a and c == "ALT")
        per_target_1b[lid] = (r1b, a1b)
        per_target_1a[lid] = (r1a, a1a)

    # Emit primary `counts.tsv` rows (sorted deterministically by `(chrom, pos1)`):
    sorted_targets = sorted(
        all_targets_by_lid.values(),
        key=lambda x: (str(x["chrom"]), int(x["pos1"]), 0 if x["variant_type"] == "indel" else 1),
    )

    seen_qnames_in_region: dict[str, set[str]] = collections.defaultdict(set)

    for t in sorted_targets:
        if v_mode == "indel" and t["variant_type"] != "indel":
            continue
        lid = t["locus_id"]
        tkey = (str(t["chrom"]), int(t["pos1"]), str(t["ref"]), str(t["alt"]))
        regions_for_t: list[str | None]
        if reg_map is None:
            regions_for_t = [None]
        else:
            matched_regs = reg_map.get(tkey, [])
            if not matched_regs:
                continue
            regions_for_t = list(matched_regs)

        obs_filtered = [
            (qn, c)
            for qn, c, ok1a in all_obs_by_lid.get(lid, [])
            if (adm_mode == "expanded-1b" or ok1a)
        ]

        for reg_name in regions_for_t:
            ref_c = 0
            alt_c = 0
            dedup_bucket = (
                f"reg:{reg_name}"
                if (eff_dedup == "per-region" and reg_name is not None)
                else (f"chr:{t['chrom']}" if eff_dedup == "per-region" else None)
            )
            for qn, call_s in obs_filtered:
                if dedup_bucket is not None:
                    if qn in seen_qnames_in_region[dedup_bucket]:
                        region_dedup_dropped += 1
                        continue
                    seen_qnames_in_region[dedup_bucket].add(qn)
                if call_s == "REF":
                    ref_c += 1
                else:
                    alt_c += 1

            row_d: dict[str, Any] = {
                "chrom": str(t["chrom"]),
                "pos": int(t["pos1"]),
                "ref": str(t["ref"]),
                "alt": str(t["alt"]),
                "GT": str(t["GT"]),
            }
            if region_file is not None:
                row_d["region"] = str(reg_name)
            row_d["ref_count"] = ref_c
            row_d["alt_count"] = alt_c
            row_d["other_count"] = 0
            primary_rows.append(row_d)

    primary_schema: dict[str, Any] = {
        "chrom": pl.Utf8,
        "pos": pl.UInt32,
        "ref": pl.Utf8,
        "alt": pl.Utf8,
        "GT": pl.Utf8,
    }
    if region_file is not None:
        primary_schema["region"] = pl.Utf8
    primary_schema["ref_count"] = pl.UInt32
    primary_schema["alt_count"] = pl.UInt32
    primary_schema["other_count"] = pl.UInt32

    combined_df = pl.DataFrame(primary_rows, schema=primary_schema, orient="row")
    if not combined_df.is_empty():
        combined_df = combined_df.sort(["chrom", "pos"])

    resolved_out = (
        Path(out_file).resolve() if out_file is not None else (Path.cwd() / "counts.tsv").resolve()
    )
    resolved_out.parent.mkdir(parents=True, exist_ok=True)
    combined_df.write_csv(str(resolved_out), include_header=True, separator="\t")

    # Build companion `.indel_combinatorics_counts.tsv` sidecar:
    inferred_by_lid: dict[str, list[tuple[str, str]]] = collections.defaultdict(list)
    if emit_haplotype_inferred and inferred_frag_calls:
        for (l_h, q_h), c_h in inferred_frag_calls.items():
            inferred_by_lid[l_h].append((q_h, c_h))

    sidecar_rows: list[dict[str, Any]] = []
    for t in focal_indels:
        lid = t["locus_id"]
        r1b, a1b = per_target_1b[lid]
        r1a, a1a = per_target_1a[lid]
        assert r1a <= r1b and a1a <= a1b, f"Nestedness 1A <= 1B violated at {lid}"
        s_row: dict[str, Any] = {
            "chrom": str(t["chrom"]),
            "pos0": int(t["pos0"]),
            "pos": int(t["pos1"]),
            "ref": str(t["ref"]),
            "alt": str(t["alt"]),
            "GT": str(t["GT"]),
            "variant_type": "indel",
            "direction": str(t["direction"]),
            "subcontext": str(t["subcontext"]),
            "indel_len": int(t["indel_len"]),
            "ref_count_1b": int(r1b),
            "alt_count_1b": int(a1b),
            "ref_count_1a": int(r1a),
            "alt_count_1a": int(a1a),
            "nested_1a_subset_1b": True,
        }
        if eff_emit_capture_offset is not None:
            eta_val, se_log_eta_val = _resolve_eta_for_indel(
                eff_emit_capture_offset, detected_constructor, str(t["direction"])
            )
            th_adj, th_lo, th_hi = (
                _apply_offset_adjustment(r1b, a1b, eta_val)
                if eta_val is not None
                else (None, None, None)
            )
            s_row["eta_capture_offset"] = eta_val
            if se_log_eta_val is not None:
                s_row["se_log_eta"] = round(float(se_log_eta_val), 6)
            s_row["theta_adjusted_1b"] = th_adj
            s_row["theta_sens_10pct_lo"] = th_lo
            s_row["theta_sens_10pct_hi"] = th_hi
        if emit_haplotype_inferred:
            direct_qn_set = {qn_d for qn_d, _c_d, _ok_d in all_obs_by_lid.get(lid, [])}
            hi_only_ref = 0
            hi_only_alt = 0
            for q_h, c_h in inferred_by_lid.get(lid, ()):
                if q_h not in direct_qn_set:
                    if c_h == "REF":
                        hi_only_ref += 1
                    elif c_h == "ALT":
                        hi_only_alt += 1
            comb_ref = int(r1b) + int(hi_only_ref)
            comb_alt = int(a1b) + int(hi_only_alt)
            s_row["haplotype_inferred_only_ref_count"] = int(hi_only_ref)
            s_row["haplotype_inferred_only_alt_count"] = int(hi_only_alt)
            s_row["combined_direct_plus_inferred_ref_count"] = int(comb_ref)
            s_row["combined_direct_plus_inferred_alt_count"] = int(comb_alt)
            s_row["haplotype_inferred_ref_count"] = int(comb_ref)
            s_row["haplotype_inferred_alt_count"] = int(comb_alt)
        sidecar_rows.append(s_row)

    out_stem = resolved_out.stem if resolved_out.suffix else resolved_out.name
    sidecar_tsv = resolved_out.parent / f"{out_stem}.indel_combinatorics_counts.tsv"
    audit_json = resolved_out.parent / f"{out_stem}.indel_count_audit.json"

    sidecar_df = (
        pl.DataFrame(sidecar_rows, orient="row")
        if sidecar_rows
        else pl.DataFrame(
            schema={
                "chrom": pl.Utf8,
                "pos0": pl.Int64,
                "pos": pl.Int64,
                "ref": pl.Utf8,
                "alt": pl.Utf8,
                "GT": pl.Utf8,
                "variant_type": pl.Utf8,
                "direction": pl.Utf8,
                "subcontext": pl.Utf8,
                "indel_len": pl.Int64,
                "ref_count_1b": pl.Int64,
                "alt_count_1b": pl.Int64,
                "ref_count_1a": pl.Int64,
                "alt_count_1a": pl.Int64,
                "nested_1a_subset_1b": pl.Boolean,
            }
        )
    )
    sidecar_df.write_csv(str(sidecar_tsv), include_header=True, separator="\t")

    audit_payload = {
        "schema": SCHEMA_COMBINATORICS_AUDIT_V1,
        "stage": "count_variants",
        "variants_mode": v_mode,
        "admission_mode_primary_tsv": adm_mode,
        "dedup_scope_effective": eff_dedup,
        "region_dedup_secondary_target_drops": region_dedup_dropped,
        "indel_constructor": detected_constructor,
        "indel_background_policy": detected_bg_policy,
        "provenance_verified": bam_prov,
        "emit_capture_offset": eff_emit_capture_offset,
        "counts_tsv": str(resolved_out),
        "indel_combinatorics_sidecar_tsv": str(sidecar_tsv),
        "emitted_rows_primary_tsv": int(combined_df.height),
        "eligible_focal_indels": len(focal_indels),
        "total_indel_ref_1b": sum(v[0] for v in per_target_1b.values()),
        "total_indel_alt_1b": sum(v[1] for v in per_target_1b.values()),
        "total_indel_ref_1a": sum(v[0] for v in per_target_1a.values()),
        "total_indel_alt_1a": sum(v[1] for v in per_target_1a.values()),
        "nested_1a_subset_1b_verified": True,
    }
    audit_json.write_text(json.dumps(audit_payload, indent=2) + "\n", encoding="utf-8")

    success(f"Wrote {v_mode} allele counts ({adm_mode}, dedup={eff_dedup}): {resolved_out}")
    success(f"Wrote nested 1A/1B indel combinatorics table: {sidecar_tsv}")
    return audit_payload
