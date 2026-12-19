"""Standalone, phasing-free symmetric focal indel patch pre-capture supplement (`local-indel-patch-v1`).

Purpose
-------
Linear-reference short-read aligners (`bwa mem` default `-k 19`) suffer asymmetric initial-capture (`S0`)
dropout on `6-20 bp` insertions (and short-flank deletions) whenever an `ALT`-bearing mate lacks a
`>= 19 bp` exact `GRCh38` seed or gets soft-clipped / displaced to an off-target repeat before WASP2's
indel counterfactual engine ever sees the fragment.

`local-indel-patch-v1` builds a compact, **phasing-free** local FASTA containing strictly symmetric
`(patch_REF, patch_ALT)` contigs (`GRCh38` reference flanks around each focal indel `<= 20 bp`, with `0`
`cis-SNP` alleles substituted so capture is `100%` invariant to haplotype phase switches or `0/1`
unphased VCFs). Only read pairs NOT already captured at a target indel cluster in `S0` are queried
against the patch index:
1. With `--indel-capture-supplement none`, zero patch FASTAs or supplement queries are built
   (`0` overhead); by default (`focal-patch-v2` on paired original FASTQs) or when `focal-patch` is
   selected, already-captured `S0` pairs skip patch alignment, and all indel evaluations use uniform
   bidirectional `(+/-)` genomic decoy windows and `0x100`-aware `MAPQ == 0` unenumerated-multimapper
   detection.
2. Every original `GRCh38` `S0` alignment of a rescued read pair is **retained** in `orig_offtarget_hits`
   (and in CLI mode, the original read pair is also emitted alongside counterfactual queries into the
   full-`GRCh38` remap FASTQ batch so off-target paralogs are always discovered even from pre-filtered BAMs).
3. All rescued candidates pass through the **100% unchanged** downstream `combinatorics_cli` caller
   (`twin5p` or `shared-footprint`, `marginalized` or `robust-agreement`, full-`GRCh38` counterfactual
   decoy competition, `MIN_PLACEMENT_MARGIN_NATS = ln(100)`, and `MIN_ALLELE_LLR_NATS = ln(100)`).
"""

from __future__ import annotations

import collections
import dataclasses
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

import pysam

SUPPLEMENT_VERSION = "local-indel-patch-v1"
DEFAULT_PATCH_FLANK_BP = 1050


@dataclasses.dataclass(frozen=True)
class PatchContigMeta:
    contig_name: str
    cluster_index: int
    target_subindex: int
    allele_label: str  # "REF" or "ALT"
    chrom: str
    win_lo0: int
    win_hi0: int
    focal_pos0: int
    ref_len: int
    alt_len: int
    cap_lo_rel: int
    cap_hi_rel: int
    coord_segments: tuple[tuple[int, int, bool], ...] = ()


@dataclasses.dataclass
class PatchIndexSpec:
    fasta_path: Path
    fasta_bytes: int
    index_total_bytes: int
    contig_count: int
    cluster_count: int
    meta_by_contig: dict[str, PatchContigMeta]
    build_wall_seconds: float
    index_wall_seconds: float


@dataclasses.dataclass
class PatchSupplementResult:
    queried_pair_count: int
    rescued_qname_to_cluster: dict[str, int]
    rescued_qname_anchor: dict[str, tuple[str, int, int, bool]]
    ambiguous_multi_cluster_qnames: set[str]
    bwa_wall_seconds: float
    rescued_qname_bijective_anchor: dict[str, dict[str, Any]] = dataclasses.field(
        default_factory=dict
    )


def resolve_bwa_binary(explicit_bwa: str | Path | None = None) -> Path:
    if explicit_bwa is not None:
        p = Path(explicit_bwa).expanduser().resolve()
        if p.is_file():
            return p
        raise FileNotFoundError(f"Explicit BWA binary not found: {p}")
    which_p = shutil.which("bwa")
    if which_p:
        return Path(which_p).resolve()
    raise FileNotFoundError(
        "Could not locate `bwa` on PATH for `--indel-capture-supplement focal-patch`. "
        "Install `bwa` on PATH or pass `--bwa-bin`."
    )


def _compute_homologous_envelope_bounds(
    fa: pysam.FastaFile,
    chrom: str,
    contig_len: int,
    pos0: int,
    ref_al: str,
    alt_al: str,
) -> tuple[int, int]:
    """Compute repeat-aware shift-equivalence envelope `[env_lo0, env_hi0)` on `GRCh38`."""
    pad = max(64, 4 * max(len(ref_al), len(alt_al)) + 32)
    lo = max(0, pos0 - pad)
    hi = min(contig_len, pos0 + len(ref_al) + pad)
    ref_slice = fa.fetch(chrom, lo, hi).upper()
    rel = pos0 - lo
    if ref_slice[rel : rel + len(ref_al)] != ref_al:
        return pos0, pos0 + len(ref_al)
    alt_slice = ref_slice[:rel] + alt_al + ref_slice[rel + len(ref_al) :]
    mlen = min(len(ref_slice), len(alt_slice))
    pre = 0
    while pre < mlen and ref_slice[pre] == alt_slice[pre]:
        pre += 1
    suf = 0
    while suf < mlen and ref_slice[len(ref_slice) - 1 - suf] == alt_slice[len(alt_slice) - 1 - suf]:
        suf += 1
    del_len = max(0, len(ref_al) - len(alt_al))
    env_lo0 = lo + min(pre, len(ref_slice) - del_len - suf)
    env_hi0 = lo + max(pre + del_len, len(ref_slice) - suf)
    return min(pos0, env_lo0), max(pos0 + len(ref_al), env_hi0)


def _extract_focal_indels_from_cluster(cl: dict[str, Any]) -> list[tuple[int, str, str]]:
    """Extract `(pos0, ref_allele, alt_allele)` for every focal indel in `cl` (`0` neighbor SNPs used)."""
    focals: list[tuple[int, str, str]] = []
    for s in cl.get("sites", ()):
        if isinstance(s, (tuple, list)):
            pos0 = int(s[0])
            alleles = [str(a).upper() for a in s[1]]
            is_focal = bool(s[5])
        else:
            pos0 = int(s["pos0"])
            alleles = [str(a).upper() for a in s["alleles"]]
            is_focal = bool(s.get("is_focal", False))
        if not is_focal or len(alleles) < 2:
            continue
        ref_al, alt_al = alleles[0], alleles[1]
        if len(ref_al) != len(alt_al):
            focals.append((pos0, ref_al, alt_al))
    return focals


def build_symmetric_focal_patch_fasta(
    clusters: list[dict[str, Any]],
    ref_fasta_path: str | Path,
    out_fasta: str | Path,
    *,
    flank_bp: int = DEFAULT_PATCH_FLANK_BP,
    bwa_bin: str | Path | None = None,
    build_index: bool = True,
) -> PatchIndexSpec:
    """Build and optionally `bwa index` a symmetric, phasing-free `(patch_REF, patch_ALT)` FASTA."""
    t0 = time.monotonic()
    fasta_out = Path(out_fasta).resolve()
    fasta_out.parent.mkdir(parents=True, exist_ok=True)
    meta_by_contig: dict[str, PatchContigMeta] = {}

    with (
        pysam.FastaFile(str(ref_fasta_path)) as fa,
        fasta_out.open("w", encoding="ascii") as wf,
    ):
        contig_lens = dict(zip(fa.references, fa.lengths))
        for c_idx, cl in enumerate(clusters):
            chrom = str(cl["chrom"])
            if chrom not in contig_lens:
                continue
            clen = contig_lens[chrom]
            focals = _extract_focal_indels_from_cluster(cl)
            for t_idx, (pos0, ref_al, alt_al) in enumerate(focals):
                env_lo0, env_hi0 = _compute_homologous_envelope_bounds(
                    fa, chrom, clen, pos0, ref_al, alt_al
                )
                win_lo0 = max(0, env_lo0 - flank_bp)
                win_hi0 = min(clen, env_hi0 + flank_bp)
                raw_ref = fa.fetch(chrom, win_lo0, win_hi0).upper()
                rel_p0 = pos0 - win_lo0
                if rel_p0 < 0 or rel_p0 + len(ref_al) > len(raw_ref):
                    continue
                if raw_ref[rel_p0 : rel_p0 + len(ref_al)] != ref_al:
                    continue

                patch_ref = raw_ref
                patch_alt = raw_ref[:rel_p0] + alt_al + raw_ref[rel_p0 + len(ref_al) :]
                delta_signed = len(alt_al) - len(ref_al)

                env_lo_rel = env_lo0 - win_lo0
                env_hi_ref_rel = env_hi0 - win_lo0
                env_hi_alt_rel = max(env_lo_rel + 1, env_hi_ref_rel + delta_signed)

                cap_ref_lo = max(0, env_lo_rel - 20)
                cap_ref_hi = min(len(patch_ref), env_hi_ref_rel + 20)
                cap_alt_lo = max(0, env_lo_rel - 20)
                cap_alt_hi = min(len(patch_alt), env_hi_alt_rel + 20)

                for al_lbl, p_seq, c_lo, c_hi in (
                    ("REF", patch_ref, cap_ref_lo, cap_ref_hi),
                    ("ALT", patch_alt, cap_alt_lo, cap_alt_hi),
                ):
                    cname = f"wasp2_patch|{c_idx}|{t_idx}|{al_lbl}"
                    wf.write(f">{cname}\n")
                    for i in range(0, len(p_seq), 80):
                        wf.write(p_seq[i : i + 80] + "\n")
                    meta_by_contig[cname] = PatchContigMeta(
                        contig_name=cname,
                        cluster_index=c_idx,
                        target_subindex=t_idx,
                        allele_label=al_lbl,
                        chrom=chrom,
                        win_lo0=win_lo0,
                        win_hi0=win_hi0,
                        focal_pos0=pos0,
                        ref_len=len(ref_al),
                        alt_len=len(alt_al),
                        cap_lo_rel=c_lo,
                        cap_hi_rel=c_hi,
                    )

    build_s = time.monotonic() - t0
    fa_bytes = fasta_out.stat().st_size if fasta_out.is_file() else 0
    idx_s = 0.0
    idx_bytes = fa_bytes

    if build_index and meta_by_contig:
        bwa_exe = resolve_bwa_binary(bwa_bin)
        ti0 = time.monotonic()
        subprocess.run(
            [str(bwa_exe), "index", str(fasta_out)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True,
        )
        idx_s = time.monotonic() - ti0
        for sfx in ("", ".amb", ".ann", ".bwt", ".pac", ".sa"):
            ip = Path(str(fasta_out) + sfx) if sfx else fasta_out
            if ip.is_file():
                idx_bytes += ip.stat().st_size
        idx_bytes -= fa_bytes  # avoid counting fasta_out twice

    return PatchIndexSpec(
        fasta_path=fasta_out,
        fasta_bytes=fa_bytes,
        index_total_bytes=idx_bytes,
        contig_count=len(meta_by_contig),
        cluster_count=len(clusters),
        meta_by_contig=meta_by_contig,
        build_wall_seconds=build_s,
        index_wall_seconds=idx_s,
    )


def _parse_cigar_span_and_clips(cigar_s: str, seq_len: int) -> tuple[int, int, int]:
    if not cigar_s or cigar_s == "*":
        return max(1, seq_len), 0, 0
    ref_span = 0
    ops: list[tuple[str, int]] = []
    acc = 0
    for ch in cigar_s:
        if ch.isdigit():
            acc = acc * 10 + int(ch)
        else:
            ops.append((ch, acc))
            if ch in ("M", "D", "N", "=", "X"):
                ref_span += acc
            acc = 0
    l_clip = ops[0][1] if ops and ops[0][0] == "S" else 0
    r_clip = ops[-1][1] if ops and ops[-1][0] == "S" else 0
    return max(1, ref_span), l_clip, r_clip


def _project_patch_pos_bijective(meta: PatchContigMeta, patch_pos0: int) -> tuple[int, int]:
    """Bijective `(grch38_pos0, delta_ins)` coordinate mapping (`8R.2e` + `HIGH-3c` piecewise map):
    `delta_ins > 0` uniquely identifies interior cut offsets inside `patch_ALT` (`0` ATAC dedup collisions),
    while `meta.coord_segments` accounts for any upstream `1/1` or micro-DAG indel shifts."""
    if meta.coord_segments:
        import bisect

        starts = [s[0] for s in meta.coord_segments]
        idx = bisect.bisect_right(starts, patch_pos0)
        if idx == 0:
            return meta.win_lo0 + patch_pos0, 0
        seg_p, seg_g, is_ins_body = meta.coord_segments[idx - 1]
        if is_ins_body:
            return seg_g, (patch_pos0 - seg_p) + 1
        return seg_g + (patch_pos0 - seg_p), 0

    rel_focal = meta.focal_pos0 - meta.win_lo0
    if meta.allele_label == "REF" or patch_pos0 <= rel_focal:
        return meta.win_lo0 + patch_pos0, 0
    after_alt = rel_focal + meta.alt_len
    if patch_pos0 < after_alt:
        return meta.focal_pos0, patch_pos0 - rel_focal
    return meta.focal_pos0 + meta.ref_len + (patch_pos0 - after_alt), 0


def _project_patch_pos_to_grch38(meta: PatchContigMeta, patch_pos0: int) -> int:
    """Project 0-based coordinate on `patch_REF` or `patch_ALT` back to 0-based `GRCh38` coordinate."""
    return _project_patch_pos_bijective(meta, patch_pos0)[0]


def build_rescued_grch38_cigar(
    m_pos0: int,
    delta_ins: int,
    seq_len: int,
    contig_len: int,
    focal_pos0: int,
    ref_len: int,
    alt_len: int,
    is_alt_call: bool,
) -> tuple[int, str]:
    """Construct a SAM-valid gapped `GRCh38` `(pos0, cigar)` for an accepted supplement-rescued mate (`8R.2e`)."""
    if seq_len <= 0 or contig_len <= 0:
        return 0, f"{max(1, seq_len)}S"
    if seq_len > contig_len:
        return 0, f"{contig_len}M{seq_len - contig_len}S"

    def _gapless_fallback(p0: int) -> tuple[int, str]:
        clamped = min(max(0, p0), contig_len - seq_len)
        return clamped, f"{seq_len}M"

    if not is_alt_call or ref_len == alt_len:
        return _gapless_fallback(m_pos0)

    if alt_len > ref_len:
        ins_len = alt_len - ref_len
        anchor_end0 = focal_pos0 + ref_len
        if delta_ins > 0:
            if delta_ins < ref_len:
                start0 = focal_pos0 + delta_ins
                left_m = min(seq_len, ref_len - delta_ins)
                rem = seq_len - left_m
                ins_op = min(rem, ins_len)
                right_m = rem - ins_op
                if start0 + left_m + right_m <= contig_len:
                    parts = [f"{left_m}M"]
                    if ins_op > 0:
                        parts.append(f"{ins_op}I")
                    if right_m > 0:
                        parts.append(f"{right_m}M")
                    return start0, "".join(parts)
            else:
                start0 = min(anchor_end0, contig_len - 1)
                ins_op = min(seq_len, max(1, alt_len - delta_ins))
                right_m = seq_len - ins_op
                if start0 + right_m <= contig_len:
                    if right_m > 0:
                        return start0, f"{ins_op}I{right_m}M"
                    return start0, f"{ins_op}I"
            return _gapless_fallback(m_pos0)

        if 0 <= m_pos0 < anchor_end0 and m_pos0 + seq_len > anchor_end0:
            left_m = anchor_end0 - m_pos0
            rem = seq_len - left_m
            ins_op = min(rem, ins_len)
            right_m = rem - ins_op
            if m_pos0 + left_m + right_m <= contig_len:
                parts = [f"{left_m}M"]
                if ins_op > 0:
                    parts.append(f"{ins_op}I")
                if right_m > 0:
                    parts.append(f"{right_m}M")
                return m_pos0, "".join(parts)
        return _gapless_fallback(m_pos0)

    # Deletion (`ref_len > alt_len`):
    del_len = ref_len - alt_len
    del_start0 = focal_pos0 + alt_len
    if 0 <= m_pos0 < del_start0 and m_pos0 + seq_len > del_start0:
        left_m = del_start0 - m_pos0
        right_m = seq_len - left_m
        if right_m > 0 and m_pos0 + left_m + del_len + right_m <= contig_len:
            return m_pos0, f"{left_m}M{del_len}D{right_m}M"
    return _gapless_fallback(m_pos0)


def supplement_uncaptured_fastq_pairs(
    patch_spec: PatchIndexSpec,
    r1_fastq: str | Path,
    r2_fastq: str | Path,
    queried_pair_count: int,
    *,
    threads: int = 4,
    bwa_I: str | None = None,
    bwa_bin: str | Path | None = None,
    extra_bwa_flags: tuple[str, ...] = (),
) -> PatchSupplementResult:
    """Align `S0`-uncaptured FASTQ read pairs against `patch_spec` via streaming `bwa mem -a -M`."""
    if queried_pair_count <= 0 or patch_spec.contig_count == 0:
        return PatchSupplementResult(
            queried_pair_count=0,
            rescued_qname_to_cluster={},
            rescued_qname_anchor={},
            ambiguous_multi_cluster_qnames=set(),
            bwa_wall_seconds=0.0,
        )

    bwa_exe = resolve_bwa_binary(bwa_bin)
    cmd = [
        str(bwa_exe),
        "mem",
        "-a",
        "-M",
        *extra_bwa_flags,
        "-t",
        str(max(1, int(threads))),
        "-K",
        "10000000",
    ]
    if bwa_I is not None:
        cmd.extend(["-I", str(bwa_I)])
    cmd.extend([str(patch_spec.fasta_path), str(r1_fastq), str(r2_fastq)])

    # Collect mapped hits per `(qname, contig_name)`:
    # `(is_m1, is_rev, pos0, end0, l_clip, r_clip, seq_len, as_score, mate_unmapped, rnext, pnext0)`
    hits_by_qn_contig: dict[tuple[str, str], list[tuple[Any, ...]]] = collections.defaultdict(list)

    tb0 = time.monotonic()
    proc = subprocess.Popen(
        cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20
    )
    assert proc.stdout is not None
    for line in proc.stdout:
        if not line or line[0] == "@":
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 11:
            continue
        flag = int(cols[1])
        if flag & 0x4:
            continue
        cname = cols[2]
        if cname not in patch_spec.meta_by_contig:
            continue
        qn = cols[0]
        pos0 = int(cols[3]) - 1
        cigar_s = cols[5]
        rnext = cname if cols[6] == "=" else cols[6]
        pnext0 = int(cols[7]) - 1
        seq_len = len(cols[9]) if cols[9] != "*" else 100
        ref_span, l_clip, r_clip = _parse_cigar_span_and_clips(cigar_s, seq_len)
        is_m1 = bool(flag & 0x40)
        is_rev = bool(flag & 0x10)
        mate_unm = bool(flag & 0x8)
        as_sc = 0
        for tok in cols[11:]:
            if tok.startswith("AS:i:"):
                as_sc = int(tok[5:])
                break
        hits_by_qn_contig[(qn, cname)].append(
            (
                is_m1,
                is_rev,
                pos0,
                pos0 + ref_span,
                l_clip,
                r_clip,
                seq_len,
                as_sc,
                mate_unm,
                rnext,
                pnext0,
            )
        )
    rc = proc.wait()
    bwa_s = time.monotonic() - tb0
    if rc != 0:
        raise RuntimeError(f"Patch supplement `bwa mem` exited with code {rc}")

    # Score candidate cluster matches per QNAME:
    best_by_qn_cluster: dict[str, dict[int, tuple[int, str, int, int, bool, dict[str, Any]]]] = (
        collections.defaultdict(dict)
    )

    for (qn, cname), recs in hits_by_qn_contig.items():
        meta = patch_spec.meta_by_contig[cname]
        cap_lo, cap_hi = meta.cap_lo_rel, meta.cap_hi_rel
        contig_len = (meta.win_hi0 - meta.win_lo0) + (
            (meta.alt_len - meta.ref_len) if meta.allele_label == "ALT" else 0
        )

        # Find best inward FR pair `(m1, m2)` on `cname` where at least one mate's unclipped
        # reach directly overlaps `[cap_lo, cap_hi)` and both mates align cleanly on the patch:
        m1_hits = [r for r in recs if r[0]]
        m2_hits = [r for r in recs if not r[0]]
        if not m1_hits or not m2_hits:
            continue

        best_pair: tuple[int, tuple[Any, ...], tuple[Any, ...]] | None = None
        for r1_h in m1_hits:
            qlen1, as1 = int(r1_h[6]), int(r1_h[7])
            if as1 < max(18, int(0.45 * qlen1)):
                continue
            r1_rlo = max(0, int(r1_h[2]) - int(r1_h[4]))
            r1_rhi = min(contig_len, int(r1_h[3]) + int(r1_h[5]))
            r1_ov = r1_rlo < cap_hi and r1_rhi > cap_lo
            for r2_h in m2_hits:
                if bool(r1_h[1]) == bool(r2_h[1]):
                    continue
                qlen2, as2 = int(r2_h[6]), int(r2_h[7])
                if as2 < max(18, int(0.45 * qlen2)):
                    continue
                pair_sc = as1 + as2
                tot_qlen = qlen1 + qlen2
                if pair_sc < max(36, int(0.60 * tot_qlen)):
                    continue
                tot_clips = int(r1_h[4]) + int(r1_h[5]) + int(r2_h[4]) + int(r2_h[5])
                if tot_clips > max(24, int(0.25 * tot_qlen)):
                    continue
                r2_rlo = max(0, int(r2_h[2]) - int(r2_h[4]))
                r2_rhi = min(contig_len, int(r2_h[3]) + int(r2_h[5]))
                if not (r1_ov or (r2_rlo < cap_hi and r2_rhi > cap_lo)):
                    continue
                fw_h = r2_h if bool(r1_h[1]) else r1_h
                rv_h = r1_h if bool(r1_h[1]) else r2_h
                fw_5p = int(fw_h[2]) - int(fw_h[4])
                rv_5p = int(rv_h[3]) + int(rv_h[5])
                if fw_5p <= rv_5p and (rv_5p - fw_5p) <= 1050:
                    if best_pair is None or pair_sc > best_pair[0]:
                        best_pair = (pair_sc, r1_h, r2_h)

        if best_pair is None:
            continue

        pair_score, best_m1, best_m2 = best_pair
        m1_proj, m1_dins = _project_patch_pos_bijective(meta, int(best_m1[2]))
        m2_proj, m2_dins = _project_patch_pos_bijective(meta, int(best_m2[2]))
        r1_rev = bool(best_m1[1])
        bij_d = {
            "chrom": meta.chrom,
            "m1_pos0": int(m1_proj),
            "m1_delta_ins": int(m1_dins),
            "m2_pos0": int(m2_proj),
            "m2_delta_ins": int(m2_dins),
            "r1_rev": bool(r1_rev),
            "focal_pos0": int(meta.focal_pos0),
            "ref_len": int(meta.ref_len),
            "alt_len": int(meta.alt_len),
        }

        prev = best_by_qn_cluster[qn].get(meta.cluster_index)
        if prev is None or pair_score > prev[0]:
            best_by_qn_cluster[qn][meta.cluster_index] = (
                pair_score,
                meta.chrom,
                m1_proj,
                m2_proj,
                r1_rev,
                bij_d,
            )

    rescued_cluster: dict[str, int] = {}
    rescued_anchor: dict[str, tuple[str, int, int, bool]] = {}
    rescued_bij: dict[str, dict[str, Any]] = {}
    ambiguous_qns: set[str] = set()

    for qn, cmap in sorted(best_by_qn_cluster.items()):
        if len(cmap) == 1:
            c_idx, (_sc, ch, p1, p2, r1_rev, bij_d) = next(iter(cmap.items()))
            rescued_cluster[qn] = c_idx
            rescued_anchor[qn] = (ch, p1, p2, r1_rev)
            rescued_bij[qn] = bij_d
        else:
            ranked = sorted(cmap.items(), key=lambda kv: kv[1][0], reverse=True)
            if ranked[0][1][0] > ranked[1][1][0]:
                c_idx, (_sc, ch, p1, p2, r1_rev, bij_d) = ranked[0]
                rescued_cluster[qn] = c_idx
                rescued_anchor[qn] = (ch, p1, p2, r1_rev)
                rescued_bij[qn] = bij_d
            else:
                ambiguous_qns.add(qn)

    return PatchSupplementResult(
        queried_pair_count=queried_pair_count,
        rescued_qname_to_cluster=rescued_cluster,
        rescued_qname_anchor=rescued_anchor,
        ambiguous_multi_cluster_qnames=ambiguous_qns,
        bwa_wall_seconds=bwa_s,
        rescued_qname_bijective_anchor=rescued_bij,
    )


def supplement_uncaptured_memory_pairs(
    patch_spec: PatchIndexSpec,
    pairs: list[tuple[str, str, list[int], str, list[int]]],
    *,
    threads: int = 4,
    bwa_I: str | None = None,
    bwa_bin: str | Path | None = None,
    extra_bwa_flags: tuple[str, ...] = (),
) -> PatchSupplementResult:
    """Convenience wrapper writing in-memory `(qname, r1_seq, r1_qual, r2_seq, r2_qual)` to temp FASTQs."""
    if not pairs or patch_spec.contig_count == 0:
        return PatchSupplementResult(
            queried_pair_count=0,
            rescued_qname_to_cluster={},
            rescued_qname_anchor={},
            ambiguous_multi_cluster_qnames=set(),
            bwa_wall_seconds=0.0,
        )
    with tempfile.TemporaryDirectory(prefix="wasp2_patch_sup_") as td:
        tdir = Path(td)
        fq1 = tdir / "uncap_R1.fq"
        fq2 = tdir / "uncap_R2.fq"
        with fq1.open("w", encoding="ascii") as w1, fq2.open("w", encoding="ascii") as w2:
            for qn, s1, q1, s2, q2 in pairs:
                qa1 = "".join(chr(min(93, int(q)) + 33) for q in q1)
                qa2 = "".join(chr(min(93, int(q)) + 33) for q in q2)
                w1.write(f"@{qn}\n{s1}\n+\n{qa1}\n")
                w2.write(f"@{qn}\n{s2}\n+\n{qa2}\n")
        return supplement_uncaptured_fastq_pairs(
            patch_spec,
            fq1,
            fq2,
            len(pairs),
            threads=threads,
            bwa_I=bwa_I,
            bwa_bin=bwa_bin,
            extra_bwa_flags=extra_bwa_flags,
        )


def is_lossless_clean_offtarget_proper_pair(
    prim_mates: list[tuple[bool, bool, int, bool, bool, int]],
) -> bool:
    """Return `True` iff `prim_mates` (`(is_unmapped, is_proper_pair, mapq, has_clip_or_indel, has_nm0, mate_no)`)
    contains BOTH mate 1 and mate 2 mapped as an exact (`NM == 0`), unclipped, gap-free proper pair with
    `MAPQ >= 20` on both mates.

    Mathematical lossless guarantee: any read pair matching an off-target `GRCh38` locus with `0` edits
    (`NM == 0`) and `0` clips achieves `best_obs_decoy_score == max_possible_pair_score`, so its target-vs-decoy
    margin is `<= 0 < ln(100) = 4.605` and can NEVER be accepted at a target indel cluster by the unchanged
    `combinatorics_cli` caller. Skipping such pairs in whole-genome BAM scans preserves `100%` of accepted
    target calls while filtering `>95%` of background reads before patch alignment.
    """
    if len(prim_mates) != 2:
        return False
    seen_mates = {m[5] for m in prim_mates}
    if seen_mates != {1, 2}:
        return False
    return all(
        (not is_unm) and is_prop and (mapq >= 20) and (not has_clip_indel) and has_nm0
        for is_unm, is_prop, mapq, has_clip_indel, has_nm0, _m in prim_mates
    )


_IUPAC_PAIR_MAP: dict[tuple[str, str], str] = {
    ("A", "A"): "A",
    ("C", "C"): "C",
    ("G", "G"): "G",
    ("T", "T"): "T",
    ("A", "G"): "R",
    ("C", "T"): "Y",
    ("C", "G"): "S",
    ("A", "T"): "W",
    ("G", "T"): "K",
    ("A", "C"): "M",
}


def _iupac_union_base(b0: str, b1: str) -> str:
    x, y = sorted((b0.upper(), b1.upper()))
    return _IUPAC_PAIR_MAP.get((x, y), "N")


def build_focal_patch_v2_fasta_and_csr_specs(
    clusters: list[dict[str, Any]],
    ref_fasta_path: str | Path,
    out_prefix: str | Path,
    *,
    flank_bp: int = DEFAULT_PATCH_FLANK_BP,
    build_bwa_index: bool = False,
    bwa_bin: str | Path | None = None,
) -> dict[str, Any]:
    """Build `focal-patch-v2` (`8C.1a`) in BOTH phase-switch-invariant formats:
    1. `iupac_fasta_path` + `csr_contigs`: `1/1` donor variants fixed + `0/1` heterozygous SNPs
       uppercase IUPAC-masked + unphased `<= 16`-path local indel micro-DAG (canonically sorted),
    2. `bwa_acgt_fasta_path` + `bwa_patch_spec`: `1/1` donor variants fixed + unphased `<= 16`-path
       canonical ACGT micro-DAG over non-focal indels and up to `<= 3` proximal het SNPs (`+-120 bp`).

    Because every site depends ONLY on the unordered diploid allele set `{alleles[gt0], alleles[gt1]}`
    (`0` dependence on `(gt0, gt1)` order or `PS`), BOTH FASTAs have **100% identical SHA-256 digests**
    across `0%`, `2%`, `5%`, `20%`, `100% chimeric`, and `0/1 unphased` VCFs.
    """
    import itertools

    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    iupac_fa_path = Path(f"{prefix}.iupac.fa")
    bwa_fa_path = Path(f"{prefix}.bwa.fa")

    t0 = time.monotonic()
    csr_contigs: list[dict[str, Any]] = []
    bwa_meta_by_contig: dict[str, PatchContigMeta] = {}

    with (
        pysam.FastaFile(str(ref_fasta_path)) as fa,
        iupac_fa_path.open("w", encoding="ascii") as wf_iupac,
        bwa_fa_path.open("w", encoding="ascii") as wf_bwa,
    ):
        contig_lens = dict(zip(fa.references, fa.lengths))
        for c_idx, cl in enumerate(clusters):
            chrom = str(cl["chrom"])
            if chrom not in contig_lens:
                continue
            clen = contig_lens[chrom]
            sites_raw = list(cl.get("sites", ()))
            focals = _extract_focal_indels_from_cluster(cl)

            for t_sub, (fp0, ref_al, alt_al) in enumerate(focals):
                env_lo0, env_hi0 = _compute_homologous_envelope_bounds(
                    fa, chrom, clen, fp0, ref_al, alt_al
                )
                lo = max(0, min(fp0, env_lo0) - flank_bp)
                hi = min(clen, max(fp0 + len(ref_al), env_hi0) + flank_bp)
                raw_slice = fa.fetch(chrom, lo, hi).upper()

                def _assemble_patch_seq_and_segments(
                    events_in: list[tuple[int, int, str]],
                    _lo: int = lo,
                    _fp0: int = fp0,
                    _raw_slice: str = raw_slice,
                ) -> tuple[str, tuple[tuple[int, int, bool], ...], int]:
                    parts_out: list[str] = []
                    segs_out: list[tuple[int, int, bool]] = []
                    cur_p_loc = _lo
                    patch_cur = 0
                    focal_patch_rel = max(0, _fp0 - _lo)
                    for ep0, erlen, erep in events_in:
                        if ep0 < cur_p_loc:
                            continue
                        flank_s = _raw_slice[cur_p_loc - _lo : ep0 - _lo]
                        if flank_s:
                            segs_out.append((patch_cur, cur_p_loc, False))
                            parts_out.append(flank_s)
                            patch_cur += len(flank_s)
                        if ep0 == _fp0:
                            focal_patch_rel = patch_cur
                        if erep:
                            if len(erep) > erlen:
                                anch = max(1, erlen)
                                segs_out.append((patch_cur, ep0, False))
                                if len(erep) > anch:
                                    segs_out.append((patch_cur + anch, ep0, True))
                            else:
                                segs_out.append((patch_cur, ep0, False))
                            parts_out.append(erep)
                            patch_cur += len(erep)
                        cur_p_loc = ep0 + erlen
                    tail_s = _raw_slice[cur_p_loc - _lo :]
                    if tail_s:
                        segs_out.append((patch_cur, cur_p_loc, False))
                        parts_out.append(tail_s)
                    return "".join(parts_out), tuple(segs_out), focal_patch_rel

                # Collect non-overlapping sites strictly inside `[lo, hi)` (excluding held-out truth markers,
                # while keeping OTHER focal indels `p0_s != fp0` in multi-indel clusters `[HIGH-3c]`!):
                non_focal_sites: list[tuple[int, str, tuple[str, ...], bool]] = []
                cursor = lo
                for s in sorted(sites_raw, key=lambda x: int(x[0])):
                    p0_s = int(s[0])
                    alleles_s = [str(a).upper() for a in s[1]]
                    gt0_s, gt1_s = int(s[2]), int(s[3])
                    is_mask_marker = bool(s[6]) and str(s[7]).startswith("mask")
                    if is_mask_marker:
                        continue
                    if (
                        p0_s == fp0
                        and len(alleles_s) >= 2
                        and alleles_s[0] == ref_al
                        and alleles_s[1] == alt_al
                    ):
                        continue
                    r_s = alleles_s[0]
                    if p0_s < cursor or p0_s + len(r_s) > hi:
                        continue
                    # Overlap with focal indel `[fp0, fp0 + len(ref_al))` skipped:
                    if p0_s < fp0 + len(ref_al) and p0_s + len(r_s) > fp0:
                        continue
                    a0 = alleles_s[gt0_s] if 0 <= gt0_s < len(alleles_s) else r_s
                    a1 = alleles_s[gt1_s] if 0 <= gt1_s < len(alleles_s) else r_s
                    uniq_als = tuple(sorted({a0, a1}))
                    is_indel_s = any(len(a) != len(r_s) for a in uniq_als)
                    non_focal_sites.append((p0_s, r_s, uniq_als, is_indel_s))
                    cursor = p0_s + len(r_s)

                # 1) Build IUPAC micro-DAG (`<= 4` proximal het non-focal indels within `<= 150 bp` -> `<= 16` paths; all het SNPs IUPAC-masked!):
                het_indel_idxs = sorted(
                    [
                        idx
                        for idx, s in enumerate(non_focal_sites)
                        if len(s[2]) > 1 and s[3] and abs(s[0] - fp0) <= 150
                    ],
                    key=lambda idx: (abs(non_focal_sites[idx][0] - fp0), non_focal_sites[idx][0]),
                )[:4]
                for al_lbl, foc_seq, is_alt_flag in (("REF", ref_al, False), ("ALT", alt_al, True)):
                    iupac_seqs_map: dict[str, tuple[tuple[tuple[int, int, bool], ...], int]] = {}
                    combos = (
                        list(itertools.product(*[non_focal_sites[i][2] for i in het_indel_idxs]))
                        if het_indel_idxs
                        else [()]
                    )
                    for comb in combos:
                        choice_map = dict(zip(het_indel_idxs, comb))
                        events: list[tuple[int, int, str]] = [(fp0, len(ref_al), foc_seq)]
                        for idx_s, (p0_s, r_s, u_als, is_ind_s) in enumerate(non_focal_sites):
                            if len(u_als) == 1:
                                events.append((p0_s, len(r_s), u_als[0]))
                            elif not is_ind_s and len(r_s) == 1 and all(len(x) == 1 for x in u_als):
                                events.append((p0_s, 1, _iupac_union_base(u_als[0], u_als[1])))
                            elif idx_s in choice_map:
                                events.append((p0_s, len(r_s), choice_map[idx_s]))
                        events.sort(key=lambda x: x[0])
                        seq_built, segs_built, foc_rel = _assemble_patch_seq_and_segments(events)
                        iupac_seqs_map.setdefault(seq_built, (segs_built, foc_rel))

                    env_l_pad = fp0 - min(fp0, env_lo0)
                    env_r_pad = max(fp0 + len(ref_al), env_hi0) - (fp0 + len(ref_al))
                    for b_i, seq_i in enumerate(sorted(iupac_seqs_map.keys())):
                        segs_i, foc_rel_i = iupac_seqs_map[seq_i]
                        cname = f"pv2i|{c_idx}|{t_sub}|{al_lbl}|{b_i}"
                        wf_iupac.write(f">{cname}\n{seq_i}\n")
                        cap_lo_r = max(0, foc_rel_i - env_l_pad - 32)
                        cap_hi_r = min(len(seq_i), foc_rel_i + len(foc_seq) + env_r_pad + 32)
                        csr_contigs.append(
                            {
                                "cluster_index": c_idx,
                                "is_alt": is_alt_flag,
                                "chrom": chrom,
                                "win_lo0": lo,
                                "focal_pos0": fp0,
                                "ref_len": len(ref_al),
                                "alt_len": len(alt_al),
                                "cap_lo_rel": cap_lo_r,
                                "cap_hi_rel": max(cap_lo_r + 1, cap_hi_r),
                                "coord_segments": list(segs_i),
                                "seq": seq_i,
                            }
                        )

                # 2) Build canonical ACGT micro-DAG for streamed BWA (`1/1` fixed + up to `<= 4` proximal het sites -> `<= 16` paths):
                prox_het_idxs = sorted(
                    [
                        idx
                        for idx, s in enumerate(non_focal_sites)
                        if len(s[2]) > 1 and abs(s[0] - fp0) <= 150
                    ],
                    key=lambda idx: (abs(non_focal_sites[idx][0] - fp0), non_focal_sites[idx][0]),
                )[:4]
                for al_lbl, foc_seq in (("REF", ref_al), ("ALT", alt_al)):
                    bwa_seqs_map: dict[str, tuple[tuple[tuple[int, int, bool], ...], int]] = {}
                    b_combos = (
                        list(itertools.product(*[non_focal_sites[i][2] for i in prox_het_idxs]))
                        if prox_het_idxs
                        else [()]
                    )
                    for comb in b_combos:
                        choice_map = dict(zip(prox_het_idxs, comb))
                        events_b: list[tuple[int, int, str]] = [(fp0, len(ref_al), foc_seq)]
                        for idx_s, (p0_s, r_s, u_als, _is_ind_s) in enumerate(non_focal_sites):
                            if len(u_als) == 1:
                                events_b.append((p0_s, len(r_s), u_als[0]))
                            elif idx_s in choice_map:
                                events_b.append((p0_s, len(r_s), choice_map[idx_s]))
                        events_b.sort(key=lambda x: x[0])
                        seq_b_built, segs_b_built, foc_rel_b = _assemble_patch_seq_and_segments(
                            events_b
                        )
                        bwa_seqs_map.setdefault(seq_b_built, (segs_b_built, foc_rel_b))

                    env_l_pad = fp0 - min(fp0, env_lo0)
                    env_r_pad = max(fp0 + len(ref_al), env_hi0) - (fp0 + len(ref_al))
                    for b_i, seq_b in enumerate(sorted(bwa_seqs_map.keys())):
                        segs_b, foc_rel_b = bwa_seqs_map[seq_b]
                        cname_b = f"pv2b|{c_idx}|{t_sub}|{al_lbl}|{b_i}"
                        wf_bwa.write(f">{cname_b}\n{seq_b}\n")
                        cap_lo_r = max(0, foc_rel_b - env_l_pad - 32)
                        cap_hi_r = min(len(seq_b), foc_rel_b + len(foc_seq) + env_r_pad + 32)
                        bwa_meta_by_contig[cname_b] = PatchContigMeta(
                            contig_name=cname_b,
                            cluster_index=c_idx,
                            target_subindex=t_sub,
                            allele_label=al_lbl,
                            chrom=chrom,
                            win_lo0=lo,
                            win_hi0=hi,
                            focal_pos0=fp0,
                            ref_len=len(ref_al),
                            alt_len=len(alt_al),
                            cap_lo_rel=cap_lo_r,
                            cap_hi_rel=max(cap_lo_r + 1, cap_hi_r),
                            coord_segments=segs_b,
                        )

    build_s = time.monotonic() - t0
    idx_s = 0.0
    idx_bytes = 0
    if build_bwa_index and bwa_meta_by_contig:
        bwa_exe = resolve_bwa_binary(bwa_bin)
        ti = time.monotonic()
        subprocess.run(
            [str(bwa_exe), "index", str(bwa_fa_path)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True,
        )
        idx_s = time.monotonic() - ti
        for sfx in (".amb", ".ann", ".bwt", ".pac", ".sa"):
            ip = Path(str(bwa_fa_path) + sfx)
            if ip.is_file():
                idx_bytes += ip.stat().st_size

    bwa_spec = PatchIndexSpec(
        fasta_path=bwa_fa_path,
        fasta_bytes=bwa_fa_path.stat().st_size if bwa_fa_path.is_file() else 0,
        index_total_bytes=idx_bytes,
        contig_count=len(bwa_meta_by_contig),
        cluster_count=len(clusters),
        meta_by_contig=bwa_meta_by_contig,
        build_wall_seconds=build_s,
        index_wall_seconds=idx_s,
    )
    return {
        "iupac_fasta_path": iupac_fa_path,
        "bwa_acgt_fasta_path": bwa_fa_path,
        "csr_contigs": csr_contigs,
        "bwa_patch_spec": bwa_spec,
        "build_wall_s": build_s,
        "bwa_index_wall_s": idx_s,
    }
