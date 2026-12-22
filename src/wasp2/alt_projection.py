"""Strict, fail-closed GRCh38 `.alt`-contig projection guard.

Exempts a BAM decoy/competitor set for a focal locus ONLY when **every** listed
BAM competitor for that record/window is an ALT contig (`*_alt`) that has:
  1. Exactly one unambiguous primary SAM alignment (`flag in {0, 16}`) in the
     `.alt` file onto a non-ALT primary reference contig, with total CIGAR
     query consumption equal to the ALT contig length in `.fai`.
  2. A single contiguous ungapped alignment block (`M`/`=`, never crossing
     `I`, `D`, `S`, `H`, or `X`) covering the entire oriented decoy window.
  3. A projected primary interval on the exact focal chromosome covering the
     focal reference allele plus at least `±25 bp` flanks on both sides.
  4. Exact base-for-base sequence identity between the oriented ALT decoy
     sequence and the projected primary reference sequence, with strictly
     canonical `A/C/G/T` bases and an exact match to the focal reference allele.

Repeat-completion competitors (from whole-FASTA repeat certification or
second-pass repeat searches) have no `.alt` projection provenance and are NEVER
exempted by this module.
"""

from __future__ import annotations

import bisect
import re
from dataclasses import dataclass
from pathlib import Path

import pysam

DEFAULT_ALT_PROJECTION_FLANK_BP = 25

_ACGT_SET = frozenset("ACGT")
_STRIP_ACGT_TABLE = str.maketrans("", "", "ACGT")
_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_CIGAR_FULL_RE = re.compile(r"^(?:\d+[MIDSH=X])+$")
_CIGAR_TOKEN_RE = re.compile(r"(\d+)([MIDSH=X])")
_CIGAR_SPLIT_RE = re.compile(r"([MIDSH=X])")
_bisect_right = bisect.bisect_right


def _rc_seq(seq: str) -> str:
    return seq.translate(_RC_TABLE)[::-1]


def is_alt_contig_name(chrom: str) -> bool:
    """Return True only for GRCh38-style ALT scaffold contigs (`*_alt`)."""
    return bool(chrom) and chrom.endswith("_alt")


def parse_decoy_label(label: str) -> tuple[str, int, int] | None:
    """Parse a 1-based closed decoy label (`chrom:start1-end1`) into 0-based half-open `(chrom, start0, end0)`."""
    if not label:
        return None
    chrom, sep, coords = label.rpartition(":")
    if not sep or not chrom:
        return None
    start_s, dash, end_s = coords.partition("-")
    if not dash or not start_s.isdigit() or not end_s.isdigit():
        return None
    start1 = int(start_s)
    end1 = int(end_s)
    if start1 < 1 or end1 < start1:
        return None
    return (chrom, start1 - 1, end1)


def discover_alt_file(ref_fasta: str | Path, alt_file: str | Path | None = None) -> Path | None:
    """Resolve an explicit `--alt-file` or auto-discover `<reference>.alt` when present.

    - Explicit `alt_file`: must exist and be readable on disk, otherwise raises
      `FileNotFoundError` or `OSError`.
    - Omitted (`None`): checks `<ref_fasta>.alt` (and `<resolved_ref_fasta>.alt`
      for symlinked FASTAs) and returns `None` when absent so callers degrade
      cleanly as a no-op.
    """
    if alt_file is not None:
        explicit = Path(alt_file).expanduser().resolve()
        if not explicit.is_file():
            raise FileNotFoundError(f"ALT projection file not found: {explicit}")
        with explicit.open("rb"):
            pass
        return explicit

    raw_ref = Path(ref_fasta).expanduser()
    direct = Path(f"{raw_ref}.alt")
    if direct.is_file():
        return direct.resolve()

    resolved_ref = raw_ref.resolve()
    resolved_alt = Path(f"{resolved_ref}.alt")
    if resolved_alt.is_file():
        return resolved_alt.resolve()
    return None


@dataclass(frozen=True, slots=True)
class AltProjectionResult:
    """Unambiguous ungapped projection of an ALT-contig interval onto a primary chromosome."""

    primary_chrom: str
    primary_start0: int
    primary_end0: int
    is_reverse: bool


@dataclass(frozen=True, slots=True)
class AltWindowVerification:
    """Result of strictly verifying a single decoy window against a focal primary locus."""

    verified: bool
    reason: str
    projection: AltProjectionResult | None = None


@dataclass(frozen=True, slots=True)
class _AltContigRecord:
    primary_chrom: str
    is_reverse: bool
    # Sorted by `q_lo`: tuples of `(ref_lo, ref_hi, q_lo)` for contiguous ungapped M/= blocks.
    blocks: tuple[tuple[int, int, int], ...]
    block_q_starts: tuple[int, ...]
    alt_len: int = 0
    primary_len: int = 0


class AltProjectionIndex:
    """In-memory index of unambiguous, ungapped `.alt` SAM projections."""

    def __init__(
        self,
        *,
        alt_path: Path,
        contig_lengths: dict[str, int],
        records: dict[str, _AltContigRecord],
        ambiguous_contigs: frozenset[str],
        file_corrupt: bool,
    ) -> None:
        self.alt_path = alt_path
        self._contig_lengths = dict(contig_lengths)
        self._records = records
        self._ambiguous_contigs = ambiguous_contigs
        self._file_corrupt = file_corrupt
        self._prim_seq_cache: dict[tuple[str, int, int], tuple[str, bool]] = {}

    @property
    def file_corrupt(self) -> bool:
        return self._file_corrupt

    @property
    def valid_alt_contig_count(self) -> int:
        return len(self._records)

    @property
    def ambiguous_alt_contig_count(self) -> int:
        return len(self._ambiguous_contigs)

    @classmethod
    def from_alt_file(
        cls,
        alt_path: str | Path,
        contig_lengths: dict[str, int],
    ) -> AltProjectionIndex:
        """Parse a GRCh38 `.alt` SAM file with strict fail-closed validation."""
        resolved = Path(alt_path).resolve()
        records: dict[str, _AltContigRecord] = {}
        ambiguous: set[str] = set()
        file_corrupt = False

        cigar_split = _CIGAR_SPLIT_RE.split

        try:
            raw_text = resolved.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            return cls(
                alt_path=resolved,
                contig_lengths=contig_lengths,
                records={},
                ambiguous_contigs=frozenset(),
                file_corrupt=True,
            )

        for raw_line in raw_text.splitlines():
            line = raw_line.strip()
            if not line or line[0] == "@":
                continue
            fields = line.split(None, 6)
            if len(fields) < 6:
                file_corrupt = True
                break
            qname = fields[0]
            flag_s = fields[1]
            rname = fields[2]
            pos_s = fields[3]
            cigar = fields[5]
            try:
                flag = int(flag_s)
                pos1 = int(pos_s)
            except ValueError:
                file_corrupt = True
                break
            if flag < 0 or pos1 < 0:
                file_corrupt = True
                break

            if not qname.endswith("_alt"):
                continue
            q_expected_len = contig_lengths.get(qname)
            if q_expected_len is None:
                continue
            if qname in ambiguous:
                continue

            if flag & 4:
                # Any ALT contig with an unmapped SAM record cannot be cleanly projected;
                # poison it so a secondary unmapped record cannot hide alongside a mapped one.
                ambiguous.add(qname)
                continue

            if flag not in (0, 16):
                # Reject secondary (0x100), supplementary (0x800), or any non-primary SAM flag.
                ambiguous.add(qname)
                continue

            r_len = contig_lengths.get(rname)
            if r_len is None or rname.endswith("_alt") or rname == qname or pos1 < 1 or not cigar:
                ambiguous.add(qname)
                continue

            cigar_parts = cigar_split(cigar)
            n_parts = len(cigar_parts)
            if n_parts < 3 or cigar_parts[-1]:
                ambiguous.add(qname)
                continue

            ref_pos = pos1 - 1
            q_pos = 0
            blocks: list[tuple[int, int, int]] = []
            q_starts: list[int] = []
            has_blk = False
            blk_ref_lo = 0
            blk_ref_hi = 0
            blk_q_lo = 0
            cigar_invalid = False
            for idx_p in range(0, n_parts - 1, 2):
                n_str = cigar_parts[idx_p]
                if not n_str.isdecimal():
                    cigar_invalid = True
                    break
                n = int(n_str)
                if n <= 0:
                    cigar_invalid = True
                    break
                op = cigar_parts[idx_p + 1]
                if op == "M" or op == "=":
                    if (
                        has_blk
                        and blk_ref_hi == ref_pos
                        and (blk_q_lo + (blk_ref_hi - blk_ref_lo)) == q_pos
                    ):
                        blk_ref_hi = ref_pos + n
                    else:
                        if has_blk:
                            blocks.append((blk_ref_lo, blk_ref_hi, blk_q_lo))
                            q_starts.append(blk_q_lo)
                        blk_ref_lo = ref_pos
                        blk_ref_hi = ref_pos + n
                        blk_q_lo = q_pos
                        has_blk = True
                    q_pos += n
                    ref_pos += n
                elif op == "I" or op == "S" or op == "H":
                    q_pos += n
                elif op == "D":
                    ref_pos += n
                else:
                    # op == "X"
                    q_pos += n
                    ref_pos += n

            if has_blk:
                blocks.append((blk_ref_lo, blk_ref_hi, blk_q_lo))
                q_starts.append(blk_q_lo)

            if cigar_invalid or q_pos != q_expected_len or ref_pos > r_len:
                ambiguous.add(qname)
                continue

            if qname in records:
                # Multi-hit ALT contig: fail closed!
                ambiguous.add(qname)
                continue

            records[qname] = _AltContigRecord(
                primary_chrom=rname,
                is_reverse=(flag == 16),
                blocks=tuple(blocks),
                block_q_starts=tuple(q_starts),
                alt_len=q_expected_len,
                primary_len=r_len,
            )

        if file_corrupt:
            return cls(
                alt_path=resolved,
                contig_lengths=contig_lengths,
                records={},
                ambiguous_contigs=frozenset(ambiguous),
                file_corrupt=True,
            )

        for bad_contig in ambiguous:
            records.pop(bad_contig, None)

        return cls(
            alt_path=resolved,
            contig_lengths=contig_lengths,
            records=records,
            ambiguous_contigs=frozenset(ambiguous),
            file_corrupt=False,
        )

    def project(
        self,
        chrom: str,
        start0: int,
        end0: int,
    ) -> tuple[AltProjectionResult | None, str]:
        """Project a 0-based half-open ALT-contig window onto its unique ungapped primary interval."""
        if not chrom or not chrom.endswith("_alt"):
            return (None, "non_alt_contig")
        if self._file_corrupt:
            return (None, "corrupt_alt_file")
        if self._ambiguous_contigs and chrom in self._ambiguous_contigs:
            return (None, "ambiguous_or_multihit_alt")
        rec = self._records.get(chrom)
        if rec is None:
            return (None, "unmapped_or_missing_alt")
        c_len = rec.alt_len if rec.alt_len > 0 else self._contig_lengths.get(chrom)
        if c_len is None:
            return (None, "unmapped_or_missing_alt")
        if start0 < 0 or end0 <= start0 or end0 > c_len:
            return (None, "invalid_interval")

        v, w = (c_len - end0, c_len - start0) if rec.is_reverse else (start0, end0)
        idx = _bisect_right(rec.block_q_starts, v) - 1
        if idx < 0:
            return (None, "gapped_or_unprojected")
        ref_lo, ref_hi, q_lo = rec.blocks[idx]
        if q_lo <= v and w <= q_lo + (ref_hi - ref_lo):
            proj_lo = ref_lo + (v - q_lo)
            proj_hi = ref_lo + (w - q_lo)
            prim_len = (
                rec.primary_len
                if rec.primary_len > 0
                else self._contig_lengths.get(rec.primary_chrom, 0)
            )
            if 0 <= proj_lo < proj_hi <= prim_len and (proj_hi - proj_lo) == (end0 - start0):
                return (
                    AltProjectionResult(
                        primary_chrom=rec.primary_chrom,
                        primary_start0=proj_lo,
                        primary_end0=proj_hi,
                        is_reverse=rec.is_reverse,
                    ),
                    "projected",
                )
        return (None, "gapped_or_unprojected")

    def verify_window(
        self,
        chrom: str,
        start0: int,
        end0: int,
        *,
        focal_chrom: str,
        focal_pos0: int,
        focal_ref: str,
        fasta: pysam.FastaFile,
        alt_seq: str | None = None,
        flank_bp: int = DEFAULT_ALT_PROJECTION_FLANK_BP,
    ) -> AltWindowVerification:
        """Strictly verify that an ALT decoy window maps back to the exact focal primary locus."""
        focal_ref_u = focal_ref.upper()

        proj, reason = self.project(chrom, start0, end0)
        if proj is None:
            return AltWindowVerification(False, reason, None)
        if proj.primary_chrom != focal_chrom:
            return AltWindowVerification(False, "wrong_chrom", proj)
        if not focal_ref_u or focal_pos0 < 0 or flank_bp < 0:
            return AltWindowVerification(False, "invalid_focal_locus", proj)
        if (
            proj.primary_start0 > focal_pos0 - flank_bp
            or proj.primary_end0 < focal_pos0 + len(focal_ref_u) + flank_bp
        ):
            return AltWindowVerification(False, "insufficient_flank", proj)

        exp_len = proj.primary_end0 - proj.primary_start0
        prim_key = (proj.primary_chrom, proj.primary_start0, proj.primary_end0)
        try:
            u = alt_seq.upper() if alt_seq is not None else fasta.fetch(chrom, start0, end0).upper()
            cached_prim = self._prim_seq_cache.get(prim_key)
            if cached_prim is None:
                v = fasta.fetch(proj.primary_chrom, proj.primary_start0, proj.primary_end0).upper()
                is_acgt = not v.translate(_STRIP_ACGT_TABLE)
                self._prim_seq_cache[prim_key] = (v, is_acgt)
            else:
                v, is_acgt = cached_prim
        except (KeyError, ValueError, OSError):
            return AltWindowVerification(False, "sequence_fetch_error", proj)

        if len(u) != exp_len or len(v) != exp_len:
            return AltWindowVerification(False, "sequence_mismatch", proj)
        if proj.is_reverse:
            u = _rc_seq(u)
        if not is_acgt:
            return AltWindowVerification(False, "non_acgt_reference", proj)
        if u != v:
            return AltWindowVerification(False, "sequence_mismatch", proj)
        rel_off = focal_pos0 - proj.primary_start0
        if v[rel_off : rel_off + len(focal_ref_u)] != focal_ref_u:
            return AltWindowVerification(False, "focal_ref_mismatch", proj)

        return AltWindowVerification(True, "verified", proj)

    def verify_competitor_set(
        self,
        *,
        decoy_labels: list[str],
        decoy_seqs: list[str] | None = None,
        raw_hits: list[tuple[str, int, int]] | None = None,
        focal_chrom: str,
        focal_pos0: int,
        focal_ref: str,
        fasta: pysam.FastaFile,
        flank_bp: int = DEFAULT_ALT_PROJECTION_FLANK_BP,
    ) -> tuple[bool, str]:
        """Verify that EVERY listed BAM competitor for a record/window is a strictly equivalent ALT projection.

        Fails closed immediately if any raw hit or decoy window is non-ALT, missing,
        unparseable, ambiguous, multi-hit, gapped, insufficiently flanked, wrong-strand,
        wrong-coordinate, or sequence-mismatched.
        """
        if self._file_corrupt:
            return (False, "corrupt_alt_file")
        if not decoy_labels:
            return (False, "no_decoys")

        if raw_hits is not None:
            for h_ch, _h_lo, _h_hi in raw_hits:
                h_ch_s = str(h_ch)
                if not is_alt_contig_name(h_ch_s):
                    return (False, "non_alt_contig")
                if h_ch_s not in self._contig_lengths:
                    return (False, "unmapped_or_missing_alt")

        unidir_match = decoy_seqs is not None and len(decoy_seqs) == len(decoy_labels)
        bidir_match = decoy_seqs is not None and len(decoy_seqs) == 2 * len(decoy_labels)

        for idx, label in enumerate(decoy_labels):
            parsed = parse_decoy_label(label)
            if parsed is None:
                return (False, "invalid_interval")
            ch, lo0, hi0 = parsed
            seq_hint: str | None = None
            if decoy_seqs is not None:
                if unidir_match:
                    seq_hint = decoy_seqs[idx]
                elif bidir_match:
                    seq_hint = decoy_seqs[2 * idx]
            ver = self.verify_window(
                ch,
                lo0,
                hi0,
                focal_chrom=focal_chrom,
                focal_pos0=focal_pos0,
                focal_ref=focal_ref,
                fasta=fasta,
                alt_seq=seq_hint,
                flank_bp=flank_bp,
            )
            if not ver.verified:
                return (False, ver.reason)
        return (True, "verified")
