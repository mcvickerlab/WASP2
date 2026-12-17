"""Genotype preparation for common-reference, direct indel counts.

Coordinates are VCF (one-based). The flanks are *backgrounds*, never
focal-allele labels. Unphased heterozygotes branch in both directions.
Do not pass an incomplete set of variants for the requested interval.
"""

import json
from collections import Counter
from hashlib import sha256
from operator import index


def context_site(chrom, pos, ref, alt, start, sequence, neighbors=()):
    """Build symmetric counterfactuals from a reference slice and diploid GTs.

    neighbors contains (pos1, REF, ALT, sample_GT) from a single phase
    block. Supply '/' outside that block. Exclude the focal record.
    """
    seq = sequence.upper()
    mid = pos - start
    end = mid + len(ref)
    if start < 1 or mid < 0 or seq[mid:end] != ref:
        raise ValueError("reference mismatch at focal site")
    blocks = {(h, seq[:mid], seq[end:]) for h in (0, 1)}
    prev = len(seq)
    for p, r, a, gt in sorted(neighbors, reverse=True):
        i = p - start
        j = i + len(r)
        if i < 0 or j > prev or (i < end and j > mid):
            raise ValueError("overlapping or truncated background variant")
        choices = [r, *a.split(",")]
        if any(not x or set(x) - set("ACGT") for x in choices) or seq[i:j] != r:
            raise ValueError("invalid background allele or reference mismatch")
        bits = gt.replace("|", "/").split("/")
        if len(bits) != 2 or any(not b.isdigit() or int(b) >= len(choices) for b in bits):
            raise ValueError("missing or unsupported genotype")
        prev = i
        new = set()
        for h, left, right in blocks:
            for bit in [bits[h]] if "|" in gt else set(bits):
                text = choices[int(bit)]
                if j <= mid:
                    new.add((h, left[:i] + text + left[j:], right))
                else:
                    new.add((h, left, right[: i - end] + text + right[j - end :]))
        if len(new) > 128:
            raise ValueError("too many unphased background configurations")
        blocks = new
    flanks = sorted({(l, r) for _, l, r in blocks})
    if len(flanks) > 64:
        raise ValueError("too many distinct backgrounds")
    return chrom, pos, ref, alt, flanks


def indexed_site(fasta, chrom, pos, ref, alt, neighbors=(), flank=256):
    """Read the common FASTA using an open pysam.FastaFile."""
    start = max(1, pos - flank)
    seq = fasta.fetch(chrom, start - 1, pos - 1 + len(ref) + flank)
    return context_site(chrom, pos, ref, alt, start, seq, neighbors)


def count_direct(bam_path, sites, min_qual=0, trace=True):
    """Return a list of per-site Counters and a fragment evidence ledger."""
    from wasp2_rust import BamCounter

    raw, rows = BamCounter(str(bam_path)).count_indels_context(sites, min_qual, trace)
    states = ("REF", "ALT", "AMBIGUOUS", "OTHER", "INSUFFICIENT")
    counts = [Counter({s: n for s, n in zip(states, r, strict=True) if n}) for r in raw]
    return counts, rows


def prepare_site(target, start, sequence, records, *, complete=False, expected=None):
    """Prepare one VCF target with a separate sample background, including the focal GT.

    Each record is (pos1, REF, comma-separated ALT, diploid_GT, phase_set).
    complete is an explicit assertion about input provenance, never inferred
    from marker density. expected pins a previously verified sample window.
    """
    if complete is not True:
        raise ValueError("background completeness unconfirmed")
    return _prepare_site(target, start, sequence, records, expected)


def _prepare_site(target, start, sequence, records, expected):
    """Validate supplied genotypes independently of input completeness."""
    chrom, pos, ref, alt = target
    start, pos = index(start), index(pos)
    target = (chrom, pos, ref, alt)
    if (
        not ref
        or not alt
        or len(ref) == len(alt)
        or ref[0] != alt[0]
        or set(ref + alt) - set("ACGT")
    ):
        raise ValueError("unsupported focal indel")
    background = []
    focal = []
    for p, r, a, gt, ps in records:
        p = index(p)
        if gt is None or "." in gt:
            raise ValueError("missing genotype")
        bits = gt.replace("|", "/").split("/")
        if len(bits) != 2 or any(not b.isdecimal() or int(b) > a.count(",") + 1 for b in bits):
            raise ValueError("invalid diploid genotype")
        if (pos, ref, alt) == (p, r, a):
            focal.append(bits)
        elif bits != ["0", "0"]:
            background.append((p, r, a, gt, str(ps)))
    if len(focal) != 1 or sorted(focal[0]) != ["0", "1"]:
        raise ValueError("missing or nonheterozygous focal genotype")
    background.sort()
    digest = sha256(
        json.dumps([target, start, sequence.upper(), background], separators=(",", ":")).encode()
    ).hexdigest()
    if expected is not None and expected != digest:
        raise ValueError("background changed since qualified input")
    # Only relative phase between neighbors matters. Retain one phase block,
    # expanding other heterozygous markers independently.
    blocks = Counter(
        ps for _, _, _, gt, ps in background if "|" in gt and gt.split("|")[0] != gt.split("|")[1]
    )
    main = blocks.most_common(1)[0][0] if blocks else None
    ns = [(p, r, a, gt if ps == main else gt.replace("|", "/")) for p, r, a, gt, ps in background]
    site = context_site(chrom, pos, ref, alt, start, sequence, ns)
    if any(len(s) < 12 or set(s) - set("ACGT") for pair in site[-1] for s in pair):
        raise ValueError("insufficient reference context")
    return site, digest


def prepare_vcf_sites(
    targets, fasta, background_vcf, sample, *, complete=False, manifest=None, flank=256
):
    """Read an indexed sample VCF without applying the focal list as a filter.

    Return accepted sites plus a status for every target, including exclusions.
    The manifest, if supplied, must cover every target requested.
    """
    if sample not in background_vcf.header.samples:
        raise ValueError("sample absent from background VCF")
    flank = index(flank)
    if flank < 0:
        raise ValueError("flank must be nonnegative")
    sites, audit = [], {}
    for target in targets:
        chrom, pos, ref, alt = target
        if target in audit:
            raise ValueError("duplicate focal target")
        pos = index(pos)
        if chrom not in background_vcf.header.contigs:
            audit[target] = {"status": "contig absent from reference or background", "index": None}
            continue
        if pos < 1:
            audit[target] = {"status": "target outside reference", "index": None}
            continue
        lo, hi = max(0, pos - 1 - flank), pos - 1 + len(ref) + flank
        # Keep fetch-only reference adapters usable and propagate I/O failures.
        try:
            seq = fasta.fetch(chrom, lo, hi)
        except KeyError:
            audit[target] = {"status": "contig absent from reference", "index": None}
            continue
        if lo + len(seq) < pos - 1 + len(ref):
            audit[target] = {"status": "target outside reference", "index": None}
            continue
        try:
            records = _donor_records(background_vcf, sample, chrom, lo, hi)
            if manifest is not None and not manifest.get(target):
                raise ValueError("no qualified background digest")
            site, fingerprint = prepare_site(
                target,
                lo + 1,
                seq,
                records,
                complete=complete,
                expected=None if manifest is None else manifest[target],
            )
        except ValueError as exc:
            audit[target] = {"status": str(exc), "index": None}
            continue
        audit[target] = {
            "status": "ok",
            "index": len(sites),
            "digest": fingerprint,
            "paths": len(site[-1]),
        }
        sites.append(site)
    return sites, audit


def _donor_records(background_vcf, sample, chrom, lo, hi):
    """Retain the entire donor interval, including homozygous and non-target calls."""
    records = []
    for v in background_vcf.fetch(chrom, lo, hi):
        if set(v.filter.keys()) - {"PASS"} or not v.alts:
            raise ValueError("filtered or unsupported record")
        call = v.samples[sample]
        gt = call.get("GT")
        if not gt or None in gt:
            raise ValueError("missing genotype")
        text = ("|" if call.phased else "/").join(map(str, gt))
        records.append((v.pos, v.ref, ",".join(v.alts), text, call.get("PS")))
    return records
