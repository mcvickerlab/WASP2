"""Count ordinary, indexed BAMs without borrowing WASP2 mapping certificates."""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import pysam
import typer

from wasp2.combinatorics_indels import (
    BAM_HEADER_PROVENANCE_PREFIX,
    _extract_and_validate_bam_provenance,
    _map_variants_to_bed_regions,
    sha256_file,
    validate_max_indel_len,
    validate_reference_fasta,
)
from wasp2.contigs import validate_contig_overlap
from wasp2.samples import normalize_names

from .indel_context import _donor_records, _prepare_site

_COORDS = ("chrom", "pos", "ref", "alt")
_STATES = ("REF", "ALT", "OTHER", "AMBIGUOUS", "INSUFFICIENT")
_BATCH = 128


def certified_header(bam, background_vcf):
    """Decide the route before examining any evidence. Never retry failed certificates."""
    with pysam.AlignmentFile(bam, "rb") as source:
        comments = source.header.to_dict().get("CO", [])
    prefix = BAM_HEADER_PROVENANCE_PREFIX
    entries = [c for c in comments if c.strip().startswith(prefix.rstrip(":"))]
    if not entries:
        return None
    if len(entries) != 1 or not entries[0].startswith(prefix):
        raise ValueError("Missing or conflicting WASP2 provenance fields")
    certificate = json.loads(entries[0][len(prefix) :])
    if not isinstance(certificate, dict) or not certificate.get("schema"):
        raise ValueError("Invalid WASP2 provenance")
    if background_vcf is not None:
        raise ValueError(
            "A certified BAM requires the original mapping VCF. Omit --background-vcf."
        )
    return certificate


def _sample(vcf, samples):
    donors = normalize_names(samples) or list(vcf.header.samples)
    if len(donors) != 1 or donors[0] not in vcf.header.samples:
        raise ValueError("Select one donor present in the genotype VCF with --samples")
    return donors[0]


def validate_sc_certificate(bam, variants, certificate, mode, samples, reference):
    """Keep the original reference optional for previously certified cells."""
    with pysam.VariantFile(variants) as vcf:
        sample = _sample(vcf, samples)
    digest = certificate.get("reference_sha256")
    if not digest:
        raise ValueError("Missing reference digest in WASP2 provenance")
    if reference is not None:
        digest = sha256_file(validate_reference_fasta(reference)[0])
    _extract_and_validate_bam_provenance(
        Path(bam), mode, digest, sha256_file(variants), sample, None
    )
    if mode == "joint":
        with pysam.VariantFile(variants) as vcf:
            for rec in vcf:
                srec = rec.samples[sample]
                gt = srec.get("GT")
                if gt is None or len(gt) != 2 or gt[0] is None or gt[1] is None:
                    continue
                g0, g1 = int(gt[0]), int(gt[1])
                if g0 == g1 or {g0, g1} != {0, 1}:
                    continue
                alleles = [str(a).upper() for a in (rec.alleles or ()) if a is not None]
                if len(alleles) != 2 or len(alleles[0]) != 1 or len(alleles[1]) != 1:
                    continue
                if any("*" in a or "<" in a or "[" in a or "]" in a for a in alleles):
                    continue
                if not bool(srec.phased):
                    raw_gt = f"{g0}/{g1}"
                    raise ValueError(
                        "--variants joint requires phased heterozygous SNVs (0|1 or 1|0). "
                        f"Found unphased {raw_gt} at {rec.chrom}:{rec.pos} for sample {sample}. "
                        "Phase the VCF first, or run --variants snv and --variants indel separately."
                    )
    return sample


def _select_targets(panel, sample, mode, limit):
    if panel.header.samples and sample not in panel.header.samples:
        raise ValueError("Donor absent from target VCF")
    targets = {}
    for record in panel:
        if not record.alts or len(record.alts) != 1:
            continue
        ref, alt = record.ref, record.alts[0]
        if len(ref) == len(alt) and (mode != "joint" or len(ref) != 1):
            continue
        target = (record.chrom, record.pos, ref, alt)
        if target in targets:
            raise ValueError(f"Duplicate target {target}")
        status = "ok"
        if record.samples:
            gt = record.samples[sample].get("GT")
            if gt in ((0, 0), (1, 1)):
                continue
            if gt not in ((0, 1), (1, 0)):
                status = "missing or invalid target genotype"
        if set(record.filter.keys()) - {"PASS"}:
            status = "filtered target"
        if set(ref + alt) - set("ACGT") or ref == alt or min(len(ref), len(alt)) != 1:
            status = "unsupported target"
        if abs(len(ref) - len(alt)) > limit:
            status = "indel exceeds length limit"
        targets[target] = status
    return dict(sorted(targets.items()))


def _site(target, fasta, donor, sample):
    chrom, pos, ref, alt = target
    flank = 0 if len(ref) == len(alt) else 256
    start = max(0, pos - 1 - flank)
    end = pos - 1 + len(ref) + flank
    seq = fasta.fetch(chrom, start, end).upper()
    records = _donor_records(donor, sample, chrom, start, end)
    focal = [gt for p, r, a, gt, _ in records if (p, r, a) == (pos, ref, alt)]
    if len(focal) != 1 or focal[0] not in ("0|1", "1|0", "0/1", "1/0"):
        raise ValueError("missing or nonheterozygous focal genotype in donor VCF")
    if not flank:
        if any(
            (p, r, a) != (pos, ref, alt) and gt not in ("0|0", "0/0") for p, r, a, gt, _ in records
        ):
            raise ValueError("overlapping donor variant at SNV")
        if seq != ref:
            raise ValueError("reference mismatch at SNV")
        return (*target, []), focal[0], ""
    site, digest = _prepare_site(target, start + 1, seq, records, expected=None)
    return site, focal[0], digest


def _batches(targets, fasta, donor, sample, lengths):
    sites = []
    for target, row in targets.items():
        if row["status"] != "ok":
            continue
        chrom = target[0]
        if (
            chrom not in lengths
            or chrom not in donor.header.contigs
            or chrom not in fasta.references
        ):
            row["status"] = "contig missing from BAM, FASTA or donor VCF"
            continue
        if lengths[chrom] != fasta.get_reference_length(chrom):
            raise ValueError(f"BAM and reference lengths differ for {chrom}")
        try:
            site, gt, digest = _site(target, fasta, donor, sample)
        except ValueError as exc:
            row["status"] = str(exc)
            continue
        row.update(GT=gt, digest=digest, paths=len(site[-1]))
        sites.append(site)
        if len(sites) == _BATCH:
            yield sites
            sites = []
    if sites:
        yield sites


def _write_table(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(
            out, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def _write_cells(path, cells, sample, rows, counts, features):
    import anndata as ad
    import pandas as pd

    from .count_alleles_sc import _sparse_from_counts

    shape = len(cells), len(rows)
    layers = {key.lower(): _sparse_from_counts(counts[key], shape) for key in _STATES}
    matrix = ad.AnnData(X=layers["ref"] + layers["alt"] + layers["other"], layers=layers)
    matrix.obs_names = cells
    var = pd.DataFrame(rows, columns=[*_COORDS, "GT", "ref_count", "alt_count"])
    var["index"] = range(len(rows))
    var[sample] = var["GT"]
    var.index = [f"{r['chrom']}:{r['pos']}:{r['ref']}>{r['alt']}" for r in rows]
    matrix.var = var
    matrix.uns["samples"] = [sample]
    if features:
        links = pd.DataFrame(features, columns=["region", "index"])
        links["fragment_column"] = range(len(links))
        matrix.uns["feature"] = links
        # A site can belong to two peaks with different earlier informative sites.
        # Keep the per-site layers intact and store counts for each peak-site link.
        for allele in ("ref", "alt"):
            key = f"feature_{allele}"
            matrix.obsm[key] = _sparse_from_counts(counts[key], (len(cells), len(links)))
    matrix.write_h5ad(path)


def _collect(counter, batches, evidence, mapping, cells, by_region):
    """Count once per target and fragment. Keep audit totals before regional deduplication."""
    seen = set()
    rows, features = [], []
    counts = defaultdict(Counter)
    for sites in batches:
        votes = defaultdict(list)
        for idx, cell, rg, name, state, _ in counter.count_direct_fragments(sites, cells):
            votes[idx].append((cell, rg, name, state))
        for idx, site in enumerate(sites):
            target = site[:4]
            row = evidence[target]
            groups = mapping[target] if mapping is not None else [None]
            column = len(rows)
            if cells and mapping is not None:
                for group in groups:
                    link = len(features)
                    features.append((group, column))
                    for cell, rg, name, state in votes[idx]:
                        if state not in ("REF", "ALT"):
                            continue
                        # As in bulk per-region mode, retain the first informative
                        # target in panel order, once per cell and fragment.
                        key = (group, cell, rg, name)
                        if key not in seen:
                            seen.add(key)
                            counts[f"feature_{state.lower()}"][cell, link] += 1
            for cell, _, _, state in votes[idx]:
                row[state] += 1
                if cells:
                    counts[state][cell, column] += 1
            for group in [None] if cells else groups:
                totals = Counter()
                for _, rg, name, state in votes[idx]:
                    if by_region and state in ("REF", "ALT"):
                        key = (group or target[0], rg, name)
                        if key in seen:
                            continue
                        seen.add(key)
                    totals[state] += 1
                rows.append(
                    {
                        **row,
                        "region": group,
                        "ref_count": totals["REF"],
                        "alt_count": totals["ALT"],
                        "other_count": totals["OTHER"],
                    }
                )

    return rows, features, counts


def count_direct_variants(
    bam,
    variants,
    reference,
    mode,
    samples,
    background_vcf,
    out_file,
    max_indel_len,
    *,
    regions=None,
    use_region_names=False,
    dedup_scope="auto",
    barcode_file=None,
):
    """Count heterozygous donor loci and report exclusions separately from zero coverage."""
    from wasp2_rust import BamCounter

    if not hasattr(BamCounter, "count_direct_fragments"):
        raise ValueError("Direct counting requires the matching WASP2 Rust extension")
    ref_path, _ = validate_reference_fasta(reference)
    limit = validate_max_indel_len(max_indel_len)
    out = Path(out_file or ("allele_counts.h5ad" if barcode_file else "counts.tsv"))
    audit = Path(f"{out}.evidence.tsv")
    inputs = [bam, variants, reference, background_vcf, regions, barcode_file]
    if any(Path(f).resolve() in (out.resolve(), audit.resolve()) for f in inputs if f):
        raise ValueError("Output would overwrite an input file")
    cells = None
    if barcode_file:
        cells = [b.strip() for b in Path(barcode_file).read_text().splitlines()]
        if not cells or not all(cells) or len(set(cells)) != len(cells):
            raise ValueError("Barcode whitelist must contain unique nonempty barcodes")
    with pysam.AlignmentFile(bam, "rb") as source:
        lengths = dict(zip(source.references, source.lengths, strict=True))
    by_region = dedup_scope == "per-region" or (dedup_scope == "auto" and regions and not cells)
    with (
        pysam.VariantFile(background_vcf or variants) as donor,
        pysam.VariantFile(variants) as panel,
        pysam.FastaFile(str(ref_path)) as fasta,
    ):
        if donor.index is None:
            raise ValueError(
                "BAM lacks wasp2_combinatorics_provenance. Direct counting requires an "
                "indexed donor VCF.gz or BCF as input or via --background-vcf."
            )
        sample = _sample(donor, samples)
        if cells and sample in {*_COORDS, "GT", "index", "ref_count", "alt_count"}:
            raise ValueError("Donor name conflicts with a required count matrix column")
        typer.echo(
            f"Warning: direct counting for {sample} cannot verify genotype completeness. "
            "Missing variants can bias counts. For a panel, supply --background-vcf with "
            "the full donor genotypes, including homozygous ALT and neighboring indels. "
            "Direct counting does not correct mapping bias.",
            err=True,
        )
        targets = _select_targets(panel, sample, mode, limit)
        mapping = _map_variants_to_bed_regions(
            [{"chrom": c, "pos1": p, "ref": r, "alt": a} for c, p, r, a in targets],
            regions,
            use_region_names,
        )
        evidence = {
            t: dict(
                zip(_COORDS, t, strict=True),
                sample=sample,
                status=status,
                completeness="unverified",
                **dict.fromkeys(_STATES, 0),
            )
            for t, status in targets.items()
            if mapping is None or t in mapping
        }
        target_contigs = [t[0] for t in targets]
        if target_contigs:
            validate_contig_overlap(
                f"BAM ({Path(bam).name})",
                lengths.keys(),
                f"variants ({Path(variants).name})",
                target_contigs,
            )
            validate_contig_overlap(
                f"reference FASTA ({ref_path.name})",
                fasta.references,
                f"variants ({Path(variants).name})",
                target_contigs,
            )
            donor_contigs = list(donor.header.contigs)
            if not donor_contigs and donor.index is not None:
                donor_contigs = list(donor.index.keys())
            validate_contig_overlap(
                f"donor VCF ({Path(background_vcf or variants).name})",
                donor_contigs,
                f"variants ({Path(variants).name})",
                target_contigs,
            )
        batches = _batches(evidence, fasta, donor, sample, lengths)
        rows, features, counts = _collect(
            BamCounter(bam), batches, evidence, mapping, cells, by_region
        )

    _write_table(
        audit,
        [*_COORDS, "sample", "GT", "status", "completeness", "digest", "paths", *_STATES],
        evidence.values(),
    )
    excluded = sum(row["status"] != "ok" for row in evidence.values())
    if not rows:
        raise ValueError(f"No eligible targets. See {audit} for exclusions.")
    if excluded:
        typer.echo(f"Warning: withheld {excluded} targets. See {audit}.", err=True)
    if cells:
        _write_cells(out, cells, sample, rows, counts, features)
    else:
        fields = [*_COORDS, "GT"] + (["region"] if regions else [])
        _write_table(out, [*fields, "ref_count", "alt_count", "other_count"], rows)
