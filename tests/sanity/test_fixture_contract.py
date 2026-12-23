"""Public regression checks that run without the private chromosome 21 files."""

import hashlib
from pathlib import Path

import pytest
from scripts.verify_sanity_fixture import SHA256, verify

from tests.regression.mapping_fixtures import (
    iter_fastq,
    quickbench_snv_variants,
    write_bed,
    write_synthetic_bam,
)
from tests.sanity.conftest import SANITY_FILES


def test_fixture_manifest_covers_every_required_file() -> None:
    assert set(SHA256) == set(SANITY_FILES)


def test_fixture_verification(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    for name in SANITY_FILES:
        content = name.encode()
        (tmp_path / name).write_bytes(content)
        monkeypatch.setitem(SHA256, name, hashlib.sha256(content).hexdigest())

    assert verify(tmp_path) == []
    (tmp_path / "chr21.bam.bai").unlink()
    (tmp_path / "expected_r2.fq.gz").write_bytes(b"changed")
    assert set(verify(tmp_path)) == {
        "chr21.bam.bai: missing or not a regular file",
        "expected_r2.fq.gz: SHA-256 mismatch",
    }


def test_legacy_snv_mode(tmp_path: Path) -> None:
    """A paired SNV fixture must generate both mates and reject legacy indel mode."""
    import wasp2_rust

    bam, bed = tmp_path / "pair.bam", tmp_path / "sites.bed"
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    write_synthetic_bam(bam)
    write_bed(bed, quickbench_snv_variants())

    def make_reads(*, indel_mode: bool) -> None:
        wasp2_rust.unified_make_reads_py(
            str(bam),
            str(bed),
            str(r1),
            str(r2),
            threads=1,
            compression_threads=1,
            compress_output=False,
            indel_mode=indel_mode,
        )

    with pytest.raises(ValueError, match="does not support indel_mode"):
        make_reads(indel_mode=True)
    make_reads(indel_mode=False)
    first = [name.removesuffix("/1") for name, _, _ in iter_fastq(r1)]
    second = [name.removesuffix("/2") for name, _, _ in iter_fastq(r2)]
    assert first
    assert first == second
