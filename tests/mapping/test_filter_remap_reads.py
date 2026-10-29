import pytest

from mapping import filter_remap_reads


def test_make_reads_forwards_insertion_quality_to_native_remapper(monkeypatch):
    from mapping import make_remap_reads

    calls = []

    def remap(*args, **options):
        calls.append((args, options))
        return 1, 2

    monkeypatch.setattr(make_remap_reads, "remap_all_chromosomes", remap)
    make_remap_reads.write_remap_bam(
        "reads.bam",
        "intersection.bed",
        "r1.fq",
        "r2.fq",
        ["sample"],
        include_indels=True,
        insert_qual=7,
    )
    assert calls == [
        (
            ("reads.bam", "intersection.bed", "r1.fq", "r2.fq"),
            {"max_seqs": 64, "parallel": True, "insert_qual": 7},
        )
    ]


def test_multisample_indels_are_rejected_before_native_remapping(monkeypatch):
    from mapping import make_remap_reads

    def unexpected(*args, **kwargs):
        raise AssertionError("unsupported request reached native remapper")

    monkeypatch.setattr(make_remap_reads, "remap_chromosome_multi", unexpected)
    with pytest.raises(ValueError, match="Multi-sample remapping supports SNPs only"):
        make_remap_reads.write_remap_bam(
            "reads.bam",
            "intersection.bed",
            "r1.fq",
            "r2.fq",
            ["s1", "s2"],
            include_indels=True,
        )


def test_merge_filt_bam_uses_portable_samtools_syntax(monkeypatch):
    calls = []

    def record_run(args, *, check):
        calls.append((args, check))

    monkeypatch.setattr(filter_remap_reads.subprocess, "run", record_run)

    filter_remap_reads.merge_filt_bam("keep.bam", "remapped_filtered.bam", "output.bam", threads=3)

    assert calls == [
        (
            [
                "samtools",
                "merge",
                "-@",
                "3",
                "-f",
                "output.bam",
                "keep.bam",
                "remapped_filtered.bam",
            ],
            True,
        ),
        (["samtools", "index", "-@", "3", "output.bam"], True),
    ]
