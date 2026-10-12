"""Unit conventions for SequenceStats fields.

These exist because a migration from the older FASTA-only parser silently changed
`mean_gc_content` from percent to a fraction, which would have rendered 50 % GC as
"0.5%" in the UI without any error anywhere. The unit is part of the contract
(docs/API_CONTRACT.md shows 33.1) and is asserted here so it cannot drift again.
"""

from __future__ import annotations

import pytest

from nanopore_pipeline.utils.sequence_io import compute_stats


def _write(tmp_path, name: str, text: str):
    path = tmp_path / name
    path.write_text(text)
    return path


class TestGcUnit:
    def test_mean_gc_content_is_percent_not_fraction(self, tmp_path):
        # 10 G/C out of 20 bases -> 50 %, not 0.5.
        path = _write(tmp_path, "half.fasta", ">r1\nGCGCGCGCGCATATATATAT\n")
        assert compute_stats(path).mean_gc_content == pytest.approx(50.0)

    def test_all_gc_is_one_hundred(self, tmp_path):
        path = _write(tmp_path, "gc.fasta", ">r1\nGCGCGCGCGC\n")
        assert compute_stats(path).mean_gc_content == pytest.approx(100.0)

    def test_gc_is_base_weighted_not_mean_of_per_read_values(self, tmp_path):
        """A long AT read and a short GC read: the base-weighted answer is not 50 %.

        The older parser averaged per-read GC fractions, which over-weights short
        reads. 2 GC bases out of 22 is 9.09 %, whereas the unweighted mean of the two
        reads' values would be 50 %.
        """
        path = _write(tmp_path, "weighted.fasta", ">short\nGC\n>long\n" + "AT" * 10 + "\n")
        assert compute_stats(path).mean_gc_content == pytest.approx(100 * 2 / 22, abs=1e-6)


class TestMeanQualityUnit:
    def test_fasta_has_no_mean_quality(self, tmp_path):
        """FASTA carries no quality scores; None means 'not measured', not zero."""
        path = _write(tmp_path, "plain.fasta", ">r1\nACGT\n")
        assert compute_stats(path).mean_quality is None

    def test_fastq_mean_quality_is_phred(self, tmp_path):
        # 'I' is Phred 40 under the Sanger/Illumina-1.8 offset of 33.
        path = _write(tmp_path, "q.fastq", "@r1\nACGT\n+\nIIII\n")
        assert compute_stats(path).mean_quality == pytest.approx(40.0)

    def test_mean_quality_is_base_weighted(self, tmp_path):
        path = _write(tmp_path, "q2.fastq", "@a\nAC\n+\nII\n@b\nACGTACGTAC\n+\n!!!!!!!!!!\n")
        # (2*40 + 10*0) / 12
        assert compute_stats(path).mean_quality == pytest.approx(80 / 12, abs=1e-6)
