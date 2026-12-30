"""Tests for geneview.genometracks module - track classes and stacking.

Tests cover:
    - GenomicInterval dataclass
    - Base track classes (Track, RangeTrack, StackedTrack, NumericTrack)
    - Stacking algorithms
    - Individual track types (GenomeAxisTrack, AnnotationTrack, etc.)
    - File I/O utilities
"""
import os
import tempfile

import pytest
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

from geneview.genometracks._base import (
    GenomicInterval,
    Track,
    RangeTrack,
    StackedTrack,
    NumericTrack,
    _format_genomic_position,
    _genomic_position_formatter,
)
from geneview.genometracks._stacking import (
    compute_stacking,
    get_num_stacks,
    get_stack_heights,
)
from geneview.genometracks._genome_axis import GenomeAxisTrack
from geneview.genometracks._annotation import AnnotationTrack
from geneview.genometracks._gene_region import GeneRegionTrack
from geneview.genometracks._data_track import DataTrack
from geneview.genometracks._highlight import HighlightTrack
from geneview.genometracks._io import (read_bed, read_gff, read_bedgraph,
                                       read_auto, FastaGenomeSource)
from geneview.genometracks._ideogram import IdeogramTrack


# =============================================================================
# GenomicInterval tests
# =============================================================================

class TestGenomicInterval:

    def test_basic_creation(self):
        gi = GenomicInterval("chr1", 100, 200)
        assert gi.chrom == "chr1"
        assert gi.start == 100
        assert gi.end == 200
        assert gi.strand == "*"

    def test_with_strand(self):
        gi = GenomicInterval("chr1", 100, 200, "+")
        assert gi.strand == "+"

    def test_width(self):
        gi = GenomicInterval("chr1", 100, 300)
        assert gi.width == 200

    def test_invalid_end_less_than_start(self):
        with pytest.raises(ValueError, match="cannot be less than"):
            GenomicInterval("chr1", 200, 100)

    def test_invalid_strand(self):
        with pytest.raises(ValueError, match="Strand must be"):
            GenomicInterval("chr1", 100, 200, "x")

    def test_overlaps(self):
        a = GenomicInterval("chr1", 100, 200)
        b = GenomicInterval("chr1", 150, 250)
        c = GenomicInterval("chr1", 200, 300)
        d = GenomicInterval("chr2", 100, 200)
        assert a.overlaps(b)
        assert not a.overlaps(c)  # adjacent, not overlapping
        assert not a.overlaps(d)  # different chromosome

    def test_contains(self):
        gi = GenomicInterval("chr1", 100, 200)
        assert gi.contains(150)
        assert gi.contains(100)
        assert not gi.contains(200)  # end is exclusive
        assert not gi.contains(50)

    def test_extend(self):
        gi = GenomicInterval("chr1", 100, 200)
        ext = gi.extend(left=50, right=50)
        assert ext.start == 50
        assert ext.end == 250

    def test_extend_no_negative_start(self):
        gi = GenomicInterval("chr1", 10, 200)
        ext = gi.extend(left=100)
        assert ext.start == 0

    def test_repr(self):
        gi = GenomicInterval("chr1", 100, 200)
        assert "chr1" in repr(gi)
        assert "100" in repr(gi)


class TestGenomicPositionFormatting:

    @pytest.mark.parametrize("value, span, expected", [
        (1_500_000_000, 2_000_000_000, "1.5Gb"),
        (1_500_000, 2_000_000, "1.5Mb"),
        (1_500, 2_000, "1.5kb"),
        (500, 999, "500bp"),
    ])
    def test_formatter_delegates_to_single_value_format(self, value, span, expected):
        formatter = _genomic_position_formatter(span)
        assert formatter(value, 0) == expected
        assert _format_genomic_position(value, span) == expected

    def test_explicit_exponent_remains_supported(self):
        assert _format_genomic_position(1_500, 999, exponent=3) == "1.5kb"


# =============================================================================
# Stacking algorithm tests
# =============================================================================

class TestStacking:

    def test_empty_input(self):
        result = compute_stacking(np.array([]), np.array([]))
        assert len(result) == 0

    def test_hide_mode(self):
        starts = np.array([1, 5, 10])
        ends = np.array([4, 8, 15])
        result = compute_stacking(starts, ends, mode="hide")
        assert all(r == 0 for r in result)

    def test_dense_mode(self):
        starts = np.array([1, 3, 5])
        ends = np.array([4, 6, 8])
        result = compute_stacking(starts, ends, mode="dense")
        assert all(r == 0 for r in result)

    def test_non_overlapping_same_row(self):
        starts = np.array([1, 10, 20])
        ends = np.array([5, 15, 25])
        result = compute_stacking(starts, ends, mode="squish")
        # All non-overlapping should be in same row
        assert all(r == 0 for r in result)

    def test_overlapping_different_rows(self):
        starts = np.array([1, 3, 5])
        ends = np.array([4, 6, 8])
        result = compute_stacking(starts, ends, mode="squish")
        # Each overlaps, should get different rows
        assert get_num_stacks(result) >= 2

    def test_fully_overlapping(self):
        starts = np.array([1, 1, 1])
        ends = np.array([10, 10, 10])
        result = compute_stacking(starts, ends, mode="squish")
        assert get_num_stacks(result) == 3

    def test_min_distance(self):
        starts = np.array([1, 6])
        ends = np.array([5, 10])
        # Without min_distance they can share a row
        result1 = compute_stacking(starts, ends, mode="squish", min_distance=0)
        assert all(r == 0 for r in result1)
        # With min_distance=2 they need separate rows
        result2 = compute_stacking(starts, ends, mode="squish", min_distance=2)
        assert get_num_stacks(result2) == 2

    def test_full_mode_own_row(self):
        # 'full' gives every feature its own row, even without overlaps.
        starts = np.array([1, 10, 20])
        ends = np.array([5, 15, 25])
        result = compute_stacking(starts, ends, mode="full")
        assert get_num_stacks(result) == 3
        assert len(set(result)) == 3

    def test_invalid_mode_raises(self):
        with pytest.raises(ValueError, match="Invalid stacking mode"):
            compute_stacking(np.array([1]), np.array([5]), mode="bogus")

    def test_get_stack_heights(self):
        stacks = np.array([0, 0, 1, 1, 2])
        info = get_stack_heights(stacks, mode="squish")
        assert info["total_rows"] == 3
        assert len(info["y_positions"]) == 3
        assert info["row_height"] > 0


# =============================================================================
# RangeTrack tests
# =============================================================================

class _ConcreteRangeTrack(RangeTrack):
    """Minimal concrete subclass for testing (RangeTrack is abstract)."""
    def draw(self, ax, region):
        pass


class TestRangeTrack:

    def _make_data(self):
        return pd.DataFrame({
            "chrom": ["chr1"] * 5,
            "start": [100, 200, 300, 400, 500],
            "end": [150, 250, 350, 450, 550],
            "name": ["a", "b", "c", "d", "e"],
        })

    def test_creation_from_dataframe(self):
        data = self._make_data()
        track = _ConcreteRangeTrack(data=data, name="test")
        assert track.name == "test"
        assert len(track.data) == 5

    def test_creation_from_none(self):
        track = _ConcreteRangeTrack(data=None, name="empty")
        assert track.data is None

    def test_missing_columns_raises(self):
        bad_data = pd.DataFrame({"x": [1], "y": [2]})
        with pytest.raises(ValueError, match="Missing required columns"):
            _ConcreteRangeTrack(data=bad_data)

    def test_subset(self):
        data = self._make_data()
        track = _ConcreteRangeTrack(data=data)
        region = GenomicInterval("chr1", 180, 320)
        result = track.subset(region)
        assert len(result) == 2  # features at 200-250 and 300-350

    def test_subset_no_overlap(self):
        data = self._make_data()
        track = _ConcreteRangeTrack(data=data)
        region = GenomicInterval("chr1", 600, 700)
        result = track.subset(region)
        assert result is None

    def test_get_region(self):
        data = self._make_data()
        track = _ConcreteRangeTrack(data=data)
        region = track.get_region()
        assert region.chrom == "chr1"
        assert region.start == 100
        assert region.end == 550

    def test_get_region_ignores_other_chromosomes(self):
        data = pd.DataFrame({
            "chrom": ["chr2", "chr1", "chr2"],
            "start": [500, 0, 100],
            "end": [600, 50, 200],
        })
        region = _ConcreteRangeTrack(data=data).get_region()
        assert (region.chrom, region.start, region.end) == ("chr2", 100, 600)

    def test_column_normalization(self):
        data = pd.DataFrame({
            "Chrom": ["chr1"], "Start": [100], "End": [200]
        })
        track = _ConcreteRangeTrack(data=data)
        assert "chrom" in track.data.columns
        assert "start" in track.data.columns


# =============================================================================
# GenomeAxisTrack tests
# =============================================================================

class TestGenomeAxisTrack:

    def test_creation(self):
        track = GenomeAxisTrack()
        assert track.name == "Axis"
        assert track.height == 0.3

    def test_draw_full_axis(self):
        track = GenomeAxisTrack()
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 2000000, 2200000)
        track.draw(ax, region)
        # Should set x limits
        assert ax.get_xlim() == (2000000, 2200000)

    def test_draw_scale_bar(self):
        track = GenomeAxisTrack(scale=0.1, label_pos="below")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 2000000, 2200000)
        track.draw(ax, region)
        assert ax.get_xlim() == (2000000, 2200000)

    def test_get_region_returns_none(self):
        track = GenomeAxisTrack()
        assert track.get_region() is None

    def test_custom_height(self):
        track = GenomeAxisTrack(height=0.5)
        assert track.height == 0.5


# =============================================================================
# AnnotationTrack tests
# =============================================================================

class TestAnnotationTrack:

    def _make_data(self):
        return pd.DataFrame({
            "chrom": ["chr7"] * 4,
            "start": [2000000, 2070000, 2100000, 2160000],
            "end":   [2050000, 2130000, 2150000, 2170000],
            "strand": ["-", "+", "-", "-"],
            "name": ["feat1", "feat2", "feat3", "feat4"],
            "group": ["grp1", "grp2", "grp1", "grp3"],
            "feature": ["exon", "CDS", "exon", "CDS"],
        })

    def test_creation(self):
        data = self._make_data()
        track = AnnotationTrack(data)
        assert track.name == "Annotation"
        assert len(track.data) == 4

    def test_invalid_shape(self):
        with pytest.raises(ValueError, match="Shape must be"):
            AnnotationTrack(self._make_data(), shape="triangle")

    def test_draw(self):
        data = self._make_data()
        track = AnnotationTrack(data, stacking="squish")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 1900000, 2200000)
        track.draw(ax, region)
        assert ax.get_xlim() == (1900000, 2200000)

    def test_draw_empty_region(self):
        data = self._make_data()
        track = AnnotationTrack(data)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 5000000, 6000000)
        track.draw(ax, region)
        # Should handle empty data gracefully

    def test_different_shapes(self):
        data = self._make_data()
        for shape in ("box", "ellipse", "arrow"):
            track = AnnotationTrack(data, shape=shape)
            fig, ax = plt.subplots()
            region = GenomicInterval("chr7", 1900000, 2200000)
            track.draw(ax, region)
            plt.close(fig)

    def test_show_labels(self):
        data = self._make_data()
        track = AnnotationTrack(data, show_label=True, label_pos="above")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 1900000, 2200000)
        track.draw(ax, region)

    def test_stacking_modes(self):
        data = self._make_data()
        for mode in ("squish", "pack", "dense", "full"):
            track = AnnotationTrack(data, stacking=mode)
            fig, ax = plt.subplots()
            region = GenomicInterval("chr7", 1900000, 2200000)
            track.draw(ax, region)
            plt.close(fig)


# =============================================================================
# GeneRegionTrack tests
# =============================================================================

class TestGeneRegionTrack:

    def _make_data(self):
        return pd.DataFrame({
            "chrom": ["chr7"] * 6,
            "start": [1000, 1500, 2000, 3000, 3200, 4000],
            "end":   [1200, 1700, 2200, 3100, 3400, 4200],
            "strand": ["+"] * 6,
            "feature": ["UTR", "CDS", "CDS", "CDS", "CDS", "UTR"],
            "transcript_id": ["tx1"] * 3 + ["tx2"] * 3,
            "gene_name": ["GeneA"] * 6,
        })

    def test_creation(self):
        data = self._make_data()
        track = GeneRegionTrack(data)
        assert track.name == "GeneRegion"
        assert len(track.data) == 6

    def test_draw(self):
        data = self._make_data()
        track = GeneRegionTrack(data)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 500, 5000)
        track.draw(ax, region)
        assert ax.get_xlim() == (500, 5000)

    def test_collapse_transcripts_gene(self):
        data = self._make_data()
        track = GeneRegionTrack(data, collapse_transcripts="gene")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 500, 5000)
        track.draw(ax, region)

    def test_collapse_transcripts_longest(self):
        data = self._make_data()
        track = GeneRegionTrack(data, collapse_transcripts="longest")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 500, 5000)
        track.draw(ax, region)

    def test_show_id_options(self):
        data = self._make_data()
        for show_id in ("gene", "transcript", None):
            track = GeneRegionTrack(data, show_id=show_id)
            fig, ax = plt.subplots()
            region = GenomicInterval("chr7", 500, 5000)
            track.draw(ax, region)
            plt.close(fig)


# =============================================================================
# DataTrack tests
# =============================================================================

class TestDataTrack:

    def _make_data(self):
        np.random.seed(42)
        return pd.DataFrame({
            "chrom": ["chr7"] * 50,
            "start": np.arange(2000000, 2050000, 1000),
            "end":   np.arange(2001000, 2051000, 1000),
            "value": np.random.randn(50).cumsum(),
        })

    def test_creation(self):
        data = self._make_data()
        track = DataTrack(data, type="line")
        assert track.name == "Data"
        assert track.plot_type == "line"

    def test_invalid_type(self):
        with pytest.raises(ValueError, match="Plot type must be"):
            DataTrack(self._make_data(), type="invalid")

    def test_draw_line(self):
        data = self._make_data()
        track = DataTrack(data, type="line")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 2000000, 2050000)
        track.draw(ax, region)

    def test_draw_histogram(self):
        data = self._make_data()
        track = DataTrack(data, type="histogram")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 2000000, 2050000)
        track.draw(ax, region)

    def test_draw_polygon(self):
        data = self._make_data()
        track = DataTrack(data, type="polygon")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 2000000, 2050000)
        track.draw(ax, region)

    def test_draw_points(self):
        data = self._make_data()
        track = DataTrack(data, type="points")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 2000000, 2050000)
        track.draw(ax, region)

    def test_draw_gradient(self):
        data = self._make_data()
        track = DataTrack(data, type="gradient")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 2000000, 2050000)
        track.draw(ax, region)

    def test_draw_mountain(self):
        data = self._make_data()
        track = DataTrack(data, type="mountain")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 2000000, 2050000)
        track.draw(ax, region)

    def test_draw_heatmap(self):
        data = self._make_data()
        data["value2"] = data["value"] * 0.5 + 1
        track = DataTrack(data, type="heatmap")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 2000000, 2050000)
        track.draw(ax, region)

    def test_custom_ylim(self):
        data = self._make_data()
        track = DataTrack(data, ylim=(-10, 10))
        assert track.get_ylim() == (-10, 10)

    def test_auto_ylim(self):
        data = self._make_data()
        track = DataTrack(data)
        ylim = track.get_ylim()
        assert ylim[0] < ylim[1]

    def test_value_column_auto_detect(self):
        data = self._make_data()
        track = DataTrack(data)
        assert "value" in track.value_columns

    def test_draw_ylim_uses_visible_region(self):
        data = pd.DataFrame({
            "chrom": ["chr1"] * 4,
            "start": [0, 100, 200, 300],
            "end": [100, 200, 300, 400],
            "value": [1.0, 2.0, 100.0, 3.0],
        })
        track = DataTrack(data, type="line")
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr1", 0, 200))
        assert ax.get_ylim() == pytest.approx((0.95, 2.05))
        plt.close(fig)

    def test_draw_ylim_uses_transformed_values(self):
        data = pd.DataFrame({
            "chrom": ["chr1"] * 3,
            "start": [0, 100, 200],
            "end": [100, 200, 300],
            "value": [1.0, 8.0, 64.0],
        })
        track = DataTrack(data, type="line", transformation=np.log2)
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr1", 0, 300))
        assert ax.get_ylim() == pytest.approx((-0.3, 6.3))
        plt.close(fig)

    def test_line_sorts_unsorted_coordinates(self):
        data = pd.DataFrame({
            "chrom": ["chr1"] * 3,
            "start": [200, 0, 100],
            "end": [300, 100, 200],
            "value": [3.0, 1.0, 2.0],
        })
        track = DataTrack(data, type="line")
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr1", 0, 300))
        assert list(ax.lines[0].get_xdata()) == [50.0, 150.0, 250.0]
        plt.close(fig)


# =============================================================================
# HighlightTrack tests
# =============================================================================

class TestHighlightTrack:

    def test_creation(self):
        regions = pd.DataFrame({
            "chrom": ["chr7"], "start": [2050000], "end": [2100000]
        })
        ht = HighlightTrack(regions=regions)
        assert ht.fill == "#FFE3E6"
        assert ht.alpha == 0.3

    def test_creation_from_intervals(self):
        regions = [GenomicInterval("chr7", 2050000, 2100000)]
        ht = HighlightTrack(regions=regions)
        assert len(ht._data) == 1

    def test_draw_highlights(self):
        regions = pd.DataFrame({
            "chrom": ["chr7"], "start": [2050000], "end": [2100000]
        })
        ht = HighlightTrack(regions=regions)
        fig, ax = plt.subplots()
        ax.set_ylim(0, 1)
        region = GenomicInterval("chr7", 2000000, 2200000)
        ht.draw_highlights(ax, region)


# =============================================================================
# I/O tests
# =============================================================================

class TestIO:

    def test_read_bed(self):
        content = "chr1\t100\t200\tfeat1\t0\t+\nchr1\t300\t400\tfeat2\t0\t-\n"
        with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as f:
            f.write(content)
            f.flush()
            df = read_bed(f.name)
        os.unlink(f.name)
        assert len(df) == 2
        assert "chrom" in df.columns
        assert "start" in df.columns
        assert "end" in df.columns

    def test_read_gff(self):
        content = (
            "chr1\ttest\texon\t101\t200\t.\t+\t.\tgene_id \"GeneA\"; transcript_id \"tx1\";\n"
            "chr1\ttest\tCDS\t151\t180\t.\t+\t0\tgene_id \"GeneA\"; transcript_id \"tx1\";\n"
        )
        with tempfile.NamedTemporaryFile(mode="w", suffix=".gff", delete=False) as f:
            f.write(content)
            f.flush()
            df = read_gff(f.name)
        os.unlink(f.name)
        assert len(df) == 2
        assert df["start"].iloc[0] == 100  # 0-based conversion
        assert "gene_id" in df.columns

    def test_read_bedgraph(self):
        content = "chr1\t100\t200\t1.5\nchr1\t200\t300\t2.3\n"
        with tempfile.NamedTemporaryFile(mode="w", suffix=".bedgraph", delete=False) as f:
            f.write(content)
            f.flush()
            df = read_bedgraph(f.name)
        os.unlink(f.name)
        assert len(df) == 2
        assert "value" in df.columns

    def test_read_auto_bed(self):
        content = "chr1\t100\t200\tfeat1\n"
        with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as f:
            f.write(content)
            f.flush()
            df = read_auto(f.name)
        os.unlink(f.name)
        assert "chrom" in df.columns

    def test_read_auto_unknown_extension(self):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".xyz", delete=False) as f:
            f.write("not a valid file")
            f.flush()
            with pytest.raises(ValueError, match="Cannot determine"):
                read_auto(f.name)
        os.unlink(f.name)


class TestFastaGenomeSource:
    """FastaGenomeSource must manage its lazily opened FASTA handle."""

    @staticmethod
    def _make_fasta(tmp_path):
        pysam = pytest.importorskip("pysam")
        fa_path = tmp_path / "tiny.fa"
        fa_path.write_text(">chr1\n" + "ACGT" * 250 + "\n")  # 1000 bp
        pysam.faidx(str(fa_path))
        return str(fa_path)

    def test_get_seq(self, tmp_path):
        src = FastaGenomeSource(self._make_fasta(tmp_path))
        assert src.get_seq("chr1", 0, 8) == "ACGTACGT"
        src.close()

    def test_close_and_lazy_reopen(self, tmp_path):
        src = FastaGenomeSource(self._make_fasta(tmp_path))
        src.get_seq("chr1", 0, 4)
        assert src._fasta is not None
        src.close()
        assert src._fasta is None
        # The handle is lazily reopened on the next access.
        assert src.get_seq("chr1", 4, 12) == "ACGTACGT"
        assert src._fasta is not None
        src.close()

    def test_close_idempotent(self, tmp_path):
        src = FastaGenomeSource(self._make_fasta(tmp_path))
        src.close()  # never opened -> no-op
        src.get_seq("chr1", 0, 4)
        src.close()
        src.close()  # second close is safe
        assert src._fasta is None

    def test_context_manager(self, tmp_path):
        with FastaGenomeSource(self._make_fasta(tmp_path)) as src:
            assert src.get_seq("chr1", 0, 4) == "ACGT"
            assert src._fasta is not None
        assert src._fasta is None

    def test_reverse_strand(self, tmp_path):
        src = FastaGenomeSource(self._make_fasta(tmp_path))
        # reverse complement of ACGTACGT is ACGTACGT (repeat unit)
        assert src.get_seq("chr1", 0, 8, "-") == "ACGTACGT"
        src.close()


# =====================================================================
# New tests for gap-analysis features
# =====================================================================
from geneview.genometracks._overlay import OverlayTrack
from geneview.genometracks._data_track import DataTrack
from geneview.genometracks._highlight import HighlightTrack
from geneview.genometracks._annotation import AnnotationTrack
from geneview.genometracks._gene_region import GeneRegionTrack
from geneview.genometracks._genome_axis import GenomeAxisTrack
from geneview.genometracks._track_plot import plot_tracks


def _make_data(n=20, chrom="chr7", seed=42):
    rng = np.random.RandomState(seed)
    starts = np.linspace(1000, 2000, n, dtype=int)
    return pd.DataFrame({
        "chrom": [chrom] * n,
        "start": starts,
        "end": starts + 50,
        "value": rng.randn(n).cumsum(),
    })


def _make_gene_data():
    return pd.DataFrame({
        "chrom": ["chr7"] * 6,
        "start": [1000, 1200, 1500, 1000, 1200, 1800],
        "end":   [1100, 1400, 1700, 1100, 1400, 2000],
        "strand": ["+"] * 6,
        "feature": ["CDS", "exon", "CDS", "CDS", "exon", "CDS"],
        "transcript_id": ["tx1"] * 3 + ["tx2"] * 3,
        "gene_name": ["GeneA"] * 6,
    })


class TestOverlayTrack:
    def test_basic_overlay(self):
        d1 = _make_data(seed=1)
        d2 = _make_data(seed=2)
        dt1 = DataTrack(d1, type="line", col="blue")
        dt2 = DataTrack(d2, type="line", col="red")
        ot = OverlayTrack(track_list=[dt1, dt2], name="Overlay")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([GenomeAxisTrack(), ot], region=region, figsize=(8, 4))
        assert len(axes) == 2
        plt.close("all")

    def test_empty_overlay(self):
        ot = OverlayTrack(track_list=[])
        assert ot.name == "Overlay"
        region = GenomicInterval("chr7", 1000, 2000)
        fig, ax = plt.subplots()
        ot.draw(ax, region)
        plt.close("all")

    def test_overlay_inherits_name(self):
        dt = DataTrack(_make_data(), name="MyData")
        ot = OverlayTrack(track_list=[dt])
        assert ot.name == "MyData"

    def test_overlay_unites_numeric_y_ranges(self):
        def data(values):
            return pd.DataFrame({
                "chrom": ["chr1", "chr1"], "start": [0, 100],
                "end": [100, 200], "value": values,
            })
        ot = OverlayTrack([
            DataTrack(data([1.0, 2.0]), type="line"),
            DataTrack(data([100.0, 200.0]), type="line"),
        ])
        fig, ax = plt.subplots()
        ot.draw(ax, GenomicInterval("chr1", 0, 200))
        assert ax.get_ylim() == pytest.approx((0.95, 205.0))
        plt.close(fig)

    def test_call_kwargs_reach_children_and_state_restored(self):
        dt = DataTrack(_make_data(), type="line")
        dp_before = dt.display_params()
        explicit_before = set(dt._explicit_params)
        ot = OverlayTrack([dt])
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([ot], region=region, col="red", figsize=(8, 3))
        line_colors = [l.get_color() for ax in axes for l in ax.get_lines()]
        assert "red" in line_colors
        # Call-scoped parameters must not leak into the child track.
        assert dt.display_params() == dp_before
        assert dt._explicit_params == explicit_before
        assert not hasattr(dt, "_gv_style")
        plt.close("all")

    def test_overlay_display_params_apply_to_children(self):
        dt1 = DataTrack(_make_data(seed=1), type="line")
        dt2 = DataTrack(_make_data(seed=2), type="line")
        ot = OverlayTrack([dt1, dt2], display_params={"col": "red"})
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([ot], region=region, figsize=(8, 3))
        line_colors = [l.get_color() for ax in axes for l in ax.get_lines()]
        assert line_colors.count("red") == 2
        # Children are restored after rendering.
        assert dt1.get_param("col") == "#0080FF"
        assert dt2.get_param("col") == "#0080FF"
        plt.close("all")

    def test_scheme_reaches_overlay_children(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [1000, 1500], "end": [1300, 1800],
            "gene_name": ["A", "B"],
        })
        at = AnnotationTrack(data)
        ot = OverlayTrack([at])
        region = GenomicInterval("chr7", 900, 2000)
        axes = plot_tracks([ot], region=region, scheme="genes", figsize=(8, 3))
        colors = {tuple(np.round(p.get_facecolor(), 3))
                  for ax in axes for p in ax.patches}
        assert len(colors) == 2
        assert not hasattr(at, "_scheme_color_map")
        plt.close("all")


class TestStackingRendering:
    """'hide' draws nothing; 'full' puts every feature on its own row."""

    def _annotation_data(self):
        return pd.DataFrame({
            "chrom": ["chr7"] * 3,
            "start": [1000, 2000, 3000],
            "end": [1500, 2500, 3500],
            "name": ["a", "b", "c"],
        })

    def test_annotation_hide_draws_nothing(self):
        track = AnnotationTrack(self._annotation_data(), stacking="hide")
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr7", 0, 5000))
        assert len(ax.patches) == 0
        assert len(ax.get_lines()) == 0
        assert len(ax.texts) == 0
        plt.close(fig)

    def test_gene_region_hide_draws_nothing(self):
        track = GeneRegionTrack(_make_gene_data(), stacking="hide")
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr7", 0, 5000))
        assert len(ax.patches) == 0
        assert len(ax.get_lines()) == 0
        assert len(ax.texts) == 0
        plt.close(fig)

    def test_annotation_full_rows_are_distinct(self):
        track = AnnotationTrack(self._annotation_data(), stacking="full")
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr7", 0, 5000))
        assert len(ax.patches) == 3
        y_centers = {round(float(np.mean(p.get_path().vertices[:, 1])), 4)
                     for p in ax.patches}
        assert len(y_centers) == 3
        plt.close(fig)


class TestDataTrackNewFeatures:
    def test_combined_plot_type(self):
        dt = DataTrack(_make_data(), type="b")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_stairs_post(self):
        dt = DataTrack(_make_data(), type="s")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_stairs_pre(self):
        dt = DataTrack(_make_data(), type="S")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_transformation(self):
        dt = DataTrack(_make_data(), type="line",
                       transformation=lambda x: np.abs(x))
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_window_binning(self):
        dt = DataTrack(_make_data(n=50), type="line", window=10)
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_window_auto(self):
        dt = DataTrack(_make_data(n=50), type="histogram", window="auto")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_grid_display(self):
        dt = DataTrack(_make_data(), type="line",
                       display_params={"grid": True})
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_legend(self):
        dt = DataTrack(_make_data(), type="line", groups=["A"], legend=True)
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_histogram_negative_baseline(self):
        data = _make_data()
        data["value"] = data["value"] - data["value"].mean()
        dt = DataTrack(data, type="histogram", baseline=0)
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")


class TestGeneRegionMetaCollapse:
    def test_meta_collapse(self):
        data = _make_gene_data()
        grt = GeneRegionTrack(data, collapse_transcripts="meta")
        region = GenomicInterval("chr7", 900, 2100)
        axes = plot_tracks([GenomeAxisTrack(), grt], region=region, figsize=(8, 4))
        assert len(axes) == 2
        plt.close("all")

    def test_meta_produces_single_transcript(self):
        data = _make_gene_data()
        grt = GeneRegionTrack(data, collapse_transcripts="meta")
        collapsed = grt._collapse(data)
        # Should have a single transcript_id
        tx_ids = collapsed["transcript_id"].unique()
        assert len(tx_ids) == 1
        assert "meta" in tx_ids[0]


class TestHighlightPerRegionColors:
    def test_per_region_fill(self):
        data = _make_data(n=5)
        dt = DataTrack(data, type="line")
        regions = pd.DataFrame({
            "chrom": ["chr7", "chr7"],
            "start": [1000, 1500],
            "end": [1200, 1700],
        })
        ht = HighlightTrack(
            track_list=[dt], regions=regions,
            fill=["#FF0000", "#00FF00"], col=["red", "green"],
        )
        region = GenomicInterval("chr7", 900, 2100)
        axes = plot_tracks([GenomeAxisTrack(), ht], region=region, figsize=(8, 4))
        assert len(axes) == 2
        plt.close("all")


class TestAnnotationTrackShapes:
    def test_fixed_arrow(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [1000, 1500],
            "end": [1300, 1800],
            "strand": ["+", "-"],
        })
        at = AnnotationTrack(data, shape="fixedArrow")
        region = GenomicInterval("chr7", 900, 2000)
        axes = plot_tracks([at], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_small_arrow(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [1000, 1500],
            "end": [1300, 1800],
            "strand": ["+", "-"],
        })
        at = AnnotationTrack(data, shape="smallArrow")
        region = GenomicInterval("chr7", 900, 2000)
        axes = plot_tracks([at], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_group_annotation(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 3,
            "start": [1000, 1200, 1500],
            "end": [1100, 1400, 1700],
            "group": ["grp1", "grp1", "grp2"],
            "name": ["a", "b", "c"],
        })
        at = AnnotationTrack(data, group_annotation="group")
        region = GenomicInterval("chr7", 900, 2000)
        axes = plot_tracks([at], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")


class TestGenomeAxisDirection:
    def test_add53(self):
        at = GenomeAxisTrack(add53=True)
        region = GenomicInterval("chr7", 1000, 5000)
        axes = plot_tracks([at], region=region, figsize=(8, 2))
        assert len(axes) == 1
        plt.close("all")

    def test_add35(self):
        at = GenomeAxisTrack(add35=True)
        region = GenomicInterval("chr7", 1000, 5000)
        axes = plot_tracks([at], region=region, figsize=(8, 2))
        assert len(axes) == 1
        plt.close("all")

    def test_both_directions(self):
        at = GenomeAxisTrack(add53=True, add35=True)
        region = GenomicInterval("chr7", 1000, 5000)
        axes = plot_tracks([at], region=region, figsize=(8, 2))
        assert len(axes) == 1
        plt.close("all")


class TestPlotTracksNewFeatures:
    def test_show_title_false(self):
        data = _make_data()
        dt = DataTrack(data, type="line")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([GenomeAxisTrack(), dt], region=region,
                           show_title=False, figsize=(8, 4))
        assert len(axes) == 2
        plt.close("all")

    def test_reverse_strand(self):
        data = _make_data()
        dt = DataTrack(data, type="line")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([GenomeAxisTrack(), dt], region=region,
                           reverse_strand=True, figsize=(8, 4))
        assert len(axes) == 2
        plt.close("all")

    def test_fractional_extend(self):
        data = _make_data()
        dt = DataTrack(data, type="line")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([GenomeAxisTrack(), dt], region=region,
                           extend_left=0.05, extend_right=0.05, figsize=(8, 4))
        assert len(axes) == 2
        plt.close("all")

    def test_highlight_targeting(self):
        """Bug 1 fix: highlights should only appear on targeted tracks."""
        d1 = _make_data(seed=1)
        d2 = _make_data(seed=2)
        dt1 = DataTrack(d1, type="line", name="Track1")
        dt2 = DataTrack(d2, type="line", name="Track2")
        regions = pd.DataFrame({
            "chrom": ["chr7"], "start": [1200], "end": [1500],
        })
        # Highlight only targets dt1
        ht = HighlightTrack(track_list=[dt1], regions=regions, fill="yellow")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([GenomeAxisTrack(), ht, dt2], region=region,
                           figsize=(8, 6))
        assert len(axes) == 3
        plt.close("all")


# =============================================================================
# IdeogramTrack tests
# =============================================================================

def _make_bands(chrom="chr7"):
    """Helper to create synthetic cytoband data."""
    return pd.DataFrame({
        "chrom": [chrom] * 8,
        "chromStart": [0, 10000000, 25000000, 40000000,
                       50000000, 52000000, 60000000, 80000000],
        "chromEnd":   [10000000, 25000000, 40000000, 50000000,
                       52000000, 60000000, 80000000, 100000000],
        "name": ["p22", "p21", "p15", "p14", "acen", "acen", "q11", "q21"],
        "gieStain": ["gneg", "gpos50", "gneg", "gpos75",
                     "acen", "acen", "gneg", "gpos100"],
    })


class TestIdeogramTrack:

    def test_basic_creation(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7")
        assert ideo.chromosome == "chr7"
        assert len(ideo._chr_bands) == 8

    def test_default_display_params(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7")
        assert ideo.get_param("background_title") == "transparent"
        assert ideo.get_param("show_title") is False
        assert ideo.get_param("col") == "red"
        assert ideo.get_param("fill") == "#FFE3E6"

    def test_get_region(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7")
        region = ideo.get_region()
        assert region is not None
        assert region.chrom == "chr7"
        assert region.start == 0
        assert region.end == 100000000

    def test_draw_basic(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7")
        fig, ax = plt.subplots(figsize=(12, 2))
        region = GenomicInterval("chr7", 20000000, 70000000)
        ideo.draw(ax, region)
        plt.close("all")

    def test_draw_with_centromere_triangle(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7",
                             centromere_shape="triangle")
        fig, ax = plt.subplots(figsize=(12, 2))
        region = GenomicInterval("chr7", 0, 100000000)
        ideo.draw(ax, region)
        plt.close("all")

    def test_draw_with_centromere_circle(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7",
                             centromere_shape="circle")
        fig, ax = plt.subplots(figsize=(12, 2))
        region = GenomicInterval("chr7", 0, 100000000)
        ideo.draw(ax, region)
        plt.close("all")

    def test_show_band_id(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7", show_band_id=True)
        fig, ax = plt.subplots(figsize=(12, 2))
        region = GenomicInterval("chr7", 0, 100000000)
        ideo.draw(ax, region)
        plt.close("all")

    def test_no_bands_auto_load(self):
        """When bands=None, auto-load hg38 karyotype from geneview-data."""
        ideo = IdeogramTrack(chromosome="chr7")
        assert ideo.chromosome == "chr7"
        assert ideo.genome_build == "hg38"
        assert len(ideo._chr_bands) > 0
        fig, ax = plt.subplots(figsize=(12, 2))
        region = GenomicInterval("chr7", 0, 100000000)
        ideo.draw(ax, region)
        plt.close("all")

    def test_auto_load_hg19(self):
        """Auto-load hg19 karyotype from geneview-data."""
        ideo = IdeogramTrack(chromosome="chr7", genome_build="hg19")
        assert ideo.genome_build == "hg19"
        assert len(ideo._chr_bands) > 0

    def test_invalid_genome_build(self):
        """Invalid genome_build should raise ValueError."""
        import pytest
        with pytest.raises(ValueError, match="Unknown genome_build"):
            IdeogramTrack(chromosome="chr7", genome_build="hg99")

    def test_plot_tracks_integration(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7")
        gtrack = GenomeAxisTrack()
        ann_data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [25000000, 55000000],
            "end": [35000000, 65000000],
            "strand": ["+", "-"],
            "name": ["feat1", "feat2"],
        })
        ann = AnnotationTrack(ann_data)
        region = GenomicInterval("chr7", 20000000, 70000000)
        axes = plot_tracks([ideo, gtrack, ann], region=region, figsize=(12, 5))
        assert len(axes) == 3
        plt.close("all")

    def test_name_defaults_to_chromosome(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7")
        assert ideo.name == "chr7"

    def test_custom_name(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7", name="My Ideogram")
        assert ideo.name == "My Ideogram"

    def test_file_input(self, tmp_path):
        bands = _make_bands()
        fpath = tmp_path / "bands.tsv"
        bands.to_csv(fpath, sep="\t", index=False)
        ideo = IdeogramTrack(str(fpath), chromosome="chr7")
        assert len(ideo._chr_bands) == 8

    def test_missing_chromosome(self):
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chrX")
        assert len(ideo._chr_bands) == 0

    def test_outline_enabled(self):
        """Test IdeogramTrack with outline=True."""
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7", outline=True)
        assert ideo.outline is True
        fig, ax = plt.subplots(figsize=(12, 2))
        region = GenomicInterval("chr7", 0, 100000000)
        ideo.draw(ax, region)
        plt.close("all")

    def test_genome_build_attribute(self):
        """Test that genome_build attribute is stored correctly."""
        bands = _make_bands()
        ideo = IdeogramTrack(bands, chromosome="chr7", genome_build="hg19")
        assert ideo.genome_build == "hg19"

        ideo2 = IdeogramTrack(bands, chromosome="chr7")
        assert ideo2.genome_build == "hg38"  # default


# =============================================================================
# Heatmap enhancements tests
# =============================================================================

class TestHeatmapEnhancements:

    def _make_heatmap_data(self):
        """Create multi-sample heatmap data."""
        rng = np.random.RandomState(42)
        n = 20
        return pd.DataFrame({
            "chrom": ["chr7"] * n,
            "start": np.linspace(2000000, 2040000, n, dtype=int),
            "end": np.linspace(2002000, 2042000, n, dtype=int),
            "sample_A": rng.randn(n).cumsum() / 3,
            "sample_B": rng.randn(n).cumsum() / 3 + 2,
            "sample_C": rng.randn(n).cumsum() / 3 - 1,
        })

    def test_heatmap_with_separator(self):
        """Test heatmap with separator lines between rows."""
        data = self._make_heatmap_data()
        dt = DataTrack(data, type="heatmap", separator=2)
        assert dt.separator == 2
        region = GenomicInterval("chr7", 2000000, 2050000)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_heatmap_show_sample_names(self):
        """Test heatmap with sample names displayed."""
        data = self._make_heatmap_data()
        dt = DataTrack(data, type="heatmap", show_sample_names=True)
        assert dt.show_sample_names is True
        region = GenomicInterval("chr7", 2000000, 2050000)
        axes = plot_tracks([dt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_heatmap_blues_colormap(self):
        """Test that heatmap uses Blues colormap (Gviz default)."""
        from geneview.genometracks._data_track import _HEATMAP_CMAP
        assert _HEATMAP_CMAP == "Blues"

    # --- coordinate accuracy & y-range regression tests -------------------

    def _irregular_data(self):
        """Two samples, non-uniform bins with a gap between 3000 and 7000."""
        return pd.DataFrame({
            "chrom": ["chr1"] * 5,
            "start": [1000, 2000, 7000, 8000, 9000],
            "end":   [2000, 3000, 8000, 9000, 10000],
            "s1": [1.0, 2.0, 3.0, 4.0, 5.0],
            "s2": [5.0, 4.0, 3.0, 2.0, 1.0],
        })

    def _cell_left_edges(self, ax):
        paths = ax.collections[0].get_paths()
        return sorted({round(p.vertices[:, 0].min()) for p in paths})

    def test_heatmap_cells_at_true_coordinates(self):
        """Cells must be drawn at their real genomic [start, end], not stretched
        uniformly across the region (regression for imshow extent bug)."""
        data = self._irregular_data()
        dt = DataTrack(data, type="heatmap")
        fig, ax = plt.subplots()
        dt.draw(ax, GenomicInterval("chr1", 1000, 10000))
        # 5 bins x 2 samples = 10 cells
        assert len(ax.collections[0].get_paths()) == 10
        assert self._cell_left_edges(ax) == [1000, 2000, 7000, 8000, 9000]
        plt.close("all")

    def test_heatmap_gap_not_filled(self):
        """The empty 3000-7000 region must not receive a cell."""
        data = self._irregular_data()
        dt = DataTrack(data, type="heatmap")
        fig, ax = plt.subplots()
        dt.draw(ax, GenomicInterval("chr1", 1000, 10000))
        # no cell should start inside the gap
        assert 3000 not in self._cell_left_edges(ax)
        plt.close("all")

    def test_heatmap_unsorted_input(self):
        """Unsorted rows must still map to correct coordinates (regression for
        starts[0]/ends[-1] extent bug)."""
        data = self._irregular_data().iloc[[2, 0, 4, 1, 3]].reset_index(drop=True)
        dt = DataTrack(data, type="heatmap")
        fig, ax = plt.subplots()
        dt.draw(ax, GenomicInterval("chr1", 1000, 10000))
        assert self._cell_left_edges(ax) == [1000, 2000, 7000, 8000, 9000]
        plt.close("all")

    def test_heatmap_yrange_is_row_based(self):
        """y-range must span the sample rows, not the value range (regression
        for the squished-heatmap bug)."""
        data = self._make_heatmap_data()  # 3 samples
        dt = DataTrack(data, type="heatmap")
        fig, ax = plt.subplots()
        dt.draw(ax, GenomicInterval("chr7", 2000000, 2050000))
        assert ax.get_ylim() == (0.0, 3.0)
        plt.close("all")

    def test_gradient_cells_at_true_coordinates(self):
        """Gradient bins must also be placed at their real genomic interval."""
        data = self._irregular_data()
        dt = DataTrack(data, type="gradient")
        fig, ax = plt.subplots()
        dt.draw(ax, GenomicInterval("chr1", 1000, 10000))
        assert self._cell_left_edges(ax) == [1000, 2000, 7000, 8000, 9000]
        assert ax.get_ylim() == (0.0, 1.0)
        plt.close("all")

    def test_heatmap_yrange_restored_for_line_after_heatmap(self):
        """Row-based y-range must not leak into a subsequent value-based draw."""
        data = self._make_heatmap_data()
        region = GenomicInterval("chr7", 2000000, 2050000)
        dt = DataTrack(data, type="heatmap")
        fig, ax = plt.subplots()
        dt.draw(ax, region)
        # re-draw the same track as a line: y-range must revert to values
        dt2 = DataTrack(data, type="line")
        fig2, ax2 = plt.subplots()
        dt2.draw(ax2, region)
        assert ax2.get_ylim() != (0.0, 3.0)
        plt.close("all")


# =============================================================================
# AnnotationTrack transparent edge tests
# =============================================================================

class TestAnnotationTrackTransparentEdge:

    def test_default_col_is_transparent(self):
        """Test that AnnotationTrack col defaults to 'transparent' (Gviz)."""
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [2000000, 2100000],
            "end": [2050000, 2150000],
            "strand": ["+", "-"],
            "name": ["feat1", "feat2"],
        })
        atrack = AnnotationTrack(data)
        assert atrack.get_param("col") == "transparent"

    def test_draw_with_transparent_edge(self):
        """Test that drawing works with transparent edge color."""
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [2000000, 2100000],
            "end": [2050000, 2150000],
            "strand": ["+", "-"],
            "name": ["feat1", "feat2"],
        })
        atrack = AnnotationTrack(data)
        region = GenomicInterval("chr7", 1900000, 2200000)
        axes = plot_tracks([atrack], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_custom_col_overrides_transparent(self):
        """Test that custom col overrides transparent default."""
        data = pd.DataFrame({
            "chrom": ["chr7"],
            "start": [2000000],
            "end": [2050000],
            "strand": ["+"],
            "name": ["feat1"],
        })
        atrack = AnnotationTrack(data, display_params={"col": "black"})
        assert atrack.get_param("col") == "black"


# =============================================================================
# DetailsAnnotationTrack tests
# =============================================================================

class TestDetailsAnnotationTrack:

    def _make_data(self):
        return pd.DataFrame({
            "chrom": ["chr7"] * 3,
            "start": [1000, 1500, 2000],
            "end": [1300, 1800, 2300],
            "strand": ["+", "-", "+"],
            "name": ["feat1", "feat2", "feat3"],
        })

    def test_creation(self):
        from geneview.genometracks._annotation import DetailsAnnotationTrack
        data = self._make_data()
        track = DetailsAnnotationTrack(data)
        assert track.name == "Annotation"
        assert track.details_size == 0.4

    def test_draw_with_details(self):
        from geneview.genometracks._annotation import DetailsAnnotationTrack
        data = self._make_data()
        track = DetailsAnnotationTrack(data)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 900, 2400)
        track.draw(ax, region)
        plt.close(fig)

    def test_custom_fun(self):
        from geneview.genometracks._annotation import DetailsAnnotationTrack
        data = self._make_data()
        calls = []
        def my_fun(ax, identifier, region, **kwargs):
            calls.append(identifier)
        track = DetailsAnnotationTrack(data, fun=my_fun)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 900, 2400)
        track.draw(ax, region)
        assert len(calls) > 0
        plt.close(fig)

    def test_select_fun(self):
        from geneview.genometracks._annotation import DetailsAnnotationTrack
        data = self._make_data()
        track = DetailsAnnotationTrack(
            data, select_fun=lambda row: row["name"] == "feat1"
        )
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 900, 2400)
        track.draw(ax, region)
        plt.close(fig)

    def test_detail_panels_are_inside_y_limits(self):
        from geneview.genometracks._annotation import DetailsAnnotationTrack
        track = DetailsAnnotationTrack(self._make_data())
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr7", 900, 2400))
        rectangles = [p for p in ax.patches if hasattr(p, "get_y")]
        assert rectangles
        assert ax.get_ylim()[0] <= min(p.get_y() for p in rectangles)
        assert any(list(line.get_ydata()) == [0.0, -0.05] for line in ax.lines)
        plt.close(fig)

    def test_feature_filter_also_filters_detail_panels(self):
        from geneview.genometracks._annotation import DetailsAnnotationTrack
        calls = []
        track = DetailsAnnotationTrack(
            self._make_data(),
            feature_filter=lambda row: row["name"] == "feat1",
            fun=lambda ax, identifier, region, **kwargs: calls.append(identifier),
        )
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr7", 900, 2400))
        assert calls == ["feat1"]
        plt.close(fig)


# =============================================================================
# AnnotationTrack enhancement tests
# =============================================================================

class TestAnnotationTrackEnhancements:

    def test_just_group(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [1000, 1500],
            "end": [1300, 1800],
            "group": ["grp1", "grp1"],
        })
        at = AnnotationTrack(data, just_group="above")
        assert at.just_group == "above"

    def test_show_overplotting(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [1000, 1100],
            "end": [1500, 1600],
        })
        at = AnnotationTrack(data, show_overplotting=True)
        assert at.show_overplotting is True

    def test_merge_groups(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [1000, 1100],
            "end": [1500, 1600],
            "group": ["grp1", "grp1"],
        })
        at = AnnotationTrack(data, merge_groups=True)
        assert at.merge_groups is True

    def test_col_line(self):
        data = pd.DataFrame({
            "chrom": ["chr7"],
            "start": [1000],
            "end": [1300],
        })
        at = AnnotationTrack(data, col_line="red")
        assert at.get_param("col_line") == "red"


# =============================================================================
# GeneRegionTrack enhancement tests
# =============================================================================

class TestGeneRegionTrackEnhancements:

    def _make_data(self):
        return pd.DataFrame({
            "chrom": ["chr7"] * 6,
            "start": [1000, 1200, 1500, 1000, 1200, 1800],
            "end":   [1100, 1400, 1700, 1100, 1400, 2000],
            "strand": ["+"] * 6,
            "feature": ["CDS", "exon", "CDS", "CDS", "exon", "CDS"],
            "transcript_id": ["tx1"] * 3 + ["tx2"] * 3,
            "gene_name": ["GeneA"] * 6,
        })

    def test_exon_annotation(self):
        data = self._make_data()
        grt = GeneRegionTrack(data, exon_annotation="exon")
        assert grt.exon_annotation == "exon"
        region = GenomicInterval("chr7", 900, 2100)
        axes = plot_tracks([grt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_collapse_shortest(self):
        data = self._make_data()
        grt = GeneRegionTrack(data, collapse_transcripts="shortest")
        collapsed = grt._collapse(data)
        # Should pick the shorter transcript
        tx_ids = collapsed["transcript_id"].unique()
        assert len(tx_ids) == 1

    def test_gene_symbols(self):
        data = self._make_data()
        grt = GeneRegionTrack(data, gene_symbols=True)
        assert grt.gene_symbols is True
        region = GenomicInterval("chr7", 900, 2100)
        axes = plot_tracks([grt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_transcript_annotation(self):
        data = self._make_data()
        grt = GeneRegionTrack(data, transcript_annotation="symbol")
        assert grt.transcript_annotation == "symbol"
        region = GenomicInterval("chr7", 900, 2100)
        axes = plot_tracks([grt], region=region, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")


# =============================================================================
# Gene-body readability tests (LocusZoom-inspired UCSC enhancements)
# =============================================================================

class TestGeneBodyReadability:
    """Minimum exon width, taper direction fallback, footprint stacking,
    and below-gene labels."""

    REGION = GenomicInterval("chr1", 90_000, 200_000)

    def _draw(self, data, region=None, **kwargs):
        track = GeneRegionTrack(data, **kwargs)
        axes = plot_tracks([track], region=region or self.REGION,
                           figsize=(10, 2))
        return track, axes[0]

    @staticmethod
    def _exon_rects(ax):
        return [p for p in ax.patches
                if isinstance(p, mpatches.Rectangle)
                and matplotlib.colors.to_hex(p.get_facecolor())
                in ("#e89e9d", "#8c8fce")]

    @staticmethod
    def _nose_polys(ax):
        # Taper noses are closed 3-vertex triangles; intron chevrons are
        # open polylines and are excluded.  matplotlib appends a closing
        # vertex to closed polygons, so normalise it away.
        noses = []
        for p in ax.patches:
            if not (isinstance(p, mpatches.Polygon) and p.get_closed()):
                continue
            xy = p.get_xy()
            if len(xy) == 4 and (xy[0] == xy[-1]).all():
                xy = xy[:-1]
            if len(xy) == 3:
                noses.append(p)
        return noses

    @staticmethod
    def _two_exon_data():
        return pd.DataFrame({
            "chrom": ["chr1"] * 2,
            "start": [100_000, 150_000],
            "end": [100_050, 150_050],
            "strand": ["+"] * 2,
            "feature": ["exon"] * 2,
            "transcript_id": ["tx1"] * 2,
            "gene_name": ["Wide"] * 2,
        })

    @staticmethod
    def _dense_data():
        rows = []
        for i in range(6):
            s = 100_000 + i * 600
            rows.append({"chrom": "chr1", "start": s, "end": s + 400,
                         "strand": "+", "feature": "exon",
                         "transcript_id": f"tx{i}", "gene_name": f"Gene{i}"})
        return pd.DataFrame(rows)

    def test_min_exon_widening(self):
        _, ax = self._draw(self._two_exon_data())
        rects = self._exon_rects(ax)
        assert len(rects) == 2
        min_w = (self.REGION.end - self.REGION.start) * 0.006
        assert all(r.get_width() >= min_w - 1 for r in rects)
        plt.close("all")

    def test_min_exon_fraction_zero_disables(self):
        _, ax = self._draw(self._two_exon_data(),
                           display_params={"min_exon_fraction": 0})
        rects = self._exon_rects(ax)
        assert len(rects) == 2
        assert all(r.get_width() <= 51 for r in rects)
        plt.close("all")

    def test_widen_positions_keeps_step_proportions(self):
        track = GeneRegionTrack(self._two_exon_data())
        positions = [(100_000, 100_100, "UTR"), (100_100, 100_400, "coding")]
        out = track._widen_positions(positions, self.REGION)
        min_w = (self.REGION.end - self.REGION.start) * 0.006
        # Touching CDS/UTR parts stay contiguous and keep their 1:3 ratio
        assert out[0][1] == out[1][0]
        assert (out[-1][1] - out[0][0]) == pytest.approx(min_w)
        w_utr = out[0][1] - out[0][0]
        w_cds = out[1][1] - out[1][0]
        assert w_utr / w_cds == pytest.approx(100 / 300)
        # Disabled: positions pass through unchanged (as floats)
        track0 = GeneRegionTrack(self._two_exon_data(),
                                 display_params={"min_exon_fraction": 0})
        out0 = track0._widen_positions(positions, self.REGION)
        assert out0 == [(100_000.0, 100_100.0, "UTR"),
                        (100_100.0, 100_400.0, "coding")]

    def test_taper_single_exon_direction(self):
        for strand in ("+", "-"):
            data = pd.DataFrame({
                "chrom": ["chr1"], "start": [180_000], "end": [180_500],
                "strand": [strand], "feature": ["exon"],
                "transcript_id": ["txS"], "gene_name": ["Single"],
            })
            _, ax = self._draw(data)
            noses = self._nose_polys(ax)
            assert len(noses) == 1
            tip = noses[0].get_xy()[1]   # middle vertex is the tip
            rects = self._exon_rects(ax)
            if strand == "+":
                assert tip[0] > max(r.get_x() + r.get_width() for r in rects)
            else:
                assert tip[0] < min(r.get_x() for r in rects)
            plt.close("all")

    def test_no_taper_with_wide_introns(self):
        # Wide introns carry chevrons, so no taper fallback is needed
        _, ax = self._draw(self._two_exon_data())
        assert self._nose_polys(ax) == []
        plt.close("all")

    def test_no_taper_when_downstream_truncated(self):
        # The transcript continues past the view edge: an arrow on the
        # last in-view exon would claim a false terminus.
        data = pd.DataFrame({
            "chrom": ["chr1"] * 3,
            "start": [100_000, 100_200, 160_000],
            "end": [100_200, 100_400, 160_100],
            "strand": ["+"] * 3,
            "feature": ["UTR", "CDS", "UTR"],
            "transcript_id": ["txD"] * 3,
            "gene_name": ["Stepped"] * 3,
        })
        region = GenomicInterval("chr1", 99_000, 101_000)
        _, ax = self._draw(data, region=region)
        assert self._nose_polys(ax) == []
        # Backbone runs to the view edge, signalling continuation
        assert any(max(l.get_xdata()) == pytest.approx(region.end)
                   for l in ax.get_lines())
        plt.close("all")

    def test_cds_blocks_are_centered_rectangles(self):
        # Regression: stepped CDS/UTR polygons used degenerate vertices
        # and filled an asymmetric strip; CDS blocks must be symmetric
        # thick rectangles aligned with plain CDS blocks.
        data = pd.DataFrame({
            "chrom": ["chr1"] * 3,
            "start": [100_000, 100_200, 150_000],
            "end": [100_200, 100_400, 150_200],
            "strand": ["+"] * 3,
            "feature": ["UTR", "CDS", "CDS"],
            "transcript_id": ["tx1"] * 3,
            "gene_name": ["G"] * 3,
        })
        _, ax = self._draw(data)
        rects = self._exon_rects(ax)
        max_h = max(r.get_height() for r in rects)
        thick = [r for r in rects if r.get_height() == max_h]
        assert len(thick) == 2   # both CDS blocks are Rectangles
        assert thick[0].get_y() == pytest.approx(thick[1].get_y())
        plt.close("all")

    def test_footprint_stacking_separates_dense_genes(self):
        region = GenomicInterval("chr1", 95_000, 125_000)
        data = self._dense_data()
        _, ax_def = self._draw(data, region=region)
        ys_def = {round(r.get_y(), 6) for r in self._exon_rects(ax_def)}
        plt.close("all")
        _, ax_fp = self._draw(data, region=region,
                              display_params={"footprint_stacking": True})
        ys_fp = {round(r.get_y(), 6) for r in self._exon_rects(ax_fp)}
        plt.close("all")
        assert len(ys_def) == 1    # raw intervals do not overlap
        assert len(ys_fp) >= 2     # rendered footprints (labels) do

    def test_label_position_below(self):
        region = GenomicInterval("chr1", 95_000, 125_000)
        data = self._dense_data()
        _, ax_below = self._draw(data, region=region,
                                 display_params={"label_position": "below"})
        texts = [t for t in ax_below.texts if t.get_text().startswith("Gene")]
        assert len(texts) == 6
        assert all(t.get_ha() == "center" for t in texts)
        plt.close("all")
        _, ax_left = self._draw(data, region=region)
        texts_left = [t for t in ax_left.texts if t.get_text().startswith("Gene")]
        assert len(texts_left) == 6
        assert all(t.get_ha() == "right" for t in texts_left)
        plt.close("all")


class TestGeneBodySizing:
    """Consistent vertical sizing controls across all gene drawing styles."""

    REGION = GenomicInterval("chr1", 90_000, 200_000)

    def _draw(self, data, **kwargs):
        kwargs.setdefault("show_id", None)
        track = GeneRegionTrack(data, **kwargs)
        axes = plot_tracks([track], region=self.REGION, figsize=(10, 2))
        return axes[0]

    @staticmethod
    def _height_data():
        return pd.DataFrame({
            "chrom": ["chr1"] * 2,
            "start": [100_000, 150_000],
            "end": [100_200, 150_200],
            "strand": ["*"] * 2,
            "feature": ["UTR", "CDS"],
            "transcript_id": ["tx1"] * 2,
        })

    @staticmethod
    def _patch_heights(ax):
        heights = []
        for patch in ax.patches:
            if matplotlib.colors.to_hex(patch.get_facecolor()) not in (
                    "#e89e9d", "#8c8fce"):
                continue
            if isinstance(patch, mpatches.Rectangle):
                heights.append(patch.get_height())
            else:
                xy = patch.get_xy()
                heights.append(np.ptp(xy[:, 1]))
        return sorted(heights)

    @staticmethod
    def _height_at(ax, position):
        heights = []
        for patch in ax.patches:
            if matplotlib.colors.to_hex(patch.get_facecolor()) not in (
                    "#e89e9d", "#8c8fce"):
                continue
            if isinstance(patch, mpatches.Rectangle):
                x0, x1 = patch.get_x(), patch.get_x() + patch.get_width()
                height = patch.get_height()
            else:
                xy = patch.get_xy()
                x0, x1 = xy[:, 0].min(), xy[:, 0].max()
                height = np.ptp(xy[:, 1])
            if x0 <= position <= x1:
                heights.append(height)
        assert len(heights) == 1
        return heights[0]

    @pytest.mark.parametrize("style", ["UCSC", "flybase", "tssarrow", "exonarrows"])
    def test_gene_body_scale_all_styles(self, style):
        baseline_ax = self._draw(self._height_data(), style=style)
        baseline = self._patch_heights(baseline_ax)
        plt.close("all")
        scaled_ax = self._draw(
            self._height_data(), style=style,
            display_params={"gene_body_scale": 0.5},
        )
        scaled = self._patch_heights(scaled_ax)
        assert len(scaled) == len(baseline) >= 2
        assert scaled == pytest.approx(np.array(baseline) * 0.5)
        plt.close("all")

    @pytest.mark.parametrize("style", ["UCSC", "flybase", "tssarrow", "exonarrows"])
    def test_height_utr_all_styles(self, style):
        ax = self._draw(
            self._height_data(), style=style,
            display_params={"height_utr": 0.25},
        )
        utr_height = self._height_at(ax, 100_100)
        cds_height = self._height_at(ax, 150_100)
        assert utr_height / cds_height == pytest.approx(0.25)
        plt.close("all")

    def test_ucsc_defaults_and_available_params_are_compatible(self):
        from geneview.genometracks import available_display_params

        ax = self._draw(self._height_data())
        assert self._height_at(ax, 100_100) / self._height_at(ax, 150_100) == \
            pytest.approx(0.5)
        params = available_display_params("GeneRegionTrack")
        assert params["gene_body_scale"] == 1.0
        assert params["height_utr"] is None
        plt.close("all")

    def test_scaling_preserves_genomic_widths_and_centres(self):
        data = TestGeneBodyReadability._two_exon_data()
        baseline_ax = self._draw(data)
        baseline = TestGeneBodyReadability._exon_rects(baseline_ax)
        plt.close("all")
        scaled_ax = self._draw(
            data, display_params={"gene_body_scale": 0.35},
        )
        scaled = TestGeneBodyReadability._exon_rects(scaled_ax)
        for before, after in zip(baseline, scaled):
            assert after.get_x() == pytest.approx(before.get_x())
            assert after.get_width() == pytest.approx(before.get_width())
            assert after.get_y() + after.get_height() / 2 == pytest.approx(
                before.get_y() + before.get_height() / 2
            )
            assert after.get_height() == pytest.approx(before.get_height() * 0.35)
        plt.close("all")

    def test_below_labels_follow_scaled_gene_body(self):
        data = TestGeneBodyReadability._two_exon_data()
        baseline_ax = self._draw(
            data, show_id="gene", display_params={"label_position": "below"},
        )
        baseline_y = baseline_ax.texts[0].get_position()[1]
        plt.close("all")
        scaled_ax = self._draw(
            data, show_id="gene",
            display_params={"label_position": "below", "gene_body_scale": 0.5},
        )
        assert scaled_ax.texts[0].get_position()[1] > baseline_y
        plt.close("all")

    def test_ungrouped_features_use_the_same_height_controls(self):
        data = self._height_data().drop(columns="transcript_id")
        baseline_ax = self._draw(data)
        baseline_cds = self._height_at(baseline_ax, 150_100)
        plt.close("all")
        ax = self._draw(
            data, display_params={"gene_body_scale": 0.5, "height_utr": 0.25},
        )
        cds_height = self._height_at(ax, 150_100)
        assert cds_height == pytest.approx(baseline_cds * 0.5)
        assert self._height_at(ax, 100_100) / cds_height == pytest.approx(0.25)
        plt.close("all")

    @pytest.mark.parametrize("params", [
        {"gene_body_scale": value}
        for value in (None, 0, -1, np.inf, np.nan, True, "1")
    ] + [
        {"height_utr": value}
        for value in (-0.1, np.inf, np.nan, True, "1")
    ])
    def test_rejects_invalid_height_controls(self, params):
        with pytest.raises(ValueError, match="gene_body_scale|height_utr"):
            self._draw(self._height_data(), display_params=params)
        plt.close("all")


# =============================================================================
# Stubs tests
# =============================================================================

class TestStubs:

    def test_biomart_raises(self):
        from geneview.genometracks._biomart import BiomartGeneRegionTrack
        track = BiomartGeneRegionTrack(genome="hg38", chromosome="chr7")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 0, 1000)
        with pytest.raises(NotImplementedError, match="Biomart"):
            track.draw(ax, region)
        plt.close(fig)

    def test_biomart_get_region(self):
        from geneview.genometracks._biomart import BiomartGeneRegionTrack
        track = BiomartGeneRegionTrack(
            genome="hg38", chromosome="chr7", start=100, end=200
        )
        region = track.get_region()
        assert region is not None
        assert region.chrom == "chr7"
        assert region.start == 100

    def test_ucsc_raises(self):
        from geneview.genometracks._ucsc import UcscTrack
        track = UcscTrack(genome="hg38", chromosome="chr7")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr7", 0, 1000)
        with pytest.raises(NotImplementedError, match="UCSC"):
            track.draw(ax, region)
        plt.close(fig)

    def test_ucsc_get_region(self):
        from geneview.genometracks._ucsc import UcscTrack
        track = UcscTrack(genome="hg38", chromosome="chr7", from_=100, to=200)
        region = track.get_region()
        assert region is not None
        assert region.start == 100


# =============================================================================
# Schemes tests
# =============================================================================

class TestSchemes:

    def test_apply_default_scheme(self):
        from geneview.genometracks._schemes import apply_scheme
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [1000, 1500],
            "end": [1300, 1800],
        })
        at = AnnotationTrack(data)
        apply_scheme(at, "default")
        assert at.get_param("fill") == "lightgray"

    def test_apply_genes_scheme(self):
        from geneview.genometracks._schemes import apply_scheme
        data = pd.DataFrame({
            "chrom": ["chr7"] * 2,
            "start": [1000, 1500],
            "end": [1300, 1800],
            "gene_name": ["GeneA", "GeneB"],
        })
        grt = GeneRegionTrack(data)
        apply_scheme(grt, "genes")
        assert hasattr(grt, '_scheme_color_map')

    def test_invalid_scheme(self):
        from geneview.genometracks._schemes import apply_scheme
        data = pd.DataFrame({
            "chrom": ["chr7"], "start": [1000], "end": [1300],
        })
        at = AnnotationTrack(data)
        with pytest.raises(ValueError, match="Unknown scheme"):
            apply_scheme(at, "nonexistent")

    def test_scheme_in_plot_tracks(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 3,
            "start": [1000, 1500, 2000],
            "end": [1300, 1800, 2300],
            "gene_name": ["A", "B", "C"],
        })
        grt = GeneRegionTrack(data)
        region = GenomicInterval("chr7", 900, 2400)
        axes = plot_tracks([grt], region=region, scheme="genes", figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_genes_scheme_colors_rendered(self):
        # The per-group colour map must actually drive feature colours.
        data = pd.DataFrame({
            "chrom": ["chr7"] * 4,
            "start": [1000, 2000, 3000, 4000],
            "end": [1500, 2500, 3500, 4500],
            "gene_name": ["G1", "G2", "G1", "G2"],
            "feature": ["gene"] * 4,
        })
        region = GenomicInterval("chr7", 0, 5000)
        for cls in (GeneRegionTrack, AnnotationTrack):
            track = cls(data)
            axes = plot_tracks([track], region=region, scheme="genes",
                               figsize=(8, 3))
            colors = {tuple(np.round(p.get_facecolor(), 3))
                      for ax in axes for p in ax.patches}
            assert len(colors) == 2, cls.__name__
            # Call-scoped scheme state is restored afterwards.
            assert not hasattr(track, "_scheme_color_map")
            assert not hasattr(track, "_scheme_group_col")
            plt.close("all")


# =============================================================================
# plot_tracks new parameter tests
# =============================================================================

class TestPlotTracksNewParams:

    def test_cex(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 10,
            "start": np.linspace(1000, 2000, 10, dtype=int),
            "end": np.linspace(1050, 2050, 10, dtype=int),
            "value": np.random.randn(10).cumsum(),
        })
        dt = DataTrack(data, type="line")
        region = GenomicInterval("chr7", 1000, 2050)
        axes = plot_tracks([dt], region=region, cex=1.5, figsize=(8, 3))
        assert len(axes) == 1
        plt.close("all")

    def test_add_mode(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 5,
            "start": np.linspace(1000, 2000, 5, dtype=int),
            "end": np.linspace(1050, 2050, 5, dtype=int),
            "value": np.random.randn(5).cumsum(),
        })
        dt = DataTrack(data, type="line")
        region = GenomicInterval("chr7", 1000, 2050)
        fig, ax = plt.subplots()
        axes = plot_tracks([dt], region=region, add=True, ax=ax)
        assert len(axes) == 1
        plt.close("all")

    def test_ylim(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 5,
            "start": np.linspace(1000, 2000, 5, dtype=int),
            "end": np.linspace(1050, 2050, 5, dtype=int),
            "value": np.random.randn(5).cumsum(),
        })
        dt = DataTrack(data, type="line")
        region = GenomicInterval("chr7", 1000, 2050)
        original_params = dt.display_params()
        axes = plot_tracks([dt], region=region, ylim=(-5, 5), figsize=(8, 3))
        assert axes[0].get_ylim() == (-5, 5)
        assert dt._ylim is None
        assert dt.display_params() == original_params
        plt.close("all")
