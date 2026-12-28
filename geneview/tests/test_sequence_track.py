"""Tests for SequenceTrack."""
import pytest
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from geneview.genometracks._sequence_track import SequenceTrack, _reverse_complement
from geneview.genometracks._base import GenomicInterval
from geneview.genometracks._track_plot import plot_tracks


class TestSequenceTrackHelpers:

    def test_reverse_complement(self):
        assert _reverse_complement("ACGT") == "ACGT"  # palindrome
        assert _reverse_complement("AAAA") == "TTTT"
        assert _reverse_complement("GCGC") == "GCGC"
        assert _reverse_complement("ACGTacgt") == "acgtACGT"

    def test_reverse_complement_empty(self):
        assert _reverse_complement("") == ""


class TestSequenceTrackCreation:

    def test_basic_string_sequence(self):
        track = SequenceTrack(sequence="ACGTACGT")
        assert track.name == "Sequence"
        assert track.height == 0.5

    def test_custom_name_height(self):
        track = SequenceTrack(sequence="ACGT", name="MySeq", height=1.0)
        assert track.name == "MySeq"
        assert track.height == 1.0

    def test_default_nuc_colors(self):
        track = SequenceTrack(sequence="ACGT")
        assert "A" in track._nuc_colors
        assert "C" in track._nuc_colors
        assert "G" in track._nuc_colors
        assert "T" in track._nuc_colors

    def test_custom_fontcolor(self):
        track = SequenceTrack(sequence="ACGT", fontcolor={"A": "red"})
        assert track._nuc_colors["A"] == "red"


class TestSequenceTrackDraw:

    def test_draw_letters_small_window(self):
        """At small window (< 200bp), letters should be drawn."""
        seq = "ACGTACGT" * 10
        track = SequenceTrack(sequence=seq)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr1", 0, len(seq))
        track.draw(ax, region)
        assert ax.get_xlim() == (0, len(seq))
        assert [t.get_text() for t in ax.texts] == list(seq)
        plt.close(fig)

    def test_dataframe_subregion_uses_true_coordinates(self):
        import pandas as pd
        data = pd.DataFrame({
            "chrom": ["chr1"], "start": [100], "end": [104],
            "seq": ["ACGT"],
        })
        track = SequenceTrack(sequence=data)
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr1", 101, 103))
        assert [(t.get_text(), t.get_position()) for t in ax.texts] == [
            ("C", (101.5, 0.5)), ("G", (102.5, 0.5)),
        ]
        plt.close(fig)

    def test_dataframe_segments_keep_genomic_gaps(self):
        import pandas as pd
        data = pd.DataFrame({
            "chrom": ["chr1", "chr1"], "start": [100, 104],
            "end": [102, 106], "seq": ["AC", "GT"],
        })
        track = SequenceTrack(sequence=data)
        fig, ax = plt.subplots()
        track.draw(ax, GenomicInterval("chr1", 99, 107))
        assert [(t.get_text(), t.get_position()[0]) for t in ax.texts] == [
            ("A", 100.5), ("C", 101.5), ("G", 104.5), ("T", 105.5),
        ]
        plt.close(fig)

    def test_draw_boxes_medium_window(self):
        """At medium window (200-2000bp), colored boxes should be drawn."""
        seq = "ACGTACGT" * 100
        track = SequenceTrack(sequence=seq)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr1", 0, len(seq))
        track.draw(ax, region)
        assert ax.get_xlim() == (0, len(seq))
        assert len(ax.patches) == len(seq)
        plt.close(fig)

    def test_draw_line_large_window(self):
        """At large window (> 2000bp), a single colored line."""
        seq = "ACGTACGT" * 500
        track = SequenceTrack(sequence=seq)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr1", 0, len(seq))
        track.draw(ax, region)
        assert ax.get_xlim() == (0, len(seq))
        assert len(ax.lines) == 1
        plt.close(fig)

    def test_draw_noLetters(self):
        """noLetters=True forces boxes even at small window."""
        seq = "ACGTACGT"
        track = SequenceTrack(sequence=seq, noLetters=True)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr1", 0, len(seq))
        track.draw(ax, region)
        assert len(ax.patches) == len(seq)
        assert not ax.texts
        plt.close(fig)


class TestSequenceTrackComplement:

    def test_complement_mode(self):
        seq = "AAAA"
        track = SequenceTrack(sequence=seq, complement=True)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr1", 0, 4)
        track.draw(ax, region)
        assert [t.get_text() for t in ax.texts] == ["T", "T", "T", "T"]
        plt.close(fig)


class TestSequenceTrackAdd53:

    def test_add53_arrow(self):
        seq = "ACGTACGT" * 10
        track = SequenceTrack(sequence=seq, add53=True)
        fig, ax = plt.subplots()
        region = GenomicInterval("chr1", 0, len(seq))
        track.draw(ax, region)
        plt.close(fig)


class TestSequenceTrackIntegration:

    def test_plot_tracks_integration(self):
        seq = "ACGTACGT" * 20
        track = SequenceTrack(sequence=seq)
        region = GenomicInterval("chr1", 0, len(seq))
        axes = plot_tracks([track], region=region, figsize=(8, 2))
        assert len(axes) == 1
        plt.close("all")

    def test_empty_sequence(self):
        track = SequenceTrack(sequence="")
        fig, ax = plt.subplots()
        region = GenomicInterval("chr1", 0, 100)
        track.draw(ax, region)
        plt.close(fig)
