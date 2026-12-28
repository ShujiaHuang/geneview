"""Tests for geneview.genometracks.plot_tracks integration.

Tests cover the main plot_tracks orchestrator function with various
combinations of track types, ensuring correct rendering and layout.
"""
import warnings

import pytest
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from geneview.genometracks._base import GenomicInterval
from geneview.genometracks._genome_axis import GenomeAxisTrack
from geneview.genometracks._annotation import AnnotationTrack
from geneview.genometracks._gene_region import GeneRegionTrack
from geneview.genometracks._data_track import DataTrack
from geneview.genometracks._highlight import HighlightTrack
from geneview.genometracks._track_plot import plot_tracks


def _make_annotation_data():
    return pd.DataFrame({
        "chrom": ["chr7"] * 4,
        "start": [2000000, 2070000, 2100000, 2160000],
        "end":   [2050000, 2130000, 2150000, 2170000],
        "strand": ["-", "+", "-", "-"],
        "name": ["feat1", "feat2", "feat3", "feat4"],
    })


def _make_gene_data():
    return pd.DataFrame({
        "chrom": ["chr7"] * 6,
        "start": [2001000, 2001500, 2002000, 2070000, 2070500, 2071000],
        "end":   [2001200, 2001700, 2002200, 2070200, 2070700, 2071200],
        "strand": ["+"] * 6,
        "feature": ["UTR", "CDS", "UTR", "CDS", "CDS", "UTR"],
        "transcript_id": ["tx1"] * 3 + ["tx2"] * 3,
        "gene_name": ["GeneA"] * 3 + ["GeneB"] * 3,
    })


def _make_data_track_data():
    np.random.seed(42)
    return pd.DataFrame({
        "chrom": ["chr7"] * 50,
        "start": np.arange(2000000, 2050000, 1000),
        "end":   np.arange(2001000, 2051000, 1000),
        "value": np.random.randn(50).cumsum(),
    })


class TestPlotTracks:

    def test_single_axis_track(self):
        """Should plot a single GenomeAxisTrack."""
        track = GenomeAxisTrack()
        region = GenomicInterval("chr7", 2000000, 2200000)
        axes = plot_tracks(track, region=region)
        assert len(axes) == 1

    def test_multiple_tracks(self):
        """Should plot multiple tracks stacked."""
        ax_track = GenomeAxisTrack()
        ann_track = AnnotationTrack(_make_annotation_data())
        region = GenomicInterval("chr7", 1900000, 2200000)
        axes = plot_tracks([ax_track, ann_track], region=region)
        assert len(axes) == 2

    def test_auto_region_detection(self):
        """Should auto-detect region from track data."""
        ann_track = AnnotationTrack(_make_annotation_data())
        axes = plot_tracks([ann_track])
        assert len(axes) == 1

    def test_no_region_no_data_raises(self):
        """Should raise when no region can be determined."""
        ax_track = GenomeAxisTrack()
        with pytest.raises(ValueError, match="Cannot determine"):
            plot_tracks([ax_track])

    def test_with_title(self):
        """Should add a main title."""
        track = GenomeAxisTrack()
        region = GenomicInterval("chr7", 2000000, 2200000)
        axes = plot_tracks(track, region=region, title="My Plot")
        assert len(axes) >= 1

    def test_custom_sizes(self):
        """Should respect custom track sizes."""
        ax_track = GenomeAxisTrack()
        ann_track = AnnotationTrack(_make_annotation_data())
        region = GenomicInterval("chr7", 1900000, 2200000)
        axes = plot_tracks([ax_track, ann_track], region=region, sizes=[1, 3])
        assert len(axes) == 2

    def test_custom_figsize(self):
        """Should use provided figure size."""
        track = GenomeAxisTrack()
        region = GenomicInterval("chr7", 2000000, 2200000)
        axes = plot_tracks(track, region=region, figsize=(8, 4))
        fig = plt.gcf()
        assert fig.get_size_inches()[0] == 8.0

    def test_extend_left_right(self):
        """Should extend the plotting region."""
        track = GenomeAxisTrack()
        region = GenomicInterval("chr7", 2000000, 2200000)
        axes = plot_tracks(track, region=region,
                          extend_left=100000, extend_right=100000)
        assert axes[0].get_xlim() == (1900000, 2300000)

    def test_plot_into_existing_ax(self):
        """Should plot into a provided axes."""
        fig, ax = plt.subplots()
        track = GenomeAxisTrack()
        region = GenomicInterval("chr7", 2000000, 2200000)
        result = plot_tracks(track, region=region, ax=ax)
        assert result[0] is ax

    def test_empty_track_list_raises(self):
        """Should raise ValueError for empty track list."""
        with pytest.raises(ValueError, match="No tracks"):
            plot_tracks([])


class TestFigureSizeContract:
    """Public sizing arguments and external-axes boundaries."""

    region = GenomicInterval("chr7", 2000000, 2200000)

    def _figure(self, **kwargs):
        axes = plot_tracks(GenomeAxisTrack(), region=self.region, **kwargs)
        assert isinstance(axes, list) and len(axes) == 1
        return axes[0].figure

    def test_explicit_dimensions_override_journal_style(self):
        fig = self._figure(width=8, height=3, style="nature")
        assert np.allclose(fig.get_size_inches(), (8, 3))
        plt.close(fig)

    def test_dimensions_support_mm(self):
        fig = self._figure(width=183, height=72, units="mm")
        assert np.allclose(fig.get_size_inches(), (183 / 25.4, 72 / 25.4))
        plt.close(fig)

    def test_dimensions_support_cm(self):
        fig = self._figure(width=12, height=6, units="cm")
        assert np.allclose(fig.get_size_inches(), (12 / 2.54, 6 / 2.54))
        plt.close(fig)

    def test_fixed_width_keeps_height_automatic(self):
        auto_fig = self._figure(style="nature")
        fig = self._figure(width=5, style="nature")
        assert fig.get_size_inches()[0] == 5
        assert fig.get_size_inches()[1] == auto_fig.get_size_inches()[1]
        plt.close(fig)
        plt.close(auto_fig)

    def test_fixed_height_keeps_width_automatic(self):
        auto_fig = self._figure(style="nature")
        fig = self._figure(width="auto", height=2.5, style="nature")
        assert fig.get_size_inches()[0] == auto_fig.get_size_inches()[0]
        assert fig.get_size_inches()[1] == 2.5
        plt.close(fig)
        plt.close(auto_fig)

    def test_auto_width_respects_explicit_maximum(self):
        cap = 150 / 25.4
        compact = self._figure(style="nature", max_width=150, units="mm")
        assert 0 < compact.get_size_inches()[0] < cap
        with pytest.warns(UserWarning, match="exceed the figure bounds"):
            capped = self._figure(
                style="nature", max_width=150, units="mm", title="x" * 160,
            )
        assert capped.get_size_inches()[0] == pytest.approx(cap)
        plt.close(compact)
        plt.close(capped)

    def test_auto_height_respects_explicit_maximum(self):
        axes = plot_tracks(
            [GenomeAxisTrack() for _ in range(4)], region=self.region,
            style="nature", max_height=0.5,
        )
        fig = axes[0].figure
        assert fig.get_size_inches()[1] == pytest.approx(0.5)
        assert fig.get_size_inches()[0] <= 7.2
        plt.close(fig)

    @pytest.mark.parametrize("kwargs", [
        {"width": 8, "max_width": 7},
        {"height": 3, "max_height": 2},
    ])
    def test_explicit_dimension_conflicts_with_explicit_maximum(self, kwargs):
        with pytest.raises(ValueError, match="Explicit"):
            self._figure(**kwargs)

    @pytest.mark.parametrize("kwargs", [
        {"width": 0}, {"width": -1}, {"width": np.nan},
        {"height": np.inf}, {"max_width": 0}, {"max_height": -2},
    ])
    def test_dimensions_must_be_finite_and_positive(self, kwargs):
        with pytest.raises(ValueError, match="finite|greater"):
            self._figure(**kwargs)

    @pytest.mark.parametrize("kwargs", [
        {"width": True}, {"height": "wide"}, {"max_width": "wide"},
    ])
    def test_dimension_types_are_validated(self, kwargs):
        with pytest.raises(TypeError):
            self._figure(**kwargs)

    def test_invalid_units_raise(self):
        with pytest.raises(ValueError, match="units"):
            self._figure(width=10, units="px")

    def test_figsize_conflicts_with_new_size_arguments(self):
        with pytest.raises(ValueError, match="mutually exclusive"):
            self._figure(figsize=(8, 4), width=8)

    @pytest.mark.parametrize("units", ["in", "inch", "inches", "IN"])
    def test_figsize_accepts_equivalent_inch_units(self, units):
        fig = self._figure(figsize=(8, 4), units=units)
        assert np.allclose(fig.get_size_inches(), (8, 4))
        plt.close(fig)

    def test_figsize_rejects_non_inch_units(self):
        with pytest.raises(ValueError, match="mutually exclusive"):
            self._figure(figsize=(8, 4), units="mm")

    @pytest.mark.parametrize("kwargs", [
        {"width": 5}, {"height": "auto"}, {"max_width": 5},
        {"max_height": 2}, {"units": "mm"},
    ])
    def test_new_size_arguments_reject_external_axes(self, kwargs):
        fig, ax = plt.subplots(figsize=(9, 3))
        before = tuple(fig.get_size_inches())
        with pytest.raises(ValueError, match="external Figure"):
            plot_tracks(GenomeAxisTrack(), region=self.region, ax=ax, **kwargs)
        assert tuple(fig.get_size_inches()) == before
        plt.close(fig)

    def test_legacy_figsize_with_external_axes_warns_without_resizing(self):
        fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3))
        fig.subplots_adjust(left=0.11, right=0.89, top=0.83, bottom=0.17)
        before = (
            tuple(fig.get_size_inches()), tuple(left.get_position().bounds),
            tuple(right.get_position().bounds), fig.subplotpars.left,
            fig.subplotpars.right,
        )
        with pytest.warns(UserWarning, match="figsize is ignored"):
            result = plot_tracks(
                GenomeAxisTrack(), region=self.region,
                ax=right, figsize=(14, 2.5), style="nature",
            )
        after = (
            tuple(fig.get_size_inches()), tuple(left.get_position().bounds),
            tuple(right.get_position().bounds), fig.subplotpars.left,
            fig.subplotpars.right,
        )
        assert result[0] is right
        assert after == before
        plt.close(fig)

    @pytest.mark.parametrize("mode", ["ax", "add", "panel_only"])
    def test_external_modes_preserve_figure_and_sibling_geometry(self, mode):
        fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3))
        fig.subplots_adjust(
            left=0.11, right=0.89, top=0.83, bottom=0.17, wspace=0.31,
        )

        def geometry():
            return (
                tuple(fig.get_size_inches()),
                tuple(left.get_position().bounds),
                tuple(right.get_position().bounds),
                fig.subplotpars.left, fig.subplotpars.right,
                fig.subplotpars.top, fig.subplotpars.bottom,
                fig.subplotpars.wspace, len(fig.axes),
            )

        before = geometry()
        kwargs = {"ax": right}
        if mode != "ax":
            kwargs[mode] = True
        result = plot_tracks(
            GenomeAxisTrack(), region=self.region, style="nature", **kwargs,
        )
        assert result[0] is right
        assert geometry() == before
        plt.close(fig)


class TestAdaptiveLayout:
    """Renderer-measured content drives only automatic figure dimensions."""

    region = GenomicInterval("chr1", 0, 100)

    @staticmethod
    def _annotation(name, rotation=90):
        data = pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [100]})
        return AnnotationTrack(data, name=name, rotation_title=rotation)

    def test_track_count_increases_automatic_height(self):
        one = plot_tracks(GenomeAxisTrack(), region=self.region, style="nature")
        four = plot_tracks(
            [GenomeAxisTrack() for _ in range(4)],
            region=self.region, style="nature",
        )
        assert four[0].figure.get_size_inches()[1] > one[0].figure.get_size_inches()[1]
        plt.close(one[0].figure)
        plt.close(four[0].figure)

    def test_unnormalised_sizes_increase_automatic_height(self):
        thin = plot_tracks(
            GenomeAxisTrack(), region=self.region, sizes=[0.3], style="nature",
        )
        thick = plot_tracks(
            GenomeAxisTrack(), region=self.region, sizes=[3.0], style="nature",
        )
        assert thick[0].figure.get_size_inches()[1] > 2 * thin[0].figure.get_size_inches()[1]
        plt.close(thin[0].figure)
        plt.close(thick[0].figure)

    def test_long_main_title_expands_width_and_stays_on_canvas(self):
        short = plot_tracks(
            [GenomeAxisTrack(), self._annotation("Features")], region=self.region,
            title="short", style="nature", max_width=None,
        )
        long = plot_tracks(
            [GenomeAxisTrack(), self._annotation("Features")], region=self.region,
            title="x" * 80, style="nature", max_width=None,
        )
        short_fig = short[0].figure
        long_fig = long[0].figure
        assert long_fig.get_size_inches()[0] > short_fig.get_size_inches()[0]
        long_fig.canvas.draw()
        title_bbox = long_fig.axes[0].texts[0].get_window_extent(
            long_fig.canvas.get_renderer()
        )
        assert title_bbox.x0 >= long_fig.bbox.x0
        assert title_bbox.x1 <= long_fig.bbox.x1
        plt.close(short_fig)
        plt.close(long_fig)

    def test_horizontal_track_title_expands_automatic_width(self):
        short = plot_tracks(
            self._annotation("A", rotation=0), region=self.region, style="nature",
        )
        long = plot_tracks(
            self._annotation("Long track name" * 8, rotation=0),
            region=self.region, style="nature",
        )
        short_width = short[0].figure.get_size_inches()[0]
        long_width = long[0].figure.get_size_inches()[0]
        assert long_width > short_width
        assert long_width <= 7.2
        plt.close(short[0].figure)
        plt.close(long[0].figure)

    def test_rotated_track_title_expands_automatic_height(self):
        short = plot_tracks(
            self._annotation("A"), region=self.region, style="nature",
        )
        long = plot_tracks(
            self._annotation("Long track name" * 8),
            region=self.region, style="nature",
        )
        assert long[0].figure.get_size_inches()[1] > short[0].figure.get_size_inches()[1]
        plt.close(short[0].figure)
        plt.close(long[0].figure)

    def test_legend_expands_minimum_track_height(self):
        columns = ["long legend label " + str(i) for i in range(6)]
        data = pd.DataFrame({
            "chrom": ["chr1", "chr1"], "start": [0, 50], "end": [40, 90],
            **{name: [1, 2] for name in columns},
        })
        figures = []
        for show_legend in (False, True):
            track = DataTrack(
                data, value_columns=columns, groups=columns, legend=show_legend,
            )
            axes = plot_tracks(
                track, region=self.region, sizes=[0.1], show_title=False,
                style="nature",
            )
            figures.append(axes[0].figure)
        assert figures[1].get_size_inches()[1] > figures[0].get_size_inches()[1]
        for fig in figures:
            plt.close(fig)

    def test_oversized_content_does_not_change_explicit_dimensions(self):
        with pytest.warns(UserWarning, match="exceed the figure bounds"):
            axes = plot_tracks(
                GenomeAxisTrack(), region=self.region, title="x" * 100,
                width=3, height=2, style="nature",
            )
        assert np.allclose(axes[0].figure.get_size_inches(), (3, 2))
        plt.close(axes[0].figure)

    @pytest.mark.parametrize("sizes", [[0], [-1], [np.nan], [np.inf], [1, 2]])
    def test_invalid_track_sizes_raise(self, sizes):
        with pytest.raises(ValueError, match="sizes"):
            plot_tracks(GenomeAxisTrack(), region=self.region, sizes=sizes)


class TestPlotTracksIntegration:
    """Integration tests with various track combinations."""

    def test_axis_plus_annotation(self):
        """GenomeAxisTrack + AnnotationTrack."""
        ax_track = GenomeAxisTrack()
        ann_track = AnnotationTrack(_make_annotation_data())
        region = GenomicInterval("chr7", 1900000, 2200000)
        axes = plot_tracks([ax_track, ann_track], region=region)
        assert len(axes) == 2

    def test_axis_plus_gene_region(self):
        """GenomeAxisTrack + GeneRegionTrack."""
        ax_track = GenomeAxisTrack()
        gene_track = GeneRegionTrack(_make_gene_data())
        region = GenomicInterval("chr7", 1999000, 2073000)
        axes = plot_tracks([ax_track, gene_track], region=region)
        assert len(axes) == 2

    def test_axis_plus_data_track(self):
        """GenomeAxisTrack + DataTrack."""
        ax_track = GenomeAxisTrack()
        data_track = DataTrack(_make_data_track_data(), type="line")
        region = GenomicInterval("chr7", 2000000, 2050000)
        axes = plot_tracks([ax_track, data_track], region=region)
        assert len(axes) == 2

    def test_all_track_types(self):
        """All track types together."""
        ax_track = GenomeAxisTrack()
        ann_track = AnnotationTrack(_make_annotation_data())
        gene_track = GeneRegionTrack(_make_gene_data())
        data_track = DataTrack(_make_data_track_data(), type="histogram")
        region = GenomicInterval("chr7", 2000000, 2080000)
        axes = plot_tracks(
            [ax_track, ann_track, gene_track, data_track],
            region=region,
        )
        assert len(axes) == 4

    def test_with_highlight(self):
        """HighlightTrack wrapping other tracks."""
        ax_track = GenomeAxisTrack()
        ann_track = AnnotationTrack(_make_annotation_data())
        hl_regions = pd.DataFrame({
            "chrom": ["chr7"], "start": [2050000], "end": [2100000]
        })
        ht = HighlightTrack(
            track_list=[ax_track, ann_track],
            regions=hl_regions,
        )
        region = GenomicInterval("chr7", 1900000, 2200000)
        axes = plot_tracks([ht], region=region)
        # Expanded: 2 tracks from HighlightTrack
        assert len(axes) == 2

    def test_data_track_types(self):
        """Various DataTrack plot types."""
        data = _make_data_track_data()
        region = GenomicInterval("chr7", 2000000, 2050000)

        for plot_type in ("line", "histogram", "polygon", "points", "gradient", "mountain"):
            track = DataTrack(data, type=plot_type)
            axes = plot_tracks([track], region=region)
            plt.close("all")
            assert len(axes) == 1

    def test_annotation_stacking_modes(self):
        """AnnotationTrack with different stacking modes."""
        data = _make_annotation_data()
        region = GenomicInterval("chr7", 1900000, 2200000)

        for mode in ("squish", "pack", "dense", "full"):
            track = AnnotationTrack(data, stacking=mode)
            axes = plot_tracks([track], region=region)
            plt.close("all")
            assert len(axes) == 1

    def test_scale_bar_axis(self):
        """GenomeAxisTrack with scale bar."""
        track = GenomeAxisTrack(scale=0.1, label_pos="below")
        region = GenomicInterval("chr7", 2000000, 2200000)
        axes = plot_tracks([track], region=region)
        assert len(axes) == 1

    def test_main_title_parameter(self):
        """main parameter as alias for title."""
        track = GenomeAxisTrack()
        region = GenomicInterval("chr7", 2000000, 2200000)
        axes = plot_tracks([track], region=region, main="Test Title")
        assert len(axes) >= 1


class TestPlotTracksEdgeCases:

    def test_single_feature_annotation(self):
        """AnnotationTrack with just one feature."""
        data = pd.DataFrame({
            "chrom": ["chr7"], "start": [2000000], "end": [2100000]
        })
        track = AnnotationTrack(data)
        region = GenomicInterval("chr7", 1900000, 2200000)
        axes = plot_tracks([track], region=region)
        assert len(axes) == 1

    def test_many_overlapping_features(self):
        """AnnotationTrack with many overlapping features."""
        np.random.seed(42)
        n = 100
        data = pd.DataFrame({
            "chrom": ["chr7"] * n,
            "start": np.random.randint(2000000, 2100000, n),
            "end": np.random.randint(2100000, 2200000, n),
        })
        data["end"] = data["start"] + np.random.randint(1000, 50000, n)
        track = AnnotationTrack(data, stacking="squish")
        region = GenomicInterval("chr7", 2000000, 2200000)
        axes = plot_tracks([track], region=region)
        assert len(axes) == 1

    def test_empty_data_track(self):
        """DataTrack with no data in region."""
        data = pd.DataFrame({
            "chrom": ["chr7"] * 5,
            "start": [100, 200, 300, 400, 500],
            "end": [150, 250, 350, 450, 550],
            "value": [1.0, 2.0, 3.0, 4.0, 5.0],
        })
        track = DataTrack(data)
        region = GenomicInterval("chr7", 5000000, 6000000)  # No data here
        axes = plot_tracks([track], region=region)
        assert len(axes) == 1

    def test_kwargs_passed_to_tracks(self):
        """Extra kwargs should be applied to all tracks."""
        track = GenomeAxisTrack()
        region = GenomicInterval("chr7", 2000000, 2200000)
        axes = plot_tracks([track], region=region, alpha=0.5)
        assert len(axes) >= 1


class TestDataTrackColorbarsAndLegends:
    region = GenomicInterval("chr1", 0, 300)

    @staticmethod
    def _data(high=100.0):
        return pd.DataFrame({
            "chrom": ["chr1"] * 3,
            "start": [0, 100, 200],
            "end": [100, 200, 300],
            "sample_a": [1.0, 2.0, 4.0],
            "sample_b": [0.0, 5.0, high],
        })

    @staticmethod
    def _colorbars(fig):
        return [ax._gv_colorbar for ax in fig.axes if hasattr(ax, "_gv_colorbar")]

    @pytest.mark.parametrize("plot_type", ["heatmap", "gradient"])
    def test_colorbar_uses_transformed_values_and_label(self, plot_type):
        data = self._data()
        data["sample_b"] = [1.0, 5.0, 100.0]
        track = DataTrack(
            data, type=plot_type, colorbar=True,
            transformation=np.log2, transformation_label="log2(value)",
            colorbar_label="Signal", name="ignored",
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            axes = plot_tracks(track, region=self.region, style="nature")
        assert not [warning for warning in caught
                    if "exceed the figure bounds" in str(warning.message)]
        colorbars = self._colorbars(axes[0].figure)
        assert len(colorbars) == 1
        colorbar = colorbars[0]
        assert colorbar.ax.get_ylabel() == "Signal (log2(value))"
        expected_max = (np.log2(100.0) if plot_type == "heatmap"
                        else (2.0 + np.log2(100.0)) / 2.0)
        assert colorbar.mappable.norm.vmin == pytest.approx(0.0)
        assert colorbar.mappable.norm.vmax == pytest.approx(expected_max)
        assert colorbar.mappable.norm(4.0) == pytest.approx(4.0 / expected_max)
        plt.close(axes[0].figure)

    def test_colorbar_range_overrides_data_extrema(self):
        track = DataTrack(
            self._data(), type="heatmap", colorbar=True,
            colorbar_range=(-10, 10),
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            axes = plot_tracks(track, region=self.region)
        assert not [warning for warning in caught
                    if "exceed the figure bounds" in str(warning.message)]
        norm = self._colorbars(axes[0].figure)[0].mappable.norm
        assert (norm.vmin, norm.vmax) == (-10, 10)
        plt.close(axes[0].figure)

    def test_shared_colorbar_uses_global_norm_and_identical_value_colours(self):
        tracks = [
            DataTrack(self._data(10), type="heatmap", colorbar=True, colorbar_group="expression"),
            DataTrack(self._data(100), type="heatmap", colorbar=True, colorbar_group="expression"),
        ]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            axes = plot_tracks(tracks, region=self.region, style="nature")

        assert not [warning for warning in caught if "exceed the figure bounds" in str(warning.message)]
        colorbars = self._colorbars(axes[0].figure)
        assert len(colorbars) == 1
        assert colorbars[0].mappable.norm.vmin == 0
        assert colorbars[0].mappable.norm.vmax == 100
        colours = [ax.collections[0].get_facecolors()[4] for ax in axes]
        assert np.allclose(colours[0], colours[1])

        plt.close(axes[0].figure)

    def test_shared_mode_uses_one_norm_for_compatible_tracks(self):
        tracks = [
            DataTrack(self._data(10), type="heatmap", colorbar="shared"),
            DataTrack(self._data(100), type="heatmap", colorbar="shared"),
        ]
        axes = plot_tracks(tracks, region=self.region, style="nature")
        colorbars = self._colorbars(axes[0].figure)
        assert len(colorbars) == 1
        assert colorbars[0].mappable.norm.vmin == 0
        assert colorbars[0].mappable.norm.vmax == 100
        assert np.allclose(
            axes[0].collections[0].get_facecolors()[4],
            axes[1].collections[0].get_facecolors()[4],
        )
        plt.close(axes[0].figure)

    def test_shared_colorbar_rejects_different_colormaps(self):
        tracks = [
            DataTrack(self._data(), type="heatmap", colorbar="shared",
                      display_params={"heatmap_cmap": "Blues"}),
            DataTrack(self._data(), type="heatmap", colorbar="shared",
                      display_params={"heatmap_cmap": "Reds"}),
        ]
        with pytest.raises(ValueError, match="same colormap"):
            plot_tracks(tracks, region=self.region)

    def test_shared_colorbar_rejects_incompatible_transformation_labels(self):
        tracks = [
            DataTrack(self._data(), type="heatmap", colorbar="shared",
                      transformation_label="log2"),
            DataTrack(self._data(), type="heatmap", colorbar="shared",
                      transformation_label="sqrt"),
        ]
        with pytest.raises(ValueError, match="transformation_label"):
            plot_tracks(tracks, region=self.region)

    def test_figure_legend_deduplicates_and_aligns_sample_colours(self):
        data = self._data()
        columns = ["sample_a", "sample_b"]
        tracks = [
            DataTrack(data, value_columns=columns, groups=columns,
                      legend="figure"),
            DataTrack(data, value_columns=columns[::-1], groups=columns[::-1],
                      legend="figure"),
        ]
        axes = plot_tracks(tracks, region=self.region, style="nature")
        fig = axes[0].figure
        assert len(fig.legends) == 1
        assert [text.get_text() for text in fig.legends[0].get_texts()] == columns
        line_colours = [
            {line.get_label(): line.get_color() for line in ax.lines}
            for ax in axes
        ]
        assert line_colours[0]["sample_a"] == line_colours[1]["sample_a"]
        assert line_colours[0]["sample_b"] == line_colours[1]["sample_b"]
        legend_bbox = fig.legends[0].get_window_extent()
        assert legend_bbox.x1 <= fig.bbox.x1
        assert legend_bbox.y0 >= fig.bbox.y0
        plt.close(fig)

    def test_shared_colorbar_and_figure_legend_do_not_overlap(self):
        columns = ["sample_a", "sample_b"]
        tracks = [
            DataTrack(self._data(10), type="heatmap", colorbar=True,
                      colorbar_group="expression"),
            DataTrack(self._data(100), type="heatmap", colorbar=True,
                      colorbar_group="expression"),
            DataTrack(self._data(), value_columns=columns, groups=columns,
                      legend="figure"),
        ]
        axes = plot_tracks(tracks, region=self.region, style="nature")
        fig = axes[0].figure
        colorbar = self._colorbars(fig)[0]
        colorbar_right = max(
            [colorbar.ax.get_window_extent().x1]
            + [label.get_window_extent().x1 for label in
               colorbar.ax.yaxis.get_ticklabels()]
            + [colorbar.ax.yaxis.label.get_window_extent().x1]
        )
        legend_bbox = fig.legends[0].get_window_extent()
        assert legend_bbox.x0 >= colorbar_right
        assert legend_bbox.x1 <= fig.bbox.x1
        plt.close(fig)

    def test_figure_legend_rejects_conflicting_explicit_sample_colours(self):
        columns = ["sample_a", "sample_b"]
        tracks = [
            DataTrack(self._data(), value_columns=columns, groups=columns,
                      col=["red", "blue"], legend="figure"),
            DataTrack(self._data(), value_columns=columns, groups=columns,
                      col=["green", "blue"], legend="figure"),
        ]
        with pytest.raises(ValueError, match="conflicting colours"):
            plot_tracks(tracks, region=self.region)

    def test_right_legend_is_external_and_inside_automatic_canvas(self):
        columns = ["sample_a", "sample_b"]
        track = DataTrack(
            self._data(), value_columns=columns, groups=columns,
            legend="right", legend_title="Samples",
        )
        axes = plot_tracks(track, region=self.region, style="nature")
        fig = axes[0].figure
        legend = axes[0].get_legend()
        assert legend.get_title().get_text() == "Samples"
        assert legend.get_window_extent().x0 > axes[0].get_window_extent().x1
        assert legend.get_window_extent().x1 <= fig.bbox.x1
        plt.close(fig)

    def test_heatmap_legacy_legend_does_not_create_empty_artist(self):
        track = DataTrack(
            self._data(), type="heatmap", groups=["sample_a", "sample_b"],
            legend=True,
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            axes = plot_tracks(track, region=self.region)
        assert axes[0].get_legend() is None
        assert not [warning for warning in caught
                    if "No artists with labels" in str(warning.message)]
        plt.close(axes[0].figure)

    def test_long_colorbar_label_does_not_override_explicit_size(self):
        track = DataTrack(
            self._data(), type="heatmap", colorbar=True,
            colorbar_label="Very long quantitative scale " * 4,
        )
        with pytest.warns(UserWarning, match="exceed the figure bounds"):
            axes = plot_tracks(
                track, region=self.region, width=3, height=2,
            )
        assert np.allclose(axes[0].figure.get_size_inches(), (3, 2))
        plt.close(axes[0].figure)

    @pytest.mark.parametrize("mode", ["colorbar", "right", "figure"])
    def test_embedded_axes_reject_external_accessories_without_geometry_change(self, mode):
        fig, (left, right) = plt.subplots(1, 2, figsize=(8, 3))
        before_size = fig.get_size_inches().copy()
        before_left = left.get_position().bounds
        before_right = right.get_position().bounds
        kwargs = {"colorbar": True} if mode == "colorbar" else {"legend": mode}
        plot_type = "heatmap" if mode == "colorbar" else "line"
        track = DataTrack(
            self._data(), type=plot_type, groups=["sample_a", "sample_b"],
            **kwargs,
        )
        with pytest.raises(ValueError, match="Embedded Axes"):
            plot_tracks(track, region=self.region, ax=right)
        assert np.allclose(fig.get_size_inches(), before_size)
        assert left.get_position().bounds == before_left
        assert right.get_position().bounds == before_right
        assert len(fig.axes) == 2
        plt.close(fig)

    @pytest.mark.parametrize("kwargs", [
        {"legend": "bottom"}, {"colorbar": "horizontal"},
        {"colorbar": True}, {"colorbar": True, "colorbar_range": (1, 1)},
    ])
    def test_invalid_accessory_arguments_raise(self, kwargs):
        plot_type = "line" if kwargs.get("colorbar") is True else "heatmap"
        with pytest.raises(ValueError):
            DataTrack(self._data(), type=plot_type, **kwargs)
