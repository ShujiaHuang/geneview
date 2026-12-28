"""Tests for genome tracks + plotstyle integration.

Verifies that ``plot_tracks()`` correctly accepts and applies journal
styles (nature, science, cell, geneview) to genome track figures.
"""
import numpy as np
import pandas as pd
import pytest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from geneview.genometracks import (
    plot_tracks, GenomeAxisTrack, AnnotationTrack, DataTrack,
    GeneRegionTrack, AlignmentsTrack, GenomicInterval, HighlightTrack,
    plot_tracks_grid, plot_tracks_multi,
)
from geneview.plotstyle import (
    PlotStyle, get_active_style, get_style, list_styles, use_style,
)


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture
def sample_data():
    """Numeric data for a DataTrack."""
    np.random.seed(42)
    return pd.DataFrame({
        "chrom": ["chr7"] * 50,
        "start": np.arange(2_000_000, 2_050_000, 1000),
        "end": np.arange(2_001_000, 2_051_000, 1000),
        "value": np.random.randn(50).cumsum(),
    })


@pytest.fixture
def sample_annotations():
    """Annotation data for an AnnotationTrack."""
    return pd.DataFrame({
        "chrom": ["chr7"] * 4,
        "start": [2_000_000, 2_010_000, 2_020_000, 2_035_000],
        "end": [2_005_000, 2_015_000, 2_030_000, 2_040_000],
        "strand": ["+", "-", "+", "-"],
        "name": ["GeneA", "GeneB", "GeneC", "GeneD"],
    })


@pytest.fixture
def region():
    return GenomicInterval("chr7", 2_000_000, 2_050_000)


def _make_tracks(sample_data, sample_annotations):
    """Create a standard 3-track set."""
    return [
        GenomeAxisTrack(),
        AnnotationTrack(sample_annotations, stacking="squish"),
        DataTrack(sample_data, type="histogram"),
    ]


_MISSING = object()
_TRANSIENT_ATTRS = (
    "_gv_style", "_ylim", "_row_ylim", "_vis", "_target_ids",
    "_scheme_color_map", "_scheme_group_col", "_gv_color_norm",
    "_gv_mappable", "_gv_category_colors",
)


def _track_snapshot(track):
    return (
        track.display_params(),
        track._explicit_params.copy(),
        {name: getattr(track, name, _MISSING) for name in _TRANSIENT_ATTRS},
    )


def _assert_track_restored(track, snapshot):
    display_params, explicit_params, attrs = snapshot
    assert track.display_params() == display_params
    assert track._explicit_params == explicit_params
    for name, value in attrs.items():
        if value is _MISSING:
            assert not hasattr(track, name), f"{name} leaked after plotting"
        else:
            assert getattr(track, name) is value


class TestTrackParamOverrides:
    """Styles affect rendered artists without mutating reusable tracks."""

    @pytest.mark.parametrize("style_name", ["nature", "geneview"])
    def test_title_panel_background(self, sample_annotations, region, style_name):
        style = get_style(style_name)
        track = AnnotationTrack(sample_annotations)
        before = _track_snapshot(track)
        axes = plot_tracks([track], region=region, style=style_name)
        title_ax = axes[0].figure.axes[0]
        assert title_ax.get_facecolor() == matplotlib.colors.to_rgba(
            style.tracks_title_bg,
        )
        _assert_track_restored(track, before)
        plt.close("all")

    def test_fontsize_overridden(self, region):
        style = get_style("nature")
        track = GenomeAxisTrack(ticks_at=[2_000_000, 2_020_000])
        before = _track_snapshot(track)
        axes = plot_tracks([track], region=region, style="nature")
        assert axes[0].texts
        assert {text.get_fontsize() for text in axes[0].texts} == {
            style.tracks_feature_fontsize,
        }
        _assert_track_restored(track, before)
        plt.close("all")

    def test_axis_color_overridden(self, sample_data, region):
        style = get_style("science")
        track = DataTrack(sample_data, type="line")
        before = _track_snapshot(track)
        axes = plot_tracks([track], region=region, style="science")
        assert axes[0].spines["left"].get_edgecolor() == matplotlib.colors.to_rgba(
            style.tracks_axis_color,
        )
        _assert_track_restored(track, before)
        plt.close("all")

    def test_lwd_overridden(self, sample_data, region):
        style = get_style("cell")
        track = DataTrack(sample_data, type="line")
        before = _track_snapshot(track)
        axes = plot_tracks([track], region=region, style="cell")
        assert axes[0].lines[0].get_linewidth() == style.tracks_linewidth
        _assert_track_restored(track, before)
        plt.close("all")


# ---------------------------------------------------------------------------
# Test: explicit user parameters and state isolation
# ---------------------------------------------------------------------------

class TestUserKwargsOverrideStyle:
    """Explicit parameters win over style defaults for the current render."""

    @pytest.mark.parametrize("explicit_kind", ["kwargs", "display_params", "set_param"])
    def test_track_explicit_fontsize_wins(self, region, explicit_kind):
        options = {"ticks_at": [2_000_000, 2_020_000]}
        if explicit_kind == "kwargs":
            options["fontsize"] = 20
        elif explicit_kind == "display_params":
            options["display_params"] = {"fontsize": 20}
        track = GenomeAxisTrack(**options)
        if explicit_kind == "set_param":
            track.set_param("fontsize", 20)
        before = _track_snapshot(track)
        axes = plot_tracks([track], region=region, style="nature")
        assert {text.get_fontsize() for text in axes[0].texts} == {20}
        _assert_track_restored(track, before)
        plt.close("all")

    def test_call_kwarg_overrides_style_without_persisting(self, region):
        track = GenomeAxisTrack(ticks_at=[2_000_000, 2_020_000])
        before = _track_snapshot(track)
        axes = plot_tracks([track], region=region, style="nature", fontsize=20)
        assert {text.get_fontsize() for text in axes[0].texts} == {20}
        _assert_track_restored(track, before)
        plt.close("all")

    def test_custom_style_object(self, region):
        custom = PlotStyle(
            name="track_object_test",
            tracks_feature_fontsize=13,
            tracks_linewidth=1.25,
        )
        track = GenomeAxisTrack(ticks_at=[2_000_000, 2_020_000])
        before = _track_snapshot(track)
        axes = plot_tracks([track], region=region, style=custom)
        assert {text.get_fontsize() for text in axes[0].texts} == {13}
        assert axes[0].lines[0].get_linewidth() == 1.25
        _assert_track_restored(track, before)
        plt.close("all")


class TestTransientState:

    def test_repeated_cex_does_not_accumulate(self, region):
        track = GenomeAxisTrack(ticks_at=[2_000_000, 2_020_000])
        before = _track_snapshot(track)
        for _ in range(2):
            axes = plot_tracks([track], region=region, style="nature", cex=2)
            assert {text.get_fontsize() for text in axes[0].texts} == {12}
            _assert_track_restored(track, before)
            plt.close("all")

    def test_scheme_ylim_and_highlight_state_restored(
        self, sample_data, sample_annotations, region,
    ):
        annotation = AnnotationTrack(
            sample_annotations.assign(gene_name=["A", "B", "A", "B"]),
        )
        data = DataTrack(sample_data, type="line")
        highlight = HighlightTrack(
            [annotation],
            regions=[GenomicInterval("chr7", 2_005_000, 2_010_000)],
        )
        old_style = get_style("cell")
        old_targets = {"existing"}
        data._gv_style = old_style
        data._ylim = (-5, 5)
        highlight._target_ids = old_targets
        snapshots = [_track_snapshot(t) for t in (annotation, data, highlight)]
        plot_tracks(
            [highlight, data], region=region, style="nature",
            scheme="genes", ylim=(0, 2), fontsize=20,
        )
        for track, snapshot in zip((annotation, data, highlight), snapshots):
            _assert_track_restored(track, snapshot)
        assert data._gv_style is old_style
        assert highlight._target_ids is old_targets
        plt.close("all")

    def test_exception_restores_track_rcparams_and_active_style(
        self, region, monkeypatch,
    ):
        track = GenomeAxisTrack(ticks_at=[2_000_000, 2_020_000])
        before = _track_snapshot(track)
        active_before = get_active_style()
        rc_before = matplotlib.rcParams.copy()

        def fail_draw(ax, draw_region):
            raise RuntimeError("draw failed")

        monkeypatch.setattr(track, "draw", fail_draw)
        with pytest.raises(RuntimeError, match="draw failed"):
            plot_tracks(
                [track], region=region, style="nature", cex=2, fontsize=20,
            )
        _assert_track_restored(track, before)
        assert get_active_style() is active_before
        assert matplotlib.rcParams["axes.titlesize"] == rc_before["axes.titlesize"]
        plt.close("all")

    def test_outer_style_context_is_restored(self, region):
        track = GenomeAxisTrack(ticks_at=[2_000_000, 2_020_000])
        with use_style("science") as outer:
            rc_before = matplotlib.rcParams["axes.titlesize"]
            plot_tracks([track], region=region, style="nature")
            assert get_active_style() is outer
            assert matplotlib.rcParams["axes.titlesize"] == rc_before
        plt.close("all")

    def test_data_track_row_ylim_restored(self, sample_data, region):
        track = DataTrack(sample_data, type="heatmap")
        track._row_ylim = (9, 10)
        before = _track_snapshot(track)
        plot_tracks([track], region=region, style="nature")
        _assert_track_restored(track, before)
        plt.close("all")

    @pytest.mark.parametrize("layout", ["grid", "multi"])
    def test_multi_view_style_object_and_state_restored(self, region, layout):
        custom = PlotStyle(
            name=f"{layout}_object_test", tracks_feature_fontsize=20,
        )
        track = GenomeAxisTrack(ticks_at=[2_000_000, 2_020_000])
        before = _track_snapshot(track)
        if layout == "grid":
            axes = plot_tracks_grid(
                [[track]], regions=[region], columns=1, style=custom,
            )[0]
        else:
            axes = plot_tracks_multi([([track], region)], style=custom)
        assert {text.get_fontsize() for text in axes[0].texts} == {20}
        _assert_track_restored(track, before)
        plt.close("all")


# ---------------------------------------------------------------------------
# Test: style parameter accepted
# ---------------------------------------------------------------------------

class TestStyleParamAccepted:
    """plot_tracks() accepts style= without errors."""

    @pytest.mark.parametrize("style_name", ["geneview", "nature", "science", "cell"])
    def test_style_accepted(self, sample_data, sample_annotations, region, style_name):
        tracks = _make_tracks(sample_data, sample_annotations)
        axes = plot_tracks(tracks, region=region, style=style_name)
        assert len(axes) == 3
        plt.close("all")

    def test_style_none(self, sample_data, sample_annotations, region):
        tracks = _make_tracks(sample_data, sample_annotations)
        axes = plot_tracks(tracks, region=region, style=None)
        assert len(axes) == 3
        plt.close("all")

    def test_style_invalid_raises(self, sample_data, sample_annotations, region):
        tracks = _make_tracks(sample_data, sample_annotations)
        with pytest.raises(ValueError, match="Unknown plot style"):
            plot_tracks(tracks, region=region, style="nonexistent")


# ---------------------------------------------------------------------------
# Test: figure size matches style definition
# ---------------------------------------------------------------------------

class TestFigureSize:
    """Automatic width follows content up to the style's maximum."""

    def test_default_width(self, sample_data, sample_annotations, region):
        tracks = _make_tracks(sample_data, sample_annotations)
        axes = plot_tracks(tracks, region=region, style=None)
        fig = plt.gcf()
        assert 0 < fig.get_size_inches()[0] < 12.0
        plt.close("all")

    def test_nature_width(self, sample_data, sample_annotations, region):
        tracks = _make_tracks(sample_data, sample_annotations)
        axes = plot_tracks(tracks, region=region, style="nature")
        fig = plt.gcf()
        style = get_style("nature")
        assert 0 < fig.get_size_inches()[0] <= style.tracks_figsize_width
        plt.close("all")

    def test_science_width(self, sample_data, sample_annotations, region):
        tracks = _make_tracks(sample_data, sample_annotations)
        axes = plot_tracks(tracks, region=region, style="science")
        fig = plt.gcf()
        style = get_style("science")
        assert 0 < fig.get_size_inches()[0] <= style.tracks_figsize_width
        plt.close("all")

    def test_cell_width(self, sample_data, sample_annotations, region):
        tracks = _make_tracks(sample_data, sample_annotations)
        axes = plot_tracks(tracks, region=region, style="cell")
        fig = plt.gcf()
        style = get_style("cell")
        assert 0 < fig.get_size_inches()[0] <= style.tracks_figsize_width
        plt.close("all")

    def test_explicit_figsize_overrides_style(self, sample_data, sample_annotations, region):
        tracks = _make_tracks(sample_data, sample_annotations)
        axes = plot_tracks(tracks, region=region, style="nature", figsize=(10, 5))
        fig = plt.gcf()
        assert fig.get_size_inches()[0] == 10.0
        assert fig.get_size_inches()[1] == 5.0
        plt.close("all")


# ---------------------------------------------------------------------------
# Test: to_track_params() method
# ---------------------------------------------------------------------------

class TestToTrackParams:

    @pytest.mark.parametrize("name", ["geneview", "nature", "science", "cell"])
    def test_returns_dict(self, name):
        style = get_style(name)
        params = style.to_track_params()
        assert isinstance(params, dict)
        assert len(params) > 0

    @pytest.mark.parametrize("name", ["geneview", "nature", "science", "cell"])
    def test_required_keys_present(self, name):
        style = get_style(name)
        params = style.to_track_params()
        required = {
            "background_title", "col_title", "fontsize_title",
            "col_border_title", "col_axis", "fontsize", "fontcolor", "lwd",
        }
        assert required.issubset(params.keys())


# ---------------------------------------------------------------------------
# Test: PlotStyle tracks_* fields exist
# ---------------------------------------------------------------------------

class TestPlotStyleTracksFields:

    @pytest.mark.parametrize("name", ["geneview", "nature", "science", "cell"])
    def test_tracks_fields_exist(self, name):
        style = get_style(name)
        assert hasattr(style, "tracks_title_bg")
        assert hasattr(style, "tracks_title_color")
        assert hasattr(style, "tracks_title_fontsize")
        assert hasattr(style, "tracks_title_border")
        assert hasattr(style, "tracks_axis_color")
        assert hasattr(style, "tracks_axis_linewidth")
        assert hasattr(style, "tracks_tick_fontsize")
        assert hasattr(style, "tracks_feature_fontsize")
        assert hasattr(style, "tracks_linewidth")
        assert hasattr(style, "tracks_figsize_width")
        assert hasattr(style, "tracks_height_per_track")

    def test_nature_compact(self):
        nature = get_style("nature")
        default = get_style("geneview")
        # Nature should be more compact
        assert nature.tracks_figsize_width < default.tracks_figsize_width
        assert nature.tracks_feature_fontsize < default.tracks_feature_fontsize
        assert nature.tracks_height_per_track < default.tracks_height_per_track

    def test_journal_styles_white_title_bg(self):
        for name in ["nature", "science", "cell"]:
            style = get_style(name)
            assert style.tracks_title_bg == "white"

    def test_default_style_gray_title_bg(self):
        style = get_style("geneview")
        assert style.tracks_title_bg == "#D3D3D3"


# ---------------------------------------------------------------------------
# Test: GeneRegionTrack with style
# ---------------------------------------------------------------------------

class TestGeneRegionTrackStyle:

    def test_gene_region_with_nature(self, region):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 6,
            "start": [2_000_000, 2_010_000, 2_020_000,
                      2_030_000, 2_035_000, 2_040_000],
            "end": [2_005_000, 2_015_000, 2_025_000,
                    2_032_000, 2_038_000, 2_045_000],
            "strand": ["+"] * 6,
            "feature": ["UTR", "CDS", "CDS", "CDS", "CDS", "UTR"],
            "transcript_id": ["tx1"] * 6,
            "gene_name": ["TestGene"] * 6,
        })
        track = GeneRegionTrack(data)
        ax_track = GenomeAxisTrack()
        axes = plot_tracks([ax_track, track], region=region, style="nature")
        assert len(axes) == 2
        plt.close("all")


# ---------------------------------------------------------------------------
# Test: single-axes mode with style
# ---------------------------------------------------------------------------

class TestSingleAxesMode:

    def test_single_ax_with_style(self, sample_data, region):
        fig, ax = plt.subplots()
        track = DataTrack(sample_data, type="line")
        axes = plot_tracks([track], region=region, ax=ax, style="nature")
        assert len(axes) == 1
        plt.close("all")


# ---------------------------------------------------------------------------
# Test: multi-category colour-blind-safe recolouring (journal styles only)
# ---------------------------------------------------------------------------

class TestPlotStyleCategoricalFields:
    """New multi-category colour slots on PlotStyle."""

    @pytest.mark.parametrize("name", ["geneview", "nature", "science", "cell"])
    def test_fields_exist(self, name):
        style = get_style(name)
        assert hasattr(style, "tracks_categorical_palette")
        assert hasattr(style, "tracks_strand_fwd_color")
        assert hasattr(style, "tracks_strand_rev_color")

    def test_default_style_off(self):
        """Default geneview leaves the categorical slots disabled."""
        style = get_style("geneview")
        assert style.tracks_categorical_palette == []
        assert style.tracks_strand_fwd_color is None
        assert style.tracks_strand_rev_color is None

    @pytest.mark.parametrize("name", ["nature", "science", "cell"])
    def test_journal_styles_populated(self, name):
        style = get_style(name)
        assert style.tracks_categorical_palette  # non-empty
        assert style.tracks_categorical_palette == style.color_palette
        assert style.tracks_strand_fwd_color == "#0072B2"
        assert style.tracks_strand_rev_color == "#D55E00"


class TestPanelLabelStyleFields:
    """Panel-label styling slots on PlotStyle."""

    @pytest.mark.parametrize("name", ["geneview", "nature", "science", "cell"])
    def test_fields_exist(self, name):
        style = get_style(name)
        assert hasattr(style, "panel_label_fontsize")
        assert hasattr(style, "panel_label_fontweight")
        assert hasattr(style, "panel_label_uppercase")

    def test_default_style_lowercase(self):
        style = get_style("geneview")
        assert style.panel_label_uppercase is False
        assert style.panel_label_fontsize == 12.0

    def test_nature_lowercase_8pt(self):
        style = get_style("nature")
        assert style.panel_label_uppercase is False
        assert style.panel_label_fontsize == 8.0

    @pytest.mark.parametrize("name", ["science", "cell"])
    def test_science_cell_uppercase(self, name):
        style = get_style(name)
        assert style.panel_label_uppercase is True
        assert style.panel_label_fontsize == 8.0


class TestAlignmentsStrandColors:
    """AlignmentsTrack forward/reverse strand colours follow the style."""

    def test_journal_strand_pair(self):
        track = AlignmentsTrack(filepath="dummy.bam")
        with use_style("nature"):
            fwd, rev = track._strand_fill_colors()
        assert fwd == "#0072B2"
        assert rev == "#D55E00"

    def test_default_keeps_historical(self):
        track = AlignmentsTrack(filepath="dummy.bam")
        with use_style("geneview"):
            fwd, rev = track._strand_fill_colors()
        assert fwd == "#E89E9D"
        assert rev == "#8C8FCE"

    def test_explicit_colors_win(self):
        track = AlignmentsTrack(
            filepath="dummy.bam",
            fill_reads_fwd="red", fill_reads_rev="lime",
        )
        with use_style("nature"):
            fwd, rev = track._strand_fill_colors()
        assert fwd == "red"
        assert rev == "lime"


class TestDataTrackMultiSeriesColors:
    """DataTrack multi-series colours cycle the journal palette."""

    def _multi_track(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 5,
            "start": np.arange(0, 5000, 1000),
            "end": np.arange(1000, 6000, 1000),
            "a": np.arange(5, dtype=float),
            "b": np.arange(5, dtype=float),
            "c": np.arange(5, dtype=float),
        })
        return DataTrack(data, value_columns=["a", "b", "c"], type="line")

    def test_journal_cycles_palette(self):
        track = self._multi_track()
        pal = get_style("nature").tracks_categorical_palette
        with use_style("nature"):
            colors = track._multi_series_colors("#0080FF")
        assert colors == list(pal[:3])

    def test_default_repeats_single(self):
        track = self._multi_track()
        with use_style("geneview"):
            colors = track._multi_series_colors("#0080FF")
        assert colors == ["#0080FF", "#0080FF", "#0080FF"]

    def test_explicit_list_wins(self):
        track = self._multi_track()
        explicit = ["red", "green", "blue"]
        with use_style("nature"):
            colors = track._multi_series_colors(explicit)
        assert colors == explicit

    def test_single_series_not_recoloured(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 5,
            "start": np.arange(0, 5000, 1000),
            "end": np.arange(1000, 6000, 1000),
            "a": np.arange(5, dtype=float),
        })
        track = DataTrack(data, value_columns=["a"], type="line")
        with use_style("nature"):
            colors = track._multi_series_colors("#0080FF")
        assert colors == ["#0080FF"]


class TestAnnotationCategoricalColors:
    """Unknown annotation feature types use the journal palette."""

    def _unknown_feature_track(self):
        data = pd.DataFrame({
            "chrom": ["chr7"] * 3,
            "start": [2_000_000, 2_010_000, 2_020_000],
            "end": [2_005_000, 2_015_000, 2_025_000],
            "strand": ["+", "-", "+"],
            "feature": ["typeA", "typeB", "typeC"],
        })
        return AnnotationTrack(data)

    def test_nature_uses_palette(self, region):
        import matplotlib.colors as mcolors
        track = self._unknown_feature_track()
        axes = plot_tracks([GenomeAxisTrack(), track], region=region, style="nature")
        pal = get_style("nature").tracks_categorical_palette
        pal_rgba = {tuple(round(v, 3) for v in mcolors.to_rgba(c)) for c in pal}
        seen = set()
        for ax in axes:
            for patch in ax.patches:
                seen.add(tuple(round(v, 3) for v in patch.get_facecolor()))
        assert seen & pal_rgba, "expected at least one feature drawn with the journal palette"
        plt.close("all")

