"""Tests for LolliplotTrack & DandelionTrack (in geneview.genometracks)."""

import pytest
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from geneview.genometracks import (
    LolliplotTrack,
    lolliplot,
    DandelionTrack,
    dandelion_plot,
    GenomicInterval,
    GenomeAxisTrack,
    AnnotationTrack,
    plot_tracks,
)
from geneview.plotstyle import PlotStyle, get_active_style, use_style
import geneview.genometracks._mutation_utils as mutation_utils


# ---------------------------------------------------------------------------
# Test data helpers
# ---------------------------------------------------------------------------

def _make_snp_data():
    return pd.DataFrame({
        "chrom": ["chr1"] * 5,
        "start": [10, 100, 400, 600, 800],
        "end": [11, 101, 401, 601, 801],
        "score": [3, 7, 2, 5, 10],
        "label": ["rs10", "rs100", "rs400", "rs600", "rs800"],
        "fill": ["#D55E00", "#0080FF", "#009E73", "#E69F00", "#CC79A7"],
    })


def _make_feature_data():
    return pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr1"],
        "start": [1, 501, 1001],
        "end": [120, 1000, 1405],
        "name": ["Domain A", "Kinase", "DNA Binding"],
        "fill": ["#FF8833", "#51C6E6", "#DFA32D"],
        "height": [0.06, 0.05, 0.07],
    })


def _make_dense_snp_data():
    """Dense SNP data for dandelion clustering tests."""
    rng = np.random.RandomState(42)
    positions = np.sort(rng.randint(10, 1400, 30))
    return pd.DataFrame({
        "chrom": ["chr1"] * 30,
        "start": positions,
        "score": rng.randint(1, 8, 30),
        "label": [f"var{i}" for i in range(30)],
    })


def _make_region():
    return GenomicInterval("chr1", 0, 1500)


# ---------------------------------------------------------------------------
# Shared mutation utility tests
# ---------------------------------------------------------------------------

class TestMutationUtilities:

    @pytest.mark.parametrize("track_class", [LolliplotTrack, DandelionTrack])
    def test_shared_validation_normalises_without_mutating_input(self, track_class):
        source = pd.DataFrame({"START": ["10"], "SCORE": ["invalid"]})
        track = track_class(source)
        assert list(source.columns) == ["START", "SCORE"]
        assert track.snp_data.loc[0, "start"] == 10
        assert track.snp_data.loc[0, "end"] == 11
        assert track.snp_data.loc[0, "score"] == 1
        assert track.snp_data.loc[0, "chrom"] == "chr1"

    def test_explicit_and_fixed_heights_skip_content_estimation(self):
        def fail_if_called():
            raise AssertionError("content estimator should not be called")

        assert mutation_utils._resolve_track_height(
            2.5, True, fail_if_called,
        ) == 2.5
        assert mutation_utils._resolve_track_height(
            None, False, fail_if_called,
        ) == 3.0
        assert mutation_utils._resolve_track_height(
            None, True, lambda: 2.4,
        ) == pytest.approx(2.0)

    def test_pie_data_accepts_strings_and_preserves_lists(self):
        values, colors = mutation_utils._parse_pie_data(
            "60,40", "#0080FF,#E69F00",
        )
        assert values == [60.0, 40.0]
        assert colors == ["#0080FF", "#E69F00"]
        original_values = [1, 2]
        original_colors = ["red", "blue"]
        values, colors = mutation_utils._parse_pie_data(
            original_values, original_colors,
        )
        assert values is original_values
        assert colors is original_colors

    def test_region_padding_uses_two_percent_on_each_side(self):
        region = mutation_utils._pad_region(GenomicInterval("chr1", 100, 1100))
        assert region == GenomicInterval("chr1", 80, 1120)


# ---------------------------------------------------------------------------
# LolliplotTrack tests
# ---------------------------------------------------------------------------

class TestLolliplotTrack:

    def test_basic_circle(self):
        """Basic circle lolliplot track should render without errors."""
        fig, ax = plt.subplots()
        track = LolliplotTrack(_make_snp_data(), features=_make_feature_data())
        ax.set_xlim(0, 1500)
        track.draw(ax, _make_region())
        assert ax.get_xlim()[0] < ax.get_xlim()[1]

    def test_no_features(self):
        """Track without features should still render."""
        fig, ax = plt.subplots()
        track = LolliplotTrack(_make_snp_data())
        ax.set_xlim(0, 1500)
        track.draw(ax, _make_region())

    def test_pie_type(self):
        track = LolliplotTrack(_make_snp_data(), features=_make_feature_data(), type="pie")
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        track.draw(ax, _make_region())

    def test_pin_type(self):
        track = LolliplotTrack(_make_snp_data(), features=_make_feature_data(), type="pin")
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        track.draw(ax, _make_region())

    def test_flag_type(self):
        track = LolliplotTrack(_make_snp_data(), features=_make_feature_data(), type="flag")
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        track.draw(ax, _make_region())

    def test_invalid_type_raises(self):
        with pytest.raises(ValueError, match="type must be one of"):
            LolliplotTrack(_make_snp_data(), type="invalid")

    def test_custom_region(self):
        """Custom region should override auto-detection."""
        fig, ax = plt.subplots()
        track = LolliplotTrack(_make_snp_data())
        region = GenomicInterval("chr1", 0, 500)
        ax.set_xlim(region.start, region.end)
        track.draw(ax, region)
        xlim = ax.get_xlim()
        assert xlim[0] == 0
        assert xlim[1] == 500

    def test_get_region(self):
        """get_region() should return genomic extent."""
        track = LolliplotTrack(_make_snp_data(), features=_make_feature_data())
        region = track.get_region()
        assert region is not None
        assert region.chrom == "chr1"
        assert region.start <= 10
        assert region.end >= 1405

    def test_into_existing_ax(self):
        """Should draw into a provided axes."""
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1500)
        track = LolliplotTrack(_make_snp_data())
        track.draw(ax, _make_region())

    def test_convenience_function(self):
        """lolliplot() convenience function should work."""
        ax = lolliplot(_make_snp_data(), features=_make_feature_data())
        assert ax is not None

    def test_convenience_with_ax(self):
        """lolliplot() with ax= should draw into provided axes."""
        fig, ax = plt.subplots()
        result_ax = lolliplot(_make_snp_data(), ax=ax)
        assert result_ax is ax

    def test_convenience_with_type(self):
        ax = lolliplot(_make_snp_data(), type="pie")
        assert ax is not None

    def test_missing_start_raises(self):
        bad_df = pd.DataFrame({"chrom": ["chr1"], "pos": [100]})
        with pytest.raises(ValueError, match="missing required columns"):
            LolliplotTrack(bad_df)

    def test_empty_data_in_region(self):
        """Should handle region with no SNPs gracefully."""
        fig, ax = plt.subplots()
        track = LolliplotTrack(_make_snp_data())
        ax.set_xlim(5000, 6000)
        track.draw(ax, GenomicInterval("chr1", 5000, 6000))

    def test_single_snp(self):
        df = pd.DataFrame({"chrom": ["chr1"], "start": [100], "score": [5]})
        fig, ax = plt.subplots()
        track = LolliplotTrack(df)
        ax.set_xlim(0, 200)
        track.draw(ax, GenomicInterval("chr1", 0, 200))

    def test_score_all_ones(self):
        df = _make_snp_data().copy()
        df["score"] = 1
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df).draw(ax, _make_region())

    def test_large_scores_switch_style(self):
        df = pd.DataFrame({
            "chrom": ["chr1"] * 3,
            "start": [100, 200, 300],
            "score": [50, 100, 200],
        })
        fig, ax = plt.subplots(); ax.set_xlim(0, 500)
        LolliplotTrack(df, lollipop_style_switch_limit=10).draw(
            ax, GenomicInterval("chr1", 0, 500)
        )

    def test_cex_scaling(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(_make_snp_data(), cex=2.0).draw(ax, _make_region())

    def test_no_yaxis(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(_make_snp_data(), show_yaxis=False).draw(ax, _make_region())

    def test_label_on_feature(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(
            _make_snp_data(),
            features=_make_feature_data(),
            label_on_feature=True,
        ).draw(ax, _make_region())

    def test_repr(self):
        track = LolliplotTrack(_make_snp_data(), type="pin")
        r = repr(track)
        assert "LolliplotTrack" in r
        assert "pin" in r


# ---------------------------------------------------------------------------
# DandelionTrack tests
# ---------------------------------------------------------------------------

class TestDandelionTrack:

    def test_basic_fan(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(
            _make_dense_snp_data(), features=_make_feature_data(), type="fan"
        ).draw(ax, _make_region())

    def test_circle_type(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(
            _make_dense_snp_data(), features=_make_feature_data(), type="circle"
        ).draw(ax, _make_region())

    def test_pie_type(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(
            _make_dense_snp_data(), features=_make_feature_data(), type="pie"
        ).draw(ax, _make_region())

    def test_pin_type(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(
            _make_dense_snp_data(), features=_make_feature_data(), type="pin"
        ).draw(ax, _make_region())

    def test_invalid_type_raises(self):
        with pytest.raises(ValueError, match="type must be one of"):
            DandelionTrack(_make_dense_snp_data(), type="invalid")

    def test_no_features(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(_make_dense_snp_data()).draw(ax, _make_region())

    def test_get_region(self):
        track = DandelionTrack(_make_dense_snp_data(), features=_make_feature_data())
        region = track.get_region()
        assert region is not None
        assert region.chrom == "chr1"

    def test_custom_maxgaps(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(_make_dense_snp_data(), maxgaps=0.01).draw(ax, _make_region())
        plt.close("all")
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(_make_dense_snp_data(), maxgaps=0.5).draw(ax, _make_region())

    def test_custom_height_method(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(
            _make_dense_snp_data(),
            height_method=lambda scores: sum(scores),
        ).draw(ax, _make_region())

    def test_custom_region(self):
        fig, ax = plt.subplots()
        region = GenomicInterval("chr1", 0, 500)
        ax.set_xlim(region.start, region.end)
        DandelionTrack(_make_dense_snp_data()).draw(ax, region)
        xlim = ax.get_xlim()
        assert xlim[0] == 0
        assert xlim[1] == 500

    def test_convenience_function(self):
        ax = dandelion_plot(
            _make_dense_snp_data(), features=_make_feature_data()
        )
        assert ax is not None

    def test_convenience_with_ax(self):
        fig, ax = plt.subplots()
        result_ax = dandelion_plot(_make_dense_snp_data(), ax=ax)
        assert result_ax is ax

    def test_convenience_with_type(self):
        ax = dandelion_plot(_make_dense_snp_data(), type="circle")
        assert ax is not None

    def test_empty_data_in_region(self):
        fig, ax = plt.subplots(); ax.set_xlim(50000, 60000)
        DandelionTrack(_make_dense_snp_data()).draw(
            ax, GenomicInterval("chr1", 50000, 60000)
        )

    def test_single_snp(self):
        df = pd.DataFrame({"chrom": ["chr1"], "start": [100], "score": [5]})
        fig, ax = plt.subplots(); ax.set_xlim(0, 200)
        DandelionTrack(df).draw(ax, GenomicInterval("chr1", 0, 200))

    def test_two_snps_one_cluster(self):
        df = pd.DataFrame({
            "chrom": ["chr1", "chr1"],
            "start": [100, 105],
            "score": [3, 7],
        })
        fig, ax = plt.subplots(); ax.set_xlim(0, 300)
        DandelionTrack(df, maxgaps=0.1).draw(ax, GenomicInterval("chr1", 0, 300))

    def test_show_yaxis(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(_make_dense_snp_data(), show_yaxis=True).draw(ax, _make_region())

    def test_cex_scaling(self):
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(_make_dense_snp_data(), cex=1.5).draw(ax, _make_region())

    def test_repr(self):
        track = DandelionTrack(_make_dense_snp_data(), type="pin")
        r = repr(track)
        assert "DandelionTrack" in r
        assert "pin" in r


# ---------------------------------------------------------------------------
# Feature drawing tests (shared utility)
# ---------------------------------------------------------------------------

class TestFeatures:

    def test_draw_features_basic(self):
        from geneview.genometracks._mutation_features import draw_features
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1500)
        ax.set_ylim(0, 1)
        h = draw_features(ax, _make_feature_data(), 0, 1500)
        assert h > 0

    def test_draw_features_none(self):
        from geneview.genometracks._mutation_features import draw_features
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1500)
        ax.set_ylim(0, 1)
        h = draw_features(ax, None, 0, 1500)
        assert h > 0

    def test_draw_features_empty(self):
        from geneview.genometracks._mutation_features import draw_features
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1500)
        ax.set_ylim(0, 1)
        empty = pd.DataFrame({"start": [], "end": []})
        h = draw_features(ax, empty, 0, 1500)
        assert h > 0


# ---------------------------------------------------------------------------
# Shape drawing tests
# ---------------------------------------------------------------------------

class TestShapes:

    def test_draw_circle(self):
        from geneview.genometracks._mutation_shapes import draw_circle
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1000)
        ax.set_ylim(0, 1)
        fig.canvas.draw()
        draw_circle(ax, 500, 0.5, 0.02, facecolor="red")

    def test_draw_pie(self):
        from geneview.genometracks._mutation_shapes import draw_pie
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1000)
        ax.set_ylim(0, 1)
        fig.canvas.draw()
        draw_pie(ax, 500, 0.5, 0.02, [3, 7], ["red", "blue"])

    def test_draw_fan(self):
        from geneview.genometracks._mutation_shapes import draw_fan
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1000)
        ax.set_ylim(0, 1)
        fig.canvas.draw()
        draw_fan(ax, 500, 0.5, 0.02, 0.7, "green")

    def test_draw_flag(self):
        from geneview.genometracks._mutation_shapes import draw_flag
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1000)
        ax.set_ylim(0, 1)
        fig.canvas.draw()
        draw_flag(ax, 500, 0.5, 0.02, "orange")

    def test_draw_stem(self):
        from geneview.genometracks._mutation_shapes import draw_stem
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1000)
        ax.set_ylim(0, 1)
        draw_stem(ax, 500, 0.1, 0.8)


# ---------------------------------------------------------------------------
# Track integration tests (composed with other tracks via plot_tracks)
# ---------------------------------------------------------------------------

class TestTrackIntegration:

    def test_lollipop_with_genome_axis(self):
        """LolliplotTrack composed with GenomeAxisTrack in plot_tracks."""
        region = GenomicInterval("chr1", 0, 1500)
        tracks = [
            GenomeAxisTrack(),
            LolliplotTrack(_make_snp_data(), features=_make_feature_data()),
        ]
        axes = plot_tracks(tracks, region=region)
        assert len(axes) == 2

    def test_lollipop_with_annotation_track(self):
        """LolliplotTrack composed with AnnotationTrack."""
        region = GenomicInterval("chr1", 0, 1500)
        ann_data = _make_feature_data().copy()
        tracks = [
            AnnotationTrack(ann_data, name="Domains"),
            LolliplotTrack(_make_snp_data(), features=_make_feature_data()),
        ]
        axes = plot_tracks(tracks, region=region)
        assert len(axes) == 2

    def test_dandelion_with_genome_axis(self):
        """DandelionTrack composed with GenomeAxisTrack."""
        region = GenomicInterval("chr1", 0, 1500)
        tracks = [
            GenomeAxisTrack(),
            DandelionTrack(_make_dense_snp_data(), features=_make_feature_data()),
        ]
        axes = plot_tracks(tracks, region=region)
        assert len(axes) == 2

    def test_lollipop_and_dandelion_together(self):
        """Both mutation tracks in the same plot_tracks call."""
        region = GenomicInterval("chr1", 0, 1500)
        tracks = [
            LolliplotTrack(_make_snp_data(), features=_make_feature_data()),
            DandelionTrack(_make_dense_snp_data(), features=_make_feature_data()),
        ]
        axes = plot_tracks(tracks, region=region)
        assert len(axes) == 2

    def test_three_tracks_together(self):
        """GenomeAxisTrack + AnnotationTrack + LolliplotTrack."""
        region = GenomicInterval("chr1", 0, 1500)
        ann_data = _make_feature_data().copy()
        tracks = [
            GenomeAxisTrack(),
            AnnotationTrack(ann_data, name="Domains"),
            LolliplotTrack(_make_snp_data(), features=_make_feature_data()),
        ]
        axes = plot_tracks(tracks, region=region)
        assert len(axes) == 3

    def test_auto_region_from_track(self):
        """plot_tracks should auto-derive region from LolliplotTrack."""
        track = LolliplotTrack(_make_snp_data(), features=_make_feature_data())
        axes = plot_tracks([track])
        assert len(axes) == 1


# ---------------------------------------------------------------------------
# Per-SNP property tests
# ---------------------------------------------------------------------------

class TestPerSNPProperties:

    def test_per_snp_cex(self):
        """Per-SNP cex column should override global cex."""
        df = _make_snp_data().copy()
        df["cex"] = [0.5, 1.0, 1.5, 2.0, 0.8]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_per_snp_node_label(self):
        """node_label column should render text inside shapes."""
        df = _make_snp_data().copy()
        df["node_label"] = ["A", "B", "C", "D", "E"]
        df["node_label_color"] = "white"
        df["node_label_size"] = 5
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_per_snp_label_rotation(self):
        """label_rotation column should rotate external labels."""
        df = _make_snp_data().copy()
        df["label_rotation"] = [0, 45, 90, 135, 180]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_per_snp_label_color(self):
        """label_color column should set external label colour."""
        df = _make_snp_data().copy()
        df["label_color"] = ["red", "blue", "green", "orange", "purple"]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_per_snp_dashline_col(self):
        """dashline_col column should set guide line colour per SNP."""
        df = _make_snp_data().copy()
        df["score"] = [50, 100, 30, 80, 120]  # large to force non-tanghulu
        df["dashline_col"] = ["red", "blue", "green", "orange", "purple"]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_nan_cex_falls_back(self):
        """NaN cex should fall back to global default."""
        df = _make_snp_data().copy()
        df["cex"] = [1.0, np.nan, 1.5, np.nan, 0.8]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(), cex=1.2).draw(
            ax, _make_region())


# ---------------------------------------------------------------------------
# Caterpillar layout tests
# ---------------------------------------------------------------------------

class TestCaterpillarLayout:

    def test_caterpillar_basic(self):
        """side column should place SNPs above and below."""
        df = _make_snp_data().copy()
        df["side"] = ["top", "bottom", "top", "bottom", "top"]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_caterpillar_all_top(self):
        """All side=top should behave normally."""
        df = _make_snp_data().copy()
        df["side"] = "top"
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_caterpillar_all_bottom(self):
        """All side=bottom should draw below baseline."""
        df = _make_snp_data().copy()
        df["side"] = "bottom"
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_caterpillar_with_scores(self):
        """Caterpillar with integer scores (Tanghulu mode)."""
        df = _make_snp_data().copy()
        df["score"] = [2, 3, 1, 4, 2]
        df["side"] = ["top", "bottom", "top", "bottom", "top"]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())


# ---------------------------------------------------------------------------
# Tanghulu multi-shape tests
# ---------------------------------------------------------------------------

class TestTanghuluMultiShape:

    def test_list_valued_fill(self):
        """List-valued fill should alternate colours in stacked circles."""
        df = pd.DataFrame({
            "chrom": ["chr1"] * 3,
            "start": [100, 200, 300],
            "score": [3, 2, 4],
            "fill": [["#FF0000", "#0000FF"], ["#00FF00", "#FFFF00"],
                     ["#FF00FF", "#00FFFF"]],
        })
        fig, ax = plt.subplots(); ax.set_xlim(0, 500)
        LolliplotTrack(df).draw(ax, GenomicInterval("chr1", 0, 500))

    def test_list_valued_shape(self):
        """List-valued shape should alternate shapes in stacked circles."""
        df = pd.DataFrame({
            "chrom": ["chr1"] * 2,
            "start": [100, 300],
            "score": [3, 2],
            "shape": [["circle", "square", "diamond"],
                      ["triangle_point_up", "circle"]],
        })
        fig, ax = plt.subplots(); ax.set_xlim(0, 500)
        LolliplotTrack(df).draw(ax, GenomicInterval("chr1", 0, 500))


# ---------------------------------------------------------------------------
# Legend tests
# ---------------------------------------------------------------------------

class TestLegend:

    def test_legend_basic(self):
        """Basic legend with labels and fill."""
        df = _make_snp_data().copy()
        legend = {"labels": ["WT", "MUT"], "fill": ["#87CEFA", "#98CE31"]}
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(),
                       legend=legend).draw(ax, _make_region())

    def test_legend_with_ncol(self):
        """Legend with ncol parameter."""
        df = _make_snp_data().copy()
        legend = {"labels": ["A", "B", "C"], "fill": ["red", "blue", "green"],
                  "ncol": 3}
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(),
                       legend=legend).draw(ax, _make_region())

    def test_legend_empty(self):
        """Empty legend dict should not error."""
        df = _make_snp_data().copy()
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(),
                       legend={}).draw(ax, _make_region())

    def test_legend_via_lolliplot(self):
        """Legend parameter passed through lolliplot()."""
        legend = {"labels": ["X"], "fill": ["#FF0000"]}
        ax = lolliplot(_make_snp_data(), features=_make_feature_data(),
                       legend=legend)
        assert ax is not None


# ---------------------------------------------------------------------------
# Jitter, yaxis, ylab tests
# ---------------------------------------------------------------------------

class TestJitterYaxisYlab:

    def test_jitter_label(self):
        """jitter='label' should align labels at top with anti-overlap."""
        df = _make_snp_data().copy()
        df["score"] = [2, 3, 1, 4, 2]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(),
                       jitter="label").draw(ax, _make_region())

    def test_jitter_label_close_positions(self):
        """Close SNPs should be staggered to different rows."""
        df = pd.DataFrame({
            "chrom": ["chr1"] * 5,
            "start": [100, 101, 102, 500, 501],
            "score": [2, 3, 1, 2, 4],
            "label": ["a", "b", "c", "d", "e"],
        })
        fig, ax = plt.subplots(); ax.set_xlim(0, 700)
        LolliplotTrack(df, jitter="label").draw(
            ax, GenomicInterval("chr1", 0, 700))

    def test_jitter_label_with_per_snp_rotation(self):
        """jitter='label' with custom per-SNP label rotation."""
        df = _make_snp_data().copy()
        df["score"] = [2, 3, 1, 4, 2]
        df["label_rotation"] = [0, 45, 90, 45, 0]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(),
                       jitter="label").draw(ax, _make_region())

    def test_jitter_label_with_per_snp_dashline(self):
        """jitter='label' with per-SNP dashline_col for connector lines."""
        df = _make_snp_data().copy()
        df["score"] = [2, 3, 1, 4, 2]
        df["dashline_col"] = ["red", "blue", "green", "orange", "purple"]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(),
                       jitter="label").draw(ax, _make_region())

    def test_custom_yaxis(self):
        """Custom yaxis list should set tick positions."""
        df = _make_snp_data().copy()
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(),
                       yaxis=[0, 5, 10]).draw(ax, _make_region())

    def test_ylab(self):
        """ylab parameter should draw y-axis label."""
        df = _make_snp_data().copy()
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(),
                       ylab="# evidences").draw(ax, _make_region())

    def test_yaxis_and_ylab_combined(self):
        """yaxis + ylab together."""
        df = _make_snp_data().copy()
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data(),
                       yaxis=[0, 5, 10], ylab="Count").draw(ax, _make_region())


# ---------------------------------------------------------------------------
# pie.stack type tests
# ---------------------------------------------------------------------------

class TestPieStack:

    def test_pie_stack_basic(self):
        """pie.stack type should render stacked pies."""
        df = pd.DataFrame({
            "chrom": ["chr1"] * 4,
            "start": [100, 100, 300, 300],
            "score": [1, 1, 1, 1],
            "pie_values": [[3, 7], [5, 5], [2, 8], [6, 4]],
            "pie_colors": [["#0080FF", "#E69F00"]] * 4,
            "stack_factor": [1, 2, 1, 2],
        })
        fig, ax = plt.subplots(); ax.set_xlim(0, 500)
        LolliplotTrack(df, type="pie.stack").draw(
            ax, GenomicInterval("chr1", 0, 500))

    def test_pie_stack_single_position(self):
        """pie.stack with all SNPs at same position."""
        df = pd.DataFrame({
            "chrom": ["chr1"] * 3,
            "start": [100, 100, 100],
            "score": [1, 1, 1],
            "pie_values": [[3, 7], [5, 5], [2, 8]],
            "pie_colors": [["red", "blue"]] * 3,
        })
        fig, ax = plt.subplots(); ax.set_xlim(0, 300)
        LolliplotTrack(df, type="pie.stack").draw(
            ax, GenomicInterval("chr1", 0, 300))


# ---------------------------------------------------------------------------
# Rescale tests
# ---------------------------------------------------------------------------

class TestRescale:

    def test_rescale_basic(self):
        """rescale parameter should remap coordinates."""
        df = pd.DataFrame({
            "chrom": ["chr1"] * 3,
            "start": [100, 500, 900],
            "score": [3, 5, 2],
        })
        rescale_map = [(0, 1000, 0, 500)]
        fig, ax = plt.subplots(); ax.set_xlim(0, 600)
        LolliplotTrack(df, rescale=rescale_map).draw(
            ax, GenomicInterval("chr1", 0, 600))

    def test_rescale_position_function(self):
        """rescale_position should remap correctly."""
        from geneview.genometracks._mutation_features import rescale_position
        rmap = [(0, 100, 0, 50), (200, 300, 100, 150)]
        assert rescale_position(50, rmap) == 25.0
        assert rescale_position(250, rmap) == 125.0
        # Outside all ranges
        assert rescale_position(150, rmap) == 150

    def test_rescale_none(self):
        """rescale=None should be identity."""
        from geneview.genometracks._mutation_features import rescale_position
        assert rescale_position(42, None) == 42


# ---------------------------------------------------------------------------
# Multi-layer features tests
# ---------------------------------------------------------------------------

class TestMultiLayerFeatures:

    def test_multi_layer_features(self):
        """feature_layer_id should stack features on separate baselines."""
        feats = pd.DataFrame({
            "chrom": ["chr1"] * 4,
            "start": [1, 501, 1, 501],
            "end": [120, 900, 120, 900],
            "name": ["A1", "A2", "B1", "B2"],
            "feature_layer_id": [1, 1, 2, 2],
        })
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500); ax.set_ylim(0, 1)
        from geneview.genometracks._mutation_features import draw_features
        h = draw_features(ax, feats, 0, 1500)
        assert h > 0

    def test_multi_layer_with_lolliplot(self):
        """Multi-layer features via LolliplotTrack."""
        feats = _make_feature_data().copy()
        feats["feature_layer_id"] = [1, 1, 2]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(_make_snp_data(), features=feats).draw(ax, _make_region())


# ---------------------------------------------------------------------------
# New shapes tests
# ---------------------------------------------------------------------------

class TestNewShapes:

    def test_square_shape(self):
        """shape='square' should render squares."""
        df = _make_snp_data().copy()
        df["shape"] = "square"
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_diamond_shape(self):
        """shape='diamond' should render diamonds."""
        df = _make_snp_data().copy()
        df["shape"] = "diamond"
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_triangle_up_shape(self):
        df = _make_snp_data().copy()
        df["shape"] = "triangle_point_up"
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_triangle_down_shape(self):
        df = _make_snp_data().copy()
        df["shape"] = "triangle_point_down"
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_per_snp_shape(self):
        """Different shapes per SNP."""
        df = _make_snp_data().copy()
        df["shape"] = ["circle", "square", "diamond",
                       "triangle_point_up", "triangle_point_down"]
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_draw_shape_dispatcher(self):
        """draw_shape dispatcher should call correct functions."""
        from geneview.genometracks._mutation_shapes import draw_shape
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1000); ax.set_ylim(0, 1)
        fig.canvas.draw()
        for name in ["circle", "square", "diamond",
                     "triangle_point_up", "triangle_point_down"]:
            draw_shape(ax, name, 500, 0.5, 0.02, facecolor="red")

    def test_draw_node_label(self):
        """draw_node_label should render text."""
        from geneview.genometracks._mutation_shapes import draw_node_label
        fig, ax = plt.subplots()
        ax.set_xlim(0, 1000); ax.set_ylim(0, 1)
        draw_node_label(ax, 500, 0.5, 0.02, "X", color="white", fontsize=6)


# ---------------------------------------------------------------------------
# DandelionTrack new feature tests
# ---------------------------------------------------------------------------

class TestDandelionNewFeatures:

    def test_dandelion_rescale(self):
        """DandelionTrack with rescale parameter."""
        rmap = [(0, 1500, 0, 750)]
        fig, ax = plt.subplots(); ax.set_xlim(0, 800)
        DandelionTrack(
            _make_dense_snp_data(), features=_make_feature_data(),
            rescale=rmap,
        ).draw(ax, GenomicInterval("chr1", 0, 800))

    def test_dandelion_per_snp_cex(self):
        """DandelionTrack with per-SNP cex."""
        df = _make_dense_snp_data().copy()
        df["cex"] = np.random.uniform(0.5, 2.0, len(df))
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_dandelion_per_snp_label_rotation(self):
        """DandelionTrack with per-SNP label_rotation."""
        df = _make_dense_snp_data().copy()
        df["label_rotation"] = 45
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(df, features=_make_feature_data()).draw(ax, _make_region())

    def test_dandelion_per_snp_dashline_col(self):
        """DandelionTrack with per-SNP dashline_col."""
        df = _make_dense_snp_data().copy()
        df["dashline_col"] = "red"
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        DandelionTrack(df, features=_make_feature_data()).draw(ax, _make_region())


# ---------------------------------------------------------------------------
# trackViewer-style node de-overlap tests
# ---------------------------------------------------------------------------

from geneview.genometracks._lollipop_track import _spread_x_positions


def _make_close_snp_data():
    """SNPs with tight clusters that must be spread apart to stay legible."""
    positions = [10, 100, 105, 108, 400, 410, 420, 600, 1400, 1402]
    return pd.DataFrame({
        "chrom": ["chr1"] * len(positions),
        "start": positions,
        "label": [f"snp{p}" for p in positions],
    })


class TestSpreadXPositions:
    """Unit tests for the ``_spread_x_positions`` de-overlap helper."""

    def test_empty_input(self):
        out = _spread_x_positions(np.array([]), 40.0, 0.0, 1000.0)
        assert len(out) == 0

    def test_single_position_unchanged(self):
        out = _spread_x_positions(np.array([500.0]), 40.0, 0.0, 1000.0)
        assert out[0] == pytest.approx(500.0)

    def test_distant_positions_unchanged(self):
        pos = np.array([100.0, 400.0, 900.0])
        out = _spread_x_positions(pos, 40.0, 0.0, 1000.0)
        np.testing.assert_allclose(out, pos)

    def test_close_cluster_spread_to_min_gap(self):
        pos = np.array([100.0, 105.0, 108.0])
        min_gap = 40.0
        out = _spread_x_positions(pos, min_gap, 0.0, 1000.0)
        diffs = np.diff(np.sort(out))
        assert np.all(diffs >= min_gap - 1e-6)

    def test_cluster_recentred_on_centroid(self):
        pos = np.array([100.0, 105.0, 108.0])
        out = _spread_x_positions(pos, 40.0, 0.0, 1000.0)
        assert out.mean() == pytest.approx(pos.mean(), abs=1e-6)

    def test_input_order_preserved(self):
        pos = np.array([108.0, 100.0, 105.0])  # deliberately unsorted
        out = _spread_x_positions(pos, 40.0, 0.0, 1000.0)
        assert np.argmin(out) == np.argmin(pos)
        assert np.argmax(out) == np.argmax(pos)

    def test_clamp_to_lower_bound(self):
        pos = np.array([5.0, 8.0, 11.0])
        out = _spread_x_positions(pos, 40.0, 0.0, 1000.0)
        assert out.min() >= 0.0 - 1e-6

    def test_clamp_to_upper_bound(self):
        pos = np.array([990.0, 993.0, 996.0])
        out = _spread_x_positions(pos, 40.0, 0.0, 1000.0)
        assert out.max() <= 1000.0 + 1e-6

    def test_zero_min_gap_is_noop(self):
        pos = np.array([100.0, 105.0])
        out = _spread_x_positions(pos, 0.0, 0.0, 1000.0)
        np.testing.assert_allclose(out, pos)


class TestDrawTimeXlim:
    """Regression: tracks must fix xlim at draw time so geometry-dependent
    de-overlap / node radii use the true region width instead of the default
    (0, 1) autoscale limits (root cause of the missing de-overlap bug)."""

    def test_lolliplot_sets_xlim_without_presetting(self):
        fig, ax = plt.subplots()  # note: xlim NOT pre-set
        region = _make_region()
        LolliplotTrack(_make_snp_data(),
                       features=_make_feature_data()).draw(ax, region)
        assert ax.get_xlim() == (region.start, region.end)

    def test_dandelion_sets_xlim_without_presetting(self):
        fig, ax = plt.subplots()  # note: xlim NOT pre-set
        region = _make_region()
        DandelionTrack(_make_dense_snp_data(),
                       features=_make_feature_data()).draw(ax, region)
        assert ax.get_xlim() == (region.start, region.end)

    def test_lolliplot_via_plot_tracks_close_cluster(self):
        """Close clusters must render without error via the plot_tracks path."""
        ax = lolliplot(_make_close_snp_data(),
                       features=_make_feature_data(), figsize=(12, 4))
        lo, hi = ax.get_xlim()
        assert hi > lo
        plt.close("all")


class TestNodeDeoverlapRendering:
    """Node de-overlap should apply across all lollipop shape types."""

    @pytest.mark.parametrize("shape_type", ["circle", "pie", "pin", "flag"])
    def test_close_cluster_all_types(self, shape_type):
        df = _make_close_snp_data().copy()
        if shape_type == "pie":
            df["pie_values"] = [[60, 40]] * len(df)
            df["pie_colors"] = [["#87CEFA", "#98CE31"]] * len(df)
        fig, ax = plt.subplots(figsize=(12, 4))
        LolliplotTrack(df, features=_make_feature_data(),
                       type=shape_type).draw(ax, _make_region())
        plt.close("all")

    def test_pie_stack_skips_spreading(self):
        """pie.stack intentionally stacks multiple pies at one position."""
        df = _make_close_snp_data().copy()
        df["pie_values"] = [[60, 40]] * len(df)
        df["pie_colors"] = [["#87CEFA", "#98CE31"]] * len(df)
        fig, ax = plt.subplots(figsize=(12, 4))
        LolliplotTrack(df, features=_make_feature_data(),
                       type="pie.stack").draw(ax, _make_region())
        plt.close("all")


class TestCaterpillarLabelPlacement:
    """Caterpillar bottom-side labels must grow downward (va='top'), clear of
    the nodes, rather than upward into them (va='bottom')."""

    def test_bottom_labels_use_top_valignment(self):
        df = _make_snp_data().copy()
        df["side"] = "bottom"
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())
        vas = [t.get_va() for t in ax.texts if t.get_text().startswith("rs")]
        assert vas and all(v == "top" for v in vas)

    def test_top_labels_use_bottom_valignment(self):
        df = _make_snp_data().copy()
        df["side"] = "top"
        fig, ax = plt.subplots(); ax.set_xlim(0, 1500)
        LolliplotTrack(df, features=_make_feature_data()).draw(ax, _make_region())
        vas = [t.get_va() for t in ax.texts if t.get_text().startswith("rs")]
        assert vas and all(v == "bottom" for v in vas)


class TestMutationStyleIsolation:

    @pytest.mark.parametrize("plot_kind", ["lolliplot", "dandelion"])
    def test_standalone_style_object_and_global_state_restored(self, plot_kind):
        custom = PlotStyle(name="mutation_object_test", tracks_linewidth=2.75)
        plot_func = lolliplot if plot_kind == "lolliplot" else dandelion_plot
        active_before = get_active_style()
        rc_before = matplotlib.rcParams.copy()
        fig, ax = plt.subplots()
        result = plot_func(
            _make_snp_data(), features=_make_feature_data(),
            ax=ax, style=custom,
        )
        assert result is ax
        assert any(
            np.isclose(line.get_linewidth(), 2.75) for line in ax.lines
        )
        assert get_active_style() is active_before
        assert matplotlib.rcParams["axes.titlesize"] == rc_before["axes.titlesize"]
        plt.close("all")

    @pytest.mark.parametrize("track_class", [LolliplotTrack, DandelionTrack])
    def test_direct_draw_uses_scoped_active_style(self, track_class):
        custom = PlotStyle(name="mutation_scoped_test", tracks_linewidth=2.5)
        track = track_class(_make_snp_data(), features=_make_feature_data())
        fig, ax = plt.subplots()
        with use_style(custom):
            track.draw(ax, _make_region())
        assert track._vis["stem_lw"] == 2.5
        plt.close("all")

    def test_legacy_per_track_style_remains_compatible(self):
        custom = PlotStyle(name="mutation_legacy_test", tracks_linewidth=3.0)
        track = LolliplotTrack(_make_snp_data(), features=_make_feature_data())
        track._gv_style = custom
        fig, ax = plt.subplots()
        with use_style("nature"):
            track.draw(ax, _make_region())
        assert track._vis["stem_lw"] == 3.0
        plt.close("all")

    @pytest.mark.parametrize("track_class", [LolliplotTrack, DandelionTrack])
    def test_plot_tracks_restores_mutation_visual_state(self, track_class):
        track = track_class(_make_snp_data(), features=_make_feature_data())
        old_vis = {"stem_lw": 99}
        track._vis = old_vis
        plot_tracks([track], region=_make_region(), style="nature")
        assert track._vis is old_vis
        assert not hasattr(track, "_gv_style")
        plt.close("all")

    def test_standalone_exception_restores_style_context(self, monkeypatch):
        custom = PlotStyle(name="mutation_exception_test")
        active_before = get_active_style()
        rc_before = matplotlib.rcParams.copy()

        def fail_draw(self, ax, region):
            raise RuntimeError("mutation draw failed")

        monkeypatch.setattr(LolliplotTrack, "draw", fail_draw)
        fig, ax = plt.subplots()
        with pytest.raises(RuntimeError, match="mutation draw failed"):
            lolliplot(_make_snp_data(), ax=ax, style=custom)
        assert get_active_style() is active_before
        assert matplotlib.rcParams["axes.titlesize"] == rc_before["axes.titlesize"]
        plt.close("all")
