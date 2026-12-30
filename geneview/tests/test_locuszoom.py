"""Tests for LocusZoom-style regional association plots."""

import matplotlib
matplotlib.use("Agg")
from matplotlib.colors import to_rgba
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import geneview
from geneview.genometracks import GenomicInterval
from geneview.gwas import locuszoomplot
from geneview.gwas._locuszoom import LD_BIN_COLORS


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def _associations():
    return pd.DataFrame({
        "#CHROM": ["chr1"] * 7,
        "POS": [1_000_000 + i * 100 for i in range(7)],
        "P": [0.01, 0.001, 1e-4, 1e-12, 1e-5, 0.02, 0.1],
        "ID": ["rs0", "rs1", "rs2", "rsLead", "rs4", "rs5", "rs6"],
        "R2": [0.1, 0.2, 0.4, 1.0, 0.8, np.nan, 0.6],
    })


def _region():
    return GenomicInterval("chr1", 999_950, 1_000_650)


def _genes():
    return pd.DataFrame({
        "chrom": ["chr1"] * 6,
        "start": [1_000_000, 1_000_150, 1_000_300, 1_000_050, 1_000_250, 1_000_450],
        "end": [1_000_050, 1_000_200, 1_000_400, 1_000_100, 1_000_300, 1_000_550],
        "strand": ["+", "+", "+", "-", "-", "-"],
        "feature": ["CDS"] * 6,
        "transcript_id": ["tx1"] * 3 + ["tx2"] * 3,
        "gene_id": ["gene1"] * 3 + ["gene2"] * 3,
        "gene_name": ["GENEA"] * 3 + ["GENEB"] * 3,
    })


def _collections_by_position(ax):
    return {
        float(collection.get_offsets()[0, 0]): collection
        for collection in ax.collections
        if len(collection.get_offsets()) == 1
    }


def test_public_exports_ld_bins_and_lead_encoding():
    assert geneview.locuszoomplot is locuszoomplot
    data = _associations()
    original = data.copy()

    axes = locuszoomplot(data, ld="R2", region=_region())

    assert len(axes) == 1
    ax = axes[0]
    assert ax.get_xlim() == pytest.approx((_region().start, _region().end))
    assert ax.get_xlabel() == "Chromosome chr1 position (Mb)"
    assert ax.get_ylabel() == r"$-\log_{10}(P)$"
    assert [text.get_text() for text in ax.texts] == ["rsLead"]

    by_position = _collections_by_position(ax)
    expected_colors = {
        1_000_000: LD_BIN_COLORS[0],
        1_000_100: LD_BIN_COLORS[1],
        1_000_200: LD_BIN_COLORS[2],
        1_000_300: "#6A3D9A",
        1_000_400: LD_BIN_COLORS[4],
        1_000_500: "#BDBDBD",
        1_000_600: LD_BIN_COLORS[3],
    }
    for position, expected_color in expected_colors.items():
        collection = by_position[position]
        expected_alpha = 1.0 if position == 1_000_300 else 0.85
        assert to_rgba(collection.get_facecolors()[0]) == to_rgba(
            expected_color, expected_alpha,
        )
        expected_score = -np.log10(data.loc[data["POS"] == position, "P"].iloc[0])
        assert collection.get_offsets()[0, 1] == pytest.approx(expected_score)

    legend_labels = [text.get_text() for text in ax.get_legend().get_texts()]
    assert legend_labels == [
        "Lead variant", "0.8–1.0", "0.6–0.8", "0.4–0.6",
        "0.2–0.4", "0.0–0.2", "LD unavailable",
    ]
    ax.figure.canvas.draw()
    assert_frame_equal(data, original)


def test_custom_columns_explicit_lead_and_fallback_labels():
    data = _associations().rename(columns={
        "#CHROM": "chromosome", "POS": "bp", "P": "pvalue", "ID": "variant",
    })
    ax = locuszoomplot(
        data, chrom="chromosome", pos="bp", pv="pvalue", snp="variant",
        lead_snp="rs1", annotate_lead=True, legend=False,
        genomewideline=None,
    )[0]
    lead = _collections_by_position(ax)[1_000_100]
    assert lead.get_offsets()[0, 1] == pytest.approx(3)
    assert [text.get_text() for text in ax.texts] == ["rs1"]

    without_ids = data.drop(columns="variant")
    ax = locuszoomplot(without_ids, chrom="chromosome", pos="bp", pv="pvalue",
                       genomewideline=None)[0]
    assert [text.get_text() for text in ax.texts] == ["chr1:1000300"]


def test_zero_pvalue_is_finite_and_thresholds_are_included():
    data = _associations().iloc[:2].copy()
    data["P"] = [0.0, 1.0]
    ax = locuszoomplot(data, suggestiveline=1e-5, genomewideline=5e-8)[0]

    assert np.isfinite(ax.collections[-1].get_offsets()).all()
    assert ax.collections[-1].get_offsets()[0, 1] == pytest.approx(
        -np.log10(np.finfo(float).tiny)
    )
    assert len(ax.lines) == 2
    assert ax.get_ylim()[1] > -np.log10(np.finfo(float).tiny)


def test_no_ld_uses_single_colour_and_optional_legend():
    ax = locuszoomplot(
        _associations(), legend=False, color="black", genomewideline=None,
        s=31, alpha=0.5, linewidths=0,
    )[0]
    assert ax.get_legend() is None
    for collection in ax.collections[:-1]:
        assert to_rgba(collection.get_facecolors()[0]) == to_rgba("black", 0.5)
        assert collection.get_sizes()[0] == pytest.approx(31)


def test_gene_panel_reuses_track_and_shares_coordinates():
    axes = locuszoomplot(
        _associations(), ld="R2", region=_region(), genes=_genes(), style="nature",
    )

    assert len(axes) == 2
    ax, gene_ax = axes
    assert ax.figure is gene_ax.figure
    assert ax.get_shared_x_axes().joined(ax, gene_ax)
    assert gene_ax.get_xlim() == pytest.approx(ax.get_xlim())
    assert gene_ax.axison
    assert len(gene_ax.patches) > 0
    assert len(gene_ax.get_yticks()) == 0
    assert gene_ax.get_xlabel() == "Chromosome chr1 position (Mb)"
    assert not ax.spines["top"].get_visible()
    assert not ax.spines["right"].get_visible()
    ax.figure.canvas.draw()


def test_gene_body_controls_preserve_locuszoom_label_defaults():
    baseline_axes = locuszoomplot(
        _associations(), region=_region(), genes=_genes(), genomewideline=None,
    )
    baseline_gene_ax = baseline_axes[1]
    baseline_height = max(
        patch.get_height() if hasattr(patch, "get_height")
        else np.ptp(patch.get_xy()[:, 1])
        for patch in baseline_gene_ax.patches
    )
    plt.close("all")

    options = {"display_params": {"gene_body_scale": 0.4, "height_utr": 0.3}}
    axes = locuszoomplot(
        _associations(), region=_region(), genes=_genes(), genomewideline=None,
        gene_track_kws=options,
    )
    gene_ax = axes[1]
    scaled_height = max(
        patch.get_height() if hasattr(patch, "get_height")
        else np.ptp(patch.get_xy()[:, 1])
        for patch in gene_ax.patches
    )
    assert scaled_height == pytest.approx(baseline_height * 0.4)
    labels = [text for text in gene_ax.texts if text.get_text() in {"GENEA", "GENEB"}]
    assert len(labels) == 2
    assert all(text.get_ha() == "center" for text in labels)
    assert options == {
        "display_params": {"gene_body_scale": 0.4, "height_utr": 0.3}
    }


def test_external_axes_and_custom_layout_do_not_resize_figure():
    fig, (ax, gene_ax) = plt.subplots(2, 1, figsize=(7, 4))
    result = locuszoomplot(
        _associations(), genes=_genes(), ax=ax, gene_ax=gene_ax,
        figsize=(20, 20), genomewideline=None,
    )

    assert result == [ax, gene_ax]
    assert ax.get_shared_x_axes().joined(ax, gene_ax)
    assert fig.get_size_inches() == pytest.approx((7, 4))
    assert all(not tick.get_visible() for tick in ax.get_xticklabels())


@pytest.mark.parametrize("bad_data", [None, [], pd.DataFrame()])
def test_rejects_missing_or_non_dataframe_input(bad_data):
    with pytest.raises(ValueError, match="Input data"):
        locuszoomplot(bad_data)


def test_rejects_duplicate_and_missing_columns():
    data = _associations()
    with pytest.raises(ValueError, match="Column"):
        locuszoomplot(data.drop(columns="P"))
    duplicated = pd.concat([data, data[["P"]]], axis=1)
    with pytest.raises(ValueError, match="unique"):
        locuszoomplot(duplicated)


@pytest.mark.parametrize("column,value", [
    ("POS", "not-a-position"),
    ("P", "not-a-pvalue"),
    ("R2", "not-ld"),
])
def test_rejects_non_numeric_columns(column, value):
    data = _associations().astype(object)
    data.loc[data.index[0], column] = value
    with pytest.raises(ValueError, match="numeric"):
        locuszoomplot(data, ld="R2" if column == "R2" else None)


@pytest.mark.parametrize("column,value", [
    ("POS", np.nan), ("POS", np.inf), ("POS", 0), ("POS", 1.5),
    ("P", np.nan), ("P", np.inf), ("P", -0.1), ("P", 1.1),
    ("R2", np.inf), ("R2", -0.1), ("R2", 1.1),
])
def test_rejects_invalid_numeric_values(column, value):
    data = _associations()
    data[column] = data[column].astype(float)
    data.loc[data.index[0], column] = value
    with pytest.raises(ValueError):
        locuszoomplot(data, ld="R2" if column == "R2" else None)


def test_region_filters_using_one_based_gwas_positions():
    data = _associations()
    axes = locuszoomplot(data, region=("chr1", 1_000_000, 1_000_200),
                         genomewideline=None)
    positions = np.concatenate([
        collection.get_offsets()[:, 0] for collection in axes[0].collections
    ])
    assert sorted(positions) == [1_000_100, 1_000_200]


@pytest.mark.parametrize("region", [
    "chr1:1-2", ("chr1", 1), ("chr1", 1.5, 3), ("chr1", -1, 3),
    ("chr1", 3, 3), ("chr1", 4, 3),
])
def test_rejects_invalid_region(region):
    with pytest.raises(ValueError, match="region"):
        locuszoomplot(_associations(), region=region)


def test_rejects_empty_multichromosome_and_mismatched_regions():
    data = _associations()
    data.loc[data.index[0], "#CHROM"] = "chr2"
    with pytest.raises(ValueError, match="multiple chromosomes"):
        locuszoomplot(data)
    with pytest.raises(ValueError, match="No variants"):
        locuszoomplot(data, region=("chr3", 0, 100))


def test_lead_variant_validation():
    with pytest.raises(ValueError, match="not found"):
        locuszoomplot(_associations(), lead_snp="missing")
    data = _associations()
    data.loc[data.index[0], "ID"] = "rsLead"
    with pytest.raises(ValueError, match="not unique"):
        locuszoomplot(data, lead_snp="rsLead")
    with pytest.raises(ValueError, match="snp column"):
        locuszoomplot(_associations(), snp=None, lead_snp="rsLead")


@pytest.mark.parametrize("kwargs", [
    {"ylim": (2, 1)}, {"ylim": (-1, 2)}, {"ylim": (0, np.inf)},
    {"ylim": (0, 1, 2)}, {"ylim": (False, 2)},
    {"suggestiveline": 0}, {"genomewideline": 1.1},
    {"genomewideline": True}, {"ld_colors": "red"},
    {"ld_colors": ["red"] * 4}, {"color": "red", "c": "red"},
])
def test_rejects_invalid_plot_options(kwargs):
    with pytest.raises(ValueError):
        locuszoomplot(_associations(), ld="R2", **kwargs)


@pytest.mark.parametrize("ratios", [None, (1,), (0, 1), (1, np.inf), (True, 1)])
def test_rejects_invalid_height_ratios(ratios):
    with pytest.raises(ValueError, match="height_ratios"):
        locuszoomplot(_associations(), genes=_genes(), height_ratios=ratios)


def test_external_axes_validation():
    data = _associations()
    with pytest.raises(ValueError, match="gene_ax requires"):
        locuszoomplot(data, gene_ax=plt.subplots()[1])
    with pytest.raises(ValueError, match="both ax and gene_ax"):
        locuszoomplot(data, genes=_genes(), ax=plt.subplots()[1])

    fig, ax = plt.subplots()
    other_fig, other_ax = plt.subplots()
    with pytest.raises(ValueError, match="same figure"):
        locuszoomplot(data, genes=_genes(), ax=ax, gene_ax=other_ax)
    with pytest.raises(ValueError, match="different axes"):
        locuszoomplot(data, genes=_genes(), ax=ax, gene_ax=ax)
