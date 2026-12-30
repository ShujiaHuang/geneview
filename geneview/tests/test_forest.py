"""Tests for the baseplot forest-plot API."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import geneview
from geneview.baseplot import forestplot


def _effects():
    return pd.DataFrame({
        "label": ["Study A", "Study B", "Combined"],
        "estimate": [1.20, 0.85, 1.05],
        "lower": [0.90, 0.60, 0.88],
        "upper": [1.60, 1.20, 1.25],
    }, index=["a", "b", "c"])


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def test_public_exports_and_basic_geometry():
    assert geneview.forestplot is forestplot
    data = _effects()
    original = data.copy()

    ax = forestplot(data, refline=1)

    assert list(ax.get_yticks()) == [2, 1, 0]
    assert [tick.get_text() for tick in ax.get_yticklabels()] == data["label"].tolist()
    assert ax.get_ylim() == pytest.approx((-0.6, 2.6))
    assert ax.get_xlabel() == "Effect estimate (95% CI)"
    assert len(ax.containers) == 1

    points = ax.containers[0][0]
    assert np.allclose(points.get_xdata(), data["estimate"])
    assert np.allclose(points.get_ydata(), [2, 1, 0])
    assert ax.containers[0].has_xerr
    assert any(
        np.allclose(line.get_xdata(), [1, 1]) for line in ax.lines
    )
    ax.figure.canvas.draw()
    assert_frame_equal(data, original)


def test_index_labels_and_custom_columns():
    data = _effects().rename(columns={
        "estimate": "or", "lower": "ci_low", "upper": "ci_high",
    })
    ax = forestplot(
        data, label=None, estimate="or", lower="ci_low", upper="ci_high",
    )
    assert [tick.get_text() for tick in ax.get_yticklabels()] == ["a", "b", "c"]


def test_external_axes_style_and_errorbar_kwargs():
    fig, ax = plt.subplots()
    result = forestplot(
        _effects(), ax=ax, style="nature", color="purple", alpha=0.45,
        title="Genetic associations", xlabel="Odds ratio", xlim=(0.4, 2),
    )

    assert result is ax
    assert ax.get_title() == "Genetic associations"
    assert ax.get_xlabel() == "Odds ratio"
    assert ax.get_xlim() == pytest.approx((0.4, 2))
    assert ax.containers[0][0].get_alpha() == pytest.approx(0.45)


def test_log_scale_preserves_original_values():
    data = _effects()
    ax = forestplot(data, refline=1, log_scale=True, show_values=True)

    assert ax.get_xscale() == "log"
    assert np.allclose(ax.containers[0][0].get_xdata(), data["estimate"])
    assert [text.get_text() for text in ax.texts] == [
        "1.20 (0.90, 1.60)",
        "0.85 (0.60, 1.20)",
        "1.05 (0.88, 1.25)",
    ]


def test_value_format_and_text_options():
    ax = forestplot(
        _effects().iloc[:1], show_values=True,
        value_fmt="{estimate:.1f}|{lower:.1f}|{upper:.1f}",
        value_offset=1.1, value_kws={"fontsize": 13, "color": "navy"},
    )
    text = ax.texts[0]
    assert text.get_text() == "1.2|0.9|1.6"
    assert text.get_fontsize() == 13
    assert text.get_color() == "navy"
    assert text.get_position() == (1.1, 0)


def test_grid_can_be_disabled():
    ax = forestplot(_effects(), grid=False)
    assert not any(line.get_visible() for line in ax.get_xgridlines())


@pytest.mark.parametrize("bad_data", [None, [], {"estimate": [1]}])
def test_rejects_non_dataframe(bad_data):
    with pytest.raises(TypeError, match="pandas.DataFrame"):
        forestplot(bad_data)


def test_rejects_empty_data():
    with pytest.raises(ValueError, match="at least one row"):
        forestplot(_effects().iloc[:0])


def test_rejects_missing_columns():
    with pytest.raises(ValueError, match="Missing required.*'lower'"):
        forestplot(_effects().drop(columns="lower"))


def test_rejects_duplicate_columns():
    data = pd.concat([_effects(), _effects()[["label"]]], axis=1)
    with pytest.raises(ValueError, match="unique column names"):
        forestplot(data)


def test_rejects_non_numeric_values():
    data = _effects()
    data["estimate"] = data["estimate"].astype(object)
    data.loc["a", "estimate"] = "not-a-number"
    with pytest.raises(ValueError, match="only numeric values"):
        forestplot(data)


@pytest.mark.parametrize("bad_value", [np.nan, np.inf, -np.inf])
def test_rejects_non_finite_values(bad_value):
    data = _effects()
    data.loc["a", "upper"] = bad_value
    with pytest.raises(ValueError, match="non-finite value.*'a'"):
        forestplot(data)


def test_rejects_reversed_interval():
    data = _effects()
    data.loc["a", "lower"] = 1.7
    with pytest.raises(ValueError, match="Lower confidence bound.*'a'"):
        forestplot(data)


def test_rejects_estimate_outside_interval():
    data = _effects()
    data.loc["a", "estimate"] = 2.0
    with pytest.raises(ValueError, match="outside its confidence interval.*'a'"):
        forestplot(data)


def test_rejects_missing_label():
    data = _effects()
    data.loc["a", "label"] = None
    with pytest.raises(ValueError, match="Row label is missing.*'a'"):
        forestplot(data)


@pytest.mark.parametrize("kwargs,match", [
    ({"log_scale": True, "refline": 0}, "refline must be positive"),
    ({"log_scale": True, "xlim": (0, 2)}, "xlim values must be positive"),
    ({"refline": np.inf}, "refline must be a finite number"),
    ({"xlim": (1, 1)}, "lower < upper"),
    ({"value_offset": np.nan}, "value_offset must be a finite number"),
])
def test_rejects_invalid_axis_options(kwargs, match):
    with pytest.raises(ValueError, match=match):
        forestplot(_effects(), **kwargs)


def test_rejects_nonpositive_log_values():
    data = _effects()
    data.loc["a", "lower"] = 0
    data.loc["a", "estimate"] = 0.5
    with pytest.raises(ValueError, match="positive interval bounds.*'a'"):
        forestplot(data, log_scale=True)


def test_rejects_invalid_value_format():
    with pytest.raises(ValueError, match="value_fmt"):
        forestplot(_effects(), show_values=True, value_fmt="{unknown:.2f}")
