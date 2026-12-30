"""Forest plots for effect estimates and confidence intervals."""

import numpy as np
import pandas as pd

from ..core import styled_plot


def _numeric_column(data, column):
    """Return one finite numeric column as a float array."""
    try:
        values = pd.to_numeric(data[column], errors="raise").to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Column {column!r} must contain only numeric values.") from exc

    invalid = ~np.isfinite(values)
    if invalid.any():
        row = data.index[np.flatnonzero(invalid)[0]]
        raise ValueError(f"Column {column!r} contains a non-finite value at row {row!r}.")
    return values


def _validate_xlim(xlim):
    if xlim is None:
        return None

    try:
        limits = np.asarray(tuple(xlim), dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError("xlim must be a (lower, upper) pair of finite numbers.") from exc

    if limits.shape != (2,) or not np.isfinite(limits).all() or limits[0] >= limits[1]:
        raise ValueError("xlim must be a (lower, upper) pair with lower < upper.")

    return tuple(limits)


@styled_plot(figsize=(8, 5), subplot_kws={"facecolor": "w"})
def forestplot(
    data,
    label="label",
    estimate="estimate",
    lower="lower",
    upper="upper",
    ax=None,
    marker="s",
    color=None,
    markersize=6,
    linewidth=1.5,
    capsize=3,
    refline=None,
    refline_kws=None,
    log_scale=False,
    xlim=None,
    xlabel="Effect estimate (95% CI)",
    title=None,
    grid=True,
    grid_kws=None,
    show_values=False,
    value_fmt="{estimate:.2f} ({lower:.2f}, {upper:.2f})",
    value_offset=1.02,
    value_kws=None,
    style=None,
    **kwargs,
):
    """Draw a forest plot from effect estimates and confidence intervals.

    Rows retain their input order, with the first row at the top. The plotting
    values stay on their original scale when ``log_scale=True``; only the
    x-axis transform changes, so tick labels and value annotations remain in
    the original units (for example, odds ratios rather than log odds ratios).

    Parameters
    ----------
    data : pandas.DataFrame
        One row per study, group, or variant. Must contain the estimate and
        confidence-interval columns specified below.
    label : str or None, optional, default: "label"
        Column containing row labels. If None, use the DataFrame index.
    estimate, lower, upper : str, optional
        Names of the point-estimate and confidence-interval columns. Every row
        must satisfy ``lower <= estimate <= upper`` and all values must be
        finite.
    ax : matplotlib.axes.Axes, optional
        Existing axes to draw into. A new figure and axes are created when
        omitted.
    marker : matplotlib marker, optional, default: "s"
        Marker used for point estimates.
    color : matplotlib color, optional
        Marker and interval color. If None, use the active style color cycle.
    markersize, linewidth, capsize : float, optional
        Point size, interval line width, and interval cap size.
    refline : float or None, optional
        Position of a vertical reference line, commonly 1 for ratios or 0 for
        differences. None disables the line.
    refline_kws : dict, optional
        Extra keyword arguments for ``Axes.axvline``.
    log_scale : bool, optional, default: False
        Use a logarithmic x-axis. Estimates, interval bounds, and a non-None
        reference line must all be positive.
    xlim : (float, float), optional
        Explicit x-axis limits. By default Matplotlib determines limits from
        the intervals and reference line.
    xlabel, title : str or None, optional
        X-axis label and plot title. None leaves the corresponding text unset.
    grid : bool, optional, default: True
        Whether to show the x-axis grid.
    grid_kws : dict, optional
        Extra keyword arguments for ``Axes.grid``.
    show_values : bool, optional, default: False
        Add one formatted estimate/CI annotation per row to the right of the
        axes. Use ``bbox_inches="tight"`` when exporting these outside labels.
    value_fmt : str, optional
        Format string supporting the named fields ``estimate``, ``lower``, and
        ``upper``.
    value_offset : float, optional, default: 1.02
        Annotation x-position in axes coordinates; y-positions remain in data
        coordinates.
    value_kws : dict, optional
        Extra keyword arguments for ``Axes.text``, such as ``fontsize`` or
        ``color``.
    style : str, PlotStyle, or None, optional
        Plot style to apply for this call. None uses the active style.
    **kwargs
        Additional keyword arguments forwarded to ``Axes.errorbar``.

    Returns
    -------
    matplotlib.axes.Axes
        The axes containing the forest plot.

    Examples
    --------
    >>> import pandas as pd
    >>> from geneview import forestplot
    >>> effects = pd.DataFrame({
    ...     "label": ["Study A", "Study B", "Combined"],
    ...     "estimate": [1.20, 0.85, 1.05],
    ...     "lower": [0.90, 0.60, 0.88],
    ...     "upper": [1.60, 1.20, 1.25],
    ... })
    >>> ax = forestplot(effects, refline=1, log_scale=True,
    ...                 xlabel="Odds ratio (95% CI)", show_values=True)
    """
    if not isinstance(data, pd.DataFrame):
        raise TypeError("data must be a pandas.DataFrame.")
    if data.empty:
        raise ValueError("data must contain at least one row.")
    if not data.columns.is_unique:
        raise ValueError("data must have unique column names.")

    columns = [estimate, lower, upper] + ([label] if label is not None else [])
    missing = [column for column in columns if column not in data.columns]
    if missing:
        raise ValueError(f"Missing required column(s): {', '.join(map(repr, missing))}.")

    estimates = _numeric_column(data, estimate)
    lowers = _numeric_column(data, lower)
    uppers = _numeric_column(data, upper)

    if np.any(lowers > uppers):
        row = data.index[np.flatnonzero(lowers > uppers)[0]]
        raise ValueError(f"Lower confidence bound exceeds upper bound at row {row!r}.")
    outside = (estimates < lowers) | (estimates > uppers)
    if outside.any():
        row = data.index[np.flatnonzero(outside)[0]]
        raise ValueError(f"Point estimate lies outside its confidence interval at row {row!r}.")

    if log_scale and (lowers <= 0).any():
        row = data.index[np.flatnonzero(lowers <= 0)[0]]
        raise ValueError(f"log_scale=True requires positive interval bounds; see row {row!r}.")

    if refline is not None:
        try:
            refline = float(refline)
        except (TypeError, ValueError) as exc:
            raise ValueError("refline must be a finite number or None.") from exc
        if not np.isfinite(refline):
            raise ValueError("refline must be a finite number or None.")
        if log_scale and refline <= 0:
            raise ValueError("refline must be positive when log_scale=True.")

    limits = _validate_xlim(xlim)
    if limits is not None and log_scale and limits[0] <= 0:
        raise ValueError("xlim values must be positive when log_scale=True.")
    try:
        value_offset = float(value_offset)
    except (TypeError, ValueError) as exc:
        raise ValueError("value_offset must be a finite number.") from exc
    if not np.isfinite(value_offset):
        raise ValueError("value_offset must be a finite number.")

    if label is None:
        labels = [str(value) for value in data.index]
    else:
        if data[label].isna().any():
            row = data.index[np.flatnonzero(data[label].isna().to_numpy())[0]]
            raise ValueError(f"Row label is missing at row {row!r}.")
        labels = data[label].astype(str).tolist()

    y_positions = np.arange(len(data) - 1, -1, -1)
    if log_scale:
        ax.set_xscale("log")

    if refline is not None:
        line_options = {
            "color": "0.35", "linestyle": "--", "linewidth": 1.0, "zorder": 0,
        }
        line_options.update(refline_kws or {})
        ax.axvline(refline, **line_options)

    errorbar_options = {
        "fmt": marker,
        "markersize": markersize,
        "elinewidth": linewidth,
        "capsize": capsize,
    }
    if color is not None:
        errorbar_options["color"] = color
        errorbar_options["ecolor"] = color
    errorbar_options.update(kwargs)
    ax.errorbar(
        estimates,
        y_positions,
        xerr=np.vstack((estimates - lowers, uppers - estimates)),
        **errorbar_options,
    )

    ax.set_yticks(y_positions)
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.6, len(data) - 0.4)
    if limits is not None:
        ax.set_xlim(*limits)
    if xlabel is not None:
        ax.set_xlabel(xlabel)
    if title is not None:
        ax.set_title(title)

    ax.set_axisbelow(True)
    grid_options = {"axis": "x", "visible": grid}
    grid_options.update(grid_kws or {})
    ax.grid(**grid_options)

    if show_values:
        text_options = {"ha": "left", "va": "center"}
        text_options.update(value_kws or {})
        transform = ax.get_yaxis_transform()
        for y, estimate_value, lower_value, upper_value in zip(
                y_positions, estimates, lowers, uppers):
            try:
                text = value_fmt.format(
                    estimate=estimate_value, lower=lower_value, upper=upper_value,
                )
            except (KeyError, IndexError, TypeError, ValueError) as exc:
                raise ValueError(
                    "value_fmt must use valid estimate, lower, and upper named fields."
                ) from exc
            ax.text(
                value_offset, y, text, transform=transform, clip_on=False,
                **text_options,
            )

    return ax
