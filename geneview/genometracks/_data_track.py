"""
DataTrack - A track for visualizing numeric genomic data.

Supports multiple plot types: line, histogram, heatmap, polygon (area),
gradient, points, and mountain. Multi-sample data with grouping is supported.

Ported from Gviz's DataTrack-class.R.
"""

from typing import Optional, List, Dict, Any, Union, Tuple
from itertools import cycle, islice

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.collections import PolyCollection, PatchCollection
from matplotlib.cm import ScalarMappable

from ._base import NumericTrack, GenomicInterval


# Supported plot types
_PLOT_TYPES = (
    "line", "histogram", "heatmap", "polygon", "gradient",
    "points", "mountain", "boxplot",
    "b", "s", "S",  # Gviz-compatible: combined, stair-post, stair-pre
    "a", "confint", "smooth", "horizon", "g", "r",
    # Gviz additional: average, confidence interval, loess smooth,
    # horizon plot, grid, regression
)

# Aggregation functions
_AGG_FUNCS = {
    "mean": np.nanmean,
    "median": np.nanmedian,
    "sum": np.nansum,
    "min": np.nanmin,
    "max": np.nanmax,
}

# Default color palettes
_HEATMAP_CMAP = "Blues"  # Gviz: colorRampPalette(brewer.pal(9, "Blues"))
_GRADIENT_COLORS = ("white", "#08306B")  # Gviz: brewer.pal(9, "Blues")[c(1,9)]


class DataTrack(NumericTrack):
    """A track for visualizing numeric genomic data along coordinates.

    Supports multiple visualization modes including line plots, histograms,
    heatmaps, area plots (polygon), gradients, and scatter points.

    Parameters
    ----------
    data : pd.DataFrame or str
        DataFrame with 'chrom', 'start', 'end' plus numeric value column(s).
        If a string, interpreted as a file path (BigWig/bedGraph auto-detected).
    type : str
        Plot type: 'line', 'histogram', 'heatmap', 'polygon', 'gradient',
        'points', 'mountain', or 'boxplot'. Default is 'line'.
    value_columns : list of str, optional
        Column names to use as values. Auto-detected if None.
    groups : list or None, optional
        Group assignments for multi-sample data.
    ylim : tuple, optional
        Y-axis limits. Auto-computed if None.
    baseline : float, optional
        Baseline value for polygon/mountain plots. Default is 0.
    col : str or list, optional
        Color(s) for the data. Default is '#3C5488'.
    fill : str, optional
        Fill color for histograms/polygons. Default is '#5B8DB8'.
    gradient : tuple, optional
        Two colors for gradient/heatmap. Default is ('white', '#3C5488').
    ncolor : int, optional
        Number of gradient levels. Default is 100.
    show_sample_names : bool, optional
        For heatmap type, show sample names on the y-axis. Default is False (Gviz default).
    separator : int, optional
        Spacing in pixels between heatmap rows. Default is 0.
    transformation : callable, optional
        Function applied to value arrays before plotting (e.g. np.log2).
    window : int or str, optional
        Binning/windowing control. Positive int: bin into N windows.
        Negative int: running window of that size. "auto": auto-detect.
    window_size : int, optional
        Fixed running window size in bins.
    aggregation : str
        Aggregation method for windowed/grouped data: "mean", "median",
        "sum", "min", "max". Default is "mean".
    legend : bool or {"inside", "right", "figure"}
        Show a grouped-data legend. True and "inside" place it inside the
        track; "right" places it beside the track; "figure" combines labels
        from all participating tracks into one figure-level legend.
    colorbar : bool or {"track", "shared"}
        Draw a numerical colorbar for heatmap/gradient values. "shared"
        uses one normalization and colorbar for compatible tracks.
    colorbar_label : str, optional
        Label for the numerical colorbar. Defaults to the track name.
    colorbar_group : str, optional
        Share normalization and one colorbar with tracks in the same group.
    colorbar_range : tuple of float, optional
        Explicit ``(vmin, vmax)`` for color mapping and colorbar ticks.
    transformation_label : str, optional
        Description appended to the colorbar label, for example
        ``"log2(expression)"``. Ticks always use transformed values.
    legend_title : str, optional
        Title for an inside, track-right, or shared figure legend.
    name : str
        Track name. Default is "Data".
    height : float
        Relative track height. Default is 1.5.
    display_params : dict, optional
        Additional display parameters.

    Examples
    --------
    >>> import pandas as pd
    >>> import numpy as np
    >>> from geneview.genometracks import DataTrack, plot_tracks, GenomicInterval
    >>> np.random.seed(42)
    >>> data = pd.DataFrame({
    ...     "chrom": ["chr7"] * 50,
    ...     "start": np.arange(2000000, 2050000, 1000),
    ...     "end":   np.arange(2001000, 2051000, 1000),
    ...     "value": np.random.randn(50).cumsum(),
    ... })
    >>> track = DataTrack(data, type="histogram")
    >>> _ = plot_tracks([track], region=GenomicInterval("chr7", 2000000, 2050000))
    """

    def __init__(
        self,
        data: Union[pd.DataFrame, str, None] = None,
        type: Union[str, List[str]] = "line",
        value_columns: Optional[List[str]] = None,
        groups: Optional[List] = None,
        ylim: Optional[Tuple[float, float]] = None,
        baseline: float = 0.0,
        col: Union[str, List[str]] = "#0080FF",  # Gviz: bright blue
        fill: str = "#808080",           # Gviz: gray for histogram
        gradient: Tuple[str, str] = ("#F7FBFF", "#08306B"),  # Gviz gradient
        ncolor: int = 100,
        show_sample_names: bool = False,  # Gviz default: FALSE
        separator: int = 0,
        transformation: Optional[Any] = None,
        window: Optional[Union[int, str]] = None,
        window_size: Optional[int] = None,
        aggregation: str = "mean",
        legend: Union[bool, str] = False,
        colorbar: Union[bool, str] = False,
        colorbar_label: Optional[str] = None,
        colorbar_group: Optional[str] = None,
        colorbar_range: Optional[Tuple[float, float]] = None,
        transformation_label: Optional[str] = None,
        legend_title: Optional[str] = None,
        smooth_span: float = 0.3,
        name: str = "Data",
        height: float = 1.5,
        display_params: Optional[Dict[str, Any]] = None,
        **kwargs,
    ):
        # Support composite types (list of types)
        if isinstance(type, (list, tuple)):
            for t in type:
                if t not in _PLOT_TYPES:
                    raise ValueError(
                        f"Plot type must be one of {_PLOT_TYPES}, got '{t}'."
                    )
            self._composite_types = list(type)
            type_str = type[0]  # primary type for validation
        else:
            if type not in _PLOT_TYPES:
                raise ValueError(
                    f"Plot type must be one of {_PLOT_TYPES}, got '{type}'."
                )
            self._composite_types = None
            type_str = type

        dp = {
            "col": col,
            "fill": fill,
            "col_histogram": "#808080",    # Gviz: gray histogram bars
            "fill_histogram": None,        # uses general fill if None
            "col_mountain": None,           # Gviz: separate mountain line color
            "fill_mountain": None,          # Gviz: separate mountain fill
            "lwd_mountain": None,           # Gviz: mountain line width
            "lty_mountain": "solid",        # Gviz: mountain line type
            "col_baseline": "#888888",      # Gviz: baseline color
            "alpha_confint": 0.3,           # Gviz: confidence interval alpha
            "col_boxplot_frame": "lightgray",  # Gviz: boxplot frame color
            "cex_legend": 1.0,              # Gviz: legend font size factor
            "fontsize": 8,
            "fontcolor": "#555555",
            "col_axis": "#A9A9A9",         # Gviz: darkgray
            "lwd": 1.5,
        }
        if display_params:
            dp.update(display_params)

        super().__init__(
            data=data, value_columns=value_columns, name=name,
            height=height, display_params=dp,
            _explicit_display_params=display_params, **kwargs,
        )

        self.plot_type = type_str
        self.groups = groups
        self._ylim = ylim
        self.baseline = baseline
        self.gradient_colors = gradient
        self.ncolor = ncolor
        self.show_sample_names = show_sample_names
        self.separator = separator
        self.transformation = transformation
        self.window = window
        self.window_size = window_size
        self.aggregation = aggregation
        original_legend = legend
        original_colorbar = colorbar
        legend_mode = "inside" if legend is True else legend
        if legend_mode is False or legend_mode is None:
            legend_mode = "none"
        if legend_mode not in ("none", "inside", "right", "figure"):
            raise ValueError(
                "legend must be False, True, 'inside', 'right', or 'figure'."
            )
        colorbar_mode = "track" if colorbar is True else colorbar
        if colorbar_mode is False or colorbar_mode is None:
            colorbar_mode = "none"
        if colorbar_mode not in ("none", "track", "shared"):
            raise ValueError("colorbar must be False, True, 'track', or 'shared'.")
        uses_colour_scale = (
            colorbar_mode != "none" or colorbar_group is not None
            or colorbar_range is not None
        )
        if uses_colour_scale and type_str not in ("heatmap", "gradient"):
            raise ValueError(
                "colorbar, colorbar_group and colorbar_range are supported "
                "only for heatmap and gradient tracks."
            )
        if colorbar_range is not None:
            if len(colorbar_range) != 2:
                raise ValueError("colorbar_range must contain exactly (vmin, vmax).")
            vmin, vmax = (float(value) for value in colorbar_range)
            if not np.isfinite([vmin, vmax]).all() or vmin >= vmax:
                raise ValueError("colorbar_range must be finite and satisfy vmin < vmax.")
            colorbar_range = (vmin, vmax)

        # Preserve the public constructor values for backwards compatibility;
        # rendering uses the normalized private modes.
        self.legend = original_legend
        self._legend_mode = legend_mode
        self.colorbar = original_colorbar
        self._colorbar_mode = colorbar_mode
        self.colorbar_label = colorbar_label
        self.colorbar_group = colorbar_group
        self.colorbar_range = colorbar_range
        self.transformation_label = transformation_label
        self.legend_title = legend_title
        self.smooth_span = smooth_span
        # When set (by heatmap/gradient), the track owns a row-based y-range and
        # ``_format_y_axis`` must not override it with the value range.
        self._row_ylim = None

    def get_ylim(self, region: Optional[GenomicInterval] = None) -> Tuple[float, float]:
        """Get y-axis limits, using user-provided or auto-computed values.

        When *region* is supplied, limits describe the values actually drawn in
        that view (after windowing and ``transformation``), rather than extrema
        elsewhere in the dataset that can flatten or clip the visible series.
        """
        if self._ylim is not None:
            return self._ylim
        if region is None:
            return super().get_ylim()

        sub = self.subset(region)
        if sub is None or len(sub) == 0:
            return super().get_ylim()
        sub = sub.sort_values("start", kind="stable")
        _, value_arrays = self._apply_window(sub)
        vals = np.concatenate([v for _, v in value_arrays]) if value_arrays else np.array([])
        vals = vals[np.isfinite(vals)]
        if len(vals) == 0:
            return (0, 1)
        vmin, vmax = np.nanmin(vals), np.nanmax(vals)
        if vmin == vmax:
            vmin -= 1
            vmax += 1
        margin = (vmax - vmin) * 0.05
        return (vmin - margin, vmax + margin)

    def draw(self, ax, region: GenomicInterval) -> None:
        """Draw the data track.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axes to draw on.
        region : GenomicInterval
            The genomic region to display.
        """
        self._row_ylim = None
        sub = self.subset(region)
        if sub is None or len(sub) == 0:
            ax.set_xlim(region.start, region.end)
            self._format_y_axis(ax, region)
            return

        # Coordinate-connected plot types require monotonic x values; sorting
        # also makes window aggregation independent of input row order.
        sub = sub.sort_values("start", kind="stable")
        ax.set_xlim(region.start, region.end)

        # Dispatch to the appropriate plot method
        draw_methods = {
            "line": self._draw_line,
            "histogram": self._draw_histogram,
            "heatmap": self._draw_heatmap,
            "polygon": self._draw_polygon,
            "gradient": self._draw_gradient,
            "points": self._draw_points,
            "mountain": self._draw_mountain,
            "boxplot": self._draw_boxplot,
            "b": self._draw_combined,
            "s": self._draw_stairs_post,
            "S": self._draw_stairs_pre,
            "a": self._draw_average,
            "confint": self._draw_confint,
            "smooth": self._draw_smooth,
            "horizon": self._draw_horizon,
            "g": self._draw_grid_type,
            "r": self._draw_regression,
        }

        # Apply windowing if configured
        plot_data, windowed_values = self._apply_window(sub)

        # Handle composite types
        types_to_draw = self._composite_types if self._composite_types else [self.plot_type]

        for ptype in types_to_draw:
            draw_method = draw_methods.get(ptype, self._draw_line)
            if self.window is not None and ptype not in ("heatmap", "boxplot"):
                draw_method(ax, plot_data, region, _precomputed=windowed_values)
            else:
                draw_method(ax, sub, region)

        # Draw grid if requested
        if self.get_param("grid", False):
            ax.grid(axis="y", color=self.get_param("col_grid", "#DDDDDD"),
                    linewidth=0.3, alpha=0.7, zorder=1)

        self._format_y_axis(ax, region)

        # Draw the legacy in-panel legend only when labelled artists exist.
        # Colour-only heatmaps have no categorical handles; sample names belong
        # on their y-axis rather than in an empty legend.
        if self._legend_mode == "inside" and self.groups is not None:
            handles, labels = ax.get_legend_handles_labels()
            if handles:
                ax.legend(handles, labels, loc="upper right", title=self.legend_title,
                          fontsize=6, framealpha=0.8)

    def _format_y_axis(self, ax, region: Optional[GenomicInterval] = None):
        """Format the y-axis with appropriate labels."""
        if self._row_ylim is not None:
            # heatmap / gradient encode values as color, not height, and manage
            # their own row-based y-range, so don't override with the value range.
            ax.set_ylim(*self._row_ylim)
        else:
            ax.set_ylim(self.get_ylim(region))

        # Show y-axis with a few tick marks
        ax.spines["left"].set_visible(True)
        ax.spines["left"].set_color(self.get_param("col_axis", "#666666"))
        ax.spines["left"].set_linewidth(0.5)
        ax.spines["bottom"].set_visible(False)

        if self._row_ylim is None:
            ax.yaxis.set_major_locator(plt.MaxNLocator(3))
        ax.tick_params(axis="y", labelsize=7, colors=self.get_param("col_axis", "#666666"))
        ax.set_xticklabels([])

    def _get_color_values(self, region: GenomicInterval) -> np.ndarray:
        """Return finite, transformed values that drive this track's colours."""
        sub = self.subset(region)
        if sub is None or len(sub) == 0:
            return np.array([], dtype=float)
        sub = sub.sort_values("start", kind="stable")
        arrays = self._get_value_arrays(sub)
        if not arrays:
            return np.array([], dtype=float)
        matrix = np.array([values for _, values in arrays])
        values = np.nanmean(matrix, axis=0) if self.plot_type == "gradient" else matrix.ravel()
        return values[np.isfinite(values)]

    def _get_color_cmap(self):
        """Return the colormap used by heatmap or gradient rendering."""
        if self.plot_type == "heatmap":
            return plt.get_cmap(self.get_param("heatmap_cmap", _HEATMAP_CMAP))
        return LinearSegmentedColormap.from_list(
            "gradient", self.gradient_colors, N=self.ncolor,
        )

    def _get_color_norm(self, values) -> Normalize:
        """Resolve explicit, shared, or track-local colour normalization."""
        shared = getattr(self, "_gv_color_norm", None)
        if shared is not None:
            return shared
        finite = np.asarray(values)[np.isfinite(values)]
        if self.colorbar_range is not None:
            return Normalize(vmin=self.colorbar_range[0], vmax=self.colorbar_range[1])
        if len(finite) == 0:
            return Normalize(vmin=0, vmax=1)
        vmin = float(np.min(finite))
        vmax = float(np.max(finite))
        if vmin == vmax:
            vmax = vmin + 1
        return Normalize(vmin=vmin, vmax=vmax)

    def _set_color_mappable(self, norm, cmap) -> None:
        """Retain a call-scoped mappable for the plot orchestrator's colorbar."""
        self._gv_mappable = ScalarMappable(norm=norm, cmap=cmap)
        self._gv_mappable.set_array([])

    def get_colorbar_label(self) -> str:
        """Return the transformed-value description used beside a colorbar."""
        label = self.colorbar_label or self.name
        if self.transformation_label:
            label = f"{label} ({self.transformation_label})"
        return label

    def _get_value_arrays(self, data: pd.DataFrame) -> List[Tuple[str, np.ndarray]]:
        """Get value columns and their arrays, applying transformation if set."""
        result = []
        for col in self.value_columns:
            if col in data.columns:
                vals = data[col].values.astype(float)
                if self.transformation is not None:
                    vals = self.transformation(vals)
                result.append((col, vals))
        return result

    def _apply_window(self, data: pd.DataFrame) -> Tuple[pd.DataFrame, List[Tuple[str, np.ndarray]]]:
        """Apply windowing/smoothing to data if configured.

        Returns modified data and value arrays.
        """
        if self.window is None:
            return data, self._get_value_arrays(data)

        value_arrays = self._get_value_arrays(data)
        if not value_arrays:
            return data, value_arrays

        agg_func = _AGG_FUNCS.get(self.aggregation, np.nanmean)
        n = len(data)

        if self.window == "auto":
            win = max(1, n // 50)
        elif isinstance(self.window, str):
            win = self.window_size or max(1, n // 50)
        elif isinstance(self.window, int):
            if self.window > 0:
                # Bin into N equal windows
                win = max(1, n // self.window)
            else:
                win = abs(self.window)
        else:
            return data, value_arrays

        if win <= 1:
            return data, value_arrays

        # Build windowed data
        new_starts = []
        new_ends = []
        new_vals_dict = {name: [] for name, _ in value_arrays}
        starts_arr = data["start"].values
        ends_arr = data["end"].values

        for i in range(0, n, win):
            chunk_end = min(i + win, n)
            new_starts.append(int(starts_arr[i]))
            new_ends.append(int(ends_arr[chunk_end - 1]))
            for name, vals in value_arrays:
                chunk = vals[i:chunk_end]
                new_vals_dict[name].append(agg_func(chunk))

        new_data = pd.DataFrame({
            "chrom": [data["chrom"].iloc[0]] * len(new_starts),
            "start": new_starts,
            "end": new_ends,
        })
        new_value_arrays = [(name, np.array(new_vals_dict[name])) for name, _ in value_arrays]
        return new_data, new_value_arrays

    def _get_midpoints(self, data: pd.DataFrame) -> np.ndarray:
        """Get midpoint positions for data bins."""
        return (data["start"].values + data["end"].values) / 2.0

    def _multi_series_colors(self, col):
        """Return per-series colours for multi-value data.

        An explicit list of colours (``col`` is a list) always wins.  For
        multi-series data under a journal style, cycle the style's
        colour-blind-safe categorical palette so the series are
        distinguishable; otherwise repeat the single colour (historical
        behaviour, preserved for the default geneview look).
        """
        n = len(self.value_columns)
        if isinstance(col, list):
            return col
        if n > 1:
            st = self._active_style()
            pal = getattr(st, "tracks_categorical_palette", None) if st is not None else None
            if pal:
                colors = list(islice(cycle(pal), n))
            else:
                colors = [col] * n
        else:
            colors = [col] * n
        shared = getattr(self, "_gv_category_colors", None)
        if shared is not None:
            for name, color in zip(self.value_columns, colors):
                shared.setdefault(name, color)
            return [shared[name] for name in self.value_columns]
        return colors

    def _draw_line(self, ax, data, region, _precomputed=None):
        """Draw data as line plot."""
        col = self.get_param("col", "#0080FF")
        colors = self._multi_series_colors(col)

        lwd = self.get_param("lwd", 1.5)
        alpha = self.get_param("alpha", 1.0)
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        for i, (col_name, values) in enumerate(value_arrays):
            color = colors[i % len(colors)]
            ax.plot(midpoints, values, color=color, linewidth=lwd,
                    alpha=alpha, zorder=3, label=col_name)

    def _draw_histogram(self, ax, data, region, _precomputed=None):
        """Draw data as histogram (vertical bars)."""
        fill = self.get_param("fill_histogram", self.get_param("fill", "#808080"))
        col = self.get_param("col_histogram", self.get_param("col", "#808080"))
        colors = self._multi_series_colors(col)
        alpha = self.get_param("alpha", 0.8)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)

        for i, (col_name, values) in enumerate(value_arrays):
            color = colors[i % len(colors)]
            # Draw vertical bars centered on each bin
            for j, (s, e, v) in enumerate(zip(data["start"], data["end"], values)):
                if np.isnan(v):
                    continue
                width = e - s
                # Fix Bug 2: draw bars from baseline correctly
                bar_bottom = min(self.baseline, v)
                bar_height = abs(v - self.baseline)
                bar_alpha = alpha if v >= self.baseline else alpha * 0.7
                bar_fill = fill if fill is not None else "none"
                ax.bar(s + width / 2, bar_height,
                       width=width * 0.9, bottom=bar_bottom,
                       color=bar_fill, edgecolor=colors[i % len(colors)],
                       linewidth=0.5,
                       alpha=bar_alpha, zorder=3)

            # Draw baseline
            ax.axhline(y=self.baseline, color=self.get_param("col_baseline", "#888888"),
                       linewidth=0.5, linestyle="--", zorder=2)

    def _draw_polygon(self, ax, data, region, _precomputed=None):
        """Draw data as filled polygon (area plot)."""
        fill = self.get_param("fill", "#808080")
        col = self.get_param("col", "#0080FF")
        colors = self._multi_series_colors(col)
        alpha = self.get_param("alpha", 0.5)
        lwd = self.get_param("lwd", 1.0)
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        for i, (col_name, values) in enumerate(value_arrays):
            color = colors[i % len(colors)]
            # Create polygon: baseline -> data -> baseline
            x = np.concatenate([[midpoints[0]], midpoints, [midpoints[-1]]])
            y = np.concatenate([[self.baseline], values, [self.baseline]])

            ax.fill(x, y, color=color, alpha=alpha, zorder=3)
            ax.plot(midpoints, values, color=color, linewidth=lwd,
                    alpha=min(1.0, alpha + 0.3), zorder=4)

    def _draw_heatmap(self, ax, data, region):
        """Draw data as a heatmap.

        Matches Gviz: uses a sequential Blues gradient by default and draws
        one colored cell per sample/position.  Each cell is placed at its true
        genomic ``[start, end]`` interval so that non-uniform bin widths, gaps
        between bins, and unsorted input all map to the correct x coordinate
        (a plain ``imshow`` would instead stretch every column to an equal
        width and hide gaps).
        """
        cmap_name = self.get_param("heatmap_cmap", _HEATMAP_CMAP)
        cmap = plt.get_cmap(cmap_name)

        value_arrays = self._get_value_arrays(data)
        if not value_arrays:
            return

        # Sort by genomic start so rows/columns follow coordinate order and the
        # bounds stay correct even when the input DataFrame is unsorted.
        order = np.argsort(data["start"].values, kind="stable")
        starts = data["start"].values[order]
        ends = data["end"].values[order]

        # Build 2D array (samples x positions)
        matrix = np.array([vals[order] for _, vals in value_arrays])

        norm = self._get_color_norm(matrix)
        self._set_color_mappable(norm, cmap)

        n_samples = matrix.shape[0]
        n_positions = matrix.shape[1]

        # Draw each cell as a rectangle at its real genomic interval.
        rects = []
        for row in range(n_samples):
            for j in range(n_positions):
                val = matrix[row, j]
                if np.isnan(val):
                    continue
                rects.append(mpatches.Rectangle(
                    (starts[j], row), ends[j] - starts[j], 1.0,
                    facecolor=cmap(norm(val)), edgecolor="none"))
        if rects:
            ax.add_collection(
                PatchCollection(rects, match_original=True, zorder=3))

        # The heatmap owns a row-based y-range (values map to color, not height).
        self._row_ylim = (0, n_samples)
        ax.set_ylim(0, n_samples)

        # Draw separator lines between rows if requested
        if self.separator > 0 and n_samples > 1:
            sep_color = self.get_param("background_panel", "white")
            # Matplotlib doesn't understand "transparent"; use "white" as fallback
            if sep_color == "transparent":
                sep_color = "white"
            for row_idx in range(1, n_samples):
                ax.axhline(y=row_idx, color=sep_color,
                           linewidth=self.separator * 0.5, zorder=4)

        # Show sample names on y-axis if requested (Gviz default: FALSE)
        if self.show_sample_names and n_samples > 1:
            sample_names = [name for name, _ in value_arrays]
            ax.set_yticks(np.arange(n_samples) + 0.5)
            ax.set_yticklabels(sample_names, fontsize=6)
        else:
            ax.set_yticks([])

    def _draw_gradient(self, ax, data, region):
        """Draw collapsed average as a color gradient.

        Matches Gviz: uses colorRampPalette(brewer.pal(9, 'Blues')).  Each
        averaged bin is drawn at its true genomic ``[start, end]`` interval so
        the color bands line up with the coordinate axis.
        """
        colors = self.gradient_colors
        cmap = LinearSegmentedColormap.from_list("gradient", colors, N=self.ncolor)

        value_arrays = self._get_value_arrays(data)
        if not value_arrays:
            return

        order = np.argsort(data["start"].values, kind="stable")
        starts = data["start"].values[order]
        ends = data["end"].values[order]

        # Average across samples
        matrix = np.array([vals[order] for _, vals in value_arrays])
        avg = np.nanmean(matrix, axis=0)

        norm = self._get_color_norm(avg)
        self._set_color_mappable(norm, cmap)

        # Draw each averaged bin as a single-row rectangle at its real interval.
        rects = []
        for j in range(len(avg)):
            val = avg[j]
            if np.isnan(val):
                continue
            rects.append(mpatches.Rectangle(
                (starts[j], 0), ends[j] - starts[j], 1.0,
                facecolor=cmap(norm(val)), edgecolor="none"))
        if rects:
            ax.add_collection(
                PatchCollection(rects, match_original=True, zorder=3))

        self._row_ylim = (0, 1)
        ax.set_ylim(0, 1)
        ax.set_yticks([])

    def _draw_points(self, ax, data, region, _precomputed=None):
        """Draw data as scatter points."""
        col = self.get_param("col", "#0080FF")
        colors = self._multi_series_colors(col)
        alpha = self.get_param("alpha", 0.8)
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        for i, (col_name, values) in enumerate(value_arrays):
            color = colors[i % len(colors)]
            mask = np.isfinite(values)
            ax.scatter(midpoints[mask], values[mask], c=color,
                       s=10, alpha=alpha, zorder=3, label=col_name)

    def _draw_mountain(self, ax, data, region, _precomputed=None):
        """Draw smoothed mountain plot (area above baseline)."""
        fill = self.get_param("fill_mountain", self.get_param("fill", "#808080"))
        col = self.get_param("col_mountain", self.get_param("col", "#0080FF"))
        if isinstance(col, list):
            colors = col
        else:
            colors = [col] * len(self.value_columns)
        alpha = self.get_param("alpha", 0.5)
        lwd = self.get_param("lwd_mountain", self.get_param("lwd", 1.0))
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        for i, (col_name, values) in enumerate(value_arrays):
            color = colors[i % len(colors)]
            # Simple smoothing via running average
            kernel_size = max(3, len(values) // 20)
            if kernel_size % 2 == 0:
                kernel_size += 1
            kernel = np.ones(kernel_size) / kernel_size
            smoothed = np.convolve(values, kernel, mode="same")

            # Area above baseline
            baseline_vals = np.maximum(smoothed, self.baseline)
            x = np.concatenate([[midpoints[0]], midpoints, [midpoints[-1]]])
            y = np.concatenate([[self.baseline], baseline_vals, [self.baseline]])

            ax.fill(x, y, color=color, alpha=alpha, zorder=3)
            ax.plot(midpoints, baseline_vals, color=color, linewidth=lwd,
                    alpha=min(1.0, alpha + 0.3), zorder=4)

            ax.axhline(y=self.baseline,
                       color=self.get_param("col_baseline", "#888888"),
                       linewidth=0.5, linestyle="--", zorder=2)

    def _draw_boxplot(self, ax, data, region):
        """Draw data as boxplots at each genomic position."""
        col = self.get_param("col", "#0080FF")
        alpha = self.get_param("alpha", 0.8)
        midpoints = self._get_midpoints(data)

        value_arrays = self._get_value_arrays(data)
        if not value_arrays:
            return

        # Build matrix (samples x positions) and draw boxplot per position
        matrix = np.array([vals for _, vals in value_arrays])

        positions_to_plot = []
        data_to_plot = []
        for j in range(matrix.shape[1]):
            col_data = matrix[:, j]
            col_data = col_data[np.isfinite(col_data)]
            if len(col_data) >= 1:
                positions_to_plot.append(midpoints[j])
                data_to_plot.append(col_data)

        if data_to_plot:
            bp = ax.boxplot(data_to_plot, positions=positions_to_plot,
                            widths=(midpoints[1] - midpoints[0]) * 0.6 if len(midpoints) > 1 else 100,
                            patch_artist=True, showfliers=False, zorder=3)
            for patch in bp["boxes"]:
                patch.set_facecolor(col if isinstance(col, str) else col[0])
                patch.set_alpha(alpha)

    def _draw_combined(self, ax, data, region, _precomputed=None):
        """Draw data as combined line + points (Gviz type 'b')."""
        self._draw_points(ax, data, region, _precomputed=_precomputed)
        self._draw_line(ax, data, region, _precomputed=_precomputed)

    def _draw_stairs_post(self, ax, data, region, _precomputed=None):
        """Draw stair-step plot, horizontal first then vertical (Gviz type 's')."""
        colors = self._multi_series_colors(self.get_param("col", "#0080FF"))
        lwd = self.get_param("lwd", 1.5)
        alpha = self.get_param("alpha", 1.0)
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        for i, (col_name, values) in enumerate(value_arrays):
            color = colors[i % len(colors)]
            ax.step(midpoints, values, where="post", color=color,
                    linewidth=lwd, alpha=alpha, zorder=3, label=col_name)

    def _draw_stairs_pre(self, ax, data, region, _precomputed=None):
        """Draw stair-step plot, vertical first then horizontal (Gviz type 'S')."""
        colors = self._multi_series_colors(self.get_param("col", "#0080FF"))
        lwd = self.get_param("lwd", 1.5)
        alpha = self.get_param("alpha", 1.0)
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        for i, (col_name, values) in enumerate(value_arrays):
            color = colors[i % len(colors)]
            ax.step(midpoints, values, where="pre", color=color,
                    linewidth=lwd, alpha=alpha, zorder=3, label=col_name)

    def _draw_average(self, ax, data, region, _precomputed=None):
        """Draw group-wise mean at each position as a line (Gviz type 'a')."""
        col = self.get_param("col", "#0080FF")
        if isinstance(col, list):
            colors = col
        else:
            colors = [col]
        lwd = self.get_param("lwd", 1.5)
        alpha = self.get_param("alpha", 1.0)
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        if not value_arrays:
            return

        # Compute mean across all value columns at each position
        matrix = np.array([vals for _, vals in value_arrays])
        mean_vals = np.nanmean(matrix, axis=0)

        color = colors[0] if colors else "#0080FF"
        ax.plot(midpoints, mean_vals, color=color, linewidth=lwd * 1.5,
                alpha=alpha, zorder=5, label="mean")

    def _draw_confint(self, ax, data, region, _precomputed=None):
        """Draw group-wise mean +/- 1.96*SE as a filled band (Gviz type 'confint')."""
        col = self.get_param("col", "#0080FF")
        if isinstance(col, list):
            color = col[0]
        else:
            color = col
        alpha = self.get_param("alpha_confint", self.get_param("alpha", 0.3))
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        if not value_arrays:
            return

        matrix = np.array([vals for _, vals in value_arrays])
        mean_vals = np.nanmean(matrix, axis=0)
        n = matrix.shape[0]
        se = np.nanstd(matrix, axis=0) / np.sqrt(max(n, 1))

        upper = mean_vals + 1.96 * se
        lower = mean_vals - 1.96 * se

        ax.fill_between(midpoints, lower, upper, color=color, alpha=alpha,
                        zorder=3, label="95% CI")
        ax.plot(midpoints, mean_vals, color=color, linewidth=1.0,
                alpha=min(1.0, alpha + 0.5), zorder=4)

    def _draw_smooth(self, ax, data, region, _precomputed=None):
        """Draw loess/LOWESS smoothed line (Gviz type 'smooth')."""
        col = self.get_param("col", "#0080FF")
        if isinstance(col, list):
            colors = col
        else:
            colors = [col]
        lwd = self.get_param("lwd", 2.0)
        alpha = self.get_param("alpha", 1.0)
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        for i, (col_name, values) in enumerate(value_arrays):
            color = colors[i % len(colors)]

            # Try statsmodels LOWESS, fallback to rolling mean
            try:
                from statsmodels.nonparametric.smoothers_lowess import lowess
                frac = self.smooth_span
                smoothed = lowess(values, midpoints, frac=frac, return_sorted=False)
            except ImportError:
                # Fallback: rolling mean
                kernel = max(3, int(len(values) * self.smooth_span))
                if kernel % 2 == 0:
                    kernel += 1
                k = np.ones(kernel) / kernel
                smoothed = np.convolve(values, k, mode="same")

            ax.plot(midpoints, smoothed, color=color, linewidth=lwd,
                    alpha=alpha, zorder=5, label=f"{col_name} smooth")

    def _draw_horizon(self, ax, data, region, _precomputed=None):
        """Draw horizon plot: positive/negative bands as stacked layers."""
        col = self.get_param("col", "#0080FF")
        if isinstance(col, list):
            color = col[0]
        else:
            color = col
        alpha = self.get_param("alpha", 0.6)
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        if not value_arrays:
            return

        # Average across samples
        matrix = np.array([vals for _, vals in value_arrays])
        vals = np.nanmean(matrix, axis=0)

        baseline = self.baseline
        pos_vals = np.maximum(vals - baseline, 0)
        neg_vals = np.minimum(vals - baseline, 0)

        # Positive band (above baseline)
        ax.fill_between(midpoints, baseline, baseline + pos_vals,
                        color=color, alpha=alpha, zorder=3)

        # Negative band (below baseline) - mirror
        neg_color = "#DC0000"  # red for negative
        ax.fill_between(midpoints, baseline, baseline + neg_vals,
                        color=neg_color, alpha=alpha, zorder=3)

        ax.axhline(y=baseline,
                   color=self.get_param("col_baseline", "#888888"),
                   linewidth=0.5, linestyle="--", zorder=2)

    def _draw_grid_type(self, ax, data, region, _precomputed=None):
        """Draw horizontal grid lines as a standalone plot type (Gviz type 'g')."""
        ylim = self.get_ylim()
        grid_color = self.get_param("col_grid", "#DDDDDD")
        n_lines = 5
        ys = np.linspace(ylim[0], ylim[1], n_lines)
        for y in ys:
            ax.axhline(y=y, color=grid_color, linewidth=0.3, alpha=0.7, zorder=1)

    def _draw_regression(self, ax, data, region, _precomputed=None):
        """Draw linear regression line (Gviz type 'r')."""
        col = self.get_param("col", "#DC0000")
        if isinstance(col, list):
            color = col[0]
        else:
            color = col
        lwd = self.get_param("lwd", 1.5)
        alpha = self.get_param("alpha", 0.8)
        midpoints = self._get_midpoints(data)

        value_arrays = _precomputed if _precomputed else self._get_value_arrays(data)
        if not value_arrays:
            return

        for i, (col_name, values) in enumerate(value_arrays):
            # Fit linear regression: y = a + b*x
            mask = np.isfinite(values) & np.isfinite(midpoints)
            if mask.sum() < 2:
                continue
            x_fit = midpoints[mask]
            y_fit = values[mask]
            coeffs = np.polyfit(x_fit, y_fit, 1)
            y_pred = np.polyval(coeffs, midpoints)

            ax.plot(midpoints, y_pred, color=color, linewidth=lwd,
                    linestyle="--", alpha=alpha, zorder=5,
                    label=f"{col_name} regression")


# Register class-specific display parameter overrides
from ._base import _CLASS_DISPLAY_PARAM_OVERRIDES
_CLASS_DISPLAY_PARAM_OVERRIDES["DataTrack"] = {
    "col_histogram": "#808080",
    "fill_histogram": None,
    "col_mountain": None,
    "fill_mountain": None,
    "lwd_mountain": None,
    "lty_mountain": "solid",
    "col_baseline": "#888888",
    "alpha_confint": 0.3,
    "col_boxplot_frame": "lightgray",
    "cex_legend": 1.0,
    "fontsize": 8,
    "fontcolor": "#555555",
    "col_axis": "#A9A9A9",
    "lwd": 1.5,
}
