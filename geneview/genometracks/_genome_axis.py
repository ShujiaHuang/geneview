"""
GenomeAxisTrack - A genomic coordinate axis track.

Displays a customizable genomic coordinate ruler with tick marks and labels.
Automatically formats labels (bp/kb/Mb/Gb) based on the zoom level.
Optionally shows a scale bar instead of a full axis.

Ported from Gviz's GenomeAxisTrack-class.R.
"""

from typing import Optional, List, Dict, Any, Union

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator

from ._base import Track, GenomicInterval, _format_genomic_position


# "Nice" tick intervals for genomic coordinates (in base pairs)
_NICE_INTERVALS = [
    1, 2, 5, 10, 20, 50, 100, 200, 500,
    1_000, 2_000, 5_000, 10_000, 20_000, 50_000, 100_000, 200_000, 500_000,
    1_000_000, 2_000_000, 5_000_000, 10_000_000, 20_000_000, 50_000_000,
    100_000_000, 200_000_000, 500_000_000, 1_000_000_000,
]


def _choose_tick_interval(span: int, target_ticks: int = 8) -> int:
    """Choose a human-readable tick interval for the given span."""
    ideal = span / target_ticks
    for interval in _NICE_INTERVALS:
        if interval >= ideal:
            return interval
    return _NICE_INTERVALS[-1]


def get_ticks(start: int, end: int, target_n_labels: int = 10):
    """Compute nicely spaced genomic tick positions and labels.

    Tries to place approximately ``target_n_labels`` ticks at round
    coordinate positions between ``start`` and ``end``.

    This is a standalone utility ported from ``genomeview.axis.get_ticks``.
    It can be used independently of any track to build custom axes.

    Parameters
    ----------
    start : int
        Start coordinate (inclusive).
    end : int
        End coordinate (inclusive).
    target_n_labels : int
        Approximate number of ticks desired.  Default is 10.

    Returns
    -------
    list of tuple
        Each element is ``(coordinate, label)`` where *coordinate* is an
        ``int`` and *label* is a formatted string (e.g. ``"2.5Mb"``,
        ``"150kb"``, ``"1,234"``).

    Examples
    --------
    >>> ticks = get_ticks(2_000_000, 3_000_000, target_n_labels=5)
    >>> ticks[0]
    (2000000, '2000.0kb')
    >>> len(ticks)
    8
    """
    import math

    ticks = []
    start = int(start)
    end = int(end)
    width = end - start
    if width <= 0:
        return [(start, str(start))]

    # Initial resolution estimate
    res = (10 ** round(math.log10(width))) / (10 ** math.floor(math.log10(target_n_labels)))

    n_ticks = width / res
    if n_ticks > target_n_labels * 2:
        res *= 5
    elif n_ticks > target_n_labels * 1.5:
        res *= 2.5
    elif n_ticks < target_n_labels * 0.15:
        res /= 10.0
    elif n_ticks < target_n_labels * 0.25:
        res /= 8.0
    elif n_ticks < target_n_labels * 0.5:
        res /= 4.0
    elif n_ticks < target_n_labels * 0.8:
        res /= 2.0

    round_start = start - (start % res)
    res = max(1, int(res))

    for i in range(int(round_start), end, res):
        res_digits = math.log10(res)
        if res_digits >= 6:
            label = f"{i / 1e6:.1f}Mb"
        elif res_digits >= 3:
            label = f"{i / 1e3:.1f}kb"
        else:
            label = f"{i:,}"
        ticks.append((i, label))

    return ticks


class GenomeAxisTrack(Track):
    """A track displaying a genomic coordinate axis.

    Creates a ruler-like axis showing genomic positions with automatically
    formatted labels (bp/kb/Mb/Gb). Can optionally show a simple scale
    bar instead of a full axis.

    Parameters
    ----------
    ranges : pd.DataFrame, optional
        DataFrame with 'chrom', 'start', 'end' columns to highlight
        specific regions on the axis. Default is None (no highlights).
    name : str
        Track name. Default is "Axis".
    height : float
        Relative track height. Default is 0.3.
    scale : float or None, optional
        If not None, show a scale bar instead of a full axis.
        If 0 < scale <= 1, interpreted as a fraction of the plotted region.
        If scale > 1, interpreted as an absolute length in base pairs.
    label_pos : str
        Position of tick labels: 'above', 'below', or 'alternating'.
        Default is 'alternating'.
    little_ticks : bool
        If True, add smaller sub-ticks between major ticks. Default is False.
    add53 : bool
        If True, draw 5'->3' direction indicator. Default is False.
    add35 : bool
        If True, draw 3'->5' direction indicator. Default is False.
    display_params : dict, optional
        Additional display parameters.

    Examples
    --------
    >>> from geneview.genometracks import GenomeAxisTrack, plot_tracks, GenomicInterval
    >>> ax_track = GenomeAxisTrack()
    >>> region = GenomicInterval("chr7", 2000000, 2200000)
    >>> _ = plot_tracks([ax_track], region=region)
    """

    def __init__(
        self,
        ranges: Optional[pd.DataFrame] = None,
        name: str = "Axis",
        height: float = 0.3,
        scale: Optional[float] = None,
        label_pos: str = "alternating",
        little_ticks: bool = False,
        add53: bool = False,
        add35: bool = False,
        exponent: Optional[int] = None,
        ticks_at: Optional[List[float]] = None,
        display_params: Optional[Dict[str, Any]] = None,
        **kwargs,
    ):
        dp = {
            "background_title": "transparent",
            "col_border_title": "transparent",
            "show_title": False,
            "col": "darkgray",            # Gviz: darkgray axis line
            "col_range": "cornsilk4",      # Gviz: cornsilk4
            "fill_range": "cornsilk3",     # Gviz: cornsilk3
            "lwd": 2,
            "fontsize": 9,
            "fontcolor": "#808080",         # Gviz: gray labels
        }
        if display_params:
            dp.update(display_params)

        super().__init__(
            name=name, height=height, display_params=dp,
            _explicit_display_params=display_params, **kwargs,
        )

        self._ranges = ranges
        self.scale = scale
        self.label_pos = label_pos
        self.little_ticks = little_ticks
        self.add53 = add53
        self.add35 = add35
        self.exponent = exponent
        self.ticks_at = ticks_at

    def get_region(self) -> Optional[GenomicInterval]:
        """GenomeAxisTrack doesn't define its own region."""
        return None

    def draw(self, ax, region: GenomicInterval) -> None:
        """Draw the genome axis on the given axes.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axes to draw on.
        region : GenomicInterval
            The genomic region to display.
        """
        if self.scale is not None:
            self._draw_scale_bar(ax, region)
        else:
            self._draw_full_axis(ax, region)

    def _draw_full_axis(self, ax, region: GenomicInterval) -> None:
        """Draw a full genomic coordinate axis with ticks and labels."""
        span = region.end - region.start
        color = self.get_param("col", "darkgray")
        lwd = self.get_param("lwd", 2)
        fontsize = self.get_param("fontsize", 9)
        fontcolor = self.get_param("fontcolor", "#555555")

        # Draw the main axis line (in data coordinates; ylim is set to [0,1] below)
        y_center = 0.5
        ax.plot([region.start, region.end], [y_center, y_center],
                color=color, linewidth=lwd, zorder=1)

        # Draw highlighted ranges if provided
        if self._ranges is not None and len(self._ranges) > 0:
            range_data = self._ranges[
                (self._ranges["chrom"] == region.chrom) &
                (self._ranges["start"] < region.end) &
                (self._ranges["end"] > region.start)
            ]
            rfill = self.get_param("fill_range", "#CDC8B1")
            rcolor = self.get_param("col_range", "#8B8378")
            for _, row in range_data.iterrows():
                s = max(row["start"], region.start)
                e = min(row["end"], region.end)
                ax.axvspan(s, e, alpha=0.4, color=rfill, zorder=1)

        # Calculate tick positions
        if self.ticks_at is not None:
            # Use explicit tick positions (Gviz: ticksAt)
            ticks = np.array([
                t for t in self.ticks_at
                if region.start <= t <= region.end
            ])
            tick_interval = (ticks[1] - ticks[0]) if len(ticks) > 1 else span
        else:
            tick_interval = _choose_tick_interval(span)
            first_tick = np.ceil(region.start / tick_interval) * tick_interval
            ticks = np.arange(first_tick, region.end, tick_interval)

        # Draw ticks and labels
        tick_height = 0.15
        label_positions = []

        for i, tick_pos in enumerate(ticks):
            # Major tick
            ax.plot([tick_pos, tick_pos],
                    [y_center - tick_height, y_center + tick_height],
                    color=color, linewidth=lwd * 0.7, zorder=2)

            # Determine label position based on label_pos setting
            if self.label_pos == "alternating":
                above = (i % 2 == 0)
            elif self.label_pos == "above":
                above = True
            else:  # below
                above = False

            label = _format_genomic_position(tick_pos, span,
                                              exponent=self.exponent)
            y_label = y_center + tick_height + 0.05 if above else y_center - tick_height - 0.05
            va = "bottom" if above else "top"

            ax.text(tick_pos, y_label, label,
                    ha="center", va=va, fontsize=fontsize,
                    color=fontcolor, zorder=3)
            label_positions.append((above, y_label))

        # Draw minor ticks if requested
        if self.little_ticks and tick_interval > 1:
            minor_interval = tick_interval / 5
            first_minor = np.ceil(region.start / minor_interval) * minor_interval
            minor_ticks = np.arange(first_minor, region.end, minor_interval)
            # Remove major tick positions
            major_set = set(ticks)
            minor_ticks = [t for t in minor_ticks if t not in major_set]

            minor_height = tick_height * 0.5
            for tick_pos in minor_ticks:
                ax.plot([tick_pos, tick_pos],
                        [y_center - minor_height, y_center + minor_height],
                        color=color, linewidth=lwd * 0.4, alpha=0.6, zorder=2)

        # Draw direction indicators (Task 6)
        if self.add53 or self.add35:
            self._draw_direction_indicators(ax, region, y_center, color, lwd)

        # Configure axes
        ax.set_xlim(region.start, region.end)
        ax.set_ylim(0, 1)
        ax.axis("off")

    def _draw_direction_indicators(self, ax, region, y_center, color, lwd):
        """Draw 5'->3' and/or 3'->5' direction arrows on the axis."""
        span = region.end - region.start
        arrow_len = span * 0.03
        y_offset = 0.15

        fontsize = self.get_param("fontsize", 9)

        if self.add53:
            # 5'->3' arrow at right side
            x_base = region.end - span * 0.08
            x_tip = x_base + arrow_len
            y_base = y_center + y_offset

            ax.annotate("",
                        xy=(x_tip, y_base), xytext=(x_base, y_base),
                        arrowprops=dict(arrowstyle="-|>", color=color,
                                        lw=lwd * 0.6, mutation_scale=10),
                        zorder=5)
            ax.text(x_base - span * 0.005, y_base, "5'", ha="right", va="center",
                    fontsize=fontsize * 0.7, color=color, zorder=5)
            ax.text(x_tip + span * 0.005, y_base, "3'", ha="left", va="center",
                    fontsize=fontsize * 0.7, color=color, zorder=5)

        if self.add35:
            # 3'->5' arrow at left side
            x_base = region.start + span * 0.08
            x_tip = x_base - arrow_len
            y_base = y_center + y_offset

            ax.annotate("",
                        xy=(x_tip, y_base), xytext=(x_base, y_base),
                        arrowprops=dict(arrowstyle="-|>", color=color,
                                        lw=lwd * 0.6, mutation_scale=10),
                        zorder=5)
            ax.text(x_base + span * 0.005, y_base, "3'", ha="left", va="center",
                    fontsize=fontsize * 0.7, color=color, zorder=5)
            ax.text(x_tip - span * 0.005, y_base, "5'", ha="right", va="center",
                    fontsize=fontsize * 0.7, color=color, zorder=5)

    def _draw_scale_bar(self, ax, region: GenomicInterval) -> None:
        """Draw a simple scale bar instead of a full axis."""
        span = region.end - region.start
        color = self.get_param("col", "darkgray")
        lwd = self.get_param("lwd", 2)
        fontsize = self.get_param("fontsize", 9)
        fontcolor = self.get_param("fontcolor", "#555555")

        # Calculate scale bar length
        scale_len = self.scale
        if 0 < scale_len <= 1:
            scale_len = span * scale_len
            # Round to a nice number
            exp = np.floor(np.log10(scale_len))
            scale_len = round(scale_len, -int(exp))
            if scale_len == 0:
                scale_len = span * self.scale

        if scale_len > span:
            scale_len = span * 0.05

        # Position scale bar at left side with some margin
        x_offset = region.start + span * 0.03
        y_center = 0.5
        tick_height = 0.2

        # Draw scale bar line
        ax.plot([x_offset, x_offset + scale_len],
                [y_center, y_center],
                color=color, linewidth=lwd, zorder=2)

        # Draw end caps
        for x in [x_offset, x_offset + scale_len]:
            ax.plot([x, x],
                    [y_center - tick_height, y_center + tick_height],
                    color=color, linewidth=lwd, zorder=2)

        # Draw label
        label = _format_genomic_position(scale_len, scale_len)
        label_x = x_offset + scale_len / 2

        if self.label_pos == "above":
            y_label = y_center + tick_height + 0.05
            va = "bottom"
        elif self.label_pos == "below":
            y_label = y_center - tick_height - 0.05
            va = "top"
        else:  # beside
            label_x = x_offset + scale_len + span * 0.01
            y_label = y_center
            va = "center"

        ax.text(label_x, y_label, label,
                ha="center", va=va, fontsize=fontsize,
                color=fontcolor, fontweight="bold", zorder=3)

        # Configure axes
        ax.set_xlim(region.start, region.end)
        ax.set_ylim(0, 1)
        ax.axis("off")


# Register class-specific display parameter overrides
from ._base import _CLASS_DISPLAY_PARAM_OVERRIDES
_CLASS_DISPLAY_PARAM_OVERRIDES["GenomeAxisTrack"] = {
    "background_title": "transparent",
    "col_border_title": "transparent",
    "show_title": False,
    "col": "darkgray",
    "col_range": "cornsilk4",
    "fill_range": "cornsilk3",
    "lwd": 2,
    "fontsize": 9,
    "fontcolor": "#808080",
}
