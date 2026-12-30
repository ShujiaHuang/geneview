"""Shared data, sizing, and rendering helpers for mutation tracks."""

from typing import Callable, List, Optional

import numpy as np
import pandas as pd

from ._base import GenomicInterval


# Physical size of one text line for a given ``cex`` — mirrors trackViewer's
# LINE-based sizing and matches ``line_coupled_radius``.
_LINE_PT = 11.0


def _validate_snp_data(df: pd.DataFrame) -> pd.DataFrame:
    """Normalise and validate a variant DataFrame."""
    df = df.copy()
    df.columns = [c.lower() for c in df.columns]
    required = {"start"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"snp_data missing required columns: {missing}")
    if "chrom" not in df.columns:
        df["chrom"] = "chr1"
    df["start"] = df["start"].astype(int)
    if "end" not in df.columns:
        df["end"] = df["start"] + 1
    else:
        df["end"] = df["end"].astype(int)
    if "score" not in df.columns:
        df["score"] = 1
    df["score"] = pd.to_numeric(df["score"], errors="coerce").fillna(1)
    return df


def _validate_features(df: Optional[pd.DataFrame]) -> Optional[pd.DataFrame]:
    """Normalise optional gene-feature data shared by mutation tracks."""
    if df is None:
        return None
    df = df.copy()
    df.columns = [c.lower() for c in df.columns]
    required = {"start", "end"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"features missing required columns: {missing}")
    if "chrom" not in df.columns:
        df["chrom"] = "chr1"
    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)
    return df


def _snp_val(snp, col: str, default):
    """Safely read an optional per-row value with NaN fallback."""
    if col not in snp.index:
        return default
    val = snp[col]
    if isinstance(val, float) and np.isnan(val):
        return default
    if isinstance(val, str) and val.strip() == "":
        return default
    return val


def _label_inches(snp_df: pd.DataFrame, cex: float) -> float:
    """Vertical room (inches) needed by the longest 90°-rotated label."""
    labels: List[str] = []
    for col in ("label", "name"):
        if col in snp_df.columns:
            vals = [str(v) for v in snp_df[col].dropna() if str(v).strip()]
            if vals:
                labels = vals
                break
    max_chars = max((len(s) for s in labels), default=0)
    # Rotated text: its length becomes vertical extent (~0.6 em per char).
    return max_chars * (6.0 * cex) * 0.6 / 72.0


def _resolve_track_height(
    height: Optional[float],
    adaptive_height: bool,
    content_estimator: Callable[[], float],
) -> float:
    """Resolve the common explicit/adaptive/content-aware track height."""
    if height is not None:
        return height
    if not adaptive_height:
        return 3.0
    content_in = content_estimator()
    return max(1.0, min(content_in / 1.2, 6.0))


def _standalone_figure_height(content_in: float) -> float:
    """Add room for x-axis ticks and margins to mutation content height."""
    return max(1.8, min(content_in + 0.6, 9.0))


def _panel_label_fontsize(
    ax,
    cex: float,
    *,
    base_size: float,
    min_size: float,
    max_fraction: float,
) -> float:
    """Scale labels by ``cex`` while respecting physical panel height."""
    base_pt = base_size * cex
    fig = ax.figure
    pos = ax.get_position()
    h_inches = pos.height * fig.get_figheight()
    max_pt = h_inches * 72.0 * max_fraction
    return min(base_pt, max(min_size, max_pt))


def _get_mutation_region(
    snp_data: pd.DataFrame,
    features: Optional[pd.DataFrame]
) -> Optional[GenomicInterval]:
    """Return the full genomic extent of variant data and features."""
    all_starts = []
    all_ends = []
    if len(snp_data) > 0:
        all_starts.append(int(snp_data["start"].min()))
        all_ends.append(int(snp_data["end"].max()))

    if features is not None and len(features) > 0:
        all_starts.append(int(features["start"].min()))
        all_ends.append(int(features["end"].max()))

    if not all_starts:
        return None

    chrom = str(snp_data["chrom"].iloc[0])
    return GenomicInterval(
        chrom=chrom,
        start=min(all_starts),
        end=max(all_ends)
    )


def _pad_region(region: GenomicInterval, fraction: float = 0.02) -> GenomicInterval:
    """Pad an automatically determined mutation region on both sides."""
    span = region.end - region.start
    return GenomicInterval(
        region.chrom,
        max(0, region.start - int(span * fraction)),
        region.end + int(span * fraction),
    )


def _parse_pie_data(pie_values, pie_colors):
    """Accept either list-like or comma-separated pie data columns."""
    if isinstance(pie_values, str):
        pie_values = [float(v) for v in pie_values.split(",")]
    if isinstance(pie_colors, str):
        pie_colors = pie_colors.split(",")
    return pie_values, pie_colors


def _render_mutation_track(
    track,
    *,
    region,
    figsize,
    title,
    show_title,
    style,
    ax,
):
    """Render a mutation track standalone or through the full track layout."""
    from ..plotstyle import resolve_style

    resolved_style = resolve_style(style) if style is not None else None

    if ax is not None:
        if region is None:
            region = track.get_region()
            if region is None:
                raise ValueError("Cannot determine region from data.")
            region = _pad_region(region)

        from ..plotstyle import use_style
        from ._track_plot import _temporary_track_state

        with use_style(resolved_style), _temporary_track_state([track]):
            ax.set_xlim(region.start, region.end)
            track.draw(ax, region)
        return ax

    from ._track_plot import plot_tracks

    if region is None:
        region = track.get_region()
        if region is not None:
            region = _pad_region(region)

    axes = plot_tracks(
        [track],
        region=region,
        figsize=figsize or (12, track._figure_height_inches()),
        title=title,
        show_title=show_title,
        style=resolved_style,
    )
    return axes[0] if isinstance(axes, list) else axes
