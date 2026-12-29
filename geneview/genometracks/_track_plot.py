"""
plot_tracks - Main orchestrator for rendering genome tracks.

Provides the ``plot_tracks()`` function which takes a list of Track objects
and renders them as a vertically stacked genome browser view, similar to
Gviz's plotTracks() function and UCSC Genome Browser output.

Uses matplotlib's GridSpec for layout management.

Ported from Gviz's plotTracks.R.
"""

from typing import Optional, List, Any, Union, Tuple
from contextlib import contextmanager
from numbers import Real
import math
import warnings

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

from ._base import Track, GenomicInterval
from ._highlight import HighlightTrack
from ._genome_axis import GenomeAxisTrack
from ._ideogram import IdeogramTrack


_SIZE_UNITS = {
    "in": 1.0,
    "inch": 1.0,
    "inches": 1.0,
    "mm": 1.0 / 25.4,
    "cm": 1.0 / 2.54,
}


def _coerce_dimension(value, name, units, *, allow_auto=False, allow_none=False):
    """Return a positive dimension in inches, or None for auto/unbounded."""
    if value is None:
        if allow_auto or allow_none:
            return None
        raise ValueError(f"{name} must be a positive number.")
    if allow_auto and isinstance(value, str) and value.lower() == "auto":
        return None
    if isinstance(value, bool) or not isinstance(value, Real):
        qualifier = " a positive number or 'auto'" if allow_auto else " a positive number"
        raise TypeError(f"{name} must be{qualifier}; got {value!r}.")
    result = float(value) * _SIZE_UNITS[units]
    if not math.isfinite(result) or result <= 0:
        raise ValueError(f"{name} must be finite and greater than zero; got {value!r}.")
    return result


def _resolve_size_spec(figsize, width, height, max_width, max_height, units,
                       style, embedded):
    """Validate public size arguments and normalize them to inches.

    ``None`` dimensions mean automatic sizing.  A style width is a default cap
    for automatic width only; explicit user dimensions are never clipped by a
    journal style.  This resolver deliberately does not measure track content.
    """
    if not isinstance(units, str) or units.lower() not in _SIZE_UNITS:
        raise ValueError(f"units must be one of {sorted(_SIZE_UNITS)}; got {units!r}.")
    units = units.lower()

    has_dimension_args = (
        width is not None or height is not None or max_width != "style"
        or max_height is not None
    )
    has_new_size_args = has_dimension_args or units != "in"
    if embedded:
        if has_new_size_args:
            raise ValueError(
                "width, height, max_width, max_height and units apply only when "
                "plot_tracks creates the figure; set the external Figure size instead."
            )
        if figsize is not None:
            warnings.warn(
                "figsize is ignored when plotting into an existing Axes; "
                "set the external Figure size instead.",
                UserWarning,
                stacklevel=3,
            )
        return None

    if figsize is not None:
        if has_dimension_args or units not in ("in", "inch", "inches"):
            raise ValueError(
                "figsize is mutually exclusive with width, height, max_width, "
                "max_height and non-inch units."
            )
        if len(figsize) != 2:
            raise ValueError("figsize must contain exactly (width, height).")
        return {
            "width": _coerce_dimension(figsize[0], "figsize[0]", "in"),
            "height": _coerce_dimension(figsize[1], "figsize[1]", "in"),
            "width_auto": False,
            "height_auto": False,
            "max_width": None,
            "max_height": None,
        }

    resolved_width = _coerce_dimension(width, "width", units, allow_auto=True)
    resolved_height = _coerce_dimension(height, "height", units, allow_auto=True)
    width_auto = resolved_width is None
    height_auto = resolved_height is None

    if max_width == "style":
        resolved_max_width = (
            float(style.tracks_figsize_width)
            if style is not None and width_auto else None
        )
    else:
        resolved_max_width = _coerce_dimension(
            max_width, "max_width", units, allow_none=True,
        )
    resolved_max_height = _coerce_dimension(
        max_height, "max_height", units, allow_none=True,
    )

    if resolved_width is not None and resolved_max_width is not None:
        if resolved_width > resolved_max_width:
            raise ValueError("Explicit width cannot exceed the explicitly supplied max_width.")
    if resolved_height is not None and resolved_max_height is not None:
        if resolved_height > resolved_max_height:
            raise ValueError("Explicit height cannot exceed max_height.")

    return {
        "width": resolved_width,
        "height": resolved_height,
        "width_auto": width_auto,
        "height_auto": height_auto,
        "max_width": resolved_max_width,
        "max_height": resolved_max_height,
    }


def find_tracks(track_list: Union[Track, List[Track]], name: Optional[str] = None,
                track_type: Optional[type] = None) -> List[Track]:
    """Find tracks by name or type in a track list.

    Similar to genomeview's ``Document.get_tracks(name)``.  This is a
    standalone utility that works with any list of :class:`Track` objects
    (e.g. the list you pass to :func:`plot_tracks`).

    Parameters
    ----------
    track_list : Track or list of Track
        The tracks to search through.
    name : str, optional
        If provided, only tracks whose ``name`` attribute matches
        (case-sensitive) are returned.
    track_type : type, optional
        If provided, only tracks that are instances of this class
        (or a subclass) are returned.

    Returns
    -------
    list of Track
        Matching tracks.

    Examples
    --------
    >>> from geneview.genometracks import find_tracks, GenomeAxisTrack, AnnotationTrack
    >>> import pandas as pd
    >>> ann = AnnotationTrack(pd.DataFrame({"chrom":["chr1"],"start":[0],"end":[100]}), name="Genes")
    >>> tracks = [GenomeAxisTrack(), ann]
    >>> matches = find_tracks(tracks, name="Genes")
    >>> len(matches), isinstance(matches[0], AnnotationTrack)
    (1, True)
    >>> axis_tracks = find_tracks(tracks, track_type=GenomeAxisTrack)
    >>> len(axis_tracks), isinstance(axis_tracks[0], GenomeAxisTrack)
    (1, True)
    """
    if isinstance(track_list, Track):
        track_list = [track_list]

    results = []
    for track in track_list:
        # Handle HighlightTrack (contains sub-tracks)
        if isinstance(track, HighlightTrack) and track.track_list:
            results.extend(find_tracks(track.track_list, name=name, track_type=track_type))
            continue

        match = True
        if name is not None and track.name != name:
            match = False
        if track_type is not None and not isinstance(track, track_type):
            match = False
        if match:
            results.append(track)

    return results


def add_panel_labels(
    axes,
    labels=None,
    *,
    fontsize=None,
    fontweight=None,
    uppercase=None,
    x_offset=-18.0,
    y_offset=6.0,
    **text_kwargs,
):
    """Annotate anchor axes with sequential panel labels (a, b, c ...).

    This is the journal-figure ``a/b/c`` sub-panel tagging helper.  Pass the
    anchor axes of each sub-panel (e.g. the list returned by
    :func:`plot_tracks`, or the list-of-lists returned by
    :func:`plot_tracks_grid`) and each panel receives a bold letter placed
    just outside its top-left corner.

    Parameters
    ----------
    axes : Axes, list of Axes, or list of (list of Axes)
        The sub-panel anchor axes.  When an element is itself a list of
        axes (one genomic view from :func:`plot_tracks_grid`), that view's
        first axes is used as the anchor.  A numpy array of axes is also
        accepted.
    labels : list of str, optional
        Explicit labels.  When ``None`` (default), sequential letters are
        generated (``a, b, c ...`` or ``A, B, C ...`` per *uppercase*).
    fontsize : float, optional
        Label font size in pt.  When ``None``, the active plot style's
        ``panel_label_fontsize`` is used (falling back to 12).
    fontweight : str, optional
        Label font weight.  When ``None``, the active style's
        ``panel_label_fontweight`` is used (falling back to ``"bold"``).
    uppercase : bool, optional
        Force upper/lower case for auto-generated letters.  When ``None``,
        taken from the active style's ``panel_label_uppercase`` (default
        lowercase, the Nature convention).
    x_offset, y_offset : float
        Offset of the label from each panel's top-left corner, in points.
        A negative *x_offset* places the label to the left of the axes.
    **text_kwargs
        Extra keyword arguments forwarded to ``Axes.text``.

    Returns
    -------
    list of matplotlib.text.Text
        The created text artists, one per labelled panel.

    Examples
    --------
    >>> axes = plot_tracks_grid([view1, view2])            # doctest: +SKIP
    >>> add_panel_labels(axes)                             # doctest: +SKIP
    """
    import string
    import matplotlib.transforms as mtransforms

    # Normalise the axes argument into a flat list of anchor axes.
    if hasattr(axes, "flat"):            # numpy ndarray of Axes
        axes = list(axes.flat)
    elif not isinstance(axes, (list, tuple)):
        axes = [axes]

    anchors = []
    for item in axes:
        if isinstance(item, (list, tuple)):
            if len(item):
                anchors.append(item[0])
        elif item is not None:
            anchors.append(item)

    # Resolve styling from the active plot style unless explicitly overridden.
    from ..plotstyle import get_active_style
    style = get_active_style()
    if fontsize is None:
        fontsize = getattr(style, "panel_label_fontsize", None) if style else None
        fontsize = fontsize if fontsize is not None else 12.0
    if fontweight is None:
        fontweight = getattr(style, "panel_label_fontweight", None) if style else None
        fontweight = fontweight or "bold"
    if uppercase is None:
        uppercase = getattr(style, "panel_label_uppercase", None) if style else None
        uppercase = bool(uppercase)

    if labels is None:
        letters = string.ascii_uppercase if uppercase else string.ascii_lowercase
        labels = [letters[i % len(letters)] for i in range(len(anchors))]

    ha = "right" if x_offset < 0 else "left"
    texts = []
    for ax, label in zip(anchors, labels):
        trans = ax.transAxes + mtransforms.ScaledTranslation(
            x_offset / 72.0, y_offset / 72.0, ax.figure.dpi_scale_trans
        )
        txt = ax.text(
            0.0, 1.0, label, transform=trans,
            fontsize=fontsize, fontweight=fontweight,
            va="bottom", ha=ha, **text_kwargs,
        )
        texts.append(txt)
    return texts


_TRANSIENT_TRACK_ATTRS = (
    "_gv_style", "_ylim", "_row_ylim", "_vis", "_target_ids",
    "_scheme_color_map", "_scheme_group_col", "_gv_color_norm",
    "_gv_mappable", "_gv_category_colors",
)
_MISSING_ATTR = object()


@contextmanager
def _temporary_track_state(tracks):
    """Isolate call-scoped track configuration from the caller's objects."""
    snapshots = []
    seen = set()
    for track in tracks:
        if id(track) in seen:
            continue
        seen.add(id(track))
        attrs = {
            name: getattr(track, name, _MISSING_ATTR)
            for name in _TRANSIENT_TRACK_ATTRS
        }
        snapshots.append((
            track, track._dp.copy(),
            getattr(track, "_explicit_params", set()).copy(), attrs,
        ))
    try:
        yield
    finally:
        for track, display_params, explicit_params, attrs in snapshots:
            track._dp = display_params
            track._explicit_params = explicit_params
            for name, value in attrs.items():
                if value is _MISSING_ATTR:
                    if hasattr(track, name):
                        delattr(track, name)
                else:
                    setattr(track, name, value)


def _apply_style_to_tracks(tracks, style):
    """Apply style defaults without overriding explicit user parameters."""
    if style is None:
        return
    overrides = style.to_track_params()
    for track in tracks:
        # The temporary attribute serves Track.draw() methods that support
        # direct standalone styling via _active_style().  It is restored by
        # _temporary_track_state() after rendering.
        track._gv_style = style
        explicit = getattr(track, "_explicit_params", set())
        for key, value in overrides.items():
            if key not in explicit:
                track._dp[key] = value


def plot_tracks(
    track_list: Union[Track, List[Track]],
    region: Optional[GenomicInterval] = None,
    sizes: Optional[List[float]] = None,
    title: Optional[str] = None,
    title_width: float = 0.08,
    extend_left: Union[int, float] = 0,
    extend_right: Union[int, float] = 0,
    figsize: Optional[Tuple[float, float]] = None,
    ax: Optional[Any] = None,
    main: Optional[str] = None,
    fontsize_main: float = 14,
    chromosome: Optional[str] = None,
    show_title: bool = True,
    reverse_strand: bool = False,
    style: Optional[Union[str, "PlotStyle"]] = None,
    cex: Optional[float] = None,
    add: bool = False,
    ylim: Optional[Tuple[float, float]] = None,
    scheme: Optional[str] = None,
    panel_only: bool = False,
    margin: float = 6,
    inner_margin: float = 3,
    width: Optional[Union[float, str]] = None,
    height: Optional[Union[float, str]] = None,
    max_width: Optional[Union[float, str]] = "style",
    max_height: Optional[float] = None,
    units: str = "in",
    **kwargs,
) -> List:
    """Plot one or more genome tracks in a vertically stacked layout.

    This is the main entry point for rendering genome browser-style plots.
    Each track is drawn in its own panel, stacked vertically and sharing
    the same genomic x-axis coordinates. The output resembles the UCSC
    Genome Browser display.

    Parameters
    ----------
    track_list : Track or list of Track
        A single Track or list of Track objects to plot.
    region : GenomicInterval, optional
        The genomic region to display. If None, auto-derived from tracks.
    sizes : list of float, optional
        Relative vertical sizes for each track. If None, uses each track's
        ``height`` attribute.
    title : str, optional
        Main title for the entire plot.
    title_width : float
        Fraction of figure width used for track title panels. Default is 0.08.
    extend_left : int or float
        Extend the plotting range to the left. If a float between -1 and 1
        (exclusive), interpreted as a fraction of the region span.
    extend_right : int or float
        Extend the plotting range to the right. Same fractional semantics.
    show_title : bool
        Whether to show track title panels on the left. Default is True.
    reverse_strand : bool
        If True, reverse the x-axis so 3' is on the left. Default is False.
    figsize : tuple of float, optional
        Figure size (width, height) in inches. Auto-computed if None.
    ax : matplotlib Axes, optional
        If provided, plot into this single axes (no title panels or stacking).
    main : str, optional
        Alias for ``title`` parameter.
    fontsize_main : float
        Font size for the main title. Default is 14.
    chromosome : str, optional
        Force a specific chromosome for all tracks.
    style : str or PlotStyle, optional
        Registered style name or a :class:`~geneview.plotstyle.PlotStyle`
        instance. When provided, the style's font sizes, colours, figure
        dimensions, and track-panel settings are applied during this call.
        Explicit track display parameters take precedence. ``None`` preserves
        the legacy track defaults and currently active matplotlib rcParams.
        Track objects are restored before this function returns or raises.
    cex : float, optional
        Global font expansion factor applied to all track text elements.
        Multiplies the track's existing fontsize.  Default is None (no change).
    add : bool
        If True, plot into an existing axes without creating a new figure.
        Requires ``ax`` to be provided.  Default is False.
    ylim : tuple of float, optional
        Global y-axis limits applied to all DataTrack panels.
    scheme : str, optional
        Name of a color scheme to apply to GeneRegionTrack and
        AnnotationTrack objects (e.g. ``"genes"``, ``"transcripts"``).
    panel_only : bool
        If True, draw only the data panels without title panels and
        without creating a new figure. Useful for embedding tracks in
        larger matplotlib layouts. Implies ``add=True``. Default is False.
    margin : float
        Pixel margin around the entire plot. Translated to
        ``subplots_adjust`` values. Default is 6 (Gviz-compatible).
    inner_margin : float
        Inner margin between title and data panels in pixels.
        Controls ``wspace`` in the GridSpec. Default is 3.
    width, height : float, "auto", or None, optional
        Independent figure dimensions. Numeric values are exact; ``"auto"``
        and ``None`` request renderer-measured sizing from track weights,
        visible labels, legends, and margins. Explicit values take precedence
        over journal-style dimensions and are not clipped by style limits.
    max_width : float, "style", or None, optional
        Upper bound for automatic width. The default ``"style"`` uses the
        requested style's ``tracks_figsize_width``. ``None`` disables that cap.
        A numeric bound never clips an explicit width; a conflicting explicit
        width larger than the bound raises ``ValueError`` instead.
    max_height : float or None, optional
        Upper bound for automatic height, with the same explicit-dimension
        conflict rule as ``max_width``. ``None`` means no bound.
    units : {"in", "inch", "inches", "mm", "cm"}, optional
        Unit for the new width/height and maximum-size arguments. ``figsize``
        remains in inches for matplotlib compatibility. Default is ``"in"``.

        Size arguments apply only when this function creates the figure. When
        ``ax``, ``add`` or ``panel_only`` selects an existing axes, the caller
        owns the figure geometry: new size arguments raise ``ValueError`` and
        legacy ``figsize`` is ignored with a ``UserWarning``.
    **kwargs
        Additional display parameters applied to all tracks.

    Returns
    -------
    list
        List of matplotlib Axes objects, one per track.

    Examples
    --------
    >>> import pandas as pd
    >>> from geneview.genometracks import (
    ...     plot_tracks, GenomeAxisTrack, AnnotationTrack,
    ...     GeneRegionTrack, DataTrack, GenomicInterval,
    ... )
    >>> data = pd.DataFrame({
    ...     "chrom": ["chr7"] * 4,
    ...     "start": [2000000, 2070000, 2100000, 2160000],
    ...     "end":   [2050000, 2130000, 2150000, 2170000],
    ...     "strand": ["-", "+", "-", "-"],
    ...     "name": ["feat1", "feat2", "feat3", "feat4"],
    ... })
    >>> ax_track = GenomeAxisTrack()
    >>> ann_track = AnnotationTrack(data)
    >>> region = GenomicInterval("chr7", 2000000, 2200000)
    >>> axes = plot_tracks([ax_track, ann_track], region=region)

    Plot with custom figure size and title:

    >>> axes = plot_tracks(
    ...     [ax_track, ann_track],
    ...     region=region,
    ...     figsize=(12, 6),
    ...     title="My Genomic Region",
    ... )
    """
    # Normalize input
    if isinstance(track_list, Track):
        track_list = [track_list]

    if main is not None and title is None:
        title = main

    # Resolve names and custom PlotStyle objects through one boundary.
    from ..plotstyle import use_style as _use_style, resolve_style as _resolve_style
    resolved_style = _resolve_style(style) if style is not None else None

    size_spec = _resolve_size_spec(
        figsize, width, height, max_width, max_height, units,
        resolved_style, embedded=ax is not None or add or panel_only,
    )

    # Expand HighlightTrack objects
    expanded_tracks, highlights = _expand_tracks(track_list)

    if not expanded_tracks:
        raise ValueError("No tracks to plot.")

    # Overlay children share the container's panel but still receive
    # call-scoped parameters and state isolation.
    nested_tracks = _collect_overlay_children(expanded_tracks)
    param_tracks = expanded_tracks + nested_tracks

    with _temporary_track_state(expanded_tracks + highlights + nested_tracks):
        # Build per-highlight target-panel mapping (Bug 1 fix)
        for hl in highlights:
            hl._target_ids = set(id(t) for t in hl.track_list)

        # Apply style-level defaults before call-scoped user overrides.
        _apply_style_to_tracks(param_tracks, resolved_style)

        # Apply global cex factor to all tracks without accumulating state.
        if cex is not None:
            for track in param_tracks:
                current_fs = track.get_param("fontsize", 10)
                track._dp["fontsize"] = current_fs * cex

        # Apply color scheme to applicable tracks
        if scheme is not None:
            from ._schemes import apply_scheme
            for track in param_tracks:
                from ._gene_region import GeneRegionTrack
                from ._annotation import AnnotationTrack
                if isinstance(track, (GeneRegionTrack, AnnotationTrack)):
                    apply_scheme(track, scheme)

        # Apply global ylim to DataTrack objects
        if ylim is not None:
            from ._data_track import DataTrack
            for track in param_tracks:
                if isinstance(track, DataTrack):
                    track._ylim = ylim

        # Apply global display parameters to all tracks
        if kwargs:
            for track in param_tracks:
                track.set_params(kwargs)

        # Determine chromosome
        if chromosome is not None:
            target_chrom = chromosome
        else:
            target_chrom = _determine_chromosome(expanded_tracks)

        # Determine plotting region
        if region is None:
            region = _determine_region(expanded_tracks, target_chrom)
            if region is None:
                raise ValueError(
                    "Cannot determine plotting region. Please provide a 'region' "
                    "parameter or ensure tracks contain data."
                )

        # Apply extensions (support fractional values like Gviz)
        span = region.end - region.start
        ext_l = int(extend_left * span) if isinstance(extend_left, float) and -1 < extend_left < 1 else int(extend_left)
        ext_r = int(extend_right * span) if isinstance(extend_right, float) and -1 < extend_right < 1 else int(extend_right)
        region = region.extend(left=ext_l, right=ext_r)

        # Keep relative track sizes in their original units.  GridSpec only
        # needs ratios, while automatic figure height needs the unnormalised
        # weights so that adding tracks cannot collapse back to one height.
        if sizes is None:
            sizes = [t.height for t in expanded_tracks]
        else:
            sizes = list(sizes)
        if len(sizes) != len(expanded_tracks):
            raise ValueError("sizes must contain one positive value per track.")
        if any(
            isinstance(s, bool) or not isinstance(s, Real)
            or not math.isfinite(s) or s <= 0 for s in sizes
        ):
            raise ValueError("sizes must contain only finite, positive values.")

        # Render under the resolved style so its rcParams apply to figure
        # creation and drawing. use_style(None) preserves the caller's context.
        with _use_style(resolved_style):
            # Simple mode: plotting into a provided axes or add mode
            if ax is not None or add or panel_only:
                if ax is None:
                    ax = plt.gca()
                axes_list = _plot_single_ax(expanded_tracks, highlights, ax, region)
            else:
                # Full layout mode with title panels
                axes_list = _plot_full_layout(
                    expanded_tracks, highlights, region, sizes,
                    title_width, title, figsize, fontsize_main,
                    show_title=show_title,
                    style=resolved_style,
                    size_spec=size_spec,
                    margin=margin,
                    inner_margin=inner_margin,
                )
            if reverse_strand:
                for a in axes_list:
                    a.invert_xaxis()
    return axes_list


def _expand_tracks(track_list: List[Track]) -> Tuple[List[Track], List[HighlightTrack]]:
    """Expand HighlightTrack objects, returning flat track list and highlights."""
    expanded = []
    highlights = []

    for track in track_list:
        if isinstance(track, HighlightTrack):
            # Extract contained tracks and record the highlight
            highlights.append(track)
            if track.track_list:
                expanded.extend(track.track_list)
            # If no contained tracks, the highlight still needs a region reference
        else:
            expanded.append(track)

    return expanded, highlights


def _collect_overlay_children(tracks: List[Track]) -> List[Track]:
    """Return tracks nested inside OverlayTrack containers (recursively).

    Overlay children share their container's panel instead of getting one of
    their own, so they are not part of the expanded panel list.  Call-scoped
    styling, cex, schemes, ylim and kwargs must still reach them, and their
    state must be snapshotted/restored like top-level tracks.
    """
    from ._overlay import OverlayTrack

    nested: List[Track] = []
    seen = set()

    def visit(container):
        for child in getattr(container, "track_list", None) or []:
            if id(child) in seen:
                continue

            seen.add(id(child))
            nested.append(child)
            if isinstance(child, (OverlayTrack, HighlightTrack)):
                visit(child)

    for track in tracks:
        if isinstance(track, OverlayTrack):
            visit(track)
    return nested


def _determine_chromosome(tracks: List[Track]) -> Optional[str]:
    """Determine the chromosome from the track list."""
    for track in tracks:
        region = track.get_region()
        if region is not None:
            return region.chrom
    return None


def _determine_region(tracks: List[Track], chrom: Optional[str]) -> Optional[GenomicInterval]:
    """Determine the plotting region from track data."""
    if chrom is None:
        return None

    min_start = None
    max_end = None

    for track in tracks:
        region = track.get_region()
        if region is not None and region.chrom == chrom:
            if min_start is None or region.start < min_start:
                min_start = region.start
            if max_end is None or region.end > max_end:
                max_end = region.end

    if min_start is not None and max_end is not None:
        return GenomicInterval(chrom=chrom, start=min_start, end=max_end)
    return None


def _plot_single_ax(
    tracks: List[Track],
    highlights: List[HighlightTrack],
    ax,
    region: GenomicInterval,
) -> List:
    """Plot all tracks into a single axes (simple mode)."""
    from ._data_accessories import prepare_data_track_rendering
    from ._data_track import DataTrack

    prepare_data_track_rendering(tracks, region)
    if any(
        isinstance(track, DataTrack) and (
            track._colorbar_mode != "none"
            or track._legend_mode in ("right", "figure")
        ) for track in tracks
    ):
        raise ValueError(
            "External colorbars and right/figure legends require plot_tracks to "
            "create the figure. Embedded Axes keep their existing geometry; "
            "create separate legend/colorbar artists in the caller's layout instead."
        )
    track_id_to_ax = {id(t): ax for t in tracks}

    for track in tracks:
        track.draw(ax, region)

    # Apply highlights only to targeted track panels (Bug 1 fix)
    for hl in highlights:
        target_ids = getattr(hl, '_target_ids', set())
        if any(tid in track_id_to_ax for tid in target_ids):
            hl.draw_highlights(track_id_to_ax[next(iter(target_ids))], region)

    return [ax]


def _visible_artist_bbox(artist, renderer):
    """Return a finite artist bbox, ignoring hidden or empty decorations."""
    if artist is None or not artist.get_visible():
        return None
    if isinstance(artist, matplotlib.text.Text) and not artist.get_text():
        return None
    try:
        bbox = artist.get_window_extent(renderer=renderer)
    except (AttributeError, RuntimeError, ValueError):
        return None
    if not np.all(np.isfinite(bbox.extents)) or bbox.width < 0 or bbox.height < 0:
        return None
    return bbox


def _drawn_ticklabels(axis):
    """Return labels for major ticks inside the axis's current view interval."""
    lower, upper = sorted(axis.get_view_interval())
    labels = []
    locations = axis.get_majorticklocs()
    for location, tick in zip(locations, axis.get_major_ticks()):
        if not tick.get_visible() or not lower <= location <= upper:
            continue
        labels.extend((tick.label1, tick.label2))
    return labels


def _axes_decoration_artists(ax):
    """Collect text and legend artists without the Axes background patch."""
    artists = list(ax.texts)
    artists.extend((ax.title, ax._left_title, ax._right_title,
                    ax.xaxis.label, ax.yaxis.label))
    if ax.axison:
        artists.extend(_drawn_ticklabels(ax.xaxis))
        artists.extend(_drawn_ticklabels(ax.yaxis))
    artists.append(ax.get_legend())
    return artists


def _axes_decorations(ax, renderer):
    """Measure text and legends without treating the Axes patch as content."""
    boxes = []
    for artist in _axes_decoration_artists(ax):
        bbox = _visible_artist_bbox(artist, renderer)
        if bbox is not None:
            boxes.append(bbox)
    return boxes


def _required_data_width(ax, track, renderer):
    """Estimate the panel width needed by labels on each text baseline."""
    dpi = ax.figure.dpi
    pad = 2.0 * dpi / 72.0
    ax_bbox = ax.get_window_extent(renderer=renderer)
    current_width = max(ax_bbox.width, 1.0)
    required = 0.75 * dpi  # Keep a useful genomic plotting area.

    labels = []
    if ax.axison:
        labels.extend(_drawn_ticklabels(ax.xaxis))
    if isinstance(track, GenomeAxisTrack):
        labels.extend(ax.texts)

    baselines = {}
    for label in labels:
        bbox = _visible_artist_bbox(label, renderer)
        if bbox is None:
            continue
        required = max(required, bbox.width + 2 * pad)
        baseline = round((bbox.y0 + bbox.y1) / 2.0, 1)
        baselines.setdefault(baseline, []).append(bbox)

    for boxes in baselines.values():
        boxes.sort(key=lambda box: (box.x0 + box.x1) / 2.0)
        for left, right in zip(boxes, boxes[1:]):
            left_center = (left.x0 + left.x1) / 2.0
            right_center = (right.x0 + right.x1) / 2.0
            distance = right_center - left_center
            if distance <= 0:
                continue
            needed = (left.width + right.width) / 2.0 + 2 * pad
            required = max(required, current_width * needed / distance)

    legend = ax.get_legend()
    legend_bbox = _visible_artist_bbox(legend, renderer)
    if legend_bbox is not None:
        required = max(required, legend_bbox.width + 2 * pad)
    return required / dpi


def _measure_full_layout(fig, tracks, axes_list, title_axes, title_ax,
                         sizes, height_per_track, show_title, title_width,
                         margin, inner_margin, accessories=None,
                         figure_legend=None):
    """Return a physical layout specification measured in inches."""
    from ._data_accessories import position_track_legends

    accessories = accessories or []
    renderer = fig.canvas.get_renderer()
    position_track_legends(accessories, renderer)
    dpi = fig.dpi
    pad = 2.0 / 72.0
    margin_w = margin / dpi
    margin_h = margin / dpi

    track_heights = []
    title_min_widths = []
    data_width = 0.75
    left_overflow = 0.0
    right_overflow = 0.0
    bottom_overflow = 0.0
    top_overflow = 0.0

    for i, (track, ax) in enumerate(zip(tracks, axes_list)):
        minimum_height = sizes[i] * height_per_track
        ax_bbox = ax.get_window_extent(renderer=renderer)
        boxes = _axes_decorations(ax, renderer)
        if boxes:
            left_overflow = max(
                left_overflow,
                max(0.0, ax_bbox.x0 - min(box.x0 for box in boxes)) / dpi,
            )
            right_overflow = max(
                right_overflow,
                max(0.0, max(box.x1 for box in boxes) - ax_bbox.x1) / dpi,
            )

        legend_bbox = _visible_artist_bbox(ax.get_legend(), renderer)
        if legend_bbox is not None:
            minimum_height = max(minimum_height, legend_bbox.height / dpi + 2 * pad)
        if isinstance(track, GenomeAxisTrack) and ax.texts:
            text_heights = [
                bbox.height for bbox in
                (_visible_artist_bbox(text, renderer) for text in ax.texts)
                if bbox is not None
            ]
            if text_heights:
                minimum_height = max(
                    minimum_height, 2 * max(text_heights) / dpi + 2 * pad,
                )
        track_heights.append(minimum_height)
        data_width = max(data_width, _required_data_width(ax, track, renderer))

        title_boxes = []
        if show_title:
            title_boxes = [
                bbox for bbox in
                (_visible_artist_bbox(text, renderer) for text in title_axes[i].texts)
                if bbox is not None
            ]
        title_min_widths.append(
            max((box.width / dpi + 2 * pad for box in title_boxes), default=2 * pad)
        )
        track_heights[i] = max(
            track_heights[i],
            max((box.height / dpi + 2 * pad for box in title_boxes), default=0.0),
        )

    accessory_min_height = 0.0
    accessory_canvas_overflow = 0.0
    for record in accessories:
        if record["kind"] != "colorbar":
            continue

        cax = record["ax"]
        cax_bbox = cax.get_window_extent(renderer=renderer)
        boxes = [cax_bbox] + _axes_decorations(cax, renderer)
        accessory_canvas_overflow = max(
            accessory_canvas_overflow,
            max(0.0, max(box.x1 for box in boxes) - fig.bbox.x1) / dpi,
        )
        anchor_ax = axes_list[record["tracks"][0]]
        subplotspec = anchor_ax.get_subplotspec()
        if subplotspec is not None:
            cell_right = subplotspec.get_position(fig).x1 * fig.bbox.width
            right_overflow = max(
                right_overflow,
                max(0.0, max(box.x1 for box in boxes) - cell_right) / dpi,
            )
        member_boxes = [
            axes_list[index].get_window_extent(renderer=renderer)
            for index in record["tracks"]
        ]
        if 0 in record["tracks"]:
            top_overflow = max(
                top_overflow,
                max(0.0, max(box.y1 for box in boxes)
                    - max(box.y1 for box in member_boxes)) / dpi,
            )
        if len(axes_list) - 1 in record["tracks"]:
            bottom_overflow = max(
                bottom_overflow,
                max(0.0, min(box.y0 for box in member_boxes)
                    - min(box.y0 for box in boxes)) / dpi,
            )
        if len(record["tracks"]) == 1:
            index = record["tracks"][0]
            tick_heights = [
                bbox.height / dpi for bbox in
                (_visible_artist_bbox(label, renderer)
                 for label in _drawn_ticklabels(cax.yaxis))
                if bbox is not None
            ]
            if tick_heights:
                track_heights[index] = max(
                    track_heights[index],
                    max(0.4, 2 * max(tick_heights) + 4 * pad),
                )

    figure_legend_width = 0.0
    figure_canvas_overflow = 0.0
    if figure_legend is not None:
        legend_bbox = _visible_artist_bbox(figure_legend, renderer)
        if legend_bbox is not None:
            figure_legend_width = legend_bbox.width / dpi + 2 * pad
            accessory_min_height = legend_bbox.height / dpi + 2 * pad
            if getattr(figure_legend, "_gv_layout_positioned", False):
                figure_canvas_overflow = max(0.0, legend_bbox.x1 - fig.bbox.x1) / dpi
    if accessory_min_height > sum(track_heights) and sum(track_heights) > 0:
        scale = accessory_min_height / sum(track_heights)
        track_heights = [height * scale for height in track_heights]

    if axes_list:
        bottom_boxes = _axes_decorations(axes_list[-1], renderer)
        bottom_ax = axes_list[-1].get_window_extent(renderer=renderer)
        if bottom_boxes:
            bottom_overflow = max(
                bottom_overflow,
                max(0.0, bottom_ax.y0 - min(box.y0 for box in bottom_boxes)) / dpi,
            )
        top_ax = axes_list[0].get_window_extent(renderer=renderer)
        top_boxes = _axes_decorations(axes_list[0], renderer)
        if top_boxes:
            top_overflow = max(
                top_overflow,
                max(0.0, max(box.y1 for box in top_boxes) - top_ax.y1) / dpi,
            )

    main_title_width = 0.0
    main_title_height = 0.0
    if title_ax is not None:
        title_boxes = [
            bbox for bbox in
            (_visible_artist_bbox(text, renderer) for text in title_ax.texts)
            if bbox is not None
        ]
        main_title_width = max(
            (box.width / dpi for box in title_boxes), default=0.0,
        )
        main_title_height = max(
            (box.height / dpi + 2 * pad for box in title_boxes), default=0.0,
        )

    inner_gap = inner_margin / dpi
    if show_title:
        inner_gap = max(inner_gap, left_overflow + pad)
        left = margin_w
    else:
        left = margin_w + left_overflow + (pad if left_overflow else 0.0)

    right = margin_w + right_overflow + (pad if right_overflow else 0.0)
    right += figure_legend_width + figure_canvas_overflow
    if any(record["kind"] == "colorbar" for record in accessories):
        # A multi-Axes colorbar divider follows the subplot boundary. Include
        # residual canvas overflow as well as cell overflow so its labels do
        # not merely chase the right edge on each resizing pass.
        right += 2 * pad + accessory_canvas_overflow

    bottom = margin_h + bottom_overflow + (pad if bottom_overflow else 0.0)
    top = margin_h + top_overflow + (pad if top_overflow else 0.0)

    if show_title:
        data_ratio = 1.0 - title_width
        width = left + right + inner_gap + data_width / data_ratio
        for title_min in title_min_widths:
            width = max(
                width,
                left + right + inner_gap + title_min / title_width,
            )
    else:
        width = left + right + data_width
    width = max(width, main_title_width + left + right)

    row_heights = ([main_title_height] if title_ax is not None else []) + track_heights
    grid_height = sum(row_heights)
    if len(row_heights) > 1:
        grid_height += 0.05 * (len(row_heights) - 1) * np.mean(row_heights)
    height = grid_height + bottom + top

    current_wspace = 0.0
    if show_title and title_axes and axes_list:
        title_bbox = title_axes[0].get_window_extent(renderer=renderer)
        data_bbox = axes_list[0].get_window_extent(renderer=renderer)
        average_width = max((title_bbox.width + data_bbox.width) / 2.0, 1.0)
        current_wspace = inner_gap * dpi / average_width

    return {
        "width": width,
        "height": height,
        "left": left,
        "right": right,
        "bottom": bottom,
        "top": top,
        "row_heights": row_heights,
        "wspace": current_wspace,
    }


def _apply_full_layout(fig, gs, measured, size_spec, figure_legend=None):
    """Apply measured dimensions while preserving explicit user dimensions."""
    width = measured["width"] if size_spec["width_auto"] else size_spec["width"]
    height = measured["height"] if size_spec["height_auto"] else size_spec["height"]
    if size_spec["width_auto"] and size_spec["max_width"] is not None:
        width = min(width, size_spec["max_width"])
    if size_spec["height_auto"] and size_spec["max_height"] is not None:
        height = min(height, size_spec["max_height"])
    width = max(width, 0.1)
    height = max(height, 0.1)
    fig.set_size_inches(width, height, forward=True)

    if measured["row_heights"]:
        gs.set_height_ratios(measured["row_heights"])
    gs.wspace = measured["wspace"]

    left_inches = measured["left"]
    right_inches = measured["right"]
    bottom_inches = measured["bottom"]
    top_inches = measured["top"]
    if left_inches + right_inches < width - 0.05:
        left = left_inches / width
        right = 1.0 - right_inches / width
    else:
        left, right = 0.0, 1.0
    if bottom_inches + top_inches < height - 0.05:
        bottom = bottom_inches / height
        top = 1.0 - top_inches / height
    else:
        bottom, top = 0.0, 1.0

    fig.subplots_adjust(left=left, right=right, bottom=bottom, top=top)
    accessories = getattr(fig, "_gv_accessories", None)
    if accessories or figure_legend is not None:
        # Refresh artist extents after resizing before deriving pixel anchors.
        fig.canvas.draw()
        from ._data_accessories import position_colorbars, position_figure_legend
        position_colorbars(accessories or [], fig.canvas.get_renderer())
    if figure_legend is not None:
        position_figure_legend(figure_legend, width, right_inches, accessories)


def _warn_for_figure_overflow(fig, axes_list, title_axes, title_ax,
                              accessories=None, figure_legend=None):
    """Diagnose measured decorations that still extend beyond the canvas."""
    renderer = fig.canvas.get_renderer()
    canvas = fig.bbox
    accessories = accessories or []
    axes = list(axes_list) + list(title_axes)
    axes.extend(record["ax"] for record in accessories if record["kind"] == "colorbar")
    if title_ax is not None:
        axes.append(title_ax)
    for ax in axes:
        for artist in _axes_decoration_artists(ax):
            bbox = _visible_artist_bbox(artist, renderer)
            if bbox is None:
                continue
            if (bbox.x0 < canvas.x0 - 1 or bbox.x1 > canvas.x1 + 1
                    or bbox.y0 < canvas.y0 - 1 or bbox.y1 > canvas.y1 + 1):
                detail = (
                    f" ({artist.get_text()!r})"
                    if isinstance(artist, matplotlib.text.Text) else " (legend)"
                )
                warnings.warn(
                    "Track labels, legends or colorbars exceed the figure bounds"
                    f"{detail}; increase the affected width/height or its "
                    "automatic-size maximum.",
                    UserWarning,
                    stacklevel=3,
                )
                return

    if figure_legend is not None:
        bbox = _visible_artist_bbox(figure_legend, renderer)
        if bbox is not None and (
            bbox.x0 < canvas.x0 - 1 or bbox.x1 > canvas.x1 + 1
            or bbox.y0 < canvas.y0 - 1 or bbox.y1 > canvas.y1 + 1
        ):
            warnings.warn(
                "Track labels, legends or colorbars exceed the figure bounds "
                "(figure legend); increase the affected width/height or its "
                "automatic-size maximum.",
                UserWarning,
                stacklevel=3,
            )


def _plot_full_layout(
    tracks: List[Track],
    highlights: List[HighlightTrack],
    region: GenomicInterval,
    sizes: List[float],
    title_width: float,
    title: Optional[str],
    figsize: Optional[Tuple[float, float]],
    fontsize_main: float,
    show_title: bool = True,
    style=None,
    size_spec=None,
    margin: float = 6,
    inner_margin: float = 3,
) -> List:
    """Plot tracks with full layout and renderer-measured automatic sizing."""
    from ._data_accessories import (
        prepare_data_track_rendering, create_track_accessories,
        create_figure_legend,
    )

    prepare_data_track_rendering(tracks, region)
    n_tracks = len(tracks)
    has_title = show_title and title is not None and title != ""
    if show_title and not 0 < title_width < 1:
        raise ValueError("title_width must be between 0 and 1 when titles are shown.")

    if style is not None:
        default_width = style.tracks_figsize_width
        height_per_track = style.tracks_height_per_track
    else:
        default_width = 12
        height_per_track = 1.2

    if figsize is None:
        width = size_spec["width"]
        if size_spec["width_auto"]:
            width = default_width
            if size_spec["max_width"] is not None:
                width = min(width, size_spec["max_width"])
        height = size_spec["height"]
        if size_spec["height_auto"]:
            height = 1.0 + sum(sizes) * height_per_track
            if size_spec["max_height"] is not None:
                height = min(height, size_spec["max_height"])
        figsize = (width, height)

    fig = plt.figure(figsize=figsize, facecolor="white")
    n_rows = n_tracks + (1 if has_title else 0)
    width_ratios = [title_width, 1.0 - title_width] if show_title else [0, 1.0]
    gs = gridspec.GridSpec(
        n_rows, 2,
        width_ratios=width_ratios,
        height_ratios=([0.3] if has_title else []) + list(sizes),
        hspace=0.05,
        wspace=max(0, inner_margin / 100.0) if show_title else 0,
    )

    axes_list = []
    title_axes = []
    row_offset = 1 if has_title else 0
    title_ax = None
    if has_title:
        title_ax = fig.add_subplot(gs[0, :])
        title_ax.text(0.5, 0.5, title, ha="center", va="center",
                      fontsize=fontsize_main, fontweight="bold",
                      transform=title_ax.transAxes)
        title_ax.axis("off")

    for i, track in enumerate(tracks):
        row = row_offset + i
        ax_title = fig.add_subplot(gs[row, 0])
        title_axes.append(ax_title)
        ax_data = fig.add_subplot(gs[row, 1])
        axes_list.append(ax_data)
        track.draw(ax_data, region)

        if show_title:
            _draw_title_panel(ax_title, track, region)
        else:
            ax_title.axis("off")

        for hl in highlights:
            target_ids = getattr(hl, '_target_ids', set())
            if id(track) in target_ids:
                hl.draw_highlights(ax_data, region)

        is_last = (i == n_tracks - 1)
        is_genome_axis = isinstance(track, GenomeAxisTrack)
        is_ideogram = isinstance(track, IdeogramTrack)
        tick_fs = style.tracks_tick_fontsize if style is not None else 7

        if not is_last and not is_genome_axis and not is_ideogram:
            ax_data.set_xticklabels([])
        elif is_last and not is_genome_axis and not is_ideogram:
            span = region.end - region.start
            from ._base import _genomic_position_formatter
            ax_data.xaxis.set_major_formatter(_genomic_position_formatter(span))
            ax_data.tick_params(axis="x", labelsize=tick_fs)
            ax_data.spines["bottom"].set_visible(True)
            ax_data.spines["bottom"].set_color(
                style.tracks_axis_color if style is not None else "darkgray"
            )
            ax_data.spines["bottom"].set_linewidth(
                style.tracks_axis_linewidth if style is not None else 0.8
            )
        else:
            ax_data.set_xticklabels([])

    accessories = create_track_accessories(fig, tracks, axes_list)
    fig._gv_accessories = accessories
    figure_legend = create_figure_legend(fig, tracks, axes_list)

    # Text metrics are stable in points, whereas tick locations and GridSpec
    # geometry depend on figure size.  A few bounded passes let both converge.
    for _ in range(8 if accessories else 3):
        fig.canvas.draw()
        measured = _measure_full_layout(
            fig, tracks, axes_list, title_axes, title_ax,
            sizes, height_per_track, show_title, title_width,
            margin, inner_margin, accessories, figure_legend,
        )
        _apply_full_layout(fig, gs, measured, size_spec, figure_legend)
    fig.canvas.draw()

    from ._data_accessories import position_track_legends
    position_track_legends(accessories, fig.canvas.get_renderer())
    fig.canvas.draw()
    _warn_for_figure_overflow(
        fig, axes_list, title_axes, title_ax, accessories, figure_legend,
    )
    return axes_list


def _draw_title_panel(ax, track: Track, region: GenomicInterval) -> None:
    """Draw the title panel for a track (left side label).

    Mimics Gviz's title panel: lightgray background, white bold text
    rotated 90°, transparent border by default.
    """
    show_title = track.get_param("show_title", True)
    if not show_title:
        ax.axis("off")
        return

    bg_color = track.get_param("background_title", "#D3D3D3")
    text_color = track.get_param("col_title", "white")
    fontsize = track.get_param("fontsize_title", 10)
    fontface = track.get_param("fontface_title", "bold")
    rotation = track.get_param("rotation_title", 90)

    # Background
    ax.set_facecolor(bg_color)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    # Track name text
    weight = "bold" if fontface == "bold" else "normal"
    style = "italic" if fontface == "italic" else "normal"

    if rotation == 90:
        ax.text(0.5, 0.5, track.name,
                ha="center", va="center", rotation=90,
                fontsize=fontsize, color=text_color,
                fontweight=weight, fontstyle=style,
                transform=ax.transAxes)
    elif rotation != 0:
        ax.text(0.5, 0.5, track.name,
                ha="center", va="center", rotation=rotation,
                fontsize=fontsize, color=text_color,
                fontweight=weight, fontstyle=style,
                transform=ax.transAxes)
    else:
        ax.text(0.1, 0.5, track.name,
                ha="left", va="center",
                fontsize=fontsize, color=text_color,
                fontweight=weight, fontstyle=style,
                transform=ax.transAxes)

    # Border — Gviz default is transparent (no visible border)
    border_color = track.get_param("col_border_title", "transparent")
    # Matplotlib doesn't understand "transparent"; convert to "none"
    if border_color == "transparent":
        border_color = "none"
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color(border_color)
        spine.set_linewidth(0.5)

    ax.set_xticks([])
    ax.set_yticks([])
