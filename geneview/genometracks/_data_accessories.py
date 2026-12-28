"""Shared colour scales and legends for numeric genome tracks."""

from collections import OrderedDict

import numpy as np
from matplotlib.colors import Normalize, to_rgba

from ._data_track import DataTrack


def _colour_group(track):
    if track.colorbar_group is not None:
        return ("group", str(track.colorbar_group))
    
    if track._colorbar_mode == "shared":
        return ("shared",)
    
    return None


def _cmap_signature(track):
    cmap = track._get_color_cmap()
    samples = np.ascontiguousarray(cmap(np.linspace(0.0, 1.0, 256)))
    return cmap.name, samples.tobytes()


def prepare_figure_legend_colors(tracks):
    """Reuse one categorical sample-to-colour map across all figure sections."""
    selected = [
        track for track in tracks
        if isinstance(track, DataTrack) and track._legend_mode == "figure"
    ]
    if not selected:
        return

    shared = getattr(selected[0], "_gv_category_colors", None)
    if shared is None:
        shared = {}

    for track in selected:
        track._gv_category_colors = shared


def prepare_data_track_rendering(tracks, region, regions=None):
    """Resolve call-scoped colour scales, optionally across multiple regions."""
    numeric = [track for track in tracks if isinstance(track, DataTrack)]
    prepare_figure_legend_colors(numeric)
    if regions is None:
        track_regions = [region] * len(tracks)
    else:
        track_regions = list(regions)
        if len(track_regions) != len(tracks):
            raise ValueError("regions must contain one entry per track.")

    groups = OrderedDict()
    for index, track in enumerate(tracks):
        if (not isinstance(track, DataTrack) or track.plot_type not in ("heatmap", "gradient")):
            continue
        
        if track.colorbar_range is not None:
            track._gv_color_norm = Normalize(*track.colorbar_range)
            
        key = _colour_group(track)
        if key is not None:
            groups.setdefault(key, []).append(index)

    for indices in groups.values():
        members = [tracks[index] for index in indices]
        signatures = {_cmap_signature(track) for track in members}
        if len(signatures) != 1:
            raise ValueError("Tracks sharing a colorbar must use the same colormap; "
                             "use separate colorbar groups for different colormaps.")
            
        transformations = {track.transformation_label for track in members}
        if len(transformations) != 1:
            raise ValueError("Tracks sharing a colorbar must use the same transformation_label "
                             "so their numerical ticks have one meaning.")
            
        explicit_labels = {track.colorbar_label for track in members if track.colorbar_label is not None}
        if len(explicit_labels) > 1:
            raise ValueError("Tracks sharing a colorbar cannot use different colorbar_label values.")
        
        ranges = {track.colorbar_range for track in members if track.colorbar_range is not None}
        if len(ranges) > 1:
            raise ValueError("Tracks sharing a colorbar cannot use different colorbar_range values.")
        
        if ranges:
            vmin, vmax = next(iter(ranges))
        else:
            values = [tracks[index]._get_color_values(track_regions[index])
                      if track_regions[index] is not None else np.array([], dtype=float)
                      for index in indices]
            finite = np.concatenate([value for value in values if len(value)]) if any(len(value) for value in values) else np.array([0.0, 1.0])
            vmin, vmax = float(np.min(finite)), float(np.max(finite))
            if vmin == vmax:
                vmax = vmin + 1
                
        norm = Normalize(vmin=vmin, vmax=vmax)
        for index in indices:
            tracks[index]._gv_color_norm = norm


def _legend_fontsize(track):
    return track.get_param("fontsize", 8) * track.get_param("cex_legend", 1.0)


def _handle_colour(handle):
    for method_name in ("get_color", "get_facecolor"):
        method = getattr(handle, method_name, None)
        if method is None:
            continue
        
        try:
            value = method()
            if isinstance(value, str):
                return to_rgba(value)
            
            array = np.asarray(value)
            if array.ndim == 1 and len(array) in (3, 4):
                return to_rgba(array)
            
            if array.ndim == 2 and len(array):
                return to_rgba(array[0])
        
        except (TypeError, ValueError):
            continue
        
    return None


def _deduplicated_legend_entries(tracks, axes):
    entries = OrderedDict()
    titles = set()
    for track, ax in zip(tracks, axes):
        if not isinstance(track, DataTrack):
            continue
        
        if track.legend_title is not None:
            titles.add(track.legend_title)
            
        handles, labels = ax.get_legend_handles_labels()
        for handle, label in zip(handles, labels):
            if not label or label.startswith("_"):
                continue
            
            colour = _handle_colour(handle)
            if label in entries:
                previous_colour = _handle_colour(entries[label])
                if ((colour is not None) and (previous_colour is not None) 
                        and (not np.allclose(colour, previous_colour))):
                    raise ValueError(f"Legend label {label!r} has conflicting colours across tracks; "
                                     "use the same sample colour or distinct labels.")
                continue
            
            entries[label] = handle
            
    if len(titles) > 1:
        raise ValueError("A shared figure legend cannot use different legend_title values.")
    
    title = next(iter(titles)) if titles else None
    return entries, title


def create_track_accessories(fig, tracks, axes):
    """Create owned-figure colorbars and track-external legends."""
    records = []
    grouped = OrderedDict()
    for index, track in enumerate(tracks):
        if not isinstance(track, DataTrack) or track._colorbar_mode == "none":
            continue

        key = _colour_group(track)
        if key is None:
            grouped[("track", index)] = [index]
        else:
            grouped.setdefault(key, []).append(index)

    colorbars_by_track = {}
    colorbar_members_by_track = {}
    for members in grouped.values():
        track = tracks[members[0]]
        mappable = getattr(track, "_gv_mappable", None)
        if mappable is None:
            continue
        
        member_axes = list(dict.fromkeys(axes[index] for index in members))
        colorbar = fig.colorbar(mappable, ax=member_axes, pad=0.04, fraction=0.08)
        colorbar.set_label(track.get_colorbar_label(), fontsize=_legend_fontsize(track))
        colorbar.ax.tick_params(labelsize=track.get_param("fontsize", 8))
        colorbar.ax._gv_colorbar = colorbar
        records.append({
            "kind": "colorbar", 
            "ax": colorbar.ax, 
            "tracks": members,
            "colorbar": colorbar,
            "member_axes": member_axes
        })
        for index in members:
            colorbars_by_track[index] = colorbar
            colorbar_members_by_track[index] = member_axes

    for index, (track, ax) in enumerate(zip(tracks, axes)):
        if not isinstance(track, DataTrack) or track._legend_mode != "right":
            continue
        
        entries, title = _deduplicated_legend_entries([track], [ax])
        if not entries:
            continue
        
        anchor = 1.25 if index in colorbars_by_track else 1.02
        legend = ax.legend(
            list(entries.values()),
            list(entries.keys()),
            title=title,
            loc="center left",
            bbox_to_anchor=(anchor, 0.5),
            fontsize=_legend_fontsize(track),
            frameon=False
        )
        records.append({
            "kind": "track_legend",
            "ax": ax,
            "tracks": [index],
            "legend": legend,
            "colorbar": colorbars_by_track.get(index),
            "colorbar_member_axes": colorbar_members_by_track.get(index, [])
        })
        
    return records


def create_figure_legend(fig, tracks, axes):
    """Create one deduplicated figure legend for ``legend='figure'`` tracks."""
    selected = [(track, ax) for track, ax in zip(tracks, axes)
                if isinstance(track, DataTrack) and track._legend_mode == "figure"]
    
    if not selected:
        return None

    entries, title = _deduplicated_legend_entries([track for track, _ in selected], 
                                                  [ax for _, ax in selected])
    if not entries:
        return None
    
    track = selected[0][0]
    return fig.legend(list(entries.values()), 
                      list(entries.keys()),
                      title=title,
                      loc="center left",
                      bbox_to_anchor=(1.0, 0.5),
                      fontsize=_legend_fontsize(track),
                      frameon=False,
                      borderaxespad=0.0)


def position_colorbars(records, renderer):
    """Keep colorbars beside their member tracks after subplot adjustments."""
    for record in records:
        if record["kind"] != "colorbar":
            continue
        
        boxes = [ax.get_window_extent(renderer=renderer) for ax in record["member_axes"]]
        if not boxes:
            continue

        fig = record["ax"].figure
        right = max(box.x1 for box in boxes)
        bottom = min(box.y0 for box in boxes)
        top = max(box.y1 for box in boxes)
        
        # A figure-wide group may span several columns.  Its width and gap
        # follow the rightmost member, not the union width of all columns.
        rightmost = max(boxes, key=lambda box: box.x1)
        width = max(rightmost.width, 1.0)
        record["ax"].set_position((
            (right + 0.04 * width - fig.bbox.x0) / fig.bbox.width,
            (bottom - fig.bbox.y0) / fig.bbox.height,
            0.08 * width / fig.bbox.width,
            (top - bottom) / fig.bbox.height
        ))


def position_track_legends(records, renderer):
    """Place external track legends after adjacent colorbar tick labels."""
    position_colorbars(records, renderer)
    for record in records:
        if record["kind"] != "track_legend" or record["colorbar"] is None:
            continue
        
        ax = record["ax"]
        cax = record["colorbar"].ax
        boxes = [cax.get_window_extent(renderer=renderer)]
        for artist in [cax.yaxis.label, *cax.yaxis.get_major_ticks()]:
            artist = getattr(artist, "label2", artist)
            if not artist.get_visible():
                continue
            try:
                boxes.append(artist.get_window_extent(renderer=renderer))
            except (AttributeError, RuntimeError, ValueError):
                pass
            
        ax_bbox = ax.get_window_extent(renderer=renderer)
        member_axes = record.get("colorbar_member_axes", [])
        
        if member_axes:
            rightmost = max(member_ax.get_window_extent(renderer=renderer).x1 
                            for member_ax in member_axes)
            if ax_bbox.x1 < rightmost - 0.5:
                # A shared colorbar belongs to the rightmost view.  Keep a
                # right legend in an earlier view beside its own track.
                record["legend"].set_bbox_to_anchor((1.02, 0.5), transform=ax.transAxes)
                continue
            
        right = max(box.x1 for box in boxes)
        anchor = (right - ax_bbox.x0) / max(ax_bbox.width, 1.0) + 4.0 / max(ax_bbox.width, 1.0)
        record["legend"].set_bbox_to_anchor((anchor, 0.5), transform=ax.transAxes)


def position_figure_legend(legend, width, right=None, accessories=None):
    """Anchor a figure legend after track colorbars, inside the right margin."""
    if legend is None or width <= 0:
        return
    
    fig = legend.figure
    renderer = fig.canvas.get_renderer()
    position_colorbars(accessories or [], renderer)
    
    # borderaxespad is disabled for figure legends, so the center-left anchor
    # is the actual left edge. Reserve the full current artist width.
    legend_width = legend.get_window_extent(renderer=renderer).width
    anchor = (fig.bbox.x1 - 6.0 - legend_width) / fig.bbox.width
    legend.set_bbox_to_anchor((anchor, 0.5))
    legend._gv_layout_positioned = True
