"""
Multi-view layouts for genome tracks.

Provides :func:`plot_tracks_grid` for rendering multiple independent
genomic views side-by-side (e.g. comparing two loci) and
:func:`plot_tracks_multi` for stacking tracks from different genomic
regions in a single figure.

Ported from ``genomeview``'s ``ViewRow`` (side-by-side) and ``Document``
(stacked multi-region) concepts.
"""

from numbers import Real
from typing import Any, List, Optional, Tuple, Union
import math

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec_lib
import numpy as np

from ._base import Track, GenomicInterval
from ._genome_axis import GenomeAxisTrack
from ._ideogram import IdeogramTrack
from ._track_plot import (
    add_panel_labels,
    _expand_tracks,
    _collect_overlay_children,
    _determine_chromosome,
    _determine_region,
    _apply_style_to_tracks,
    _temporary_track_state,
    _draw_title_panel,
    _resolve_size_spec,
    _visible_artist_bbox,
    _axes_decorations,
    _required_data_width,
    _warn_for_figure_overflow,
)


def _prepare_section(tracks, region):
    """Expand one section and resolve its region before creating artists."""
    expanded, highlights = _expand_tracks(list(tracks))
    for highlight in highlights:
        highlight._target_ids = set(id(t) for t in highlight.track_list)

    if region is None:
        chrom = _determine_chromosome(expanded)
        region = _determine_region(expanded, chrom)
        
    return expanded, highlights, region


def _draw_section(fig, cell, tracks, region, show_title, title_width,
                  section_title=None, fontsize_section=None,
                  reserve_section_title=False, prepared=None,
                  alignment_row=False):
    """Draw one prepared section and retain artists needed for layout."""
    from ._base import _genomic_position_formatter
    from ._data_accessories import prepare_data_track_rendering
    from ..plotstyle import get_active_style

    if prepared is None:
        expanded, highlights, region = _prepare_section(tracks, region)
        if region is not None:
            prepare_data_track_rendering(expanded, region)
    else:
        expanded, highlights, region = prepared

    n = len(expanded)
    if n == 0:
        return {
            "tracks": [], 
            "sizes": [], 
            "data_axes": [], 
            "title_axes": [],
            "accessories": [], 
            "gridspec": None, 
            "cell": cell,
            "section_title_ax": None,
            "region": region
        }

    sizes = [track.height for track in expanded]
    if any(isinstance(size, bool) or not isinstance(size, Real)
           or not math.isfinite(size) or size <= 0 for size in sizes
    ):
        raise ValueError("Track heights must be finite, positive values.")

    ncol = 2 if show_title else 1
    title_offset = int(reserve_section_title)
    alignment_offset = int(alignment_row)
    sub = cell.subgridspec(
        n + title_offset + alignment_offset, ncol,
        width_ratios=[title_width, 1.0 - title_width] if show_title else None,
        height_ratios=((
            ([0.3] if reserve_section_title else []) + sizes
            + ([1.0] if alignment_row else [])
        )),
        hspace=0.05, wspace=0.02,
    )

    section_title_ax = None
    if reserve_section_title:
        section_title_ax = fig.add_subplot(sub[0, :])
        section_title_ax.text(
            0.5, 0.5, section_title or "",
            ha="center",
            va="center",
            fontsize=fontsize_section,
            fontweight="bold",
            transform=section_title_ax.transAxes
        )
        section_title_ax.axis("off")

    active = get_active_style()
    tick_fs = active.tracks_tick_fontsize if active is not None else 7
    axis_color = active.tracks_axis_color if active is not None else "darkgray"
    axis_lw = active.tracks_axis_linewidth if active is not None else 0.8

    data_axes = []
    title_axes = []
    for ti, track in enumerate(expanded):
        row = ti + title_offset
        if show_title:
            ax_title = fig.add_subplot(sub[row, 0])
            _draw_title_panel(ax_title, track, region)
            title_axes.append(ax_title)
            ax_data = fig.add_subplot(sub[row, 1])
        else:
            ax_data = fig.add_subplot(sub[row])

        if region is not None:
            track.draw(ax_data, region)

        is_last = ti == n - 1
        is_axis_like = isinstance(track, (GenomeAxisTrack, IdeogramTrack))
        if is_axis_like:
            pass  # these tracks render their own coordinate labels
        elif is_last and region is not None:
            span = region.end - region.start
            ax_data.xaxis.set_major_formatter(_genomic_position_formatter(span))
            ax_data.tick_params(axis="x", labelsize=tick_fs)
            ax_data.spines["bottom"].set_visible(True)
            ax_data.spines["bottom"].set_color(axis_color)
            ax_data.spines["bottom"].set_linewidth(axis_lw)
        else:
            ax_data.set_xticklabels([])

        for highlight in highlights:
            if id(track) in getattr(highlight, "_target_ids", set()):
                highlight.draw_highlights(ax_data, region)

        data_axes.append(ax_data)

    return {
        "tracks": expanded,
        "sizes": sizes,
        "data_axes": data_axes,
        "title_axes": title_axes,
        "accessories": [],
        "gridspec": sub,
        "cell": cell,
        "section_title_ax": section_title_ax,
        "alignment_row": alignment_row,
        "region": region,
    }


def _measure_section(record, renderer, dpi, height_per_track, show_title,
                     title_width, inner_margin):
    """Measure one section in inches, excluding outer grid margins."""
    pad = 2.0 / 72.0
    track_heights = []
    title_min_widths = []
    data_width = 0.75
    left_overflow = 0.0
    right_overflow = 0.0

    for index, (track, ax) in enumerate(zip(record["tracks"], record["data_axes"])):
        minimum_height = record["sizes"][index] * height_per_track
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
        data_width = max(data_width, _required_data_width(ax, track, renderer))

        title_boxes = []
        if show_title:
            title_boxes = [
                bbox for bbox in
                (_visible_artist_bbox(text, renderer)
                 for text in record["title_axes"][index].texts)
                if bbox is not None
            ]
        title_min_widths.append(
            max((box.width / dpi + 2 * pad for box in title_boxes), default=2 * pad)
        )
        minimum_height = max(
            minimum_height,
            max((box.height / dpi + 2 * pad for box in title_boxes), default=0.0),
        )
        track_heights.append(minimum_height)

    bottom_overflow = 0.0
    top_overflow = 0.0
    if record["data_axes"]:
        bottom_ax = record["data_axes"][-1].get_window_extent(renderer=renderer)
        bottom_boxes = _axes_decorations(record["data_axes"][-1], renderer)
        if bottom_boxes:
            bottom_overflow = max(
                bottom_overflow,
                max(0.0, bottom_ax.y0 - min(box.y0 for box in bottom_boxes)) / dpi,
            )
        top_ax = record["data_axes"][0].get_window_extent(renderer=renderer)
        top_boxes = _axes_decorations(record["data_axes"][0], renderer)
        if top_boxes:
            top_overflow = max(
                top_overflow,
                max(0.0, max(box.y1 for box in top_boxes) - top_ax.y1) / dpi,
            )

    inner_gap = inner_margin / dpi
    if show_title:
        inner_gap = max(inner_gap, left_overflow + pad)
        width = inner_gap + data_width / (1.0 - title_width)
        for title_min in title_min_widths:
            width = max(width, inner_gap + title_min / title_width)
    else:
        width = data_width

    section_title_height = 0.0
    if record["section_title_ax"] is not None:
        title_boxes = [
            bbox for bbox in (
                _visible_artist_bbox(text, renderer)
                for text in record["section_title_ax"].texts
            ) if bbox is not None
        ]
        section_title_height = max(
            2 * pad,
            max((box.height / dpi + 2 * pad for box in title_boxes), default=0.0),
        )
        width = max(
            width,
            max((box.width / dpi for box in title_boxes), default=0.0),
        )
    height_ratios = (
        ([section_title_height] if record["section_title_ax"] is not None else [])
        + track_heights
    )
    height = sum(height_ratios)
    if len(height_ratios) > 1:
        height += 0.05 * (len(height_ratios) - 1) * np.mean(height_ratios)

    current_wspace = 0.0
    if show_title and record["title_axes"] and record["data_axes"]:
        title_bbox = record["title_axes"][0].get_window_extent(renderer=renderer)
        data_bbox = record["data_axes"][0].get_window_extent(renderer=renderer)
        average_width = max((title_bbox.width + data_bbox.width) / 2.0, 1.0)
        current_wspace = inner_gap * dpi / average_width

    return {
        "width": width,
        "height": height,
        "track_heights": track_heights,
        "section_title_height": section_title_height,
        "height_ratios": height_ratios,
        "left_overflow": left_overflow,
        "right_overflow": right_overflow,
        "bottom_overflow": bottom_overflow,
        "top_overflow": top_overflow,
        "wspace": current_wspace,
    }


def _sync_section_height(record, measured):
    """Recompute a section height after accessory or alignment changes."""
    ratios = (
        ([measured["section_title_height"]]
         if record["section_title_ax"] is not None else [])
        + measured["track_heights"]
    )
    measured["height_ratios"] = ratios
    height = sum(ratios)
    if len(ratios) > 1:
        height += 0.05 * (len(ratios) - 1) * np.mean(ratios)
    measured["height"] = height


def _measure_global_accessories(section_layouts, accessories, renderer, dpi):
    """Assign figure-wide colorbar overflow to the sections that anchor it."""
    axis_map = {}
    for record, measured in section_layouts:
        for index, ax in enumerate(record["data_axes"]):
            axis_map[id(ax)] = (record, measured, index)

    colorbar_targets = {}
    for accessory in accessories or []:
        if accessory["kind"] != "colorbar":
            continue
        
        members = [axis_map[id(ax)] for ax in accessory["member_axes"] if id(ax) in axis_map]
        if not members:
            continue
        
        cax = accessory["ax"]
        boxes = [cax.get_window_extent(renderer=renderer)]
        boxes.extend(_axes_decorations(cax, renderer))
        rightmost = max(
            members, 
            key=lambda item: item[0]["data_axes"][item[2]].get_window_extent(renderer=renderer).x1
        )
        
        record, measured, index = rightmost
        anchor_ax = record["data_axes"][index]
        right_edge = max(box.x1 for box in boxes)
        overflow = max(0.0, right_edge - cax.figure.bbox.x1) / dpi
        subplotspec = anchor_ax.get_subplotspec()
        if subplotspec is not None:
            cell_right = subplotspec.get_position(cax.figure).x1 * cax.figure.bbox.width
            overflow = max(overflow, max(0.0, right_edge - cell_right) / dpi)
            
        measured["right_overflow"] = max(measured["right_overflow"], overflow)
        colorbar_targets[id(measured)] = measured

        topmost = max(
            members,
            key=lambda item: item[0]["data_axes"][item[2]].get_window_extent(
                renderer=renderer).y1
        )
        
        record, measured, index = topmost
        if index == 0:
            member_top = record["data_axes"][0].get_window_extent(renderer=renderer).y1
            measured["top_overflow"] = max(
                measured["top_overflow"],
                max(0.0, max(box.y1 for box in boxes) - member_top) / dpi
            )
            
        bottommost = min(
            members,
            key=lambda item: item[0]["data_axes"][item[2]].get_window_extent(renderer=renderer).y0
        )
        record, measured, index = bottommost
        if index == len(record["data_axes"]) - 1:
            member_bottom = record["data_axes"][index].get_window_extent(renderer=renderer).y0
            measured["bottom_overflow"] = max(
                measured["bottom_overflow"],
                max(0.0, member_bottom - min(box.y0 for box in boxes)) / dpi
            )
            
        if len(members) == 1:
            measured["track_heights"][index] = max(measured["track_heights"][index], 0.4)

    for measured in colorbar_targets.values():
        measured["right_overflow"] += 2.0 / 72.0
        
    for record, measured in section_layouts:
        _sync_section_height(record, measured)


def _align_section_tracks(section_layouts, scope):
    """Equalize compatible corresponding tracks without overriding heights."""
    scoped = {}
    for item in section_layouts:
        record = item[0]
        key = record["row"] if scope == "row" else 0
        scoped.setdefault(key, []).append(item)

    for members in scoped.values():
        groups = {}
        for record, measured in members:
            for index, track in enumerate(record["tracks"]):
                # Different configured heights are explicit user intent.  Only
                # equal base weights share a content-derived minimum height.
                key = (index, type(track), float(record["sizes"][index]))
                groups.setdefault(key, []).append((record, measured, index))
                
        for entries in groups.values():
            if len(entries) < 2:
                continue
            
            common = max(measured["track_heights"][index] for _, measured, index in entries)
            for _, measured, index in entries:
                measured["track_heights"][index] = common
                
        if scope == "row":
            titled = [item for item in members if item[0]["section_title_ax"] is not None]
            if titled:
                common = max(measured["section_title_height"] for _, measured in titled)
                for _, measured in titled:
                    measured["section_title_height"] = common
                    
        for record, measured in members:
            _sync_section_height(record, measured)


def _add_alignment_spacers(section_layouts):
    """Keep aligned ratios at one physical inch despite sibling differences."""
    by_row = {}
    for item in section_layouts:
        if item[0].get("alignment_row"):
            by_row.setdefault(item[0]["row"], []).append(item)

    for members in by_row.values():
        natural = []
        for _, measured in members:
            count = len(measured["height_ratios"])
            # The extra empty row contributes one additional GridSpec gap.
            factor = 1.0 + 0.05 * count / (count + 1)
            natural.append((sum(measured["height_ratios"]) * factor, factor))
            
        target = max(value for value, _ in natural)
        for (_, measured), (_, factor) in zip(members, natural):
            base = measured["height_ratios"]
            total_ratio = target / factor
            slack = max(0.0, total_ratio - sum(base))
            measured["height_ratios"] = base + [slack]
            measured["height"] = target


def _share_section_axes(records, scope, share_x, share_y):
    """Apply explicit, scientifically constrained axis-sharing semantics."""
    from ._data_track import DataTrack

    scoped = {}
    for record in records:
        key = record["row"] if scope == "row" else 0
        scoped.setdefault(key, []).append(record)

    for members in scoped.values():
        if share_x:
            regions = [record["region"] for record in members]
            signatures = {
                (region.chrom, region.start, region.end)
                for region in regions if region is not None
            }
            if len(signatures) != 1 or any(region is None for region in regions):
                raise ValueError("share_x=True requires every view in the sharing scope to "
                                 "have the same resolved genomic region.")
                
            leaders = [record["data_axes"][0] for record in members if record["data_axes"]]
            if leaders:
                leader = leaders[0]
                region = members[0]["region"]
                for record in members:
                    for ax in record["data_axes"]:
                        if ax is not leader:
                            ax.sharex(leader)
                        ax.set_xlim(region.start, region.end)
                        
                # Joining axes can restore default tick labels on tracks that
                # were explicitly blanked during drawing.  Only the final
                # non-axis track owns the genomic coordinate labels.
                for record in members:
                    last = len(record["data_axes"]) - 1
                    for index, (track, ax) in enumerate(zip(record["tracks"], record["data_axes"])):
                        if not isinstance(track, (GenomeAxisTrack, IdeogramTrack)):
                            ax.tick_params(axis="x", labelbottom=index == last)

        if not share_y:
            continue
        
        for index in range(max((len(record["tracks"]) for record in members), default=0)):
            entries = []
            for record in members:
                if index >= len(record["tracks"]):
                    continue
                
                track = record["tracks"][index]
                if isinstance(track, DataTrack) and track._row_ylim is None:
                    entries.append((track, record["data_axes"][index]))
                    
            if len(entries) < 2:
                continue
            
            explicit = {tuple(track._ylim) for track, _ in entries if track._ylim is not None}
            if len(explicit) > 1:
                raise ValueError("share_y=True cannot combine different explicit DataTrack ylim values.")
            
            leader = entries[0][1]
            # Capture each independently rendered range before joining axes:
            # Matplotlib may propagate the leader's limits during sharey().
            current = [ax.get_ylim() for _, ax in entries]
            for _, ax in entries[1:]:
                ax.sharey(leader)
                
            if explicit:
                limits = next(iter(explicit))
            else:
                limits = (min(min(pair) for pair in current), 
                          max(max(pair) for pair in current))
                
            for _, ax in entries:
                ax.set_ylim(*limits)


def _measure_multiview(fig, records, title_ax, n_rows, columns, show_title,
                       title_width, height_per_track, margin=6,
                       inner_margin=3, outer_margin=12, figure_legend=None,
                       accessories=None, align_tracks=False,
                       alignment_scope="row"):
    """Return a renderer-measured physical specification for a view grid."""
    from ._data_accessories import position_track_legends

    renderer = fig.canvas.get_renderer()
    position_track_legends(accessories or [], renderer)
    dpi = fig.dpi
    pad = 2.0 / 72.0
    base_gap = outer_margin / dpi
    section_layouts = [
        (record, _measure_section(record, renderer, dpi, height_per_track, 
                                  show_title, title_width, inner_margin))
        for record in records
    ]
    
    _measure_global_accessories(section_layouts, accessories, renderer, dpi)
    if align_tracks:
        _align_section_tracks(section_layouts, alignment_scope)
        if alignment_scope == "row":
            _add_alignment_spacers(section_layouts)
    by_position = {
        (record["row"], record["col"]): (record, measured)
        for record, measured in section_layouts
    }

    column_widths = [0.75] * columns
    for record, measured in section_layouts:
        column_widths[record["col"]] = max(
            column_widths[record["col"]], measured["width"],
        )

    column_gap = base_gap
    for row in range(n_rows):
        for col in range(columns - 1):
            left = by_position.get((row, col))
            right = by_position.get((row, col + 1))
            if left is None or right is None:
                continue
            left_overflow = left[1]["right_overflow"]
            right_overflow = 0.0 if show_title else right[1]["left_overflow"]
            needed = base_gap + left_overflow + right_overflow
            if left_overflow or right_overflow:
                needed += 2 * pad
            column_gap = max(column_gap, needed)

    left = margin / dpi
    if not show_title:
        left_overflow = max(
            (measured["left_overflow"] for (row, col), (_, measured)
             in by_position.items() if col == 0),
            default=0.0,
        )
        left += left_overflow + (pad if left_overflow else 0.0)
    right_overflow = 0.0
    for row in range(n_rows):
        present = [col for col in range(columns) if (row, col) in by_position]
        if present:
            right_overflow = max(right_overflow, by_position[(row, max(present))][1]["right_overflow"])

    right = margin / dpi + right_overflow + (pad if right_overflow else 0.0)
    accessory_min_height = 0.0
    if figure_legend is not None:
        legend_bbox = _visible_artist_bbox(figure_legend, renderer)
        if legend_bbox is not None:
            right += legend_bbox.width / dpi + 2 * pad
            accessory_min_height = legend_bbox.height / dpi + 2 * pad
            if getattr(figure_legend, "_gv_layout_positioned", False):
                right += max(0.0, legend_bbox.x1 - fig.bbox.x1) / dpi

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

    width = left + right + sum(column_widths) + column_gap * (columns - 1)
    width = max(width, main_title_width + left + right)

    row_heights = []
    for row in range(n_rows):
        row_heights.append(max((measured["height"] for (r, _), (_, measured) in by_position.items() if r == row),
                               default=0.05))

    row_heights = [max(height, 0.05) for height in row_heights]
    if accessory_min_height > sum(row_heights) and sum(row_heights) > 0:
        scale = accessory_min_height / sum(row_heights)
        row_heights = [height * scale for height in row_heights]

    row_gap = base_gap
    for row in range(n_rows - 1):
        upper = [m for (r, _), (_, m) in by_position.items() if r == row]
        lower = [m for (r, _), (_, m) in by_position.items() if r == row + 1]
        if not upper or not lower:
            continue
        bottom_overflow = max(m["bottom_overflow"] for m in upper)
        top_overflow = max(m["top_overflow"] for m in lower)
        needed = base_gap + bottom_overflow + top_overflow
        if bottom_overflow or top_overflow:
            needed += 2 * pad
        row_gap = max(row_gap, needed)
    if title_ax is not None and n_rows:
        top_overflow = max(
            (m["top_overflow"] for (row, _), (_, m) in by_position.items() if row == 0),
            default=0.0,
        )
        row_gap = max(row_gap, base_gap + top_overflow + (pad if top_overflow else 0.0))

    top = margin / dpi
    if title_ax is None:
        top_overflow = max(
            (m["top_overflow"] for (row, _), (_, m) in by_position.items() if row == 0),
            default=0.0,
        )
        top += top_overflow + (pad if top_overflow else 0.0)
    bottom_overflow = max(
        (m["bottom_overflow"] for (row, _), (_, m) in by_position.items()
         if row == n_rows - 1),
        default=0.0,
    )
    bottom = margin / dpi + bottom_overflow + (pad if bottom_overflow else 0.0)

    outer_row_heights = ([main_title_height] if title_ax is not None else []) + row_heights
    height = top + bottom + sum(outer_row_heights)
    if len(outer_row_heights) > 1:
        height += row_gap * (len(outer_row_heights) - 1)

    cell_widths = [
        record["cell"].get_position(fig).width * fig.bbox.width
        for record in records
    ]
    average_cell_width = max(float(np.mean(cell_widths)), 1.0) if cell_widths else 1.0
    outer_wspace = column_gap * dpi / average_cell_width if columns > 1 else 0.0

    cell_heights = [
        record["cell"].get_position(fig).height * fig.bbox.height
        for record in records
    ]
    if title_ax is not None:
        cell_heights.append(title_ax.get_window_extent(renderer=renderer).height)
    average_cell_height = max(float(np.mean(cell_heights)), 1.0) if cell_heights else 1.0
    outer_hspace = row_gap * dpi / average_cell_height if len(outer_row_heights) > 1 else 0.0

    return {
        "width": width,
        "height": height,
        "left": left,
        "right": right,
        "bottom": bottom,
        "top": top,
        "width_ratios": column_widths,
        "height_ratios": outer_row_heights,
        "wspace": outer_wspace,
        "hspace": outer_hspace,
        "sections": section_layouts,
    }


def _apply_multiview_layout(fig, outer_gs, measured, size_spec, figure_legend=None):
    """Apply measured layout without overriding explicit or external geometry."""
    embedded = size_spec is None
    if not embedded:
        width = measured["width"] if size_spec["width_auto"] else size_spec["width"]
        height = measured["height"] if size_spec["height_auto"] else size_spec["height"]
        if size_spec["width_auto"] and size_spec["max_width"] is not None:
            width = min(width, size_spec["max_width"])
            
        if size_spec["height_auto"] and size_spec["max_height"] is not None:
            height = min(height, size_spec["max_height"])
            
        width = max(width, 0.1)
        height = max(height, 0.1)
        fig.set_size_inches(width, height, forward=True)

    outer_gs.set_width_ratios(measured["width_ratios"])
    outer_gs.set_height_ratios(measured["height_ratios"])
    if embedded:
        outer_gs._wspace = measured["wspace"]
        outer_gs._hspace = measured["hspace"]
    else:
        outer_gs.wspace = measured["wspace"]
        outer_gs.hspace = measured["hspace"]

    for record, section in measured["sections"]:
        if record["gridspec"] is not None:
            sub = record["gridspec"]
            sub.set_height_ratios(section["height_ratios"])
            # GridSpecFromSubplotSpec stores spacing in _wspace and exposes
            # no public setter; assigning .wspace would not affect geometry.
            sub._wspace = section["wspace"]

    if embedded:
        fig.canvas.draw()
        return

    if measured["left"] + measured["right"] < width - 0.05:
        left = measured["left"] / width
        right = 1.0 - measured["right"] / width
    else:
        left, right = 0.0, 1.0

    if measured["bottom"] + measured["top"] < height - 0.05:
        bottom = measured["bottom"] / height
        top = 1.0 - measured["top"] / height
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
        position_figure_legend(
            figure_legend, width, measured["right"], accessories,
        )


def _plot_sections_layout(sections, columns, title, fontsize_main, show_title,
                          title_width, style, size_spec, panel_labels,
                          return_views, section_titles=None,
                          fontsize_section=None, align_tracks=False,
                          share_x=False, share_y=False, gridspec=None):
    """Render sections in an owned Figure or a caller-owned GridSpec cell."""
    from ._data_accessories import (
        prepare_data_track_rendering, create_track_accessories,
        create_figure_legend
    )
    from ._data_track import DataTrack

    embedded = gridspec is not None
    prepared = [_prepare_section(tracks, region) for tracks, region in sections]
    columns = min(columns, len(sections))
    n_rows = (len(sections) + columns - 1) // columns
    alignment_scope = "row" if return_views else "all"

    if share_x:
        scoped = {}
        for index, item in enumerate(prepared):
            key = index // columns if alignment_scope == "row" else 0
            scoped.setdefault(key, []).append(item[2])
            
        for regions in scoped.values():
            signatures = {(region.chrom, region.start, region.end)
                          for region in regions if region is not None}
            
            if len(signatures) != 1 or any(region is None for region in regions):
                raise ValueError(
                    "share_x=True requires every view in the sharing scope to "
                    "have the same resolved genomic region."
                )

    if embedded and any(
        isinstance(track, DataTrack) and (
            track._colorbar_mode != "none"
            or track._legend_mode in ("right", "figure")
        )
        for expanded, _, _ in prepared for track in expanded
    ):
        raise ValueError(
            "External colorbars and right/figure legends are unavailable in "
            "an embedded GridSpec; use inside legends and caller-owned "
            "legend/colorbar axes instead."
        )

    flat_tracks = [track for expanded, _, _ in prepared for track in expanded]
    flat_regions = [region for expanded, _, region in prepared for _ in expanded]
    prepare_data_track_rendering(flat_tracks, None, regions=flat_regions)

    if style is not None:
        default_width = style.tracks_figsize_width
        height_per_track = style.tracks_height_per_track
        section_fontsize = style.font_size_title if fontsize_section is None else fontsize_section
    else:
        default_width = 12
        height_per_track = 1.2
        section_fontsize = (max(fontsize_main - 1, 1) if fontsize_section is None else fontsize_section)

    section_weights = [sum(track.height for track in expanded) or 1.0 for expanded, _, _ in prepared]
    row_weights = [
        max(section_weights[index] for index in range(
            row * columns, min((row + 1) * columns, len(sections)),
        ))
        for row in range(n_rows)
    ]
    has_main_title = title is not None and title != ""
    row_offset = int(has_main_title)
    height_ratios = ([0.3] if has_main_title else []) + row_weights

    if embedded:
        if isinstance(gridspec, gridspec_lib.GridSpec):
            cell = gridspec[:]
            fig = getattr(gridspec, "figure", None)
        elif isinstance(gridspec, gridspec_lib.SubplotSpec):
            cell = gridspec
            fig = getattr(gridspec.get_gridspec(), "figure", None)
        else:
            raise TypeError("gridspec must be a matplotlib GridSpec or SubplotSpec.")
        
        if fig is None:
            raise ValueError("gridspec must be attached to an existing Figure.")
        
        outer_gs = cell.subgridspec(n_rows + row_offset, columns, 
                                    height_ratios=height_ratios,
                                    hspace=0.15, wspace=0.15)
    else:
        if size_spec["width_auto"]:
            width = default_width
            if size_spec["max_width"] is not None:
                width = min(width, size_spec["max_width"])
        else:
            width = size_spec["width"]
            
        if size_spec["height_auto"]:
            height = 1.0 + sum(row_weights) * height_per_track
            if size_spec["max_height"] is not None:
                height = min(height, size_spec["max_height"])
        else:
            height = size_spec["height"]
            
        fig = plt.figure(figsize=(width, height), facecolor="white")
        outer_gs = gridspec_lib.GridSpec(
            n_rows + row_offset, 
            columns, 
            height_ratios=height_ratios,
            hspace=0.15, 
            wspace=0.15,
        )

    title_ax = None
    if has_main_title:
        title_ax = fig.add_subplot(outer_gs[0, :])
        title_ax.text(0.5, 0.5, title, ha="center", va="center",
                      fontsize=fontsize_main, fontweight="bold",
                      transform=title_ax.transAxes)
        title_ax.axis("off")

    if section_titles is None:
        section_titles = [None] * len(sections)
        
    reserve_section_title = any(section_title is not None and section_title != ""
                                for section_title in section_titles)
    
    records = []
    for index, (expanded, _, region) in enumerate(prepared):
        row, col = divmod(index, columns)
        row_count = min(columns, len(sections) - row * columns)
        record = _draw_section(
            fig, outer_gs[row + row_offset, col], expanded, region,
            show_title, title_width, section_title=section_titles[index],
            fontsize_section=section_fontsize,
            reserve_section_title=reserve_section_title,
            prepared=prepared[index],
            alignment_row=align_tracks and return_views and row_count > 1,
        )
        record["row"] = row
        record["col"] = col
        records.append(record)

    _share_section_axes(records, alignment_scope, share_x, share_y)
    all_tracks = [track for record in records for track in record["tracks"]]
    all_axes = [ax for record in records for ax in record["data_axes"]]
    accessories = create_track_accessories(fig, all_tracks, all_axes)
    figure_legend = create_figure_legend(fig, all_tracks, all_axes)

    if panel_labels:
        anchors = [record["data_axes"] for record in records]
        custom = panel_labels if isinstance(panel_labels, (list, tuple)) else None
        add_panel_labels(anchors, labels=custom)

    if not embedded:
        fig._gv_accessories = accessories
        
    for _ in range(5 if accessories else 3):
        fig.canvas.draw()
        measured = _measure_multiview(
            fig, records, title_ax, n_rows, columns, show_title,
            title_width, height_per_track, figure_legend=figure_legend,
            accessories=accessories, align_tracks=align_tracks,
            alignment_scope=alignment_scope,
        )
        _apply_multiview_layout(fig, outer_gs, measured, size_spec, figure_legend)

    fig.canvas.draw()
    from ._data_accessories import position_track_legends
    position_track_legends(accessories, fig.canvas.get_renderer())
    fig.canvas.draw()
    title_axes = [ax for record in records for ax in record["title_axes"]]
    title_axes.extend(record["section_title_ax"] for record in records
                      if record["section_title_ax"] is not None)
    
    _warn_for_figure_overflow(
        fig, all_axes, title_axes, title_ax, accessories, figure_legend,
    )

    view_axes = [record["data_axes"] for record in records]
    if return_views:
        return view_axes
    return [ax for axes in view_axes for ax in axes]


def _validate_multiview_arguments(count, columns, regions, show_title, title_width):
    if count == 0:
        raise ValueError("At least one genomic view is required.")
    if isinstance(columns, bool) or not isinstance(columns, int) or columns <= 0:
        raise ValueError("columns must be a positive integer.")
    if regions is not None and len(regions) != count:
        raise ValueError("regions must contain one entry per view.")
    if show_title and not 0 < title_width < 1:
        raise ValueError("title_width must be between 0 and 1 when titles are shown.")


def _validate_multiview_options(count, section_titles, fontsize_section,
                                align_tracks, share_x, share_y):
    if section_titles is not None:
        if not isinstance(section_titles, (list, tuple)) or len(section_titles) != count:
            raise ValueError("section_titles must contain one entry per view.")
        
        if any(value is not None and not isinstance(value, str) for value in section_titles):
            raise TypeError("section_titles entries must be strings or None.")
        
    if fontsize_section is not None and (
        isinstance(fontsize_section, bool)
        or not isinstance(fontsize_section, Real)
        or not math.isfinite(fontsize_section)
        or fontsize_section <= 0
    ):
        raise ValueError("fontsize_section must be a finite, positive number.")
    
    for name, value in (("align_tracks", align_tracks), 
                        ("share_x", share_x), 
                        ("share_y", share_y)):
        if not isinstance(value, bool):
            raise TypeError(f"{name} must be True or False.")


def plot_tracks_grid(
    views: List[List[Track]],
    regions: Optional[List[Optional[GenomicInterval]]] = None,
    columns: int = 2,
    figsize: Optional[Tuple[float, float]] = None,
    title: Optional[str] = None,
    fontsize_main: float = 14,
    show_title: bool = True,
    title_width: float = 0.08,
    style: Optional[Union[str, "PlotStyle"]] = None,
    panel_labels: Union[bool, List[str], None] = None,
    width: Optional[Union[float, str]] = None,
    height: Optional[Union[float, str]] = None,
    max_width: Optional[Union[float, str]] = "style",
    max_height: Optional[float] = None,
    units: str = "in",
    section_titles: Optional[List[Optional[str]]] = None,
    fontsize_section: Optional[float] = None,
    align_tracks: bool = False,
    share_x: bool = False,
    share_y: bool = False,
    gridspec: Optional[Any] = None,
    **kwargs,
) -> List:
    """Render multiple genomic views side-by-side in a grid layout.

    Each *view* is an independent list of tracks rendered in its own
    column, allowing comparison of different genomic regions or datasets.

    Parameters
    ----------
    views : list of list of Track
        Each element is a list of :class:`Track` objects representing
        one genomic view (column).
    regions : list of GenomicInterval, optional
        One region per view. If ``None``, regions are auto-derived.
    columns : int
        Maximum number of columns in the grid. Default is 2.
    figsize : tuple of float, optional
        Explicit figure size ``(width, height)`` in inches. Mutually
        exclusive with the independent size arguments below.
    title : str, optional
        Main title for the entire figure.
    fontsize_main : float
        Font size for the main title.
    show_title : bool
        Whether to show per-track title panels on the left of each view.
    title_width : float
        Fraction of each column used for title panels. Default is 0.08.
    style : str or PlotStyle, optional
        Registered style name or PlotStyle instance, applied for this call.
    panel_labels : bool or list of str, optional
        Draw sequential or custom labels on each view.
    width, height : float, "auto", or None, optional
        Independent figure dimensions. Numeric values are exact; automatic
        dimensions are measured from visible content and track weights.
    max_width : float, "style", or None, optional
        Upper bound for automatic width. ``"style"`` uses the active
        style's track width; ``None`` disables the cap.
    max_height : float or None, optional
        Upper bound for automatic height. ``None`` means no bound.
    units : {"in", "inch", "inches", "mm", "cm"}, optional
        Unit for the independent size and maximum-size arguments.
    section_titles : list of str or None, optional
        One view-level title per grid view, below the whole-figure *title*.
        If any title is non-empty, every view reserves a matching title row.
    fontsize_section : float, optional
        Font size for view-level titles; defaults to the active style.
    align_tracks : bool, default False
        Equalize content-derived heights for corresponding tracks of the same
        type and configured height within each row. Explicitly different
        configured heights are preserved.
    share_x : bool, default False
        Share x-axes within each row. Every view in a row must resolve to the
        same genomic interval; incompatible regions raise ``ValueError``.
    share_y : bool, default False
        Share y-axes between corresponding non-row-based DataTracks in each
        row, using their explicit or combined visible value range.
    gridspec : matplotlib.gridspec.GridSpec or SubplotSpec, optional
        Render into this caller-owned cell instead of creating a Figure. The
        external Figure size, subplot parameters, and sibling Axes are left
        unchanged. External colorbars and right/figure legends are rejected;
        use inside legends and caller-owned accessory Axes.
    **kwargs
        Additional display parameters applied to all tracks in every view.

    Returns
    -------
    list of list of Axes
        Data axes for each view, in the same order as *views*.
    """
    _validate_multiview_arguments(len(views), columns, regions, show_title, title_width)
    _validate_multiview_options(len(views), section_titles, fontsize_section, align_tracks, 
                                share_x, share_y)
    if regions is None:
        regions = [None] * len(views)

    from ..plotstyle import use_style as _use_style, resolve_style as _resolve_style
    resolved_style = _resolve_style(style) if style is not None else None
    size_spec = _resolve_size_spec(
        figsize, width, height, max_width, max_height,
        units, resolved_style, embedded=gridspec is not None,
    )
    expanded_tracks = []
    state_tracks = []
    for view_tracks in views:
        expanded, highlights = _expand_tracks(list(view_tracks))
        expanded_tracks.extend(expanded)
        state_tracks.extend(expanded + highlights)

    # Overlay children share the container's panel but still receive
    # call-scoped parameters and state isolation.
    nested_tracks = _collect_overlay_children(expanded_tracks)
    state_tracks.extend(nested_tracks)
    param_tracks = expanded_tracks + nested_tracks

    with _temporary_track_state(state_tracks):
        _apply_style_to_tracks(param_tracks, resolved_style)
        if kwargs:
            for track in param_tracks:
                track.set_params(kwargs)

        with _use_style(resolved_style):
            return _plot_sections_layout(
                list(zip(views, regions)), 
                columns, 
                title, 
                fontsize_main,
                show_title, 
                title_width, 
                resolved_style, 
                size_spec,
                panel_labels, 
                return_views=True,
                section_titles=section_titles, 
                fontsize_section=fontsize_section,
                align_tracks=align_tracks, 
                share_x=share_x, 
                share_y=share_y,
                gridspec=gridspec
            )


def plot_tracks_multi(
    sections: List[Tuple[List[Track], Optional[GenomicInterval]]],
    figsize: Optional[Tuple[float, float]] = None,
    title: Optional[str] = None,
    fontsize_main: float = 14,
    show_title: bool = True,
    title_width: float = 0.08,
    style: Optional[Union[str, "PlotStyle"]] = None,
    panel_labels: Union[bool, List[str], None] = None,
    width: Optional[Union[float, str]] = None,
    height: Optional[Union[float, str]] = None,
    max_width: Optional[Union[float, str]] = "style",
    max_height: Optional[float] = None,
    units: str = "in",
    section_titles: Optional[List[Optional[str]]] = None,
    fontsize_section: Optional[float] = None,
    align_tracks: bool = False,
    share_x: bool = False,
    share_y: bool = False,
    gridspec: Optional[Any] = None,
    **kwargs,
) -> List:
    """Stack multiple genomic sections in one physically measured Figure.

    Parameters
    ----------
    sections : list of (track_list, region) tuples
        Each element is a ``(tracks, region)`` pair. ``region`` may be
        ``None`` to auto-derive from track data.
    figsize : tuple of float, optional
        Explicit figure size ``(width, height)`` in inches.
    title : str, optional
        Main title for the entire figure.
    fontsize_main : float
        Font size for the main title.
    show_title : bool
        Whether to show per-track title panels. Default is True.
    title_width : float
        Fraction of each section width used for title panels.
    style : str or PlotStyle, optional
        Registered style name or PlotStyle instance, applied for this call.
    panel_labels : bool or list of str, optional
        Draw sequential or custom labels on each section.
    width, height : float, "auto", or None, optional
        Independent exact or renderer-measured figure dimensions.
    max_width : float, "style", or None, optional
        Upper bound for automatic width. ``None`` disables the cap.
    max_height : float or None, optional
        Upper bound for automatic height. ``None`` means no bound.
    units : {"in", "inch", "inches", "mm", "cm"}, optional
        Unit for the independent size and maximum-size arguments.
    section_titles : list of str or None, optional
        One section-level title per section, below the whole-figure *title*.
        If any title is non-empty, every section reserves a matching title row.
    fontsize_section : float, optional
        Font size for section-level titles; defaults to the active style.
    align_tracks : bool, default False
        Equalize content-derived heights for corresponding tracks of the same
        type and configured height across all sections. Explicitly different
        configured heights are preserved.
    share_x : bool, default False
        Share x-axes across all sections. Every section must resolve to the
        same genomic interval; incompatible regions raise ``ValueError``.
    share_y : bool, default False
        Share y-axes between corresponding non-row-based DataTracks across all
        sections, using their explicit or combined visible value range.
    gridspec : matplotlib.gridspec.GridSpec or SubplotSpec, optional
        Render into this caller-owned cell instead of creating a Figure. The
        external Figure size, subplot parameters, and sibling Axes are left
        unchanged. External colorbars and right/figure legends are rejected;
        use inside legends and caller-owned accessory Axes.
    **kwargs
        Additional display parameters applied to all tracks in every section.

    Returns
    -------
    list of Axes
        All data axes from every section, top to bottom.
    """
    _validate_multiview_arguments(len(sections), 1, None, show_title, title_width)
    _validate_multiview_options(
        len(sections), section_titles, fontsize_section, align_tracks, share_x, share_y,
    )

    from ..plotstyle import use_style as _use_style, resolve_style as _resolve_style
    resolved_style = _resolve_style(style) if style is not None else None
    size_spec = _resolve_size_spec(
        figsize, width, height, max_width, max_height, units,
        resolved_style, embedded=gridspec is not None,
    )
    expanded_tracks = []
    state_tracks = []
    for tracks, _ in sections:
        expanded, highlights = _expand_tracks(list(tracks))
        expanded_tracks.extend(expanded)
        state_tracks.extend(expanded + highlights)

    # Overlay children share the container's panel but still receive
    # call-scoped parameters and state isolation.
    nested_tracks = _collect_overlay_children(expanded_tracks)
    state_tracks.extend(nested_tracks)
    param_tracks = expanded_tracks + nested_tracks

    with _temporary_track_state(state_tracks):
        _apply_style_to_tracks(param_tracks, resolved_style)
        if kwargs:
            for track in param_tracks:
                track.set_params(kwargs)

        with _use_style(resolved_style):
            return _plot_sections_layout(
                sections, 1, title, fontsize_main, show_title, title_width,
                resolved_style, size_spec, panel_labels, return_views=False,
                section_titles=section_titles, fontsize_section=fontsize_section,
                align_tracks=align_tracks, share_x=share_x, share_y=share_y,
                gridspec=gridspec,
            )
