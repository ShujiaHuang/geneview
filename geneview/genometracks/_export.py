"""
Export track data to standard genomic file formats.

Supports BED, GFF, bedGraph, and WIG export from RangeTrack and
NumericTrack subclasses.

Ported from Gviz's exportTracks.R.
"""

import os
from typing import Optional, Union
from urllib.parse import quote

import matplotlib
import pandas as pd

from ._base import RangeTrack, NumericTrack, Track


def export_tracks(
    track: Union[Track, "pd.DataFrame"],
    filepath: str,
    fmt: str = "bed",
    source: str = "geneview",
) -> str:
    """Export track data to a standard genomic file format.

    Parameters
    ----------
    track : Track or pd.DataFrame
        A track object or DataFrame to export.  Must contain the appropriate
        columns for the target format (e.g. chrom, start, end for BED).
    filepath : str
        Output file path.
    fmt : str
        Output format: ``"bed"``, ``"gff"``, ``"bedgraph"``, or ``"wig"``.
    source : str
        Source name used in the GFF ``source`` column. Default is ``"geneview"``.

    Returns
    -------
    str
        The path to the written file.

    Examples
    --------
    >>> import pandas as pd
    >>> from geneview.genometracks import AnnotationTrack, export_tracks
    >>> data = pd.DataFrame({
    ...     "chrom": ["chr1", "chr1"],
    ...     "start": [100, 500],
    ...     "end":   [200, 600],
    ...     "name":  ["feat1", "feat2"],
    ...     "strand": ["+", "-"],
    ... })
    >>> track = AnnotationTrack(data)
    >>> export_tracks(track, "/tmp/test.bed", fmt="bed")  # doctest: +SKIP
    '/tmp/test.bed'
    """
    fmt = fmt.lower().strip()
    valid = ("bed", "gff", "bedgraph", "wig")
    if fmt not in valid:
        raise ValueError(f"Format must be one of {valid}, got '{fmt}'.")

    # Extract the DataFrame from the track
    if isinstance(track, pd.DataFrame):
        df = track.copy()
    elif isinstance(track, (RangeTrack, NumericTrack)):
        if track.data is None:
            raise ValueError("Track has no data to export.")
        df = track.data.copy()
    elif hasattr(track, "data") and isinstance(track.data, pd.DataFrame):
        df = track.data.copy()
    else:
        raise TypeError(
            f"Expected a Track with a .data DataFrame or a pd.DataFrame, "
            f"got {type(track).__name__}."
        )

    # Normalize column names
    df.columns = [c.lower().strip() for c in df.columns]
    required = {"chrom", "start", "end"}
    missing = sorted(required.difference(df.columns))
    if missing:
        raise ValueError(f"Missing required column(s) for {fmt} export: {', '.join(missing)}.")

    if fmt == "bed":
        _write_bed(df, filepath)
    elif fmt == "gff":
        _write_gff(df, filepath, source=source)
    elif fmt == "bedgraph":
        _write_bedgraph(df, filepath)
    elif fmt == "wig":
        _write_wig(df, filepath)

    return filepath


def _write_bed(df: pd.DataFrame, filepath: str) -> None:
    """Write a BED file (BED3 through BED6 depending on available columns)."""
    cols = ["chrom", "start", "end"]
    if "name" in df.columns:
        cols.append("name")
    if "score" in df.columns:
        cols.append("score")
    if "strand" in df.columns:
        cols.append("strand")

    out = df[cols].copy()
    out["start"] = out["start"].astype(int)
    out["end"] = out["end"].astype(int)

    # Fill missing optional columns with BED defaults
    if "name" not in out.columns:
        out["name"] = "."
    if "score" not in out.columns:
        out["score"] = "0"
    if "strand" not in out.columns:
        out["strand"] = "."

    out["name"] = out["name"].fillna(".")
    out["score"] = out["score"].fillna("0")
    out["strand"] = out["strand"].fillna(".")

    out.to_csv(filepath, sep="\t", header=False, index=False)


def _write_gff(df: pd.DataFrame, filepath: str, source: str = "geneview") -> None:
    """Write a GFF3 file from zero-based, half-open intervals."""
    def field(value):
        return "." if pd.isna(value) else str(value)

    rows = []
    for _, row in df.iterrows():
        seqname = field(row.get("chrom", "."))
        feature = field(row.get("feature", "."))
        start = int(row["start"]) + 1  # GFF3 is one-based, fully closed.
        end = int(row["end"])
        score = field(row.get("score", "."))
        strand = field(row.get("strand", "."))
        frame = field(row.get("frame", "."))

        attrs = []
        for key in ("id", "name", "gene_id", "transcript_id", "gene_name"):
            if key in row.index and pd.notna(row[key]):
                # ID and Name are reserved GFF3 attributes. Percent-encoding
                # keeps separators, whitespace, and non-ASCII text in one field.
                output_key = {"id": "ID", "name": "Name"}.get(key, key)
                attrs.append(f"{output_key}={quote(str(row[key]), safe='')}")
                
        attr_str = ";".join(attrs) if attrs else "."
        rows.append([seqname, source, feature, start, end, score, strand, frame, attr_str])

    out = pd.DataFrame(rows, columns=["seqname", "source", "feature", "start", "end",
                                      "score", "strand", "frame", "attributes"])

    with open(filepath, "w", encoding="utf-8", newline="") as fh:
        fh.write("##gff-version 3\n")
        out.to_csv(fh, sep="\t", header=False, index=False)


def _write_bedgraph(df: pd.DataFrame, filepath: str) -> None:
    """Write a bedGraph file."""
    if "value" not in df.columns:
        # Try to find a numeric value column
        for col in df.columns:
            if col not in ("chrom", "start", "end", "strand", "name", "id"):
                if pd.api.types.is_numeric_dtype(df[col]):
                    df = df.rename(columns={col: "value"})
                    break
        if "value" not in df.columns:
            raise ValueError("No numeric value column found for bedGraph export.")

    out = df[["chrom", "start", "end", "value"]].copy()
    out["start"] = out["start"].astype(int)
    out["end"] = out["end"].astype(int)
    out.to_csv(filepath, sep="\t", header=False, index=False)


def _write_wig(df: pd.DataFrame, filepath: str) -> None:
    """Write variableStep WIG without changing unequal interval widths."""
    if "value" not in df.columns:
        for col in df.columns:
            if col not in ("chrom", "start", "end", "strand", "name", "id"):
                if pd.api.types.is_numeric_dtype(df[col]):
                    df = df.rename(columns={col: "value"})
                    break
        if "value" not in df.columns:
            raise ValueError("No numeric value column found for WIG export.")

    # A variableStep declaration has one span for all following values. Start
    # a new declaration whenever chromosome or width changes instead of using
    # a modal span, which would silently corrupt every non-modal interval.
    sections = []
    for row in df.itertuples(index=False):
        record = row._asdict()
        chrom = str(record["chrom"])
        start = int(record["start"])
        span = int(record["end"]) - start
        if span <= 0:
            raise ValueError("WIG intervals must have positive end - start spans.")
        
        key = (chrom, span)
        if not sections or sections[-1][0] != key:
            sections.append((key, []))
        
        sections[-1][1].append((start + 1, record["value"]))

    with open(filepath, "w", encoding="utf-8") as fh:
        for (chrom, span), values in sections:
            fh.write(f"variableStep chrom={chrom} span={span}\n")
            for pos, value in values:
                fh.write(f"{pos}\t{value}\n")


# ---------------------------------------------------------------------------
# Figure export helpers
# ---------------------------------------------------------------------------

# Formats used by the ``vector`` one-line toggle in :func:`save_figure`.
_VECTOR_FORMATS = {"pdf", "svg", "eps", "ps"}
_RASTER_FORMATS = {"png", "jpg", "jpeg", "tif", "tiff"}


def _figure_from_axes(axes):
    """Resolve one Figure from an Axes or arbitrarily nested Axes iterables."""
    from matplotlib.axes import Axes

    figures = []
    def collect(item):
        if isinstance(item, Axes):
            figures.append(item.figure)
            return
        
        if item is None:
            return
        
        if isinstance(item, (str, bytes)) or not hasattr(item, "__iter__"):
            raise TypeError(f"axes must be a matplotlib Axes or an iterable of Axes, "
                            f"got {type(item).__name__}.")
        
        for child in item:
            collect(child)

    collect(axes)
    if not figures:
        raise ValueError("No axes provided.")
    
    figure = figures[0]
    if any(candidate is not figure for candidate in figures[1:]):
        raise ValueError("All axes must belong to the same Figure.")
    
    return figure


def save_figure(
    axes,
    filepath: str,
    dpi: Optional[int] = None,
    fmt: Optional[str] = None,
    bbox_inches: Optional[str] = None,
    vector: Optional[bool] = None,
    **kwargs
) -> str:
    """Save a track figure to disk with auto-detected format.

    Parameters
    ----------
    axes : matplotlib.axes.Axes or iterable of Axes
        An Axes or the flat/nested Axes lists returned by :func:`plot_tracks`,
        :func:`plot_tracks_grid`, or :func:`plot_tracks_multi`. All supplied
        Axes must belong to one Figure.
    filepath : str
        Output file path.  The format is inferred from the extension
        (``.png``, ``.pdf``, ``.svg``, ``.eps``).  Override with *fmt*.
    dpi : int, optional
        Resolution for raster formats (PNG, JPEG).  When ``None`` (default),
        the active plot style's ``savefig_dpi`` is used (e.g. 300 for the
        journal styles), falling back to 150 if no style is active.
    fmt : str, optional
        Explicit output format (``"png"``, ``"pdf"``, ``"svg"``, ``"eps"``).
        If ``None``, inferred from *filepath* extension.  When *fmt* differs
        from the path's extension, the on-disk extension is rewritten to
        match (so ``save_figure(axes, "fig.png", fmt="pdf")`` writes
        ``fig.pdf``).  This makes *fmt* a one-line raster/vector switch.
    bbox_inches : str or matplotlib.transforms.Bbox, optional
        Passed to ``Figure.savefig``. ``"tight"`` includes visible artists
        with padding; ``"standard"`` preserves the exact canvas dimensions.
        When ``None`` (default), the active style's ``savefig_bbox`` is used,
        falling back to ``"tight"``.
    vector : bool, optional
        One-line vector toggle.  When ``True``, the figure is exported as a
        vector format (keeping an already-vector extension, else defaulting
        to PDF).  When ``False``, a raster format is forced (keeping a
        raster extension, else defaulting to PNG).  When ``None`` (default),
        *fmt* / the path extension decide.  An explicit *fmt* wins over
        *vector*.
    **kwargs
        Additional keyword arguments passed to ``Figure.savefig``.

    Returns
    -------
    str
        The path to the saved file (with the extension rewritten to match
        the resolved format when necessary).

    Examples
    --------
    >>> axes = plot_tracks(tracks, region=region)          # doctest: +SKIP
    >>> save_figure(axes, "output.pdf")                    # doctest: +SKIP
    'output.pdf'
    >>> save_figure(axes, "output.png", fmt="svg")         # doctest: +SKIP
    'output.svg'
    >>> save_figure(axes, "output.png", vector=True)       # doctest: +SKIP
    'output.pdf'
    """
    fig = _figure_from_axes(axes)
    filepath = os.fsdecode(os.fspath(filepath))

    # Honor the active journal style for export defaults so a single
    # ``set_style(...)`` also raises the export DPI / bbox strategy.
    from ..plotstyle import get_active_style
    active = get_active_style()
    if dpi is None:
        dpi = active.savefig_dpi if active is not None else 150
        
    if bbox_inches is None:
        bbox_inches = active.savefig_bbox if active is not None else "tight"
        
    if vector is not None and not isinstance(vector, bool):
        raise TypeError("vector must be True, False, or None.")
    
    if fmt is not None and not isinstance(fmt, str):
        raise TypeError("fmt must be a format name or None.")

    # Resolve the target format.  Precedence: explicit ``fmt`` > ``vector``
    # toggle > the path's own extension > PNG.
    root, ext = os.path.splitext(filepath)
    ext_fmt = ext[1:].lower() if ext else None
    if fmt is None and vector is not None:
        if vector:
            fmt = ext_fmt if ext_fmt in _VECTOR_FORMATS else "pdf"
        else:
            fmt = ext_fmt if ext_fmt in _RASTER_FORMATS else "png"
            
    target_fmt = (fmt or ext_fmt or "png").strip().lower()
    supported = _VECTOR_FORMATS | _RASTER_FORMATS
    if target_fmt not in supported:
        raise ValueError(f"Unsupported figure format '{target_fmt}'. "
                         f"Choose one of {tuple(sorted(supported))}.")

    # Keep the on-disk extension consistent with the actual format, but only
    # when the path already carries a (differing) extension -- an explicit
    # extensionless path is left untouched (the caller chose it deliberately).
    if ext_fmt is not None and target_fmt != ext_fmt:
        filepath = root + "." + target_fmt

    # Matplotlib accepts the rcParam spelling ``savefig.bbox='standard'`` but
    # Figure.savefig only accepts 'tight' or a Bbox as an explicit argument.
    # Scope the equivalent rc setting so standard output is exactly figsize *
    # dpi and the caller's global style remains unchanged.
    if bbox_inches == "standard":
        with matplotlib.rc_context({"savefig.bbox": "standard"}):
            fig.savefig(filepath, 
                        dpi=dpi, 
                        bbox_inches=None,
                        format=target_fmt, 
                        **kwargs)
    else:
        fig.savefig(filepath, dpi=dpi, bbox_inches=bbox_inches,
                    format=target_fmt, **kwargs)
    return filepath
