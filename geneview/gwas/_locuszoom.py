"""LocusZoom-style regional association plots.

The visual encoding follows the established LocusZoom convention: regional
association statistics above a shared-coordinate gene-model panel, a purple
diamond for the lead variant, and other variants coloured by their supplied
linkage-disequilibrium r-squared with the lead variant.

Reference: https://statgen.github.io/locuszoom/
"""

from numbers import Real

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

from ..genometracks import GeneRegionTrack, GenomicInterval, plot_tracks
from ..plotstyle import get_active_style, use_style


# Bins are ordered from low to high r-squared.  The lead variant is rendered
# separately and is never recoloured from its LD value.
LD_BIN_LABELS = ("0.0–0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", "0.8–1.0")
LD_BIN_COLORS = ("#4575B4", "#91BFDB", "#FEE090", "#FC8D59", "#D73027")


def locuszoomplot(
    data,
    chrom="#CHROM",
    pos="POS",
    pv="P",
    snp="ID",
    ld=None,
    region=None,
    lead_snp=None,
    genes=None,
    ax=None,
    gene_ax=None,
    marker="o",
    s=24,
    alpha=0.85,
    color="#4C78A8",
    lead_color="#6A3D9A",
    lead_marker="D",
    lead_size=64,
    lead_kws=None,
    annotate_lead=True,
    text_kws=None,
    ld_colors=None,
    missing_color="#BDBDBD",
    legend=True,
    legend_kws=None,
    suggestiveline=None,
    genomewideline=5e-8,
    suggestiveline_color="#2CA02C",
    genomewideline_color="#D62728",
    hline_kws=None,
    ylim=None,
    title=None,
    xlabel=None,
    ylabel=r"$-\log_{10}(P)$",
    figsize=(8, 5),
    height_ratios=(3, 1),
    hspace=0.05,
    gene_track_kws=None,
    style=None,
    **kwargs,
):
    """Draw a LocusZoom-style regional association plot.

    Parameters
    ----------
    data : pandas.DataFrame
        Regional association results.  The default columns are ``#CHROM``,
        ``POS``, ``P`` and optionally ``ID``.  Positions are 1-based genomic
        coordinates and P-values must be in ``[0, 1]``.  A value of zero is
        clipped to the smallest positive float before the log transform.
    chrom, pos, pv, snp : str or None
        Column names for chromosome, position, P-value and variant label.
        If ``snp`` is None or absent, labels use ``chromosome:position``.
    ld : str, optional
        Column containing pairwise LD r-squared with the selected lead
        variant.  Values must be in ``[0, 1]``; missing values are allowed and
        drawn in grey.  LD is never inferred from physical distance.
    region : GenomicInterval or (chrom, start, end), optional
        Region to display, using the genometracks 0-based, half-open
        convention.  Thus a 1-based GWAS position is included when
        ``start < POS <= end``.  By default, the single chromosome in ``data``
        and a small margin around its variant range are used.
    lead_snp : str, optional
        Identifier in the ``snp`` column.  By default, the first variant with
        the minimum P-value in the displayed region is selected.
    genes : pandas.DataFrame or str, optional
        Gene models passed to :class:`GeneRegionTrack`.  A DataFrame requires
        0-based half-open ``chrom``, ``start`` and ``end`` columns and may
        include ``strand``, ``feature``, ``transcript_id`` and ``gene_name``.
        A string is read as a genome annotation file by genometracks.
    ax, gene_ax : matplotlib.axes.Axes, optional
        External association and gene axes.  When ``genes`` is supplied,
        either provide both axes on the same figure or neither.  With external
        axes the caller retains control of figure geometry.
    marker, s, alpha, color : matplotlib scatter arguments
        Marker, area, opacity and colour for non-lead variants.  ``color`` is
        used only when ``ld`` is absent.
    lead_color, lead_marker, lead_size : matplotlib scatter arguments
        Visual encoding of the lead variant.  The defaults are the customary
        purple diamond.
    lead_kws : dict, optional
        Additional keyword arguments for the lead-variant scatter call.
    annotate_lead : bool, default True
        Label the lead variant.
    text_kws : dict, optional
        Keyword arguments forwarded to ``Axes.annotate`` for the lead label.
    ld_colors : sequence of five colours, optional
        Colours for increasing r-squared bins: 0–0.2, 0.2–0.4, 0.4–0.6,
        0.6–0.8 and 0.8–1.0.
    missing_color : matplotlib colour
        Colour for variants with missing LD.
    legend, legend_kws : bool or dict
        Show the lead/LD legend and optionally customize ``Axes.legend``.
    suggestiveline, genomewideline : float or None
        P-value thresholds for horizontal reference lines.  Set to None to
        omit a line.
    suggestiveline_color, genomewideline_color, hline_kws : optional
        Reference-line colours and additional ``Axes.axhline`` arguments.
    ylim : (float, float), optional
        Association-panel y limits.  Automatic limits include the strongest
        signal and enabled significance thresholds.
    title, xlabel, ylabel : str, optional
        Panel labels.  ``xlabel=None`` generates a chromosome-specific Mb
        label; an empty string disables it.
    figsize, height_ratios, hspace : optional
        Layout for a figure created by this function.
    gene_track_kws : dict, optional
        Additional :class:`GeneRegionTrack` constructor arguments.  By default
        the longest transcript per gene is shown with LocusZoom-style labels
        below gene bodies and footprint-aware stacking.  Use ``display_params``
        to adjust gene bodies independently of panel geometry, for example
        ``{"gene_body_scale": 0.35, "height_utr": 0.5}``.  Custom display
        parameters are merged with, rather than replacing, these defaults.
    style : str or PlotStyle, optional
        Journal style applied to both panels without changing global state.
    **kwargs
        Additional ``Axes.scatter`` arguments for non-lead variants.  Colour
        arguments are rejected because LD encoding owns the point colours.

    Returns
    -------
    list of matplotlib.axes.Axes
        The association Axes is always first.  When ``genes`` is supplied, the
        second item is its gene-model Axes; the two share genomic x limits.

    Notes
    -----
    Supplying LD for a selected lead variant is essential for meaningful
    colour interpretation.  The function does not calculate LD or retrieve
    remote annotations.

    Examples
    --------
    >>> import pandas as pd
    >>> from geneview import locuszoomplot
    >>> data = pd.DataFrame({
    ...     "#CHROM": ["chr1", "chr1", "chr1"],
    ...     "POS": [1000, 1100, 1200],
    ...     "P": [0.01, 1e-8, 0.02],
    ...     "ID": ["rs1", "rs2", "rs3"],
    ...     "R2": [0.1, 1.0, 0.7],
    ... })
    >>> axes = locuszoomplot(data, ld="R2", genomewideline=None)
    >>> len(axes), axes[0].get_xlabel()
    (1, 'Chromosome chr1 position (Mb)')
    """
    plot_data, plot_region, lead_index = _prepare_association_data(
        data, chrom, pos, pv, snp, ld, region, lead_snp,
    )
    _validate_axes(ax, gene_ax, genes)
    _validate_threshold(suggestiveline, "suggestiveline")
    _validate_threshold(genomewideline, "genomewideline")
    resolved_ylim = _resolve_ylim(
        plot_data["_score"], ylim, suggestiveline, genomewideline,
    )
    ld_colors = _resolve_ld_colors(ld_colors)
    scatter_kws = _scatter_options(marker, s, alpha, kwargs)

    with use_style(style) as requested_style:
        active_style = requested_style or get_active_style()
        created_fig = None
        try:
            if ax is None:
                if genes is None:
                    created_fig, ax = plt.subplots(figsize=figsize, facecolor="white")
                else:
                    created_fig, created_axes = plt.subplots(
                        2,
                        1,
                        sharex=True,
                        figsize=figsize,
                        facecolor="white",
                        gridspec_kw={
                            "height_ratios": _validate_height_ratios(height_ratios),
                            "hspace": hspace,
                        },
                    )
                    ax, gene_ax = created_axes
            elif genes is not None:
                _share_external_x_axes(ax, gene_ax)

            if active_style is not None:
                active_style.apply_to_axes(ax)

            _draw_association_panel(
                ax,
                plot_data,
                lead_index,
                ld=ld,
                color=color,
                lead_color=lead_color,
                lead_marker=lead_marker,
                lead_size=lead_size,
                lead_kws=lead_kws,
                annotate_lead=annotate_lead,
                text_kws=text_kws,
                ld_colors=ld_colors,
                missing_color=missing_color,
                legend=legend,
                legend_kws=legend_kws,
                suggestiveline=suggestiveline,
                genomewideline=genomewideline,
                suggestiveline_color=suggestiveline_color,
                genomewideline_color=genomewideline_color,
                hline_kws=hline_kws,
                scatter_kws=scatter_kws,
            )
            ax.set_xlim(plot_region.start, plot_region.end)
            ax.set_ylim(resolved_ylim)
            ax.set_ylabel(ylabel)
            if title is not None:
                ax.set_title(title)

            position_formatter = FuncFormatter(_format_megabases)
            axis_label = (
                "Chromosome %s position (Mb)" % plot_region.chrom
                if xlabel is None else xlabel
            )
            axes = [ax]
            if genes is None:
                ax.set_xlabel(axis_label)
                ax.xaxis.set_major_formatter(position_formatter)
            else:
                ax.set_xlabel("")
                ax.tick_params(axis="x", labelbottom=False)
                _draw_gene_panel(
                    gene_ax,
                    genes,
                    plot_region,
                    gene_track_kws,
                    active_style,
                )
                gene_ax.xaxis.set_major_formatter(position_formatter)
                gene_ax.set_xlabel(axis_label)
                gene_ax.set_xlim(plot_region.start, plot_region.end)
                axes.append(gene_ax)
            return axes
        except Exception:
            if created_fig is not None:
                plt.close(created_fig)
            raise


def _prepare_association_data(data, chrom, pos, pv, snp, ld, region, lead_snp):
    if not isinstance(data, pd.DataFrame):
        raise ValueError("[ERROR] Input data must be a pandas.DataFrame.")
    if data.empty:
        raise ValueError("[ERROR] Input data must contain at least one variant.")
    if not data.columns.is_unique:
        raise ValueError("[ERROR] Input data column names must be unique.")
    required = [column for column in (chrom, pos, pv) if column is not None]
    if len(required) != 3:
        raise ValueError("[ERROR] chrom, pos and pv column names are required.")
    if lead_snp is not None and (snp is None or snp not in data):
        raise ValueError("[ERROR] lead_snp requires an existing snp column.")
    required.extend(column for column in (ld,) if column is not None)
    missing = [column for column in required if column not in data]
    if missing:
        raise ValueError("[ERROR] Column(s) not found: %s" % ", ".join(missing))

    work = data.copy(deep=True)
    if work[chrom].isna().any():
        raise ValueError("[ERROR] Chromosome values must not be missing.")
    work["_chrom"] = work[chrom].astype(str)
    work["_position"] = _numeric_column(work, pos, "position")
    work["_pvalue"] = _numeric_column(work, pv, "P-value")
    positions = work["_position"].to_numpy(dtype=float)
    pvalues = work["_pvalue"].to_numpy(dtype=float)
    if np.any(positions <= 0) or np.any(positions != np.floor(positions)):
        raise ValueError("[ERROR] Positions must be positive, 1-based integers.")
    if np.any((pvalues < 0) | (pvalues > 1)):
        raise ValueError("[ERROR] P-values must be between 0 and 1.")

    plot_region = _resolve_region(region, work)
    in_region = (
        (work["_chrom"] == plot_region.chrom)
        & (work["_position"] > plot_region.start)
        & (work["_position"] <= plot_region.end)
    )
    work = work.loc[in_region].copy()
    if work.empty:
        raise ValueError("[ERROR] No variants fall within the requested region.")

    if ld is not None:
        work["_ld"] = _numeric_column(work, ld, "LD r-squared", allow_missing=True)
        observed_ld = work["_ld"].dropna().to_numpy(dtype=float)
        if np.any((observed_ld < 0) | (observed_ld > 1)):
            raise ValueError("[ERROR] LD r-squared values must be between 0 and 1.")

    if snp is not None and snp in work:
        if lead_snp is not None:
            matches = np.flatnonzero(work[snp].astype(str).to_numpy() == str(lead_snp))
            if len(matches) == 0:
                raise ValueError("[ERROR] Lead variant %r was not found in the region." % lead_snp)
            if len(matches) > 1:
                raise ValueError("[ERROR] Lead variant %r is not unique in the region." % lead_snp)
            lead_index = int(matches[0])
        else:
            lead_index = int(np.argmin(work["_pvalue"].to_numpy(dtype=float)))
        work["_label"] = work[snp].astype(str)
    else:
        lead_index = int(np.argmin(work["_pvalue"].to_numpy(dtype=float)))
        work["_label"] = work["_chrom"] + ":" + work["_position"].astype(int).astype(str)
    work["_score"] = -np.log10(np.maximum(
        work["_pvalue"].to_numpy(dtype=float), np.finfo(float).tiny,
    ))
    work = work.reset_index(drop=True)
    return work, plot_region, lead_index


def _numeric_column(data, column, description, allow_missing=False):
    try:
        values = pd.to_numeric(data[column], errors="raise").astype(float)
    except (TypeError, ValueError) as exc:
        raise ValueError("[ERROR] %s column %r must be numeric." % (description, column)) from exc
    observed = values.dropna() if allow_missing else values
    if observed.isna().any() or not np.isfinite(observed.to_numpy(dtype=float)).all():
        raise ValueError("[ERROR] %s column %r contains non-finite values." % (description, column))
    if not allow_missing and values.isna().any():
        raise ValueError("[ERROR] %s column %r contains missing values." % (description, column))
    return values


def _resolve_region(region, data):
    if region is None:
        chromosomes = data["_chrom"].unique()
        if len(chromosomes) != 1:
            raise ValueError("[ERROR] Supply region when data contains multiple chromosomes.")
        minimum = float(data["_position"].min())
        maximum = float(data["_position"].max())
        padding = max(1, int(maximum - minimum + 1) // 50)
        return GenomicInterval(
            chromosomes[0], max(0, int(minimum) - 1 - padding), int(maximum) + padding,
        )
    if isinstance(region, GenomicInterval):
        if region.start < 0:
            raise ValueError("[ERROR] region start must be non-negative.")
        if region.end <= region.start:
            raise ValueError("[ERROR] region end must be greater than start.")
        return region
    if isinstance(region, (str, bytes)):
        raise ValueError("[ERROR] region must be a GenomicInterval or (chrom, start, end).")
    try:
        chromosome, start, end = region
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "[ERROR] region must be a GenomicInterval or (chrom, start, end)."
        ) from exc
    if not all(isinstance(value, Real) and not isinstance(value, (bool, np.bool_))
               and np.isfinite(value) and float(value).is_integer()
               for value in (start, end)):
        raise ValueError("[ERROR] region start and end must be finite integers.")
    if start < 0:
        raise ValueError("[ERROR] region start must be non-negative.")
    if end <= start:
        raise ValueError("[ERROR] region end must be greater than start.")
    return GenomicInterval(str(chromosome), int(start), int(end))


def _validate_height_ratios(height_ratios):
    try:
        ratios = tuple(height_ratios)
    except TypeError as exc:
        raise ValueError("[ERROR] height_ratios must contain two positive values.") from exc
    if len(ratios) != 2 or any(
        isinstance(value, (bool, np.bool_)) or not isinstance(value, Real)
        or not np.isfinite(value) or value <= 0 for value in ratios
    ):
        raise ValueError("[ERROR] height_ratios must contain two positive values.")
    return ratios


def _validate_axes(ax, gene_ax, genes):
    if genes is None:
        if gene_ax is not None:
            raise ValueError("[ERROR] gene_ax requires genes to be supplied.")
        return
    if (ax is None) != (gene_ax is None):
        raise ValueError("[ERROR] With genes, provide both ax and gene_ax or neither.")
    if ax is not None:
        if ax is gene_ax:
            raise ValueError("[ERROR] ax and gene_ax must be different axes.")
        if ax.figure is not gene_ax.figure:
            raise ValueError("[ERROR] ax and gene_ax must belong to the same figure.")


def _share_external_x_axes(ax, gene_ax):
    if not ax.get_shared_x_axes().joined(ax, gene_ax):
        gene_ax.sharex(ax)


def _validate_threshold(value, name):
    if value is None:
        return
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError("[ERROR] %s must be a P-value or None." % name)
    if not np.isfinite(value) or not 0 < value <= 1:
        raise ValueError("[ERROR] %s must be in (0, 1]." % name)


def _resolve_ylim(scores, ylim, suggestiveline, genomewideline):
    if ylim is not None:
        try:
            lower, upper = ylim
        except (TypeError, ValueError) as exc:
            raise ValueError("[ERROR] ylim must contain exactly (lower, upper).") from exc
        if any(
            isinstance(value, (bool, np.bool_)) or not isinstance(value, Real)
            for value in (lower, upper)
        ):
            raise ValueError("[ERROR] ylim requires finite 0 <= lower < upper.")
        if (not np.isfinite([lower, upper]).all() or lower < 0 or lower >= upper):
            raise ValueError("[ERROR] ylim requires finite 0 <= lower < upper.")
        return float(lower), float(upper)
    heights = list(scores)
    heights.extend(
        -np.log10(value) for value in (suggestiveline, genomewideline) if value is not None
    )
    upper = max(1.0, float(max(heights)))
    return 0.0, upper * 1.12


def _resolve_ld_colors(colors):
    if colors is None:
        return LD_BIN_COLORS
    if isinstance(colors, str):
        raise ValueError("[ERROR] ld_colors must contain five colours, not a string.")
    try:
        colors = tuple(colors)
    except TypeError as exc:
        raise ValueError("[ERROR] ld_colors must contain five colours.") from exc
    if len(colors) != len(LD_BIN_COLORS):
        raise ValueError("[ERROR] ld_colors must contain exactly five colours.")
    return colors


def _scatter_options(marker, size, alpha, kwargs):
    forbidden = {"c", "color", "facecolor", "facecolors"} & set(kwargs)
    if forbidden:
        raise ValueError(
            "[ERROR] Non-lead colours are controlled by color/ld; unsupported: %s"
            % ", ".join(sorted(forbidden))
        )
    options = {"marker": marker, "s": size, "alpha": alpha, "edgecolors": "none"}
    options.update(kwargs)
    return options


def _draw_association_panel(
    ax, data, lead_index, *, ld, color, lead_color, lead_marker, lead_size,
    lead_kws, annotate_lead, text_kws, ld_colors, missing_color, legend,
    legend_kws, suggestiveline, genomewideline, suggestiveline_color,
    genomewideline_color, hline_kws, scatter_kws,
):
    lead_mask = np.zeros(len(data), dtype=bool)
    lead_mask[lead_index] = True
    nonlead = data.loc[~lead_mask]
    if ld is None:
        _scatter_rows(ax, nonlead, color, scatter_kws)
    else:
        observed = nonlead["_ld"].notna()
        _scatter_rows(ax, nonlead.loc[~observed], missing_color, scatter_kws)
        if observed.any():
            ld_values = nonlead.loc[observed, "_ld"].to_numpy(dtype=float)
            bins = np.digitize(ld_values, [0.2, 0.4, 0.6, 0.8], right=False)
            observed_rows = nonlead.loc[observed]
            for bin_index, bin_color in enumerate(ld_colors):
                _scatter_rows(
                    ax, observed_rows.iloc[np.flatnonzero(bins == bin_index)],
                    bin_color, scatter_kws,
                )

    lead = data.iloc[lead_index]
    lead_options = {
        "marker": lead_marker,
        "s": lead_size,
        "color": lead_color,
        "edgecolors": "white",
        "linewidths": 0.5,
        "zorder": 4,
    }
    lead_options.update(lead_kws or {})
    ax.scatter([lead["_position"]], [lead["_score"]], **lead_options)
    if annotate_lead:
        annotation_options = {
            "xytext": (5, 5),
            "textcoords": "offset points",
            "ha": "left",
            "va": "bottom",
        }
        annotation_options.update(text_kws or {})
        ax.annotate(
            str(lead["_label"]),
            xy=(lead["_position"], lead["_score"]),
            **annotation_options,
        )

    line_options = {"linestyle": "--", "linewidth": 0.8, "zorder": 1}
    line_options.update(hline_kws or {})
    for threshold, line_color in (
        (suggestiveline, suggestiveline_color),
        (genomewideline, genomewideline_color),
    ):
        if threshold is not None:
            ax.axhline(-np.log10(threshold), color=line_color, **line_options)

    if legend:
        handles = [Line2D(
            [], [], linestyle="none", marker=lead_marker, markersize=7,
            markerfacecolor=lead_color, markeredgecolor=lead_color,
            label="Lead variant",
        )]
        if ld is not None:
            handles.extend(Line2D(
                [], [], linestyle="none", marker="o", markersize=6,
                markerfacecolor=bin_color, markeredgecolor=bin_color,
                label=label,
            ) for label, bin_color in zip(reversed(LD_BIN_LABELS), reversed(ld_colors)))
            handles.append(Line2D(
                [], [], linestyle="none", marker="o", markersize=6,
                markerfacecolor=missing_color, markeredgecolor=missing_color,
                label="LD unavailable",
            ))
        options = {
            "loc": "upper left",
            "frameon": False,
            "title": r"LD $r^2$" if ld is not None else None,
        }
        options.update(legend_kws or {})
        ax.legend(handles=handles, **options)


def _scatter_rows(ax, rows, color, scatter_kws):
    if rows.empty:
        return
    ax.scatter(rows["_position"], rows["_score"], color=color, **scatter_kws)


def _draw_gene_panel(gene_ax, genes, region, gene_track_kws, style):
    options = {
        "collapse_transcripts": "longest",
        "display_params": {
            "label_position": "below",
            "footprint_stacking": True,
        },
    }
    requested = gene_track_kws or {}
    options["display_params"].update(requested.get("display_params") or {})
    options.update({
        key: value for key, value in requested.items() if key != "display_params"
    })
    track = GeneRegionTrack(genes, name="Genes", **options)
    plot_tracks(track, region=region, ax=gene_ax, add=True, style=style)
    # GeneRegionTrack hides all axes by design.  Restore only the genomic
    # coordinate axis needed by this composite figure, not the gene y-axis.
    gene_ax.set_axis_on()
    gene_ax.set_yticks([])
    for spine in gene_ax.spines.values():
        spine.set_visible(False)
    gene_ax.tick_params(axis="y", left=False, labelleft=False)


def _format_megabases(value, _position):
    return "{:g}".format(value / 1_000_000)
