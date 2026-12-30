"""
GeneRegionTrack - A track for displaying gene models.

Displays gene structures with multiple drawing styles:

**UCSC style** (default):
- Backbone line from transcript start to end
- Coding exons (CDS) as thick solid blocks
- UTRs as thinner blocks (~half CDS height)
- CDS/UTR steps at block junctions (thick CDS meets thin UTR)
- Introns as thin horizontal connecting lines with directional chevron arrows
- Tiny exons widened to ``min_exon_fraction`` of the view so they stay visible
- Single-exon genes (or genes whose introns are too narrow for chevrons) get
  their most downstream exon box tapered into an arrow so direction is always
  readable (LocusZoom convention)
- Gene labels positioned to the LEFT of the transcript (or centered below the
  gene span with ``label_position="below"``)

**flybase style**:
- Backbone line from transcript start to end
- Last exon drawn as a filled directional arrow polygon
- UTR with configurable height (``height_utr``)

**tssarrow style**:
- Vertical line + arrow at the transcription start site (TSS)
- Half-height exon boxes with L-shaped intron connections
- Configurable arrow length via ``arrow_length`` display param

**exonarrows style**:
- Full-height exon boxes with directional arrows drawn inside
- Filled rectangle intron connectors between exons

Supports transcript grouping, strand-aware coloring, and gene/transcript/exon labels.

Ported from Gviz's GeneRegionTrack-class.R and pyGenomeTracks' BedTrack.py.
"""

from numbers import Real
from typing import Optional, Dict, Any, Union
from packaging.version import Version

import numpy as np
import pandas as pd
import matplotlib.patches as mpatches

from ._base import StackedTrack, GenomicInterval
from ._stacking import compute_stacking, get_num_stacks
from matplotlib.lines import Line2D


# Valid gene drawing styles
_VALID_STYLES = {"UCSC", "flybase", "tssarrow", "exonarrows"}


# Features that are drawn as thin boxes (UTRs and non-coding features)
_THIN_BOX_FEATURES = {
    "utr", "utr5", "utr3", "five_prime_utr", "three_prime_utr",
    "start_codon", "stop_codon", "ncrna", "nc_rna",
}

# Feature type normalization
_FEATURE_TYPE_MAP = {
    "cds": "CDS",
    "exon": "exon",
    "five_prime_utr": "utr5",
    "three_prime_utr": "utr3",
    "5utr": "utr5",
    "3utr": "utr3",
    "utr": "utr",
}


def _normalize_feature(feat: str) -> str:
    """Normalize feature type string."""
    if pd.isna(feat):
        return "exon"
    return _FEATURE_TYPE_MAP.get(str(feat).lower().strip(), str(feat).strip())


def _is_thin_feature(feat: str) -> bool:
    """Check if a feature should be drawn as a thin box (UTR)."""
    return _normalize_feature(feat).lower() in _THIN_BOX_FEATURES


def _validate_gene_body_scale(value) -> float:
    """Return a finite positive multiplier for vertical gene-body geometry."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError("gene_body_scale must be a finite positive number.")
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError("gene_body_scale must be a finite positive number.")
    return value


def _resolve_utr_height(value, default: float) -> float:
    """Resolve UTR height relative to CDS while preserving style defaults."""
    if value is None:
        return default
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError("height_utr must be None or a finite non-negative number.")
    value = float(value)
    if not np.isfinite(value) or value < 0:
        raise ValueError("height_utr must be None or a finite non-negative number.")
    return value


class GeneRegionTrack(StackedTrack):
    """A track for displaying gene model annotations.

    Displays gene structures with exons as thick boxes, UTRs as thinner boxes,
    and introns as connecting lines between exons. Multiple transcripts per
    gene can be shown with stacking.

    Parameters
    ----------
    data : pd.DataFrame or str
        DataFrame with columns: chrom, start, end, and optionally:
        strand, transcript_id, gene_id, gene_name, exon_id, feature.
        The 'feature' column should contain 'CDS', 'exon', 'UTR', etc.
        If a string, interpreted as a GFF/GTF file path.
    stacking : str
        Stacking mode. Default is 'squish'.
    collapse_transcripts : str or bool
        How to handle multiple transcripts:
        - False: show all transcripts separately
        - True or 'gene': collapse to gene level
        - 'longest': show only longest transcript
        - 'shortest': show only shortest transcript
        - 'meta': union of all exons (meta-transcript)
        Default is False.
    show_id : str or None
        What identifier to show: 'gene', 'transcript', 'exon', or None.
        Default is 'gene'.
    thin_box_features : set, optional
        Feature types to draw as thin boxes. Default includes UTRs.
    style : str
        Drawing style for gene models. One of:
        - 'UCSC' (default): thick CDS, thin UTR, intron chevron arrows
        - 'flybase': backbone line, last exon as filled arrow
        - 'tssarrow': TSS arrow + vertical line, half-height exons
        - 'exonarrows': full-height exons with arrows inside
    name : str
        Track name. Default is "GeneRegion".
    height : float
        Relative track height. Default is 1.5.
    display_params : dict, optional
        Additional display parameters. Supports pyGenomeTracks-style params:
        ``color_utr``, ``color_backbone``, ``color_arrow``, ``height_utr``,
        ``height_intron``, ``arrow_interval``, ``arrowhead_fraction``,
        ``arrowhead_included``, ``arrow_length``.  ``height_utr`` is the UTR
        height relative to CDS; ``None`` preserves the style default (0.5 for
        UCSC, 1.0 for the other styles).  Gene-body readability params:
        ``gene_body_scale`` (positive vertical scale for exon/UTR boxes and
        their associated marks in every style, default 1.0),
        ``min_exon_fraction`` (minimum exon box width as a fraction of the
        view span, default 0.006; 0 disables), ``footprint_stacking`` (stack
        by rendered footprint -- widened boxes and label width -- instead of
        raw intervals, default False), ``label_position`` (``"left"`` default,
        or ``"below"`` for LocusZoom-style labels centered under the gene span
        with collision nudging and leaders).

    Examples
    --------
    >>> import pandas as pd
    >>> from geneview.genometracks import GeneRegionTrack, plot_tracks, GenomicInterval
    >>> data = pd.DataFrame({
    ...     "chrom": ["chr7"] * 6,
    ...     "start": [1000, 1500, 2000, 3000, 3200, 4000],
    ...     "end":   [1200, 1700, 2200, 3100, 3400, 4200],
    ...     "strand": ["+"] * 6,
    ...     "feature": ["UTR", "CDS", "CDS", "CDS", "CDS", "UTR"],
    ...     "transcript_id": ["tx1"] * 3 + ["tx2"] * 3,
    ...     "gene_name": ["GeneA"] * 6,
    ... })
    >>> track = GeneRegionTrack(data)
    >>> _ = plot_tracks([track], region=GenomicInterval("chr7", 500, 5000))
    """
    def __init__(
        self,
        data: Union[pd.DataFrame, str, None] = None,
        stacking: str = "squish",
        collapse_transcripts: Union[str, bool] = False,
        show_id: Optional[str] = "gene",
        thin_box_features: Optional[set] = None,
        exon_annotation: Optional[str] = None,
        gene_symbols: bool = False,
        transcript_annotation: Optional[str] = None,
        style: str = "UCSC",
        name: str = "GeneRegion",
        height: float = 1.5,
        display_params: Optional[Dict[str, Any]] = None,
        **kwargs,
    ):
        if style not in _VALID_STYLES:
            raise ValueError(
                f"Invalid style '{style}'. Must be one of {sorted(_VALID_STYLES)}."
            )

        dp = {
            "col": "none",                   # genomeview: no edge stroke
            "fill": "#E89E9D",               # genomeview: forward strand color
            "fill_rev": "#8C8FCE",           # genomeview: reverse strand color
            "fill_utr": None,                # genomeview: same color, just thinner
            "col_intron": None,              # genomeview: same color as exon
            "lwd": 0.8,
            "fontsize": 8,
            "fontcolor": "#333333",
            # --- pyGenomeTracks-style display params ---
            "color_utr": None,               # None = same as exon; or explicit color
            "color_backbone": None,          # None = same as intron/exon color
            "color_arrow": None,             # None = same as exon color
            "height_utr": None,              # UTR/CDS ratio; None = style default
            "height_intron": 0.5,            # intron connector height relative to CDS
            "arrow_interval": 2,             # distance between arrows (in units of arrow size)
            "arrowhead_fraction": 0.004,     # arrowhead size as fraction of region span
            "arrowhead_included": False,     # whether arrow tip is at interval boundary
            "arrow_length": None,            # tssarrow: explicit arrow length in bp (None=auto)
            # --- gene-body readability (LocusZoom-inspired) ---
            "gene_body_scale": 1.0,          # vertical gene-body scale (all styles)
            "min_exon_fraction": 0.006,      # min exon box width, fraction of view span (0=off)
            "footprint_stacking": False,     # stack by rendered footprint (boxes + labels)
            "label_position": "left",        # "left" (UCSC) or "below" (centered under gene)
        }
        if display_params:
            dp.update(display_params)

        super().__init__(
            data=data, stacking=stacking, name=name, height=height,
            display_params=dp, _explicit_display_params=display_params, **kwargs,
        )

        self.collapse_transcripts = collapse_transcripts
        self.show_id = show_id
        self.style = style
        self._thin_features = thin_box_features or _THIN_BOX_FEATURES
        self.exon_annotation = exon_annotation
        self.gene_symbols = gene_symbols
        self.transcript_annotation = transcript_annotation

    def draw(self, ax, region: GenomicInterval) -> None:
        """Draw the gene region track.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axes to draw on.
        region : GenomicInterval
            The genomic region to display.
        """
        if self.stacking == "hide":
            # 'hide' means no features are shown at all.
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(0, 1)
            ax.axis("off")
            return

        sub = self.subset(region)
        if sub is None or len(sub) == 0:
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(0, 1)
            ax.axis("off")
            return

        # Ensure required columns
        if "strand" not in sub.columns:
            sub["strand"] = "*"
        if "feature" not in sub.columns:
            sub["feature"] = "exon"

        # Handle transcript collapsing
        if self.collapse_transcripts:
            sub = self._collapse(sub)

        # Remove redundant exon features when CDS/UTR features exist
        # (GFF/GTF includes both exon + CDS/UTR rows at the same positions)
        group_col = self._get_group_column(sub)
        if group_col and group_col in sub.columns:
            dedup_parts = []
            for _, grp in sub.groupby(group_col):
                dedup_parts.append(self._deduplicate_features(grp))
            sub = pd.concat(dedup_parts)
        else:
            sub = self._deduplicate_features(sub)

        # Compute stacking at the group (transcript) level
        if group_col and group_col in sub.columns:
            groups = sub.groupby(group_col)
            group_starts = []
            group_ends = []
            group_keys = []
            footprint = bool(self.get_param("footprint_stacking", False))
            span = region.end - region.start
            min_w = max(span * float(self.get_param("min_exon_fraction", 0.006) or 0), 1.0)
            for key, grp in groups:
                g_start = grp["start"].min()
                g_end = grp["end"].max()
                if footprint:
                    # Reserve the ground the gene actually prints on: its
                    # (possibly widened) boxes and its label, so neighbours
                    # sharing a row cannot overprint each other (LocusZoom).
                    centre = (g_start + g_end) / 2.0
                    half = max(g_end - g_start + 1, min_w) / 2.0
                    label = self._resolve_label(grp) if self.show_id else None
                    if label:
                        half = max(half, len(label) * 0.007 * span / 2.0)
                    g_start, g_end = centre - half, centre + half
                    
                group_starts.append(g_start)
                group_ends.append(g_end)
                group_keys.append(key)

            stacks = compute_stacking(
                np.array(group_starts), np.array(group_ends),
                mode=self.stacking,
                min_distance=int(self.get_param("min_distance", 1)),
            )
            # Map group keys to stack rows
            group_to_stack = dict(zip(group_keys, stacks))
        else:
            # No grouping - stack individual features
            stacks = self.compute_stacks(sub)
            group_to_stack = None

        # Calculate layout
        total_rows = get_num_stacks(stacks)

        if total_rows == 0:
            total_rows = 1

        row_height = 0.85 / total_rows
        body_row_height = row_height * _validate_gene_body_scale(
            self.get_param("gene_body_scale", 1.0)
        )
        y_positions = np.linspace(1.0 - row_height / 2, row_height / 2, total_rows)

        # Support reverse stacking order
        if self.reverse_stacking:
            y_positions = y_positions[::-1]

        ax.set_xlim(region.start, region.end)
        ax.set_ylim(-0.05, 1.05)

        fill_color = self.get_param("fill", "#E89E9D")
        fill_rev = self.get_param("fill_rev", "#8C8FCE")
        fill_utr = self.get_param("fill_utr", None)  # None = same as CDS
        edge_color = self.get_param("col", "none")
        intron_color = self.get_param("col_intron", None)  # None = same as exon
        self._fill_rev = fill_rev
        self._fill_utr_override = fill_utr
        self._intron_color_override = intron_color
        lwd = self.get_param("lwd", 0.8)
        fontsize = self.get_param("fontsize", 8)
        fontcolor = self.get_param("fontcolor", "#333333")
        alpha = self.get_param("alpha", 1.0)

        # Draw by group (transcript)
        label_position = self.get_param("label_position", "left")
        below_specs = []
        if group_col and group_col in sub.columns:
            for group_key, grp in sub.groupby(group_col):
                stack_row = group_to_stack[group_key]
                y_center = y_positions[stack_row]
                self._draw_transcript(
                    ax, grp, region, y_center, body_row_height,
                    fill_color, fill_utr, edge_color, intron_color, lwd, alpha,
                )
                # Draw gene/transcript label
                if self.show_id:
                    if label_position == "below":
                        text = self._resolve_label(grp)
                        if text is not None:
                            anchor = (grp["start"].min() + grp["end"].max()) / 2.0
                            below_specs.append((y_center, anchor, text))
                    else:
                        self._draw_label(ax, grp, region, y_center, row_height, fontsize, fontcolor)
                        
            if below_specs:
                self._draw_labels_below(
                    ax, below_specs, region, body_row_height, fontsize, fontcolor
                )
                
        else:
            # No grouping - draw individual features
            scheme_map = getattr(self, "_scheme_color_map", None)
            scheme_col = getattr(self, "_scheme_group_col", None)
            has_scheme = bool(scheme_map) and scheme_col in sub.columns
            for i, (idx, row) in enumerate(sub.iterrows()):
                stack_row = stacks[i] if len(stacks) > i else 0
                y_center = y_positions[stack_row]
                row_fill = fill_color
                if has_scheme:
                    value = row.get(scheme_col)
                    if pd.notna(value) and value in scheme_map:
                        row_fill = scheme_map[value]

                self._draw_single_feature(
                    ax, row, region, y_center, body_row_height,
                    row_fill, fill_utr, edge_color, lwd, alpha,
                )

        ax.axis("off")

    def _get_group_column(self, data: pd.DataFrame) -> Optional[str]:
        """Determine which column to use for grouping."""
        for col in ["transcript_id", "transcript", "gene_id", "gene", "group"]:
            if col in data.columns:
                return col
        return None

    def _collapse(self, data: pd.DataFrame) -> pd.DataFrame:
        """Collapse transcripts based on settings."""
        if self.collapse_transcripts in (True, "gene"):
            # Collapse to gene level - merge all exons per gene
            gene_col = None
            for col in ["gene_id", "gene", "gene_name"]:
                if col in data.columns:
                    gene_col = col
                    break

            if gene_col is None:
                return data

            # Get unique gene extents
            result_rows = []
            for gene, grp in data.groupby(gene_col):
                grp = grp.copy()  # Bug 3 fix: avoid view modifications
                # Take the first strand
                strand = grp["strand"].iloc[0] if "strand" in grp.columns else "*"
                # Merge overlapping exons
                exon_ranges = grp[["start", "end"]].sort_values("start").values
                merged = [list(exon_ranges[0])]
                for s, e in exon_ranges[1:]:
                    if s <= merged[-1][1]:
                        merged[-1][1] = max(merged[-1][1], e)
                    else:
                        merged.append([s, e])

                for s, e in merged:
                    result_rows.append({
                        "chrom": grp["chrom"].iloc[0],
                        "start": s, "end": e,
                        "strand": strand,
                        "feature": "CDS",
                        gene_col: gene,
                    })
            return pd.DataFrame(result_rows)

        elif self.collapse_transcripts == "longest":
            tx_col = self._get_group_column(data)
            if tx_col is None:
                return data
            gene_col = None
            for col in ["gene_id", "gene", "gene_name"]:
                if col in data.columns:
                    gene_col = col
                    break
            if gene_col is None:
                return data

            result_rows = []
            for gene, grp in data.groupby(gene_col):
                grp = grp.copy()  # Bug 3 fix
                if tx_col not in grp.columns:
                    result_rows.append(grp)
                    continue
                # Find longest transcript
                _apply_kwargs = {} if Version(pd.__version__) < Version("2.2.0") else {"include_groups": False}
                tx_lengths = grp.groupby(tx_col).apply(
                    lambda g: g["end"].max() - g["start"].min(),
                    **_apply_kwargs,
                )
                longest_tx = tx_lengths.idxmax()
                result_rows.append(grp[grp[tx_col] == longest_tx])
            return pd.concat(result_rows) if result_rows else data

        elif self.collapse_transcripts == "shortest":
            tx_col = self._get_group_column(data)
            if tx_col is None:
                return data
            gene_col = None
            for col in ["gene_id", "gene", "gene_name"]:
                if col in data.columns:
                    gene_col = col
                    break
            if gene_col is None:
                return data

            result_rows = []
            for gene, grp in data.groupby(gene_col):
                grp = grp.copy()
                if tx_col not in grp.columns:
                    result_rows.append(grp)
                    continue
                _apply_kwargs = {} if Version(pd.__version__) < Version("2.2.0") else {"include_groups": False}
                tx_lengths = grp.groupby(tx_col).apply(
                    lambda g: g["end"].max() - g["start"].min(),
                    **_apply_kwargs,
                )
                shortest_tx = tx_lengths.idxmin()
                result_rows.append(grp[grp[tx_col] == shortest_tx])
            return pd.concat(result_rows) if result_rows else data

        elif self.collapse_transcripts == "meta":
            # Meta-transcript: union of all exon positions per gene
            gene_col = None
            for col in ["gene_id", "gene", "gene_name"]:
                if col in data.columns:
                    gene_col = col
                    break
            if gene_col is None:
                return data

            result_rows = []
            for gene, grp in data.groupby(gene_col):
                grp = grp.copy()  # Bug 3 fix
                strand = grp["strand"].iloc[0] if "strand" in grp.columns else "*"
                chrom = grp["chrom"].iloc[0]

                # Merge all exon ranges into a meta-transcript
                exon_ranges = grp[["start", "end"]].sort_values("start").values
                merged = [list(exon_ranges[0])]
                for s, e in exon_ranges[1:]:
                    if s <= merged[-1][1]:
                        merged[-1][1] = max(merged[-1][1], e)
                    else:
                        merged.append([s, e])

                # Create a single transcript_id for the meta-transcript
                tx_col = self._get_group_column(grp)
                tx_name = f"{gene}_meta" if tx_col else gene

                for s, e in merged:
                    row = {
                        "chrom": chrom,
                        "start": s, "end": e,
                        "strand": strand,
                        "feature": "CDS",
                        gene_col: gene,
                    }
                    if tx_col:
                        row[tx_col] = tx_name
                    result_rows.append(row)
            return pd.DataFrame(result_rows) if result_rows else data

        return data

    @staticmethod
    def _deduplicate_features(grp: pd.DataFrame) -> pd.DataFrame:
        """Remove redundant exon rows when CDS/UTR features exist.

        GFF/GTF files typically include both 'exon' rows and their
        constituent 'CDS'/'UTR' rows at the same coordinates.  genomeview's
        BEDTrack model only uses exon boundaries with coding_start/end to
        determine thick vs thin, so drawing both would produce double boxes.

        This method filters out 'exon' features that overlap with CDS/UTR
        features in the same transcript, keeping only the sub-features.
        When no CDS/UTR features exist, exon features are kept as-is.
        """
        features = grp["feature"].astype(str).str.lower().str.strip() if "feature" in grp.columns else pd.Series(["exon"] * len(grp))
        has_sub = features.isin({"cds", "utr", "utr5", "utr3",
                                  "five_prime_utr", "three_prime_utr",
                                  "5utr", "3utr", "ncrna", "nc_rna"}).any()
        if not has_sub:
            return grp

        # Drop 'exon' rows whose (start, end) overlaps a sub-feature
        sub_mask = features.isin({"cds", "utr", "utr5", "utr3",
                                   "five_prime_utr", "three_prime_utr",
                                   "5utr", "3utr", "ncrna", "nc_rna",
                                   "start_codon", "stop_codon"})
        sub_intervals = list(zip(grp.loc[sub_mask, "start"], grp.loc[sub_mask, "end"]))

        keep = []
        for idx, row in grp.iterrows():
            feat = str(row.get("feature", "exon")).lower().strip()
            if feat == "exon":
                # Drop the exon row if it overlaps ANY CDS/UTR sub-feature.
                # GFF/GTF lists both the exon row and its constituent CDS/UTR
                # parts (which tile the exon); keeping the exon would draw a
                # full thick box on top of the sub-features, hiding the
                # CDS/UTR distinction and doubling the glyph.
                s, e = row["start"], row["end"]
                overlaps = any(not (e <= ss or s >= ee) for ss, ee in sub_intervals)
                if not overlaps:
                    keep.append(idx)
            else:
                keep.append(idx)
        return grp.loc[keep]

    @staticmethod
    def _split_to_blocks(grp: pd.DataFrame):
        """Split a transcript group into (start, end, type) blocks.

        Mirrors pyGenomeTracks' ``_split_bed_to_blocks`` but works with
        geneview's GFF-style DataFrame.  Returns a list of tuples
        ``(start, end, feature_type)`` where *feature_type* is ``"coding"``
        or ``"UTR"``.

        Supports two data layouts:
        1. **GFF-style** – each row is an exon/CDS/UTR feature.
        2. **BED12-style** – a single row with ``thick_start``, ``thick_end``,
           ``block_count``, ``block_sizes``, ``block_starts`` columns.
        """
        # --- BED12 path ---
        if "block_count" in grp.columns and "block_sizes" in grp.columns:
            first = grp.iloc[0]
            try:
                block_count = int(first["block_count"])
                block_sizes = [
                    int(x) for x in str(first["block_sizes"]).rstrip(",").split(",") if x
                ]
                block_starts = [
                    int(x) for x in str(first["block_starts"]).rstrip(",").split(",") if x
                ]
            except (ValueError, TypeError):
                return []

            tx_start = int(first["start"])
            thick_start = (
                int(first["thick_start"])
                if "thick_start" in first.index and pd.notna(first.get("thick_start"))
                else None
            )
            thick_end = (
                int(first["thick_end"])
                if "thick_end" in first.index and pd.notna(first.get("thick_end"))
                else None
            )

            n_blocks = min(block_count, len(block_sizes), len(block_starts))
            positions = []
            for i in range(n_blocks):
                x0 = tx_start + block_starts[i]
                x1 = x0 + block_sizes[i]

                # No coding region at all
                if thick_start is None or thick_end is None or thick_start == thick_end:
                    positions.append((x0, x1, "UTR"))
                    continue

                # CDS start within this block
                if x0 < thick_start < x1:
                    positions.append((x0, thick_start, "UTR"))
                    x0 = thick_start

                # CDS end within this block
                if x0 < thick_end < x1:
                    positions.append((x0, thick_end, "coding"))
                    x0 = thick_end

                if x1 <= thick_start or x0 >= thick_end:
                    ftype = "UTR"
                else:
                    ftype = "coding"
                positions.append((x0, x1, ftype))

            return positions

        # --- GFF-style path ---
        grp_sorted = grp.sort_values("start")
        features = grp_sorted["feature"].astype(str).str.lower().str.strip() if "feature" in grp_sorted.columns else pd.Series(["exon"] * len(grp_sorted))
        has_cds = features.isin({"cds"}).any()
        has_utr = features.isin({"utr", "utr5", "utr3", "five_prime_utr",
                                 "three_prime_utr", "5utr", "3utr",
                                 "ncrna", "nc_rna"}).any()

        if not has_cds and not has_utr:
            # All features are generic 'exon' – treat as coding
            return [(int(r["start"]), int(r["end"]), "coding")
                    for _, r in grp_sorted.iterrows()]

        positions = []
        for (_, r), feat in zip(grp_sorted.iterrows(), features):
            s, e = int(r["start"]), int(r["end"])
            if feat in {"cds"}:
                positions.append((s, e, "coding"))
            elif feat in {"utr", "utr5", "utr3", "five_prime_utr", "three_prime_utr", "5utr", "3utr",
                          "ncrna", "nc_rna", "start_codon", "stop_codon"}:
                positions.append((s, e, "UTR"))
            else:
                # generic exon – check overlap with CDS/UTR already added
                positions.append((s, e, "coding"))

        return positions

    def _scheme_color_for(self, grp):
        """Return the call-scoped scheme colour for a transcript group, or None.

        ``plot_tracks(scheme=...)`` stores a per-gene/transcript colour map on
        the track; it takes precedence over the strand-based fill defaults.
        """
        scheme_map = getattr(self, "_scheme_color_map", None)
        scheme_col = getattr(self, "_scheme_group_col", None)
        if not scheme_map or scheme_col not in grp.columns:
            return None

        values = grp[scheme_col].dropna()
        if len(values) == 0:
            return None

        return scheme_map.get(values.iloc[0])

    def _draw_transcript(self, ax, grp, region, y_center, row_height, fill_color,
                         fill_utr, edge_color, intron_color, lwd, alpha):
        """Draw a complete transcript, dispatching to style-specific methods."""
        grp = self._deduplicate_features(grp).sort_values("start")
        strand = grp["strand"].iloc[0] if "strand" in grp.columns else "*"

        # Strand-based coloring; a call-scoped scheme colour wins over both.
        scheme_color = self._scheme_color_for(grp)
        if scheme_color is not None:
            tx_color = scheme_color
        elif strand == "-" and hasattr(self, '_fill_rev'):
            tx_color = self._fill_rev
        else:
            tx_color = fill_color

        # Resolve effective colours
        effective_intron = self._intron_color_override if hasattr(self, '_intron_color_override') and self._intron_color_override else tx_color
        effective_utr = self._fill_utr_override if hasattr(self, '_fill_utr_override') and self._fill_utr_override else tx_color
        effective_edge = edge_color if edge_color and edge_color != "none" else "none"

        # pyGenomeTracks-style colour overrides
        color_utr = self.get_param("color_utr", None) or effective_utr
        color_backbone = self.get_param("color_backbone", None) or effective_intron
        color_arrow = self.get_param("color_arrow", None) or tx_color
        height_utr = _resolve_utr_height(
            self.get_param("height_utr"), 0.5 if self.style == "UCSC" else 1.0
        )
        height_intron = self.get_param("height_intron", 0.5)
        arrow_interval = self.get_param("arrow_interval", 2)
        arrowhead_fraction = self.get_param("arrowhead_fraction", 0.004)
        arrowhead_included = self.get_param("arrowhead_included", False)

        span = region.end - region.start
        small_relative = arrowhead_fraction * span

        if self.style == "flybase":
            self._draw_transcript_flybase(
                ax, grp, region, y_center, row_height,
                tx_color, color_utr, effective_edge, color_backbone,
                lwd, alpha, strand, height_utr, small_relative, arrowhead_included,
            )
        elif self.style == "tssarrow":
            self._draw_transcript_tssarrow(
                ax, grp, region, y_center, row_height,
                tx_color, color_utr, effective_edge,
                lwd, alpha, strand, height_utr, small_relative,
            )
        elif self.style == "exonarrows":
            self._draw_transcript_exonarrows(
                ax, grp, region, y_center, row_height,
                tx_color, color_utr, effective_edge, color_arrow,
                lwd, alpha, strand, height_utr, height_intron, arrow_interval,
                small_relative, region,
            )
        else:
            # UCSC (default)
            self._draw_transcript_ucsc(
                ax, grp, region, y_center, row_height,
                tx_color, effective_utr, effective_edge, effective_intron,
                lwd, alpha, strand, height_utr,
            )

    def _draw_transcript_ucsc(self, ax, grp, region, y_center, row_height,
                               tx_color, effective_utr, edge_color, intron_color,
                               lwd, alpha, strand, height_utr):
        """Draw transcript in UCSC Genome Browser style.

        - Backbone line from transcript start to end (pyGenomeTracks)
        - CDS: thick solid blocks (no edge stroke by default)
        - UTR: thinner blocks (~half CDS height)
        - CDS/UTR steps at block junctions (thick CDS meets thin UTR)
        - Introns: thin horizontal connecting lines with directional chevron arrows
        - Tiny exons widened to ``min_exon_fraction`` of the view span
        - When no intron can carry a chevron (single exon, or introns too
          narrow at this zoom), the most downstream exon box is tapered into
          an arrow so the transcript direction stays readable (LocusZoom)
        """
        thick_frac = 0.7   # CDS
        thin_frac = thick_frac * height_utr

        positions = self._split_to_blocks(grp)
        if not positions:
            return
        
        positions = self._widen_positions(positions, region)

        # --- Step 1: Draw backbone line from transcript start to end ---
        # True transcript bounds come from the full data: subset() drops
        # rows outside the view, which would fake a transcript end at the
        # last in-view exon (false taper arrow, backbone stopping mid-intron).
        tx_start = int(grp["start"].min())
        tx_end = int(grp["end"].max())
        group_col = self._get_group_column(grp)
        if group_col and group_col in grp.columns and self._data is not None:
            key = grp[group_col].iloc[0]
            full = self._data[(self._data[group_col] == key) & (self._data["chrom"] == region.chrom)]
            if len(full) > 0:
                tx_start = int(full["start"].min())
                tx_end = int(full["end"].max())
                
        color_backbone = self.get_param("color_backbone", None) or intron_color
        bx_start = max(tx_start, region.start)
        bx_end = min(tx_end, region.end)
        backbone_line = None
        if bx_end > bx_start:
            backbone_line = ax.plot([bx_start, bx_end], [y_center, y_center],
                                    color=color_backbone, linewidth=max(0.5, lwd),
                                    alpha=alpha, zorder=1)[0]

        # --- Step 2: Draw exon blocks (thick CDS / thin UTR) ---
        last_block_end = None
        drew_arrow = False
        block_patches = []   # (start, end, feature_type, patch) in draw order
        for s, e, ft in positions:
            x_s = max(s, region.start)
            x_e = min(e, region.end)
            if x_e <= x_s:
                if last_block_end is None or e > last_block_end:
                    last_block_end = e
                continue

            # Draw backbone line in gap between previous block and this one
            if last_block_end is not None and last_block_end < s:
                gap_s = max(last_block_end, region.start)
                gap_e = min(s, region.end)
                if gap_e > gap_s:
                    ax.plot([gap_s, gap_e], [y_center, y_center],
                            color=color_backbone, linewidth=max(0.5, lwd),
                            alpha=alpha, zorder=1)
                    if strand in ("+", "-"):
                        drew_arrow |= self._draw_intron_arrows(
                            ax, gap_s, gap_e, y_center,
                            row_height, strand, intron_color, 
                            lwd, alpha, region)

            is_utr = (ft == "UTR")

            if is_utr:
                h = row_height * thin_frac
                patch = mpatches.Rectangle(
                    (x_s, y_center - h / 2), x_e - x_s, h,
                    facecolor=effective_utr, edgecolor=edge_color,
                    linewidth=0, alpha=alpha, zorder=3
                )
                ax.add_patch(patch)
            else:
                # CDS: thick solid block.  CDS/UTR transitions always fall
                # on block boundaries (both the GFF and BED12 paths split
                # there), so the visual step is the junction with the
                # neighbouring thin UTR block -- no in-block polygon needed.
                patch = mpatches.Rectangle(
                    (x_s, y_center - row_height * thick_frac / 2),
                    x_e - x_s, row_height * thick_frac,
                    facecolor=tx_color, edgecolor=edge_color,
                    linewidth=0, alpha=alpha, zorder=3,
                )
                ax.add_patch(patch)

            block_patches.append((s, e, ft, patch))
            last_block_end = e

        # --- Step 2b: direction fallback when no intron chevron was drawn ---
        if strand in ("+", "-") and not drew_arrow and block_patches:
            self._taper_downstream_exon(
                ax, block_patches, strand, region, y_center,
                tx_color, effective_utr, alpha, backbone_line,
                tx_start, tx_end
            )

        # --- Step 3: Draw exon annotation labels (if configured) ---
        if self.exon_annotation:
            for _, row in grp.iterrows():
                x_start = max(row["start"], region.start)
                x_end = min(row["end"], region.end)
                if x_end <= x_start:
                    continue
                feat = str(row.get("feature", "exon"))
                h = row_height * (thin_frac if _is_thin_feature(feat) else thick_frac)
                self._draw_exon_label(ax, row, x_start, x_end, y_center, h, region)

    def _widen_positions(self, positions, region):
        """Widen each exon to at least ``min_exon_fraction`` of the view span.

        Tiny exons are sub-pixel at wide zooms and vanish.  Each exon is
        widened around its true centre (LocusZoom convention).  Touching
        blocks -- the CDS/UTR parts of one exon -- are widened together and
        their internal boundaries kept at the same relative position, so the
        stepped CDS/UTR shape is preserved.  Returns float ``(s, e, ft)``
        tuples; ``min_exon_fraction=0`` disables widening.
        """
        frac = float(self.get_param("min_exon_fraction", 0.006) or 0)
        if frac <= 0 or not positions:
            return [(float(s), float(e), ft) for s, e, ft in positions]
        
        span = region.end - region.start
        min_w = max(span * frac, 1.0)

        # Group touching blocks into exon units (positions are start-sorted).
        units = []
        for s, e, ft in positions:
            if units and s == units[-1][-1][1]:
                units[-1].append((s, e, ft))
            else:
                units.append([(s, e, ft)])

        out = []
        for unit in units:
            u_s, u_e = unit[0][0], unit[-1][1]
            w = u_e - u_s
            if w >= min_w:
                out.extend((float(s), float(e), ft) for s, e, ft in unit)
                continue
            
            new_s = (u_s + u_e) / 2.0 - min_w / 2.0
            scale = min_w / w if w > 0 else 1.0
            cursor = new_s
            for i, (s, e, ft) in enumerate(unit):
                if i == len(unit) - 1:
                    out.append((cursor, new_s + min_w, ft))
                else:
                    seg = (e - s) * scale
                    out.append((cursor, cursor + seg, ft))
                    cursor += seg
                    
        return out

    def _taper_downstream_exon(self, ax, block_patches, strand, region,
                               y_center, tx_color, effective_utr,
                               alpha, backbone_line, tx_start, tx_end):
        """Point the most downstream exon box when no intron chevron was drawn.

        A single-exon transcript, or one whose introns are too narrow at this
        zoom, would otherwise carry no direction mark at all.  Following the
        LocusZoom convention, the box the transcript ends in is tapered into
        an arrow: its downstream part is cut at ``shoulder`` and a tip is
        added at the box edge on the centre line.  The nose is a fixed share
        of the view (2%) capped at 45% of the box so a widened tiny exon still
        has a body to point from, and the backbone stops at the shoulder so
        no stroke shows past the tip.

        Skipped when the transcript continues beyond the view on its
        downstream side: the boxed exon at the view edge is then not the
        transcript's end, and an arrow there would claim a false terminus.
        """
        if strand == "+":
            if tx_end > region.end:
                return
            idx = max(range(len(block_patches)), key=lambda i: block_patches[i][1])
        else:
            if tx_start < region.start:
                return
            idx = min(range(len(block_patches)), key=lambda i: block_patches[i][0])
            
        s, e, ft, patch = block_patches[idx]
        span = region.end - region.start
        nose = min(span * 0.02, (e - s) * 0.45)
        if nose <= 0:
            return

        # Every block is a uniform-height box (CDS/UTR steps fall on block
        # junctions), so the arrow body is just the box cut at the shoulder.
        h_end = patch.get_height()
        color = effective_utr if ft == "UTR" else tx_color
        x_s = max(s, region.start)
        x_e = min(e, region.end)
        if strand == "+":
            tip = x_e
            shoulder = tip - nose
            body_s, body_e = x_s, shoulder
        else:
            tip = x_s
            shoulder = tip + nose
            body_s, body_e = shoulder, x_e
            
        nose_verts = [(shoulder, y_center - h_end / 2), 
                      (tip, y_center),
                      (shoulder, y_center + h_end / 2)]

        patch.remove()
        if body_e > body_s:
            ax.add_patch(mpatches.Rectangle(
                (body_s, y_center - h_end / 2), body_e - body_s, h_end,
                facecolor=color, edgecolor="none",
                linewidth=0, alpha=alpha, zorder=3,
            ))
            
        ax.add_patch(mpatches.Polygon(
            nose_verts, closed=True, facecolor=color, edgecolor="none",
            linewidth=0, alpha=alpha, zorder=3,
        ))
        
        if backbone_line is not None:
            x0, x1 = backbone_line.get_xdata()
            if strand == "+":
                backbone_line.set_xdata([x0, min(x1, shoulder)])
            else:
                backbone_line.set_xdata([max(x0, shoulder), x1])

    # ------------------------------------------------------------------
    # pyGenomeTracks-style drawing helpers
    # ------------------------------------------------------------------

    def _make_bed_arrow(self, start, end, strand, y_center, half_height,
                        small_relative, arrowhead_included):
        """Return polygon vertices for a filled directional arrow (BED convention).

        Ported from pyGenomeTracks ``BedTrack._draw_arrow``.
        """
        y0 = y_center - half_height
        y1 = y_center + half_height

        if strand == "+":
            x0 = start
            if arrowhead_included:
                x1 = max(start, end - small_relative)
                x2 = end
            else:
                x1 = end
                x2 = end + small_relative
            vertices = [(x0, y0), (x0, y1), (x1, y1),
                        (x2, y_center), (x1, y0)]
        else:
            if arrowhead_included:
                x0 = min(end, start + small_relative)
                xb = start
            else:
                x0 = start
                xb = start - small_relative
            x1 = end
            vertices = [(x0, y0), (xb, y_center), (x0, y1),
                        (x1, y1), (x1, y0)]
        return vertices

    def _plot_small_arrow_on_interval(self, ax, start_pos, end_pos, y_top, y_bottom,
                                       strand, color, lwd, alpha, small_relative,
                                       arrow_interval):
        """Plot evenly distributed small chevron arrows on an interval.

        Ported from pyGenomeTracks ``BedTrack.plot_arrows_on_interval``.
        """
        interval_length = end_pos - start_pos + 1
        if interval_length <= small_relative:
            return
        interval_center = start_pos + interval_length / 2
        step = max(1, int(arrow_interval * small_relative))
        pos = np.arange(start_pos + small_relative,
                        end_pos + small_relative, step)
        if len(pos) == 0:
            return
        pos = pos + interval_center - pos.mean()

        for xpos in pos:
            if strand == ".":
                continue
            if strand == "+":
                xdata = [xpos - small_relative / 4,
                         xpos + small_relative / 4,
                         xpos - small_relative / 4]
            else:
                xdata = [xpos + small_relative / 4,
                         xpos - small_relative / 4,
                         xpos + small_relative / 4]
            ydata = [y_top, (y_bottom + y_top) / 2, y_bottom]
            ax.add_line(Line2D(xdata, ydata, color=color,
                               linewidth=max(0.3, lwd * 0.6), alpha=alpha, zorder=4))

    # ------------------------------------------------------------------
    # flybase style
    # ------------------------------------------------------------------

    def _draw_transcript_flybase(self, ax, grp, region, y_center, row_height,
                                  tx_color, utr_color, edge_color, backbone_color,
                                  lwd, alpha, strand, height_utr,
                                  small_relative, arrowhead_included):
        """Draw transcript in Flybase Gbrowse style.

        - Backbone line from transcript start to end
        - Last exon drawn as filled directional arrow polygon
        - UTR uses configurable height (``height_utr``) and colour
        """
        positions = self._split_to_blocks(grp)
        if not positions:
            return

        tx_start = int(grp["start"].min())
        tx_end = int(grp["end"].max())
        thick_frac = 0.7

        # Simple case: single exon, no introns, fully coding
        if len(positions) == 1:
            s, e, ft = positions[0]
            x_s = max(s, region.start)
            x_e = min(e, region.end)
            if x_e <= x_s:
                return
            h = row_height * thick_frac * (height_utr if ft == "UTR" else 1.0)
            color = utr_color if ft == "UTR" else tx_color
            if strand in ("+", "-"):
                verts = self._make_bed_arrow(
                    x_s, x_e, strand, y_center, h / 2,
                    small_relative, arrowhead_included,
                )
                poly = mpatches.Polygon(
                    verts, closed=True, fill=True,
                    facecolor=color, edgecolor=edge_color,
                    linewidth=0, alpha=alpha, zorder=3,
                )
                ax.add_patch(poly)
            else:
                rect = mpatches.Rectangle(
                    (x_s, y_center - h / 2), x_e - x_s, h,
                    facecolor=color, edgecolor=edge_color,
                    linewidth=0, alpha=alpha, zorder=3,
                )
                ax.add_patch(rect)
            return

        # Draw backbone line
        bx_start = max(tx_start, region.start)
        bx_end = min(tx_end, region.end)
        if bx_end > bx_start:
            ax.plot([bx_start, bx_end], [y_center, y_center],
                    color=backbone_color, linewidth=max(0.5, lwd),
                    alpha=alpha, zorder=1)

        # Order positions for arrow drawing: the *last* drawn exon gets the arrow
        draw_positions = list(positions)
        if strand == "-":
            draw_positions = draw_positions[::-1]

        # The first element in draw_positions (after reversal for -) is the
        # "leading" exon that gets the arrow head.
        first_pos = draw_positions.pop()

        # Draw the leading exon as a filled arrow
        s, e, ft = first_pos
        if ft == "UTR":
            _color = utr_color
            hh = row_height * thick_frac * height_utr / 2
        else:
            _color = tx_color
            hh = row_height * thick_frac / 2

        x_s = max(s, region.start)
        x_e = min(e, region.end)
        if x_e > x_s:
            verts = self._make_bed_arrow(
                x_s, x_e, strand, y_center, hh,
                small_relative, arrowhead_included,
            )
            poly = mpatches.Polygon(
                verts, closed=True, fill=True,
                facecolor=_color, edgecolor=edge_color,
                linewidth=0, alpha=alpha, zorder=3,
            )
            ax.add_patch(poly)

        # Draw remaining exons as rectangles
        for s, e, ft in draw_positions:
            if ft == "UTR":
                _color = utr_color
                h = row_height * thick_frac * height_utr
            else:
                _color = tx_color
                h = row_height * thick_frac

            x_s = max(s, region.start)
            x_e = min(e, region.end)
            if x_e <= x_s:
                continue
            rect = mpatches.Rectangle(
                (x_s, y_center - h / 2), x_e - x_s, h,
                facecolor=_color, edgecolor=edge_color,
                linewidth=0, alpha=alpha, zorder=3,
            )
            ax.add_patch(rect)

    # ------------------------------------------------------------------
    # tssarrow style
    # ------------------------------------------------------------------

    def _draw_transcript_tssarrow(self, ax, grp, region, y_center, row_height,
                                   tx_color, utr_color, edge_color,
                                   lwd, alpha, strand, height_utr,
                                   small_relative):
        """Draw transcript in TSS-arrow style.

        - Vertical line + arrow at TSS (start for +, end for -)
        - Half-height exon boxes with L-shaped intron connections
        """
        positions = self._split_to_blocks(grp)
        if not positions:
            return

        thick_frac = 0.7
        half_box_h = row_height * thick_frac * 0.5  # half-height exons

        y_top_intron = y_center - row_height * thick_frac * 0.25

        # Draw TSS arrow + vertical line
        if strand in ("+", "-"):
            arrow_length_dp = self.get_param("arrow_length", None)
            if arrow_length_dp is not None:
                arrow_length = float(arrow_length_dp)
            else:
                arrow_length = 10 * small_relative
            y_arrow = y_center - row_height * thick_frac * 0.4
            head_width = row_height * thick_frac * 0.25
            head_length = small_relative * 3

            if strand == "+":
                x_tss = grp["start"].min()
                dx = arrow_length
            else:
                x_tss = grp["end"].max()
                dx = -arrow_length

            y_bottom_line = y_center + half_box_h
            ax.add_line(Line2D(
                (x_tss, x_tss), (y_bottom_line, y_arrow),
                color=tx_color, linewidth=max(0.5, lwd), alpha=alpha, zorder=3,
            ))
            ax.arrow(x_tss, y_arrow, dx, 0, overhang=1, width=0,
                     head_width=head_width, head_length=head_length,
                     length_includes_head=True,
                     color=tx_color, linewidth=max(0.3, lwd * 0.5),
                     alpha=alpha, zorder=3)

        # Draw exon boxes and L-shaped intron connections
        last_corner = None
        for s, e, ft in positions:
            if ft == "UTR":
                _color = utr_color
                h = half_box_h * height_utr
            else:
                _color = tx_color
                h = half_box_h

            x_s = max(s, region.start)
            x_e = min(e, region.end)
            if x_e <= x_s:
                continue

            y0 = y_center + h / 2
            vertices = [(x_s, y0), (x_s, y0 - h),
                        (x_e, y0 - h), (x_e, y0)]
            poly = mpatches.Polygon(
                vertices, closed=True, fill=True,
                facecolor=_color, edgecolor="none",
                linewidth=0, alpha=alpha, zorder=3,
            )
            ax.add_patch(poly)

            # L-shaped intron connection
            if last_corner is not None and last_corner[0] < x_s:
                xdata = (last_corner[0],
                         (last_corner[0] + x_s) / 2,
                         x_s)
                ydata = (last_corner[1], y_top_intron, y_center - h / 2 + h)
                ax.add_line(Line2D(xdata, ydata, color=last_corner[2],
                                   linewidth=max(0.3, lwd * 0.5),
                                   alpha=alpha, zorder=2))

            last_corner = (x_e, y_center - h / 2, _color)

    # ------------------------------------------------------------------
    # exonarrows style
    # ------------------------------------------------------------------

    def _draw_transcript_exonarrows(self, ax, grp, region, y_center, row_height,
                                     tx_color, utr_color, edge_color, arrow_color,
                                     lwd, alpha, strand, height_utr, height_intron,
                                     arrow_interval, small_relative, plot_region):
        """Draw transcript with arrows inside exon boxes.

        ::
            ___________          ____________
            |          |________|            |
            | >  >  >  |________|  >  >  >   |
            |__________|        |____________|
        """
        positions = self._split_to_blocks(grp)
        if not positions:
            return

        thick_frac = 0.7
        full_h = row_height * thick_frac
        intron_h = full_h * height_intron

        y_intron_top = y_center + intron_h / 2
        y_intron_bottom = y_center - intron_h / 2

        last_exon_end = None
        for s, e, ft in positions:
            if ft == "UTR":
                _color = utr_color
            else:
                _color = tx_color

            x_s = max(s, region.start)
            x_e = min(e, region.end)
            if x_e <= x_s:
                continue

            # Draw exon rectangle
            exon_h = full_h * (height_utr if ft == "UTR" else 1.0)
            y_top = y_center + exon_h / 2
            y_bottom = y_center - exon_h / 2
            vertices = [(x_s, y_top), (x_s, y_bottom),
                        (x_e, y_bottom), (x_e, y_top)]
            poly = mpatches.Polygon(
                vertices, closed=True, fill=True,
                facecolor=_color, edgecolor=edge_color,
                linewidth=0, alpha=alpha, zorder=3,
            )
            ax.add_patch(poly)

            # Draw directional arrows inside the exon
            self._plot_small_arrow_on_interval(
                ax, x_s, x_e,
                y_center + exon_h * 0.25, y_center - exon_h * 0.25,
                strand, arrow_color, lwd, alpha,
                small_relative, arrow_interval,
            )

            # Draw intron connector (filled rectangle) between exons
            if last_exon_end is not None and last_exon_end < x_s:
                ix_s = max(last_exon_end, region.start)
                ix_e = min(x_s, region.end)
                if ix_e > ix_s:
                    verts = [
                        (ix_s, y_intron_top), (ix_s, y_intron_bottom),
                        (ix_e, y_intron_bottom), (ix_e, y_intron_top),
                    ]
                    intron_poly = mpatches.Polygon(
                        verts, closed=True, fill=True,
                        facecolor=_color, edgecolor=edge_color,
                        linewidth=0, alpha=alpha, zorder=3,
                    )
                    ax.add_patch(intron_poly)

            last_exon_end = x_e

    def _draw_single_feature(self, ax, row, region, y_center, row_height,
                             fill_color, fill_utr, edge_color, lwd, alpha):
        """Draw a single feature without transcript context.

        Note: called only when there is no transcript grouping.  Redundant
        exon rows should already have been filtered by the caller.
        """
        x_start = max(row["start"], region.start)
        x_end = min(row["end"], region.end)
        width = x_end - x_start
        if width <= 0:
            return

        is_thin = _is_thin_feature(str(row.get("feature", "exon")))
        height_utr = _resolve_utr_height(self.get_param("height_utr"), 0.5)
        h = row_height * 0.7 * (height_utr if is_thin else 1.0)
        effective_utr = self._fill_utr_override if hasattr(self, '_fill_utr_override') and self._fill_utr_override else fill_color
        color = effective_utr if is_thin else fill_color
        effective_edge = edge_color if edge_color and edge_color != "none" else "none"

        rect = mpatches.Rectangle(
            (x_start, y_center - h / 2), width, h,
            facecolor=color, edgecolor=effective_edge,
            linewidth=0, alpha=alpha, zorder=3,
        )
        ax.add_patch(rect)

    def _draw_intron_arrows(self, ax, x_start, x_end, y_center, row_height,
                            strand, color, lwd, alpha, region):
        """Draw directional chevron arrows along an intron line.

        The plot uses different data units on each axis: x is genomic
        position (spanning the view width in base pairs) while y is a
        normalised track coordinate in ``[-0.05, 1.05]``.  A visually
        balanced chevron cannot simply reuse one axis' units for the
        other: the vertical extent is set as a small fraction of
        ``row_height`` (y-data), and the horizontal extent is converted
        from that visual height through the axes' physical aspect ratio so
        the arrow keeps a proper ``>`` shape at any zoom level.

        Returns True when at least one chevron was placed, False when the
        intron is too narrow to hold one clear of the (possibly widened)
        exon boxes -- the caller uses this to fall back to a tapered box.
        """
        span = region.end - region.start
        intron_width = x_end - x_start
        if intron_width < span * 0.002:
            return False

        # Vertical half-height in y-data units: a small fraction of the row.
        half_h = row_height * 0.12

        # Convert the visual arrow height into a matching genomic half-width
        # via the axes aspect ratio so the chevron is not stretched.
        y0, y1 = ax.get_ylim()
        y_range = (y1 - y0) or 1.0
        ax_pos = ax.get_position()
        fig = ax.get_figure()
        fig_w, fig_h = fig.get_size_inches()
        axes_w_in = ax_pos.width * fig_w
        axes_h_in = ax_pos.height * fig_h
        arrow_aspect = 0.7  # width : height of each chevron
        if axes_w_in > 0 and axes_h_in > 0:
            half_w = arrow_aspect * half_h * (axes_h_in / y_range) * (span / axes_w_in)
            step = 0.28 * span / axes_w_in  # ~0.28" between chevrons
        else:
            half_w = span * 0.0015
            step = span * 0.03

        # Keep chevrons clear of the exon boxes on both sides; a gap that
        # cannot hold one arrow with margin is skipped entirely.
        margin = half_w * 1.5
        gap_s = x_start + margin
        gap_e = x_end - margin
        if gap_e - gap_s < max(step * 0.5, half_w * 2):
            return False

        # Space arrows evenly along the usable gap, capped to avoid clutter
        n_arrows = max(1, int((gap_e - gap_s) / max(step, half_w * 3)))
        n_arrows = min(n_arrows, 12)

        for i in range(1, n_arrows + 1):
            frac = i / (n_arrows + 1)
            cx = gap_s + (gap_e - gap_s) * frac

            if strand == "+":
                # points right: (x-w, y-h) -> (x+w, y) -> (x-w, y+h)
                verts = [
                    (cx - half_w, y_center - half_h),
                    (cx + half_w, y_center),
                    (cx - half_w, y_center + half_h),
                ]
            else:
                # points left: (x+w, y-h) -> (x-w, y) -> (x+w, y+h)
                verts = [
                    (cx + half_w, y_center - half_h),
                    (cx - half_w, y_center),
                    (cx + half_w, y_center + half_h),
                ]

            arrow = mpatches.Polygon(
                verts, closed=False,
                facecolor="none", edgecolor=color,
                linewidth=lwd * 0.75, alpha=alpha, zorder=2.5,
            )
            ax.add_patch(arrow)
            
        return True

    def _draw_exon_label(self, ax, row, x_start, x_end, y_center, h, region):
        """Draw a label on an exon based on the exon_annotation setting."""
        span = region.end - region.start
        box_width = x_end - x_start
        if box_width < span * 0.005:
            return  # Too small for labels

        fontsize = self.get_param("fontsize", 8) * 0.75
        fontcolor = self.get_param("fontcolor", "#333333")
        mid_x = (x_start + x_end) / 2

        mode = self.exon_annotation
        label = None

        if mode == "exon":
            label = str(row.get("feature", "exon"))
        elif mode == "symbol":
            for col in ["gene_name", "symbol", "gene"]:
                if col in row.index and pd.notna(row[col]):
                    label = str(row[col])
                    break
        elif mode == "gene":
            for col in ["gene_id", "gene", "gene_name"]:
                if col in row.index and pd.notna(row[col]):
                    label = str(row[col])
                    break
        elif mode == "transcript":
            for col in ["transcript_id", "transcript"]:
                if col in row.index and pd.notna(row[col]):
                    label = str(row[col])
                    break
        elif mode == "feature":
            label = str(row.get("feature", ""))

        if label:
            ax.text(mid_x, y_center + h / 2 + 0.01, label,
                    ha="center", va="bottom", fontsize=fontsize,
                    color=fontcolor, clip_on=True, zorder=5)

    def _resolve_label(self, grp):
        """Return the gene/transcript label text for a transcript group.

        Shared by the left/below label renderers and by footprint stacking
        (which needs the label width before anything is drawn).  Returns
        None when no label should be printed.
        """
        effective_show_id = self.show_id
        if self.transcript_annotation is not None:
            if self.transcript_annotation == "symbol":
                effective_show_id = "symbol"
            else:
                effective_show_id = self.transcript_annotation

        if effective_show_id == "gene":
            cols = ["gene_name", "gene", "gene_id", "symbol"]
            skip_unknown = True
        elif effective_show_id == "transcript":
            cols = ["transcript_id", "transcript"]
            skip_unknown = False
        elif effective_show_id == "symbol":
            cols = ["gene_name", "symbol", "gene"]
            skip_unknown = False
        else:
            return None   # 'exon' labels handled by exon_annotation

        label = None
        for col in cols:
            if col in grp.columns:
                value = grp[col].iloc[0]
                if pd.notna(value) and (not skip_unknown or value != "unknown"):
                    label = value
                    break
                
        if label is None:
            return None

        # Override with gene_symbols if requested
        if self.gene_symbols and effective_show_id == "gene":
            for col in ["gene_name", "symbol"]:
                if col in grp.columns:
                    value = grp[col].iloc[0]
                    if pd.notna(value):
                        label = value
                        break
                    
        return str(label)

    def _draw_label(self, ax, grp, region, y_center, row_height,
                    fontsize, fontcolor):
        """Draw a gene or transcript label (UCSC style: label to the LEFT)."""
        label = self._resolve_label(grp)
        if label is None:
            return

        # UCSC style: position label to the LEFT of the transcript
        # Gene name is drawn to the left with right-alignment (ha="right")
        span = region.end - region.start
        label_offset = span * 0.005

        x_pos = max(grp["start"].min() - label_offset, region.start)
        ha = "right"

        x_pos = np.clip(x_pos, region.start, region.end)
        y_pos = y_center

        ax.text(x_pos, y_pos, str(label),
                ha=ha, va="center", fontsize=fontsize,
                color=fontcolor,
                clip_on=True, zorder=5)

    def _draw_labels_below(self, ax, specs, region, row_height, fontsize, fontcolor):
        """LocusZoom-style labels: centered under the gene span, collision-aware.

        Each label is anchored to the middle of its gene's own span (first
        exon to last) and printed below the exon boxes.  Labels on one row
        closer than ``min_gap`` are nudged sideways and tied back to their
        anchor with a short leader line, so a dense locus stays readable.
        ``specs`` is a list of ``(y_center, anchor_x, text)``.
        """
        span = region.end - region.start
        # Label width in bp depends on fontsize and the axes' physical width,
        # not on the genomic span alone (figure size and fontsize vary here,
        # unlike a fixed journal layout).  ~0.6 em per character.
        fig = ax.get_figure()
        axes_w_in = ax.get_position().width * fig.get_size_inches()[0]
        char_bp = (fontsize * 0.6 / 72.0) / max(axes_w_in, 1e-6) * span
        pad = 0.3 * char_bp
        specs = sorted(specs, key=lambda item: (-item[0], item[1]))
        prev_right = None
        prev_y = None
        for y_center, anchor, text in specs:
            if prev_y is None or y_center != prev_y:
                # The sideways nudge is per row: two rows are already apart in y.
                prev_right = None
            half = len(text) * char_bp / 2.0
            label_x = anchor
            if prev_right is not None:
                label_x = max(anchor, prev_right + half + pad)
            y_text = y_center - row_height * 0.42
            if abs(label_x - anchor) > 1.0:
                ax.plot([anchor, label_x],
                        [y_center - row_height * 0.35, y_text + row_height * 0.02],
                        color="#999999", lw=0.5, solid_capstyle="butt",
                        clip_on=False, zorder=4)
                
            ax.text(label_x, y_text, text, ha="center", va="top",
                    fontsize=fontsize, color=fontcolor, 
                    clip_on=False, zorder=5)
            
            prev_right = label_x + half
            prev_y = y_center


# Register class-specific display parameter overrides
from ._base import _CLASS_DISPLAY_PARAM_OVERRIDES
_CLASS_DISPLAY_PARAM_OVERRIDES["GeneRegionTrack"] = {
    "col": "none",
    "fill": "#E89E9D",
    "fill_rev": "#8C8FCE",
    "fill_utr": None,
    "col_intron": None,
    "lwd": 0.8,
    "fontsize": 8,
    "fontcolor": "#333333",
    # pyGenomeTracks-style params
    "color_utr": None,
    "color_backbone": None,
    "color_arrow": None,
    "height_utr": None,
    "height_intron": 0.5,
    "arrow_interval": 2,
    "arrowhead_fraction": 0.004,
    "arrowhead_included": False,
    "arrow_length": None,
    "gene_body_scale": 1.0,
    "min_exon_fraction": 0.006,
    "footprint_stacking": False,
    "label_position": "left",
}
