"""Multi-View Layouts Example
===============================

Demonstrates the new multi-view layout functions ported from genomeview:

    - ``plot_tracks_grid`` — render independent views side-by-side (grid)
    - ``plot_tracks_multi`` — stack sections from different regions vertically

Useful for comparing loci, samples, or conditions in a single figure.
The grid figures also show automatic sizing, section titles, aligned tracks,
shared axes/color scales, caller-owned GridSpec embedding, automatic ``a/b/c``
panel labels, and the one-line raster/vector export switch (``FMT``) via
:func:`save_figure`.

Run:  python examples/scripts/genome_tracks_multi_view.py
"""
import os
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from geneview.genometracks import (
    GenomeAxisTrack,
    AnnotationTrack,
    DataTrack,
    GenomicInterval,
    plot_tracks,
    plot_tracks_grid,
    plot_tracks_multi,
    add_panel_labels,
    save_figure,
    read_bed,
    read_bedgraph,
)

# --- Journal style: change this ONE line to restyle every figure below.
#     Options: "nature" | "science" | "cell" | None (default geneview look). ---
STYLE = "nature"

# --- Output format: change this ONE line to switch raster <-> vector export.
#     Options: "png" | "pdf" | "svg" (vector formats stay editable in AI). ---
FMT = "png"

FIG_DIR = os.path.join(os.path.dirname(__file__), "..", "figures")
DATA_DIR = os.path.join(os.path.dirname(__file__), "..", "data", "genome_tracks")
os.makedirs(FIG_DIR, exist_ok=True)

gtrack = GenomeAxisTrack()

# ---------------------------------------------------------------------------
# Load shared annotation data
# ---------------------------------------------------------------------------
BED_FILE = os.path.join(DATA_DIR, "cpg_islands.bed")
cpg_data = read_bed(BED_FILE)


# ---------------------------------------------------------------------------
# 1. plot_tracks_grid — compare two regions side-by-side
# ---------------------------------------------------------------------------
region_left = GenomicInterval("chr7", 26_500_000, 26_800_000)
region_right = GenomicInterval("chr7", 27_000_000, 27_300_000)

view_left = [
    gtrack,
    AnnotationTrack(cpg_data, name="CpG Islands", stacking="squish"),
]
view_right = [
    GenomeAxisTrack(),
    AnnotationTrack(cpg_data, name="CpG Islands", stacking="squish"),
]

axes = plot_tracks_grid(
    [view_left, view_right],
    regions=[region_left, region_right],
    columns=2,
    width="auto",
    height="auto",
    title="Side-by-Side Comparison: Two Regions on chr7",
    section_titles=["26.50-26.80 Mb", "27.00-27.30 Mb"],
    align_tracks=True,
    style=STYLE,
    panel_labels=True,   # auto a/b sub-panel tags (case/size follow STYLE)
)
out = save_figure(axes, os.path.join(FIG_DIR, "genome_tracks_multi_view_grid.png"), fmt=FMT)
plt.close("all")
print(f"[INFO] Saved: {os.path.basename(out)}")


# ---------------------------------------------------------------------------
# 2. plot_tracks_grid — 2×2 grid with four views
# ---------------------------------------------------------------------------
regions_4 = [
    GenomicInterval("chr7", 26_000_000, 26_300_000),
    GenomicInterval("chr7", 26_500_000, 26_800_000),
    GenomicInterval("chr7", 27_000_000, 27_300_000),
    GenomicInterval("chr7", 27_500_000, 27_800_000),
]

views_4 = []
for i, reg in enumerate(regions_4):
    view = [
        GenomeAxisTrack(),
        AnnotationTrack(cpg_data, name=f"Region {i+1}", stacking="squish"),
    ]
    views_4.append(view)

axes = plot_tracks_grid(
    views_4,
    regions=regions_4,
    columns=2,
    width="auto",
    height="auto",
    title="2×2 Grid: Four chr7 Regions",
    section_titles=[f"Region {i + 1}" for i in range(4)],
    align_tracks=True,
    style=STYLE,
    panel_labels=True,   # auto a/b/c/d sub-panel tags
)
out = save_figure(axes, os.path.join(FIG_DIR, "genome_tracks_multi_view_grid2x2.png"), fmt=FMT)
plt.close("all")
print(f"[INFO] Saved: {os.path.basename(out)}")


# ---------------------------------------------------------------------------
# 3. plot_tracks_multi — stacked sections from different regions
# ---------------------------------------------------------------------------
section1_tracks = [
    gtrack,
    AnnotationTrack(cpg_data, name="Region A", stacking="squish"),
]
section2_tracks = [
    GenomeAxisTrack(),
    AnnotationTrack(cpg_data, name="Region B", stacking="squish"),
]

sections = [
    (section1_tracks, GenomicInterval("chr7", 26_500_000, 26_800_000)),
    (section2_tracks, GenomicInterval("chr7", 27_000_000, 27_300_000)),
]

axes = plot_tracks_multi(
    sections,
    width="auto",
    height="auto",
    title="Multi-Region Stacked View",
    section_titles=["Region A", "Region B"],
    align_tracks=True,
    style=STYLE,
)
out = save_figure(
    axes, os.path.join(FIG_DIR, "genome_tracks_multi_view_stacked.png"), fmt=FMT,
)
plt.close("all")
print(f"[INFO] Saved: {os.path.basename(out)}")


# ---------------------------------------------------------------------------
# 4. Shared x/y axes and one joint heatmap normalization across two samples
# ---------------------------------------------------------------------------
BEDGRAPH_FILE = os.path.join(DATA_DIR, "coverage.bedgraph")
try:
    bg_data = read_bedgraph(BEDGRAPH_FILE)
    has_bedgraph = True
except Exception:
    has_bedgraph = False

if has_bedgraph:
    region_d = region_left
    low_data = bg_data.copy()
    high_data = bg_data.copy()
    high_data["value"] = high_data["value"] * 2

    view_data = [
        GenomeAxisTrack(),
        DataTrack(low_data, name="Coverage A", type="line"),
        DataTrack(low_data, name="Signal A", type="heatmap",
                  colorbar="shared", colorbar_label="Coverage"),
    ]
    view_annot = [
        GenomeAxisTrack(),
        DataTrack(high_data, name="Coverage B", type="line"),
        DataTrack(high_data, name="Signal B", type="heatmap",
                  colorbar="shared", colorbar_label="Coverage"),
    ]

    axes = plot_tracks_grid(
        [view_data, view_annot],
        regions=[region_d, region_d],
        columns=2,
        width="auto",
        height="auto",
        title="Shared Axes and Colour Scale Across Samples",
        section_titles=["Sample A", "Sample B"],
        align_tracks=True,
        share_x=True,
        share_y=True,
        style=STYLE,
    )
    out = save_figure(axes, os.path.join(FIG_DIR, "genome_tracks_multi_view_mixed.png"), fmt=FMT)
    plt.close("all")
    print(f"[INFO] Saved: {os.path.basename(out)}")


# ---------------------------------------------------------------------------
# 5. Embed a grid in a caller-owned Figure without moving its sibling Axes
# ---------------------------------------------------------------------------
external_fig = plt.figure(figsize=(12, 5))
outer = external_fig.add_gridspec(1, 2, width_ratios=[2, 1])
sibling_ax = external_fig.add_subplot(outer[0, 1])
sibling_ax.plot([0, 1], [0, 1], color="#5B8DB8")
sibling_ax.set(title="Caller-owned sibling", xlabel="Predictor", ylabel="Response")

embedded_views = [
    [GenomeAxisTrack(), AnnotationTrack(cpg_data, name="CpG A", stacking="squish")],
    [GenomeAxisTrack(), AnnotationTrack(cpg_data, name="CpG B", stacking="squish")],
]
embedded_axes = plot_tracks_grid(
    embedded_views,
    regions=[region_left, region_left],
    gridspec=outer[0, 0],
    section_titles=["Sample A", "Sample B"],
    align_tracks=True,
    share_x=True,
    style=STYLE,
)
out = save_figure(
    [embedded_axes, [sibling_ax]],
    os.path.join(FIG_DIR, "genome_tracks_multi_view_embedded.png"),
    fmt=FMT,
)
plt.close(external_fig)
print(f"[INFO] Saved: {os.path.basename(out)}")

print("[INFO] Multi-view examples complete.")
