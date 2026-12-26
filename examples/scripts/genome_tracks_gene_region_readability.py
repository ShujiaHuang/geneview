"""GeneRegionTrack gene-body readability example
================================================

Demonstrates the LocusZoom-inspired readability enhancements of the UCSC
drawing style:

1. ``min_exon_fraction`` -- tiny exons are widened to a minimum share of
   the view so they stay visible at wide zooms (default 0.006; 0 restores
   the exact-width look).  Single-exon genes (or genes whose introns are
   too narrow for chevrons) get their most downstream exon box tapered
   into an arrow so strand direction is always readable.
2. ``footprint_stacking`` + ``label_position="below"`` -- optional params
   for dense loci: stack by the ground a gene actually prints on (widened
   boxes + label width) and center labels under the gene span with
   collision nudging and leader lines.

Run:  python examples/scripts/genome_tracks_gene_region_readability.py
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from geneview.genometracks import (
    plot_tracks, GenomeAxisTrack, GeneRegionTrack, GenomicInterval, read_gff,
)

# --- Journal style: change this ONE line to restyle every figure below.
#     Options: "nature" | "science" | "cell" | None (default geneview look).
STYLE = "nature"

FIG_DIR = os.path.join(os.path.dirname(__file__), "..", "figures")
DATA_DIR = os.path.join(os.path.dirname(__file__), "..", "data", "genome_tracks")

# ---------------------------------------------------------------------------
# 1. Wide zoom: widened exons + taper direction fallback vs exact widths
# ---------------------------------------------------------------------------
gene_data = read_gff(os.path.join(DATA_DIR, "gene_models.gtf"))
region = GenomicInterval("chr7", 26_490_000, 26_720_000)

fig, axes = plt.subplots(3, 1, figsize=(14, 4.6),
                         gridspec_kw={"height_ratios": [0.6, 1.5, 1.5]})
plt.close(fig)
plot_tracks([GenomeAxisTrack()], region=region, ax=axes[0], add=True,
            style=STYLE)
plot_tracks([GeneRegionTrack(gene_data, name="default: widened + taper",
                             collapse_transcripts="longest")],
            region=region, ax=axes[1], add=True, style=STYLE)
plot_tracks([GeneRegionTrack(gene_data, name="min_exon_fraction=0",
                             collapse_transcripts="longest",
                             display_params={"min_exon_fraction": 0})],
            region=region, ax=axes[2], add=True, style=STYLE)
axes[0].set_title("Gene-body readability at a 230-kb zoom", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "genome_tracks_gene_region_readability.png"),
            dpi=150, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# 2. Dense locus: footprint stacking + below-gene labels with leaders
# ---------------------------------------------------------------------------
rows = []
for i in range(6):
    s = 100_000 + i * 600
    rows.append({"chrom": "chr1", "start": s, "end": s + 400,
                 "strand": "+" if i % 2 == 0 else "-",
                 "feature": "exon", "transcript_id": f"tx{i}",
                 "gene_name": f"Gene{i}"})
dense = pd.DataFrame(rows)
region_dense = GenomicInterval("chr1", 95_000, 125_000)

fig, axes = plt.subplots(2, 1, figsize=(14, 4.2))
plt.close(fig)
plot_tracks([GeneRegionTrack(dense, name="default: left labels")],
            region=region_dense, ax=axes[0], add=True, style=STYLE)
plot_tracks([GeneRegionTrack(dense, name="footprint + below",
                             display_params={"footprint_stacking": True,
                                             "label_position": "below"})],
            region=region_dense, ax=axes[1], add=True, style=STYLE)
axes[0].set_title("Dense locus: footprint stacking & below-gene labels",
                  fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "genome_tracks_gene_region_dense_labels.png"),
            dpi=150, bbox_inches="tight")
plt.close(fig)

print("[INFO] Gene-body readability examples saved.")