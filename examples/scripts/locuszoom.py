"""Publication-style LocusZoom example with simulated association and LD data.

Run:  python examples/scripts/locuszoom.py

The r-squared values below are synthetic display data, not an LD estimate.
For real analyses, calculate pairwise LD with the selected lead variant using
an appropriate reference panel and pass the resulting column via ``ld=``.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import geneview as gv


STYLE = "nature"
FIGURE_DIR = Path(__file__).resolve().parent.parent / "figures"


def make_associations():
    """Create a deterministic regional association data set for display."""
    rng = np.random.default_rng(2026)
    # This 0-based half-open interval represents the familiar 1-based GWAS
    # interval chr10:114550452-115067678.
    region = gv.GenomicInterval("chr10", 114_550_451, 115_067_678)
    positions = np.sort(rng.integers(region.start + 1, region.end + 1, 420))
    positions = np.unique(positions)
    lead_position = int(positions[np.argmin(np.abs(positions - 114_800_000))])

    # Simulate correlated display values.  The plotting API itself only reads
    # the R2 column and never derives LD from these positions.
    distance = np.abs(positions - lead_position)
    r2 = np.clip(np.exp(-distance / 65_000) + rng.normal(0, 0.09, len(positions)), 0, 1)
    missing = rng.random(len(positions)) < 0.07
    r2[missing] = np.nan
    r2[positions == lead_position] = 1.0

    background_p = rng.uniform(0.005, 1.0, len(positions))
    signal_p = 10 ** -(0.4 + 9 * np.nan_to_num(r2) + rng.normal(0, 0.5, len(positions)))
    pvalues = np.minimum(background_p, signal_p)
    pvalues[positions == lead_position] = 5e-16
    ids = np.array(["rs%08d" % position for position in positions], dtype=object)
    lead_id = ids[positions == lead_position][0]

    associations = pd.DataFrame({
        "#CHROM": "chr10",
        "POS": positions,
        "P": pvalues,
        "ID": ids,
        "R2": r2,
    })
    return associations, region, lead_id


def make_genes():
    """Build small, synthetic CDS/UTR gene models on the same chromosome."""
    rows = []

    def add_gene(gene, strand, transcript, blocks):
        for start, end, feature in blocks:
            rows.append({
                "chrom": "chr10", "start": start, "end": end,
                "strand": strand, "feature": feature,
                "transcript_id": transcript, "gene_id": gene,
                "gene_name": gene,
            })

    add_gene("GENEA", "+", "txA", [
        (114_575_000, 114_582_000, "UTR"),
        (114_582_000, 114_586_000, "CDS"),
        (114_625_000, 114_630_000, "CDS"),
        (114_674_000, 114_681_000, "CDS"),
        (114_681_000, 114_688_000, "UTR"),
    ])
    add_gene("GENEB", "-", "txB", [
        (114_735_000, 114_742_000, "UTR"),
        (114_742_000, 114_750_000, "CDS"),
        (114_790_000, 114_797_000, "CDS"),
        (114_850_000, 114_860_000, "CDS"),
        (114_860_000, 114_868_000, "UTR"),
    ])
    add_gene("GENEC", "+", "txC", [
        (114_920_000, 114_927_000, "UTR"),
        (114_927_000, 114_935_000, "CDS"),
        (114_980_000, 114_990_000, "CDS"),
        (115_025_000, 115_035_000, "CDS"),
        (115_035_000, 115_043_000, "UTR"),
    ])
    return pd.DataFrame(rows)


def main():
    associations, region, lead_id = make_associations()
    genes = make_genes()
    axes = gv.locuszoomplot(
        associations,
        ld="R2",
        region=region,
        lead_snp=lead_id,
        genes=genes,
        title="Regional association at a simulated locus",
        style=STYLE,
        figsize=(8, 5.2),
        gene_track_kws={
            "display_params": {
                "gene_body_scale": 0.35,
                "height_utr": 0.55,
            },
        },
        legend_kws={"loc": "upper left", "ncol": 1},
    )
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    output = FIGURE_DIR / "locuszoom.png"
    axes[0].figure.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(axes[0].figure)
    print("[INFO] Saved %s" % output)


if __name__ == "__main__":
    main()
