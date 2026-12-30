"""Add the current public-API examples to tutorials using structured cell edits.

Run from the repository root::

    python ci/update_tutorial_notebooks.py

The operation is idempotent: existing section IDs are detected instead of being
inserted twice. Existing cell sources, outputs, and metadata are preserved.
"""
from pathlib import Path
from textwrap import dedent

from notebook_cells import NotebookEditor, code_cell, markdown_cell

ROOT = Path(__file__).resolve().parents[1]
TUTORIAL = ROOT / "docs" / "tutorial"


def _text(value: str) -> str:
    return dedent(value).strip()


def _insert_once(editor, anchor, cells, *, before):
    ids = [cell.id for cell in cells]
    present = [cell_id for cell_id in ids if editor.has(cell_id)]
    if len(present) == len(ids):
        print(f"unchanged: {editor.path.name} section already present")
        return
    if present:
        raise RuntimeError(f"Partial section in {editor.path}: {present}")
    if before:
        editor.insert_before(anchor, cells)
    else:
        editor.insert_after(anchor, cells)
    print(f"inserted: {editor.path.name} ({len(cells)} cells)")


def _replace_once(editor, cell_id, old, new):
    if new in editor.source(cell_id):
        return
    editor.replace_source(cell_id, old, new)


def update_plotstyle():
    editor = NotebookEditor(TUTORIAL / "plotstyle.ipynb")
    cells = [
        markdown_cell("core12-intro", _text("""
            ## 12. Reusable plotting primitives: `geneview.core`

            The public `geneview.core` package exposes the building blocks used by geneview's own plotting functions. Use them when a custom single-Axes function should support the familiar `ax=` and `style=` arguments:

            - `styled_plot()` manages style context, canvas acquisition, spine rules, and cleanup of auto-created figures.
            - `get_or_create_axes()` reuses an existing Axes or creates one with style-aware defaults.
            - `color_cycle()` turns colour specifications into an infinite iterator.
            - `resolve_colors()` resolves a colormap or colour list into concrete colours.
        """)),
        markdown_cell("core12-styled-intro", _text("""
            ### 12a. Build a custom plotting function with `@styled_plot`

            The decorated function must expose `ax=None`; adding `style=None` lets callers select a registered journal style for one call. The function body only needs to draw and return the Axes.
        """)),
        code_cell("core12-styled-example", _text("""
            import numpy as np
            from geneview.core import styled_plot

            @styled_plot(figsize=(6, 3), subplot_kws={"facecolor": "w"})
            def custom_line_plot(x, y, ax=None, style=None):
                ax.plot(x, y, marker="o")
                ax.set(xlabel="x", ylabel="sin(x)", title="Custom plot with @styled_plot")
                return ax

            x = np.linspace(0, 2 * np.pi, 40)
            custom_ax = custom_line_plot(x, np.sin(x), style="nature")
            plt.show()
        """)),
        markdown_cell("core12-axes-intro", _text("""
            ### 12b. Reuse or create an Axes

            `get_or_create_axes()` returns an existing Axes unchanged. When `ax=None`, it creates a new Figure and Axes. Its `style=` argument resolves figure-size and optional spine defaults; it does not apply that style globally.
        """)),
        code_cell("core12-axes-example", _text("""
            from geneview.core import get_or_create_axes

            fig, existing_ax = plt.subplots(figsize=(4, 3), facecolor="w")
            returned_ax = get_or_create_axes(existing_ax, style="nature", apply_spines=True)
            returned_ax.plot([0, 1, 2], [0, 1, 0])
            returned_ax.set_title("Reused Axes")

            new_ax = get_or_create_axes(figsize=(4, 3), style="science", apply_spines=True)
            new_ax.plot([0, 1, 2], [1, 0, 1], color="#D55E00")
            new_ax.set_title("Created Axes")

            print("Reused existing Axes:", returned_ax is existing_ax)
            plt.show()
        """)),
        markdown_cell("core12-colours-intro", _text("""
            ### 12c. Resolve and cycle colours

            `color_cycle()` accepts comma-separated colours, a single colour, or a list/tuple. `resolve_colors()` produces a concrete colour sequence from a colormap name, colormap object, or explicit colour list.
        """)),
        code_cell("core12-cycle-example", _text("""
            from itertools import islice
            from geneview.core import color_cycle

            colours = color_cycle("#0072B2,#D55E00")
            print("First five values:", list(islice(colours, 5)))
        """)),
        code_cell("core12-resolve-example", _text("""
            from geneview.core import resolve_colors

            resolved = resolve_colors("viridis", n_colors=4, alpha=0.8)
            print("Resolved colours:", resolved)

            fig, ax = plt.subplots(figsize=(5, 2.5), facecolor="w")
            for i, colour in enumerate(resolved):
                ax.bar(i, i + 1, color=colour)
            ax.set_title("Colours resolved from viridis")
            fig.tight_layout()
            plt.show()
        """)),
    ]
    _insert_once(editor, "e9d4f938", cells, before=True)
    _replace_once(
        editor,
        "e9d4f938",
        "| `save_figure(ax, path, vector=True)` | Save with a one-line PNG/PDF/SVG switch |",
        """| `save_figure(ax, path, vector=True)` | Save with a one-line PNG/PDF/SVG switch |
| `styled_plot(...)` | Add shared style/canvas lifecycle to a custom plotting function |
| `get_or_create_axes(ax, ...)` | Reuse or create a style-aware Axes |
| `color_cycle(color)` | Cycle through one or more colours indefinitely |
| `resolve_colors(palette, n_colors)` | Resolve a palette into concrete colours |""",
    )
    _replace_once(
        editor,
        "e9d4f938",
        "- [Example script](../../examples/scripts/plotstyle.py)",
        """- [Base Plotting Engine Developer Guide](../base_plotting_engine_guide.md)
- [Example script](../../examples/scripts/plotstyle.py)""",
    )
    editor.save()


def update_gwas():
    editor = NotebookEditor(TUTORIAL / "gwas_plot.ipynb")
    intro_id = editor.find_id(cell_type="markdown", prefix="# This tutorial")
    _replace_once(
        editor,
        intro_id,
        "static Manhattan and QQ plots.",
        "static Manhattan, QQ, and LocusZoom-style regional association plots.",
    )
    cells = [
        markdown_cell("gwas-locuszoom-intro", _text("""
            ## LocusZoom-style regional association plot

            `locuszoomplot()` combines regional association P-values, a highlighted lead variant, user-supplied LD r² colours, and optional synchronized gene models. The `R2` values below are synthetic display data: real analyses should calculate pairwise LD with an appropriate reference panel; geneview never infers LD from physical distance.

            GWAS `POS` values are 1-based, while `region` and gene-model intervals use 0-based, half-open coordinates.
        """)),
        code_cell("gwas-locuszoom-setup", _text("""
            import numpy as np
            from geneview import GenomicInterval, locuszoomplot
        """)),
        markdown_cell("gwas-locuszoom-data-intro", _text("""
            ### Prepare regional associations and gene models

            A variant is included when `start < POS <= end`. Missing LD values are allowed and are drawn in grey.
        """)),
        code_cell("gwas-locuszoom-data", _text("""
            regional_results = pd.DataFrame({
                "#CHROM": ["chr10"] * 7,
                "POS": [1_049_950, 1_049_975, 1_050_000, 1_050_025, 1_050_050, 1_050_075, 1_050_100],
                "P": [0.04, 0.002, 5e-12, 1e-15, 3e-5, 0.01, 0.2],
                "ID": ["rs1", "rs2", "rs3", "rsLead", "rs5", "rs6", "rs7"],
                "R2": [0.10, 0.45, 0.85, 1.0, 0.72, 0.30, np.nan],
            })

            gene_models = pd.DataFrame([
                {"chrom": "chr10", "start": 1_049_930, "end": 1_049_960, "strand": "+", "feature": "UTR", "transcript_id": "txA", "gene_name": "GENEA"},
                {"chrom": "chr10", "start": 1_049_960, "end": 1_049_990, "strand": "+", "feature": "CDS", "transcript_id": "txA", "gene_name": "GENEA"},
                {"chrom": "chr10", "start": 1_050_040, "end": 1_050_080, "strand": "+", "feature": "CDS", "transcript_id": "txA", "gene_name": "GENEA"},
                {"chrom": "chr10", "start": 1_050_080, "end": 1_050_100, "strand": "+", "feature": "UTR", "transcript_id": "txA", "gene_name": "GENEA"},
                {"chrom": "chr10", "start": 1_050_000, "end": 1_050_015, "strand": "-", "feature": "UTR", "transcript_id": "txB", "gene_name": "GENEB"},
                {"chrom": "chr10", "start": 1_050_015, "end": 1_050_035, "strand": "-", "feature": "CDS", "transcript_id": "txB", "gene_name": "GENEB"},
                {"chrom": "chr10", "start": 1_050_075, "end": 1_050_110, "strand": "-", "feature": "CDS", "transcript_id": "txB", "gene_name": "GENEB"},
            ])
            region = GenomicInterval("chr10", 1_049_900, 1_050_120)
            regional_results
        """)),
        markdown_cell("gwas-locuszoom-plot-intro", _text("""
            ### Draw synchronized association and gene-model panels

            The function returns the association Axes followed by the gene-model Axes. `gene_track_kws["display_params"]` customizes gene-body sizing without changing genomic widths or panel geometry.
        """)),
        code_cell("gwas-locuszoom-plot", _text("""
            axes = locuszoomplot(
                regional_results,
                ld="R2",
                region=region,
                lead_snp="rsLead",
                genes=gene_models,
                title="Regional association with user-supplied LD",
                style="nature",
                figsize=(8, 5),
                gene_track_kws={
                    "display_params": {
                        "gene_body_scale": 0.35,
                        "height_utr": 0.55,
                    },
                },
            )
            print("Returned panels:", len(axes))
            plt.show()
        """)),
    ]
    trailing_empty_id = editor.cells[-1].id
    _insert_once(editor, trailing_empty_id, cells, before=True)
    editor.save()


def update_genome_tracks():
    editor = NotebookEditor(TUTORIAL / "genome_tracks.ipynb")
    cells = [
        markdown_cell("tracks-style-intro", _text("""
            ### 1a. Pass a `PlotStyle` object and exact physical dimensions

            In addition to a registered style name, `style=` accepts a `PlotStyle` instance. The object is resolved for this call without changing global matplotlib state. Explicit numeric dimensions remain exact; here the width is 120 mm while the height is measured automatically from the rendered content.
        """)),
        code_cell("tracks-style-data", _text("""
            style_features = pd.DataFrame({
                "chrom": ["chr7", "chr7"],
                "start": [1_100, 1_500],
                "end": [1_300, 1_750],
                "strand": ["+", "-"],
                "name": ["Feature A", "Feature B"],
            })
            style_region = GenomicInterval("chr7", 1_000, 2_000)
            style_tracks = [
                GenomeAxisTrack(),
                AnnotationTrack(style_features, name="Annotations", show_label=True),
            ]
        """)),
        code_cell("tracks-style-example", _text("""
            from geneview.plotstyle import get_style

            nature_style = get_style("nature")
            style_axes = plot_tracks(
                style_tracks,
                region=style_region,
                title="PlotStyle object with a 120 mm canvas",
                width=120,
                height="auto",
                units="mm",
                style=nature_style,
            )
            print("Resolved style:", nature_style.name)
            print("Figure width (mm):", round(style_axes[0].figure.get_size_inches()[0] * 25.4, 1))
            plt.show()
        """)),
        markdown_cell("tracks-style-summary", _text("""
            **Sizing contract:** `width` and `height` independently accept an exact number or `"auto"`. `max_width` and `max_height` bound automatic dimensions, while explicit numeric sizes take precedence. Use `units="mm"` or `units="cm"` for publication dimensions. External-Axes plotting leaves caller-owned Figure and Axes geometry untouched.
        """)),
    ]
    _insert_once(editor, "71c2733c", cells, before=False)
    summary_id = editor.find_id(cell_type="markdown", prefix="## Summary")
    _replace_once(
        editor,
        summary_id,
        "19. **Export figures** — exact/tight raster output and nested-grid SVG/PDF export",
        """19. **Export figures** — exact/tight raster output and nested-grid SVG/PDF export
20. **Use style objects and physical sizing** — pass `PlotStyle` instances and set exact dimensions in inch/mm/cm""",
    )
    editor.save()


def main():
    update_plotstyle()
    update_gwas()
    update_genome_tracks()
    print("Tutorial notebook updates completed and validated with nbformat.")


if __name__ == "__main__":
    main()
