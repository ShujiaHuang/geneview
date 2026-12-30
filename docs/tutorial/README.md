## Geneview Tutorials

This directory contains Jupyter notebook tutorials for **geneview** — a Python package for genomics data visualization.

### Available Tutorials

| Tutorial | Description | Notebook |
|----------|-------------|----------|
| **GWAS Plots** | Manhattan, Q-Q, and LocusZoom-style regional association plots with LD colours and gene models | [gwas_plot.ipynb](./gwas_plot.ipynb) |
| **Admixture** | Population structure visualization from ADMIXTURE output | [admixture.ipynb](./admixture.ipynb) |
| **Venn Diagrams** | Set intersection diagrams for 2–6 datasets | [venn.ipynb](./venn.ipynb) |
| **Forest Plots** | Effect estimates and confidence intervals on linear or ratio scales | [forest_plot.ipynb](./forest_plot.ipynb) |
| **Color Palettes** | Color schemes and palette customization for genomics figures | [palettes.ipynb](./palettes.ipynb) |
| **Plot Styles & Core** | Journal-compliant styles plus reusable `geneview.core` decorators, canvas helpers, and colour utilities | [plotstyle.ipynb](./plotstyle.ipynb) |
| **Genome Tracks** | Gviz-style tracks, `PlotStyle` objects, physical sizing, multi-view layouts, and export | [genome_tracks.ipynb](./genome_tracks.ipynb) |
| **Mutation Tracks** | Lollipop- and dandelion-style visualization of mutations, variants, and methylation sites (`LolliplotTrack`, `DandelionTrack`) | [mutation_tracks.ipynb](./mutation_tracks.ipynb) |

### Additional Documentation

| Document | Description |
|----------|-------------|
| [User Guide](../user_guide.md) | Comprehensive guide covering all geneview modules (GWAS, Venn, Admixture, Karyotype, Genome Tracks, CLI, and more) |
| [Base Plotting Engine Developer Guide](../base_plotting_engine_guide.md) | Architecture and usage of `geneview.core` for custom plotting functions and extensions |
| [Genome Tracks Guide](../genome_tracks_guide.md) | Detailed Gviz-style guide for the `geneview.genometracks` module — track types, display parameters, file I/O, and complete examples |
| [mtDNA Guide](../mtdna_guide.md) | Detailed guide for the `geneview.mtdna` module — MitoQuest-style readers, circular genome map, heteroplasmy landscape/heatmap, coverage, and copy number |

### Example Scripts

Runnable Python scripts demonstrating genome tracks features are available in [`examples/scripts/`](../../examples/scripts/):

| Script | Description |
|--------|-------------|
| `genome_tracks_basic.py` | Basic GenomeAxisTrack + AnnotationTrack from BED |
| `genome_tracks_gene_region.py` | Gene models from GTF with collapsing modes |
| `genome_tracks_data.py` | DataTrack plot types: line, histogram, polygon, heatmap, points, mountain, gradient |
| `genome_tracks_highlight.py` | Cross-track highlight regions |
| `genome_tracks_comprehensive.py` | Full showcase with all track types combined |
| `mtdna.py` | Mitochondrial DNA figures: circular genome map, heteroplasmy scatter/heatmap, coverage, copy number |

Run any script with: `python examples/scripts/<script_name>.py`

Synthetic example data can be regenerated with: `python examples/scripts/generate_genome_tracks_data.py`

### Set Up the Environment for Jupyter Notebook

```bash
$ pip install jupyter        # Skip if already installed
$ pip install ipykernel
$ pip install geneview       # Install geneview and its dependencies
$ python -m ipykernel install --user --name venv --display-name "Python3(geneview)"
```

### Launch a Tutorial

```bash
$ jupyter notebook
```

Then navigate to any `.ipynb` file above and select the **Python3(geneview)** kernel to get started.

### Maintain Notebooks with nbformat

Use `ci/notebook_cells.py` for structured notebook maintenance. It reads and writes with `nbformat`, targets cells by ID, preserves existing outputs and metadata, assigns IDs to legacy cells, validates the result, and saves atomically. Avoid raw string replacement on `.ipynb` files.

```bash
# List cell IDs and source previews
python ci/notebook_cells.py list docs/tutorial/plotstyle.ipynb

# Validate one or more notebooks
python ci/notebook_cells.py validate docs/tutorial/*.ipynb
```

See [`ci/update_tutorial_notebooks.py`](../../ci/update_tutorial_notebooks.py) for an idempotent example of inserting cells and updating existing sources by cell ID.

### Dataset

The tutorials use example datasets hosted in [geneview-data](https://github.com/ShujiaHuang/geneview-data).
You can load them programmatically:

```python
import geneview as gv

# List available datasets
names = gv.get_dataset_names()

# Load a dataset by name
df = gv.load_dataset("gwas")
```
