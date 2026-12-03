# Single cell visualization

Makes single-cell montage figures for selected genes or guides. Can be random or representative cells and has many tunable parameters.

## Usage

These figures are created during [7.explore](7.explore.md) but can also be created outside of the main recipe.
Before running, you must have run the recipe through at least [5.normalize.py](5.normalize.md) to generate the single-cell CSVs.
You also need to download load_data.csv used for analysis to `{data}/load_data/`.

The minimal command for running is:

```python
python create_figures.py --data-set NAME --genes GENE [GENE ...] --grouping {gene,guide} --method {random,representative}
```

| parameter | description |
| --- | --- |
| `--data-set` | Data set name; must match a name in `data_sets` in the experiment config |
| `--genes` | One or more genes (or guide barcodes, if `--grouping guide`) to make figures for |
| `--grouping` | `gene` or `guide`; whether to use per-gene or per-guide single-cell profiles |
| `--method` | `random` or `representative` |

Including other parameters will allow you to tune the figure and optimize your run.

| parameter | description |
| --- | --- |
| `--defaults-config` | Path to the defaults config file (default `config/defaults.yaml`) |
| `--experiment-config` | Path to the experiment config file (default `config/experiment.json`) |
| `--object-root` | Root directory of the CellProfiler segmentation masks. Required unless `--no-objects` is passed |
| `--n-cells` | Number of cells to show (default 20) |
| `--box-size` | Size in pixels of the box cropped around each cell (default 100) |
| `--dpi` | Resolution of the saved figure (default 300) |
| `--percentile` | Percentile used for brightness adjustment (default 98) |
| `--no-objects` | Omit the cell object outlines |
| `--no-color` | Omit the color composite |
| `--no-bc-nuclei` | Omit the SBS nuclei image |
| `--bc-nuclei-name` | Name of the SBS nuclei image (default `Cycle01_DAPI`) |
| `--fast` | Choose cells from a random subsample of 2000 cells instead of all cells to speed up figure creation |
| `--overwrite` | Overwrite figures that already exist (default: skip them) |

### Inputs

- `{data}/Visualization_metadata.json` (written by [0.image-qc.py](0.image-qc.md))
- `{single_cell}/{plate}_alignments_{data_set_name}.csv` (written by [0.image-qc.py](0.image-qc.md))
- `{single_cell}/single_cell_by_gene/{data_set_name}_{grouping}_normalized_{gene}.csv.gz` (written by [5.normalize.py](5.normalize.md))
- the load data CSV that was used for the final analysis pipeline

It assumes that:

- In the load_data.csv `FileName_<channel>` columns hold the full path to each image.
- Objects are stored in the structure `OBJECT_ROOT/BATCH/PLATE-WELL-SITE/segmentation_masks/Plate_PLATE_Well_WELL_Site_SITE_Cells_Objects.tiff`

### Outputs

- `{data}/data_exploration/single_cell_figures/{gene}_{data_set_name}_{cell_selection_method}_{plate}.png`
