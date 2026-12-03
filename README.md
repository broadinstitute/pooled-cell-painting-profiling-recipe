# Pooled Morphological Profiling Workflow

A step-by-step data processing pipeline for pooled morphological profiling (including Cell Painting) data.
See [full documentation](https://broadinstitute.github.io/pooled-cell-painting-profiling-recipe/) for more information.

## Overview

### Inputs

This worfkflow inputs morphological measurements from single cell objects and in situ sequencing (ISS, also referred to as sequencing by synthesis or SBS) measurements/barcode calls from a pooled screens.
Measurements are made by CellProfiler software using a [template pipeline](https://github.com/broadinstitute/pooled-cell-painting-image-processing/tree/master/pipelines/12cycles) (that can be modified as needed) including custom CellProfiler plugin modules for [channel balancing](https://github.com/CellProfiler/CellProfiler-plugins/blob/master/active_plugins/compensatecolors.py) and [barcode calling](https://github.com/CellProfiler/CellProfiler-plugins/blob/master/active_plugins/callbarcodes.py).

Example datasets for use with this workflow can be found on the [Cell Painting Gallery](https://broadinstitute.github.io/cellpainting-gallery/overview.html) and include `cpg0021-periscope` and `cpg0032-pooled-rare`.

### Recipe Steps

The workflow consists of nine steps (0-8):

0. [Image QC](scripts/0.image-qc.py).
Image metrics from CellProfiler outputs are used to generate QC plots and reports.
Includes checking for cell confluency, image focus, image saturation, and phenotyping images to genotyping images alignment.
1. [Processing of SBS data](scripts/1.process-SBS.py).
Reads in SBS foci data from CellProfiler outputs and generates per-cell barcode/gene assignment and per-site SBS metrics.
2. [Merging SBS data and morphology data](scripts/2.merge-single-cells.py).
Reads in phenotyping data from CellProfiler outputs and merges it with SBS data to generate a single-cell level dataset.
Outputs a list of folders/sites that were used for single-cell dataset so that subsequent steps do not need access to the CellProfiler output data.
3. [Summarizing SBS data](scripts/3.summarize-SBS.py).
Creates QC plots and reports for SBS data and cell assignment.
Generates a total barcode count summary for comparison to NGS.
4. [Aggregating single cell profiles](scripts/4.aggregate.py).
Creates guide- and gene-level profiles by aggregating single-cell profiles using Pycytominer.
5. [Normalizing profiles](scripts/5.normalize.py).
Normalizes all profiles on a per-plate basis using Pycytominer.
6. [Feature selection](scripts/6.feature-select.py).
Performs feature selection on normalized profiles using Pycytominer.
7. [Explore](scripts/7.explore.py).
Performs preliminary hit calling, exploration of biological relationships, and per-gene and per-guide exploration in the profiles output by the recipe.
8. [Marimo](scripts/8.prep-marimo.py).
Generates comprehensive QC reports (static and interactive).

### Single Cell Visualization

Includes code for making a figure of cell crops of representative or random cells for any gene or guide.
