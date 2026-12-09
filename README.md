# BioFAIR Nextflow pipeline

This pipeline processes 10x Genomics single-cell RNA-seq samples. It imports counts, performs RNA quality control, filters metadata, normalizes counts, selects highly variable genes (HVGs), runs PCA and graph-based clustering, and computes a UMAP embedding.

## Workflow

For each sample, the pipeline:

1. Imports 10x counts with `DropletUtils`, from either Matrix Market files or a 10x HDF5 file.
2. Runs the `scrapper` RNA QC job using the configured mitochondrial-gene prefix and outlier threshold.
3. Creates QC plots for inspection.
4. Filters row and column metadata using the configured JSON predicates.
5. Normalizes RNA counts with `scrapper`.
6. Selects highly variable genes from the normalized counts.
7. Runs PCA on the normalized counts using the selected HVGs as features, retaining the number of principal components set by `--n_pcs` (default: 25).
8. Runs UMAP using the PCA results and the number of neighbours set by `--neighbours` (default: 15), and creates a UMAP plot.
9. Runs graph-based clustering on the UMAP H5AD using `--neighbours` (default: 15), `--clustering_method` (default: `multilevel`), and `--clustering_resolution` (default: 1.0). It also plots clusters on the configured reduced dimension (default: `PCA`). The published H5AD contains both PCA/UMAP results and cluster assignments.

The import, QC, and plotting tasks run in their respective DropletUtils, scrapper, and scater containers.

## Inputs and parameters

Samples are listed in a samplesheet (CSV, TSV, JSON or YAML) with one row per sample. Each row needs a `sample` name and either an `hdf5` file or all three Matrix Market files (`matrix`, `barcodes`, `features`). Rows can mix both formats.

```csv
sample,hdf5,matrix,barcodes,features
pbmc_h5,pbmc3k.h5,,,
pbmc_mtx,,matrix.mtx,barcodes.tsv,genes.tsv
```

Parameters and the samplesheet are validated against `nextflow_schema.json` and `assets/schema_input.json` with [nf-schema](https://nextflow-io.github.io/nf-schema/) before any task runs.

| Parameter | Required for | Description |
| --- | --- | --- |
| `--input` | Required | Samplesheet; see `data/samplesheet_mtx.csv` and `data/samplesheet_hdf5.csv`. |
| `--mitochondrial_prefix` | Optional | Prefix used to identify mitochondrial genes during RNA QC; defaults to `MT-`. |
| `--mitochondrial_threshold` | Optional | Mitochondrial threshold passed to RNA QC; defaults to `3.0`. |
| `--plot_qc_sum_width` | Optional | Width in inches of the QC sum plot PDF; defaults to `3.0`. |
| `--plot_qc_sum_height` | Optional | Height in inches of the QC sum plot PDF; defaults to `5.0`. |
| `--plot_qc_detected_width` | Optional | Width in inches of the QC detected plot PDF; defaults to `3.0`. |
| `--plot_qc_detected_height` | Optional | Height in inches of the QC detected plot PDF; defaults to `5.0`. |
| `--metadata_filters` | Required | JSON file containing `rowdata` and `coldata` filter trees. Either section can be empty to skip filtering that dimension. The examples use `data/metadata-filters.json`. |
| `--n_pcs` | Optional | Number of principal components to retain in PCA; defaults to `25`. |
| `--neighbours` | Optional | Number of neighbours used by graph clustering and UMAP; defaults to `15` (the example parameter files use `10`). |
| `--clustering_method` | Optional | Graph community detection method: `multilevel`, `leiden`, or `walktrap`; defaults to `multilevel`. |
| `--clustering_resolution` | Optional | Clustering resolution; defaults to `1.0` (the example parameter files use `0.45`). |
| `--clustering_plot_reduced_dim` | Optional | Reduced dimension used for the cluster plot; defaults to `UMAP`. |
| `--clustering_plot_width` | Optional | Width in inches of the cluster plot PDF; defaults to `7.0`. |
| `--clustering_plot_height` | Optional | Height in inches of the cluster plot PDF; defaults to `5.0`. |
| `--clustering_point_size` | Optional | Point size for the cluster plot; defaults to `0.1`. |
| `--plot_umap_width` | Optional | Width in inches of the UMAP plot PDF; defaults to `7.0`. |
| `--plot_umap_height` | Optional | Height in inches of the UMAP plot PDF; defaults to `5.0`. |
| `--plot_umap_point_size` | Optional | Point size in millimetres for the UMAP plot; defaults to `1.0` (the example parameter files use `0.1`). |
| `--plot_pca_var_width` | Optional | Width in inches of the PCA variance-explained plot PDF; defaults to `7.0` (the example parameter files use `9.0`). |
| `--plot_pca_var_height` | Optional | Height in inches of the PCA variance-explained plot PDF; defaults to `5.0`. |

All input files, including the metadata filter JSON, must exist and be readable by Nextflow. The JSON filter format uses explicit predicate objects; see `data/metadata-filters.json` for the example column filter and an empty row filter.

## Outputs

Nextflow publishes the post-clustering H5AD and cluster plot, UMAP plot, PCA variance-explained plot, HVG list, and QC branch outputs under `results/<sample>/`:

| Path | Contents |
| --- | --- |
| `results/samples.csv` | Index with one row per sample and one column per output, giving the published path of each file. A cell is empty if that step did not produce a file for the sample. |
| `results/<sample>/clustered/outfile.h5ad` | Metadata-filtered, normalized AnnData with PCA and UMAP results plus graph-based cluster assignments. |
| `results/<sample>/clustered/plot_clusters.pdf` | PDF plot of graph-based clusters on the configured reduced dimension. |
| `results/<sample>/umap/plot_umap.pdf` | PDF plot of the UMAP embedding. |
| `results/<sample>/pca/plot_var_explained.pdf` | PDF plot of the variance explained by the PCA components. |
| `results/<sample>/hvgs/` | Text file (`hvgs.txt`) listing the selected highly variable genes. |
| `results/<sample>/qc/tables/` | QC metrics table (`qc_table.tsv`). |
| `results/<sample>/qc/plot_sum/` | PDF plot of the `sum` QC column. |
| `results/<sample>/qc/plot_detected/` | PDF plot of the `detected` QC column. |

Intermediate imported counts and the metadata-filtered but unnormalized H5AD remain in the Nextflow `work/` directory. The QC table and plots remain published as branch outputs.

## Development container

The development container uses Docker-in-Docker so Nextflow task containers can bind-mount the pipeline work directory. Rebuild the development container after pulling this configuration before running the pipeline. Docker images and containers created from the development container are isolated from the host Docker daemon.

## Example usage

### Matrix Market input

List the three files in a samplesheet such as `data/samplesheet_mtx.csv`, set it as `input` in `params/mtx.yml`, then run:

```bash
nextflow run main.nf -with-docker -params-file params/mtx.yml
```

### HDF5 input

List the 10x HDF5 file in a samplesheet such as `data/samplesheet_hdf5.csv`, set it as `input` in `params/hdf5.yml`, then run:

```bash
nextflow run main.nf -with-docker -params-file params/hdf5.yml
```

The parameter files include the samplesheet and metadata filter file paths. Copy and edit the appropriate file to configure a run. Edit `data/metadata-filters.json` to change row or column filtering.
