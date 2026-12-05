# PDAC spatial and single-cell transcriptomic analyses

This repository contains two analyses of public pancreatic ductal adenocarcinoma (PDAC) datasets:

1. **MET spatial expression** on five treatment-naive Visium slices from [GSE274103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274103).
2. **scRNA-seq integration** of PDAC tumor and adjacent-normal tissue from [GSE155698](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155698) (Steele et al., 2020).

The two analyses use different input folders under `data/` and write to a shared `results/` directory. Run them from the repository root.

---

## 1. MET spatial expression in PDAC Visium slices

Visualizes and quantifies the spatial expression of **MET** across five treatment-naïve PDAC Visium samples from GEO series [GSE274103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274103).

### Dataset

- **Series**: GSE274103
- **Title**: Spatial transcriptomics on treatment-naïve pancreatic ductal adenocarcinoma (PDAC) patients
- **Platform**: 10x Genomics Visium (FFPE)
- **Samples used**:

| Sample | GSM        | Description |
|--------|------------|-------------|
| PDAC1  | GSM8443449 | PDAC-p1     |
| PDAC2  | GSM8443450 | PDAC-p2     |
| PDAC3  | GSM8443451 | PDAC-p3     |
| PDAC4  | GSM8443452 | PDAC-p4     |
| PDAC5  | GSM8443453 | PDAC-p5     |

Raw supplementary files (`*_filtered_feature_bc_matrix.h5` and `*_spatial.tar.gz`) are available on GEO.

### Requirements

- R ≥ 4.2
- Packages: `Seurat`, `SeuratObject`, `tidyverse`, `patchwork`, `scales`

```r
# Install if needed
# install.packages(c("tidyverse", "patchwork", "scales"))
# BiocManager::install("Seurat")   # or remotes::install_github("satijalab/seurat")
```

### Data preparation

1. Download the supplementary files from [GSE274103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274103).
2. Create one folder per sample named by the GSM accession (e.g. `GSM8443449/`).
3. Inside each folder place:
   - the corresponding `*_filtered_feature_bc_matrix.h5` file
   - the extracted `spatial/` directory (from the `*_spatial.tar.gz`)

Example structure:

```
data/
├── GSM8443449/
│   ├── GSM8443449_PDAC-p1_filtered_feature_bc_matrix.h5
│   └── spatial/
├── GSM8443450/
│   └── ...
└── ...
```

### Usage

Edit the paths and gene at the top of the script if needed, then run:

```r
source("visium_GSE274103_MET.R")
```

or

```bash
Rscript visium_GSE274103_MET.R
```

### Outputs

All results are written to the `results/` folder:

- `MET_5slices.png` / `.pdf` — combined spatial plots with a shared color scale
- Individual slice plots (`MET_PDAC1.png`, …)
- `MET_summary.csv` — mean expression and percentage of expressing spots per slice
- `PDAC_slices_SCT.RDS` — list of SCTransformed Seurat objects
- `sessionInfo.txt`

### Notes

- Each slice is SCTransformed independently.
- A common color scale (0 to the 99th percentile of expression across all slices) is used so the plots are directly comparable.
- Only spots with at least one count and one detected gene are retained.
- The script checks that the target gene is present in all slices and stops with a clear message if it is missing.

---

## 2. scRNA-seq integration of PDAC tumor and adjacent-normal tissue

Integrates 10x Genomics scRNA-seq profiles from PDAC tumor and adjacent-normal tissue in [GSE155698](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155698), then clusters, annotates cell types, and tests differential expression between tumor and adjacent normal, overall and within each cell type.

The series also includes PBMC samples; only tissue samples are used here.

### Dataset

- **Series**: GSE155698
- **Title**: Multimodal Mapping of the Tumor and Peripheral Blood Immune Landscape in Human Pancreatic Cancer
- **Platform**: 10x Genomics scRNA-seq
- **Original study**: Steele et al., *Nature Cancer*, 2020 (see Citation)

**Adjacent-normal tissue (CTRL), 3 samples:**

| Sample ID | GSM        | GEO title         |
|-----------|------------|-------------------|
| CTRLI     | GSM4710706 | AdjNorm_TISSUE_1  |
| CTRLII    | GSM4710707 | AdjNorm_TISSUE_2  |
| CTRLIII   | GSM4710708 | AdjNorm_TISSUE_3  |

**Tumor tissue (PC), 17 samples:**

| Sample ID | GSM        | GEO title        | Notes |
|-----------|------------|------------------|-------|
| T1        | GSM4710689 | PDAC_TISSUE_1    |       |
| T2        | GSM4710690 | PDAC_TISSUE_2    |       |
| T3        | GSM4710691 | PDAC_TISSUE_3    |       |
| T4        | GSM4710692 | PDAC_TISSUE_4    |       |
| T5        | GSM4710693 | PDAC_TISSUE_5    |       |
| T6        | GSM4710694 | PDAC_TISSUE_6    |       |
| T7        | GSM4710695 | PDAC_TISSUE_7    |       |
| T8        | GSM4710696 | PDAC_TISSUE_8    |       |
| T9        | GSM4710697 | PDAC_TISSUE_9    |       |
| T10       | GSM4710698 | PDAC_TISSUE_10   |       |
| T11       | GSM4710699 | PDAC_TISSUE_11A  |       |
| T12       | GSM4710700 | PDAC_TISSUE_11B  |       |
| T13       | GSM4710701 | PDAC_TISSUE_12   |       |
| T14       | GSM4710702 | PDAC_TISSUE_13   |       |
| T15       | GSM4710703 | PDAC_TISSUE_14   |       |
| T16       | GSM4710704 | PDAC_TISSUE_15   |       |
| T17       | GSM4710705 | PDAC_TISSUE_16   |       |

Sample IDs T1–T17 follow the original script. From T15 onward they do not match the GEO tissue number (T15 is PDAC_TISSUE_14, T16 is PDAC_TISSUE_15, T17 is PDAC_TISSUE_16).

### Requirements

- R ≥ 4.2
- Seurat v5 (the script uses `JoinLayers()`)
- Packages: `Seurat`, `tidyverse`, `patchwork`

This integration is memory-intensive. A machine with sufficient RAM is recommended.

### Data preparation

1. Download the processed 10x count matrices for the tissue samples above from [GSE155698](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155698) (series or individual GSM supplementary files).
2. Place the unzipped matrix files (`matrix.mtx`, `features.tsv` / `genes.tsv`, `barcodes.tsv`, or their `.gz` versions) in a folder named by GSM accession, under `AdjNorm/` or `TUMOR/` as shown below. The path given to `Read10X()` must be the folder that directly contains those files.

```
data/
├── AdjNorm/
│   ├── GSM4710706/
│   ├── GSM4710707/
│   └── GSM4710708/
└── TUMOR/
    ├── GSM4710689/
    ├── GSM4710690/
    └── ...
```

If the Visium analysis is also present, its `data/GSM8443*` folders can sit alongside `data/AdjNorm/` and `data/TUMOR/`.

### Usage

Edit the paths at the top of the script if needed, then run:

```r
source("scRNA_GSE155698_integration.R")
```

or

```bash
Rscript scRNA_GSE155698_integration.R
```

### Analysis steps

1. Create a Seurat object per sample (`min.cells = 3`, `min.features = 200`) and compute the mitochondrial percentage (`^MT-`).
2. Apply sample-specific QC thresholds (see `results/qc_thresholds.csv` and the pre-filter violin plots in `results/qc/`).
3. Log-normalize and find 2,000 variable features (`vst`) in each sample.
4. Merge adjacent-normal samples into one object and tumor samples into another; join layers.
5. Integrate the two condition-level objects with CCA (`FindIntegrationAnchors` / `IntegrateData`, dims 1:20).
6. Scale the integrated assay, run PCA (30 PCs), UMAP and neighbors (dims 1:20), and cluster at resolution 0.4.
7. Annotate clusters 0–27 with the manual cell-type mapping from the original run (see Notes).
8. Run differential expression on the RNA assay: tumor (PC) vs adjacent normal (CTRL) overall (`min.pct = 0.1`, `logfc.threshold = 0.25`) and within each cell type present in both conditions (default `FindMarkers` settings).

### Outputs

All results are written to the `results/` folder:

- `qc/<sample>_<GSM>_violin.png` — pre-filter QC violin plots
- `qc_thresholds.csv` — per-sample QC cutoffs used in the script
- `elbow.png` — PCA elbow plot (saved for inspection; clustering still uses dims 1:20)
- `umap_status.png`, `umap_clusters.png`, `umap_status_and_clusters.png`, `umap_clusters_split_status.png`
- `umap_celltype.png`, `umap_celltype_split_status.png`
- `count_table.csv` — cluster by `orig.ident` (CTRL vs PC)
- `DEG_total_PC_vs_CTRL.csv` — overall tumor vs adjacent-normal DEGs
- `DEG_<celltype>.csv` — per-cell-type DEGs (for types present in both conditions)
- `PCCTRL.combined.RDS` — integrated, clustered object (before annotation)
- `PCCTRL.combined_annotated.RDS` — annotated object used for DEG testing
- `Traject_CellChat_CTRL.RDS`, `Traject_CellChat_PC.RDS` — condition subsets for downstream trajectory or CellChat analysis (not run in this script)
- `sessionInfo_scRNA.txt`

### Notes

- QC thresholds are sample-specific and were chosen from the original violin plots; they are not a single global cutoff.
- Integration is performed on two merged condition-level objects (all CTRL vs all PC), not as a per-sample integration.
- `orig.ident` is the condition (`CTRL` or `PC`) because that value was used as the Seurat `project` name. A `sample_id` metadata column records the individual sample.
- Cluster annotation was assigned manually from marker genes for the original run. Cluster numbers can differ with another Seurat version or a new run; inspect markers before reusing the mapping in the script.
- Differential expression is run on the RNA assay after `JoinLayers()`, not on the integrated assay used for clustering.

---

## Citation

If you use this code or these datasets, please cite the original studies:

Min J, Rajapakshe KI, Pei G, Guerrero PA, Wang L, Maitra A. Spatial transcriptomics on treatment-naïve pancreatic ductal adenocarcinoma (PDAC) patients. GEO: [GSE274103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274103).

Steele NG, Carpenter ES, Kemp SB, et al. Multimodal Mapping of the Tumor and Peripheral Blood Immune Landscape in Human Pancreatic Cancer. *Nat Cancer*. 2020;1(11):1097-1112. doi:[10.1038/s43018-020-00121-4](https://doi.org/10.1038/s43018-020-00121-4). PMID: [34296197](https://pubmed.ncbi.nlm.nih.gov/34296197/). GEO: [GSE155698](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155698).

## License

MIT
