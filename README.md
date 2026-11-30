# MAP1LC3A spatial expression in PDAC Visium slices

Visualizes and quantifies the spatial expression of **MAP1LC3A** across five treatment-naïve PDAC Visium samples from GEO series [GSE274103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274103).

## Dataset

- **Series**: GSE274103
- **Title**: Spatial transcriptomics on treatment-naïve pancreatic ductal adenocarcinoma (PDAC) patients
- **Platform**: 10x Genomics Visium (FFPE)
- **Samples used**:

| Sample | GSM       | Description |
|--------|-----------|-------------|
| PDAC1  | GSM8443449 | PDAC-p1    |
| PDAC2  | GSM8443450 | PDAC-p2    |
| PDAC3  | GSM8443451 | PDAC-p3    |
| PDAC4  | GSM8443452 | PDAC-p4    |
| PDAC5  | GSM8443453 | PDAC-p5    |

Raw supplementary files (`*_filtered_feature_bc_matrix.h5` and `*_spatial.tar.gz`) are available on GEO.

## Requirements

- R ≥ 4.2
- Packages: `Seurat`, `SeuratObject`, `tidyverse`, `patchwork`, `scales`

```r
# Install if needed
# install.packages(c("tidyverse", "patchwork", "scales"))
# BiocManager::install("Seurat")   # or remotes::install_github("satijalab/seurat")
```

## Data preparation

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

## Usage

Edit the paths and gene at the top of the script if needed, then run:

```r
source("analyze_MAP1LC3A.R")
```

or

```bash
Rscript analyze_MAP1LC3A.R
```

### Outputs

All results are written to the `results/` folder:

- `MAP1LC3A_5slices.png` / `.pdf` — combined spatial plots with a shared color scale
- Individual slice plots (`MAP1LC3A_PDAC1.png`, …)
- `MAP1LC3A_summary.csv` — mean expression and percentage of expressing spots per slice
- `PDAC_slices_SCT.RDS` — list of SCTransformed Seurat objects
- `sessionInfo.txt`

## Notes

- Each slice is SCTransformed independently.
- A common color scale (0 to the 99th percentile of expression across all slices) is used so the plots are directly comparable.
- Only spots with at least one count and one detected gene are retained.
- The script checks that the target gene is present in all slices and stops with a clear message if it is missing.

## Citation

If you use this code or the dataset, please cite the original study:

Min J, Rajapakshe KI, Pei G, Guerrero PA, Wang L, Maitra A. Spatial transcriptomics on treatment-naïve pancreatic ductal adenocarcinoma (PDAC) patients. GEO: GSE274103.

## License

MIT
