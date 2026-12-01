# PHENSIM predicted nodes as a hypothesis-generating tool for viral interference studies in COVID-19

Data, simulation outputs and source code accompanying the paper

> Maria N.I.\*, Alaimo S.\*, Micale G., Mishra B., Duits A.J., Ferro A.
> *PHENSIM Predicted Nodes as a Hypothesis-Generating Tool for Viral Interference Studies in COVID-19.*
> (\* equal contribution)

The study simulates, with [PHENSIM](https://doi.org/10.1371/journal.pcbi.1009069), the infection of A549 lung
epithelial cells by five respiratory viruses (SARS-CoV-2, IAV, RSV, HPIV3 and HRV) and compares the resulting
host signatures. For each infection, the differentially expressed genes (DEGs) supplied as input to the simulation
are removed from the output, and all analyses are carried out on the remaining **predicted nodes**, whose state is
inferred by network propagation rather than measured.

## Repository layout

| Folder | Content |
|---|---|
| `data/degs/` | Input DEG lists: limma/voom results for SARS-CoV-2, HPIV3, IAV and RSV (GSE147507) and the published HRV list at 24 hpi (Etemadi et al., GSE87463). |
| `data/` | `immunity_identifiers.rds` / `immune_pathways.tsv`: the 110 immune-related pathways used for the signatures, in four categories. |
| `simulations/` | PHENSIM outputs (`*.tsv.gz`, one row per pathway/node pair) and the genes not expressed in each dataset (`*_non_exp.txt.gz`). |
| `excels/` | Curated gene selections used for the heatmaps (`virus_activity.xlsx`, `ISG15.xlsx`, `IFNgamma.xlsx`) and the matrix of activity scores of the predicted nodes (`viral_comparison_data.xlsx`). |
| `external/` | Supplementary table of Martin-Sancho et al., Mol Cell 2021 (overexpression screen). |
| `sources/` | R and Python code (see below). |
| `supplementary/` | Supplementary Data S1–S4 (Excel) and Tables S1–S3 (CSV). |
| `figures/` | Analysis plots; `figures/correlation/` signature correlations; `figures/paper/` publication figures (TIFF, 300 dpi) and their graphic sources; `figures/supplementary/` Figure S1. |
| `tables/` | Venn membership tables produced by `venn.R` and the signature correlation coefficients. |

## Paper items and where they come from

| Paper item | File | Produced by |
|---|---|---|
| Table 2 (counts of altered pathways and nodes) | `supplementary/Supplementary_Data_S2_Node_and_Pathway_Activity.xlsx`, sheet *Table 2 counts* | `sources/supplementary/build_supplementary.py` |
| Figure 1 | `figures/paper/Figure1.tif` | `sources/figures/export_figure1.sh` (from `figures/paper/sources/Figure_1_outline.pptx`) |
| Figure 2 | `figures/paper/Figure2.tif` | `sources/figures/figure2_venn.R` + `compose_figures.py` |
| Figure 3 | `figures/paper/Figure3.tif` | `sources/figures/figure_heatmaps.R` + `compose_figures.py` |
| Figure 4 | `figures/paper/Figure4.tif` | `sources/figures/figure_heatmaps.R` + `compose_figures.py` (panel A: `figures/paper/sources/Figure_4A_nups.png`) |
| Figure 5 | `figures/paper/Figure5.tif` | `sources/figures/figure_heatmaps.R` + `compose_figures.py` (panel A: `figures/paper/sources/Figure_5A_mucins.png`) |
| Figure S1 | `figures/supplementary/FigureS1.pdf` | `sources/supplementary/build_supplementary.py` |
| Table S1 | `supplementary/Table_S1.csv` | `sources/supplementary/build_supplementary.py` |
| Table S2 | `supplementary/Table_S2.csv` | `sources/supplementary/build_supplementary.py` |
| Table S3 | `supplementary/Table_S3.csv` | `sources/supplementary/build_supplementary.py` |
| Supplementary Data S1 – input DEGs and non-expressed genes | `supplementary/Supplementary_Data_S1_Input_DEGs.xlsx` | `sources/supplementary/build_supplementary.py` |
| Supplementary Data S2 – activity of all nodes and pathways | `supplementary/Supplementary_Data_S2_Node_and_Pathway_Activity.xlsx` | `sources/supplementary/build_supplementary.py` |
| Supplementary Data S3 – overlaps among infections (Figure 2) | `supplementary/Supplementary_Data_S3_Venn_Figure2.xlsx` | `sources/supplementary/build_supplementary.py` |
| Supplementary Data S4 – signature correlation and pathway decomposition | `supplementary/Supplementary_Data_S4_Signature_Correlation.xlsx` | `sources/supplementary/build_supplementary.py` |

Each Excel file starts with a *README* sheet describing its content.

## Source code

R scripts in `sources/` are run from inside that folder (they use `../` paths); Python scripts can be run from any
directory.

| Script | Purpose |
|---|---|
| `sources/create_unique_matrix.R` | Builds `excels/viral_comparison_data.xlsx`: activity scores of the predicted nodes (input DEGs set to NA). |
| `sources/heatmaps.R` | Analysis heatmaps in `figures/` (`innate_inf.pdf`, `nucleoporins.pdf`, `mucins.pdf`, `ISG15.pdf`, `IFNg.pdf`); input DEGs are shown in grey. |
| `sources/signature_correlation.R` | Pearson correlation between the SARS-CoV-2 signature and the signatures of the other infections, and its decomposition into pathway-wise partial correlations (`figures/correlation/`, `tables/signature_correlation.csv`). |
| `sources/venn.R` | Venn diagrams and membership tables of up- and down-regulated pathways and nodes (`figures/*_comparison_*.png`, `tables/`). |
| `sources/martin.R` | Activity of the restriction factors of Martin-Sancho et al. (`figures/martin_sancho.pdf`). |
| `sources/supplementary/build_supplementary.py` | Supplementary Data S1–S4, Tables S1–S3 and Figure S1. |
| `sources/figures/figure2_venn.R`, `sources/figures/figure_heatmaps.R` | Publication versions of Figures 2, 3, 4B and 5B (fonts of at least 8 pt at final size). |
| `sources/figures/compose_figures.py` | Assembles Figures 2–5 as TIFF files (300 dpi, 85 or 180 mm wide), adding panel labels. |
| `sources/figures/export_figure1.sh` | Exports Figure 1 from its PowerPoint source as a TIFF (300 dpi, 180 mm wide). |

### Reproducing the results

```bash
cd sources
Rscript create_unique_matrix.R
Rscript heatmaps.R
Rscript signature_correlation.R
Rscript venn.R
Rscript martin.R
cd ..
python3 sources/supplementary/build_supplementary.py
cd sources/figures
Rscript figure2_venn.R
Rscript figure_heatmaps.R
cd ../..
python3 sources/figures/compose_figures.py
sources/figures/export_figure1.sh
```

Requirements: R (≥ 4.3) with `readxl`, `readr`, `dplyr`, `openxlsx`, `ggplot2`, `VennDiagram`, `ComplexHeatmap`
and `circlize`; Python (≥ 3.10) with `pandas`, `numpy`, `openpyxl`, `matplotlib` and `Pillow`; `pdftoppm`
(poppler); LibreOffice (Figure 1 only); the Liberation Sans font (publication figures).

## Notes on the analysis

- **Input DEGs and predicted nodes.** For each virus, a node representing the virus is added to the meta-pathway and
  connected to its DEGs by activating or inhibiting edges according to the sign of the log fold change. In the
  simulation outputs, these nodes are flagged by `Is Direct Target = Yes`. They are excluded per virus from all
  comparisons, so a gene may be an input DEG for one virus and a predicted node for another. In the heatmaps they are
  shown in grey.
- **Activity score.** Sign gives the predicted direction (activation or inhibition); magnitude is the
  log-likelihood of the effect (maximum ±4.82 with 1,000 simulation steps), not its size.
- **Signature correlation.** The signature is the vector of activity scores of the (pathway, endpoint) pairs of KEGG
  pathways and of the 110 immune-related pathways in `data/immune_pathways.tsv`. Each comparison uses the pairs that
  are predicted nodes in both infections; the number of pairs is reported in Supplementary Data S4.
- **Venn diagrams (Figure 2).** Counts include both input DEGs and predicted nodes; the node diagrams also include
  the node representing each virus. Supplementary Data S3 gives the counts restricted to predicted nodes.

## Data sources

- SARS-CoV-2, IAV, RSV, HPIV3: Blanco-Melo D. et al., *Cell* 2020, GEO [GSE147507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147507).
- HRV: Etemadi M.R. et al., GEO [GSE87463](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE87463).
- Restriction factors: Martin-Sancho L. et al., *Mol Cell* 2021 (`external/`).
- Figure 5A is adapted from Smet A. et al., *JCI Insight* 2021.

## License

Code is released under the MIT License (see `LICENSE`).
