# EasyLipidVis

[![Open the web app](https://img.shields.io/badge/Web_app-Open_EasyLipidVis-2563EB)](https://pharmaco-omicslab.shinyapps.io/EasyLipidVis/)
[![Built with R Shiny](https://img.shields.io/badge/Framework-R_Shiny-276DC3)](https://shiny.posit.co/r/)
[![Heatmaps with ComplexHeatmap](https://img.shields.io/badge/Visualization-ComplexHeatmap-6D28D9)](https://bioconductor.org/packages/ComplexHeatmap)

**An R Shiny application for exploring lipidomics and lipid-related transcriptomics in a rat nephrotoxicity study.**

## Table of contents

- [About](#about)
- [Features](#features)
- [Quick start](#quick-start)
  - [Generate a built-in transcriptomics heatmap](#generate-a-built-in-transcriptomics-heatmap)
  - [Run a lipidomics analysis](#run-a-lipidomics-analysis)
- [Data availability and sharing](#data-availability-and-sharing)
  - [Harvard Dataverse](#harvard-dataverse)
  - [In the web app](#in-the-web-app)
  - [On GitHub](#on-github)
  - [Built-in datasets](#built-in-datasets)
- [Software requirements](#software-requirements)
- [Installation and usage](#installation-and-usage)
- [Input data formats](#input-data-formats)
  - [Lipidomics peak table](#lipidomics-peak-table)
  - [Transcriptomics CSV pair](#transcriptomics-csv-pair)
- [Interpreting and reproducing a heatmap](#interpreting-and-reproducing-a-heatmap)
- [Citation](#citation)
- [References](#references)
- [Affiliations and contact](#affiliations-and-contact)

## About

EasyLipidVis brings lipid abundance and gene expression into two heatmap workflows. You can explore the built-in study data or upload compatible processed datasets. The built-in data cover four drugs: colistin, ifosfamide, indomethacin, and puromycin. Lipidomics covers kidney, liver, and serum. Transcriptomics covers kidney and liver.

## Features

- **Lipidomics.** Analyze lipid species or subclasses in two-group or multiple-group workflows using built-in or uploaded peak tables.
- **Pathway-based transcriptomics.** Select one or two lipid-related pathways and refine the gene list before generating a heatmap.
- **Manual gene selection.** Import genes from a pathway, enter gene symbols or Entrez IDs, paste a gene list, or upload a text or CSV file.
- **Heatmap controls and export.** Choose comparisons, adjust colors and labels, and export figures as PDF, PNG, JPEG, or TIFF. Transcriptomics heatmaps also support FDR annotations and an optional significance filter.

## Quick start

### Generate a built-in transcriptomics heatmap

1. Open **Lipid-related Transcriptomics → Built-in data**.
2. Choose **Lipid-related pathways** and select `KEGG_ABC transporters` as **Pathway 1**. Review the selected genes, then click **Continue to Generate Heatmap**.
3. Set **Tissue** to **Kidney**. Under **Comparisons to show**, keep only **Colistin** (`CO_50 vs CO_0`).
4. Click **Generate Heatmap**. The plot shows three high-dose and three control samples. To display the individual sample IDs, check **Show sample names** and regenerate the plot.

To plot a specific gene panel, choose **Choose genes manually** in step 2. You can paste one gene symbol or Entrez ID per line in **Final Gene List**. For your own expression data, start with **Your data**, add a module, select the species, and upload both the normalized expression and differential expression analysis (DEA) CSVs. Review the detected groups and configure the comparison before continuing.

### Run a lipidomics analysis

1. Open **Lipidomics**. Choose a two-group analysis for exactly two groups or a multiple-group analysis for three or more.
2. On **Upload Dataset**, select **Or explore the app using our data**, or use **Add Module** to upload an annotated peak table. Review each module's sample and group assignments.
3. Choose **Lipid Species** or **Lipid Subclass**. For subclass analysis, review the recognized subclasses and which ones are included.
4. In **Statistical Analysis**, set the test, thresholds, and optional log₂ transformation. Click **Conduct Analyses**. Use **Results** and **Settings** to download the analysis output and settings as Excel files.
5. Continue to **Generate Heatmap**, choose the comparisons and display settings, and export the figure.

Two-group settings include Student's and Welch's t-tests, the Mann–Whitney U test, the paired t-test, and the Wilcoxon signed-rank test. Multiple-group settings include one-way ANOVA followed by Tukey's HSD or Fisher's LSD. The statistical settings let you choose between raw and adjusted P-value thresholds.

## Data availability and sharing

### Harvard Dataverse

The raw and processed lipidomics data that support the findings of this study are openly available in Harvard Dataverse. [Download the lipidomics study data (DOI: 10.7910/DVN/YQ9JSI)](https://doi.org/10.7910/DVN/YQ9JSI).

### In the web app

Open **Lipid-related Transcriptomics → Built-in data**. On the **Choose Transcriptomics Analysis Type** page, select **Download built-in data** in the top right to download the study workbook as an `.xlsx` file. The workbook contains a data note and eight normalized gene expression sheets, one for each kidney or liver drug comparison. Each sheet contains approximately 4,500 rat genes, with three control and three high-dose samples.

Use **Format example** for sample upload files that demonstrate the required input layout.

### On GitHub

The same [transcriptomics workbook](data/Lipid-Related_Transcriptomics_Data.xlsx) is included in the repository. The files used by the app are also available in machine-readable formats:

| Data | Repository location |
| --- | --- |
| Normalized transcriptomics expression by tissue and drug | [Expression CSVs](data/lipid_related_pathway/3_normalized_data) |
| Adjusted P-values by tissue and drug | [Differential expression analysis](data/lipid_related_pathway/2_limma_result) |
| Gene-to-pathway annotations | [Pathway reference files](data/lipid_related_pathway/1_gene_ID) |
| Lipid indices and associated genes and proteins | [LipidOne lipid index workbook](data/lipid_related_pathway/1_gene_ID/260626_LipidOne_Lipid_index.xlsx) |
| Built-in lipidomics data | [Two-group data](data/two_group) and [multiple-group data](data/multiple_group) |
| Upload format examples | [Lipidomics CSV](data/lipidomics_format_example_data.csv) and [transcriptomics ZIP](data/lipid_related_pathway_format_example_data.zip) |

The lipid-related genes and corresponding proteins/enzymes associated with the lipid indices were acquired from [LipidOne 2.4](https://lipidone.eu/) [[1]](#ref-1).

### Built-in datasets

The transcriptomics workbook uses rat NCBI Entrez Gene IDs. Its **Note** sheet describes the processing, including robust multi-array average (RMA) normalization, probe annotation and collapse to the gene level, and gene filtering. The workbook uses `#NAME` for the sample header and `#CLASS` for the group labels. The app's corresponding CSVs use `Sample` and `Label` and preserve the sample IDs and expression values.

| Drug | File code | Kidney gene rows | Liver gene rows | Heatmap comparison |
| --- | --- | ---: | ---: | --- |
| Colistin | `CO` | 4,522 | 4,495 | `CO_50 vs CO_0` |
| Ifosfamide | `IF` | 4,502 | 4,508 | `IF_100 vs IF_0` |
| Indomethacin | `IN` | 4,460 | 4,523 | `IN_10 vs IN_0` |
| Puromycin | `PU` | 4,471 | 4,509 | `PU_50 vs PU_0` |

For example, `data_normalized_kidney_CO.csv` contains kidney expression values for Colistin and `limma_kidney_CO.csv` contains the matching DEA results. The expression matrices contain the filtered gene sets from the workbook. The separate limma tables retain the full set of 12,243 tested genes per comparison. The app matches the expression and FDR values by Entrez ID.

Lipidomics tables are named `<Tissue>_<Drug>.csv`. Each lipidomics folder contains 12 tables covering kidney, liver, and serum for all four drugs. The two-group tables contain **Control** and **High Dose**. The multiple-group tables also include **Low Dose**.

## Software requirements

| Component | Role |
| --- | --- |
| R 4.5 series | Runtime |
| `shiny`, `shinythemes`, `shinyWidgets`, `shinyalert`, `shinyjs` | Web interface |
| `MetaboAnalystR` | Lipidomics preprocessing and statistics |
| `ComplexHeatmap`, `circlize` | Heatmap rendering and color scales |
| `readxl`, `writexl` | Excel input and output |
| `qs`, `qs2` | Serialization dependencies |

## Installation and usage

Download or clone the repository with its `data/` and `assets/` folders. Install the R dependencies:

```r
install.packages(c(
  "BiocManager", "shiny", "shinythemes", "shinyWidgets", "shinyalert",
  "shinyjs", "circlize", "readxl", "writexl", "qs", "qs2"
))
BiocManager::install("ComplexHeatmap")
```

Install MetaboAnalystR and its dependencies using the [MetaboAnalystR installation guide](https://github.com/xia-lab/MetaboAnalystR#installation).

Run the app from the directory containing `app.R`:

```r
shiny::runApp()
```

The application entry point is [app.R](app.R). [heatmap_utils.R](heatmap_utils.R) contains the shared heatmap rendering functions.

## Input data formats

| Upload | Required layout |
| --- | --- |
| Lipidomics peak table (`.csv`, `.tsv`, or `.txt`) | Sample IDs in row 1, group labels in row 2, lipid names in column A, and abundance values in the remaining cells |
| Normalized transcriptomics expression (`.csv`) | A `Sample` header with sample IDs, a `Label` row with group labels, then one row per Entrez gene ID with normalized expression values |
| Transcriptomics differential expression analysis (`.csv`) | One row per tested gene with its Entrez ID and adjusted P-value. Use `EntrezID` and `adj.P.Val` as in the example. |

### Lipidomics peak table

The sample columns and group labels must align. Use lipid annotations in the first column and numeric abundances in the sample columns. The app expects normalized input without missing values.

```csv
Sample,Control_1,Control_2,High_1,High_2
Label,Control,Control,High Dose,High Dose
CAR(14:1),0.31,0.51,0.42,0.57
```

### Transcriptomics CSV pair

Use the same Entrez ID system in both files and verify that group labels agree with the DEA comparison. These abbreviated examples show the two layouts.

**Normalized expression**

```csv
Sample,Control_1,Control_2,High_1,High_2
Label,Control,Control,High Dose,High Dose
25728,9.62,9.42,11.63,11.27
29139,8.20,8.32,9.01,9.13
```

**Differential expression analysis**

```csv
EntrezID,adj.P.Val
25728,0.00236
29139,0.00236
```

## Interpreting and reproducing a heatmap

- With **Z-score scaling** enabled, the expression colors show relative changes within each gene. For built-in transcriptomics, the app scales each drug comparison separately.
- The transcriptomics FDR annotations use the adjusted P-values supplied by the matching DEA table. The default threshold is 0.05. **Significant genes only** applies the threshold as a filter.
- The built-in heatmap uses genes with expression values in all selected comparisons. If a gene is dropped when several comparisons are selected, narrow the comparison list and regenerate.
- To reproduce a figure, record the dataset or repository commit, tissue, comparison order, pathway or gene list, FDR threshold, significance filter, scaling, and clustering settings. For lipidomics, also save the **Results** and **Settings** workbooks from the statistical analysis page.

## Citation

If you use EasyLipidVis in your research, cite the software:

```bibtex
@software{easylipidvis2026,
  title   = {EasyLipidVis: a web application for lipidomics and lipid-related transcriptomics visualization},
  author  = {Dat, Le Hoang Bach and Long, Nguyen Phuoc},
  year    = {2026},
  version = {v13},
  url     = {https://github.com/Pharmaco-OmicsLab/EasyLipidVis}
}
```

## References

<a name="ref-1"></a>
**[1]** Alabed HBR, Frongia Mancini D, Pergola M, Romani L, Martino S, Koulman A, Pellegrino RM. [Functional lipid analysis via index-based lipidomics profile: a new computational module in LipidOne](https://academic.oup.com/bioinformatics/article/42/3/btag090/8502570). *Bioinformatics*. 2026, 42(3), btag090. DOI `10.1093/bioinformatics/btag090`.

## Affiliations and contact

[CGU – The Pharmaco-Omics Lab](https://pharmacoomics.com/), Graduate Institute of Biomedical Sciences, College of Medicine, and Molecular Medicine Research Center, Chang Gung University, Taoyuan, Taiwan.

- Dat Le, developer
- Nguyen Phuoc Long, principal investigator
- [pharmacoomicslab@gmail.com](mailto:pharmacoomicslab@gmail.com)
