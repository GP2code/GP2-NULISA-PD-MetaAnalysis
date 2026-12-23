# Plasma proteomic associations in Parkinson's disease across globally diverse groups

<a href="https://gp2.org/"><img src="https://gp2.org/wp-content/uploads/2024/10/Screen-Shot-2020-10-13-at-2.48.11-PM.png" alt="GP2" height="28"></a> [![GP2 Open Science](https://img.shields.io/badge/-❤️%20Open%20Science-1f4e79?style=for-the-badge)](https://gp2.org/)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25573884.svg)](https://doi.org/10.5281/zenodo.25573884)

**Lead Author(s):** [![Author: @meliseedwards](https://img.shields.io/badge/Author-%40meliseedwards-181717?logo=github)](https://github.com/meliseedwards)

**Last updated:** December 2026

## Summary

This is the online repository for the manuscript *"Plasma proteomic associations in Parkinson's disease across globally diverse groups"*.

We used the NULISAseq Neuro220 panel to characterize plasma proteomic profiles associated with Parkinson's disease (PD) across five Global Parkinson's Genetics Program (GP2) cohorts representing South Asian, East Asian, African, and European ancestry groups. Cohort-specific differential abundance analyses were combined using a random-effects meta-analysis, with replication in the Parkinson's Progression Markers Initiative (PPMI). We additionally examined the relationships between protein abundance, PD status, age, sex, and dopaminergic treatment.

Eleven proteins were associated with PD in the meta-analysis, including higher abundance of NEFL and DDC and lower abundance of ITGAV.

This repository contains the code used for data preparation, quality control, differential abundance analyses, meta-analysis, replication, secondary analyses, and generation of manuscript tables and figures.

### Data statement

- Data used in this project come from the Global Parkinson's Genetics Program (GP2), specifically data from release 12 ([DOI: 10.5281/zenodo.20932193](https://doi.org/10.5281/zenodo.20932193)), together with NULISAseq Neuro220 plasma proteomic data.
- GP2 data can be requested through the [Accelerating Medicines Partnership in Parkinson's Disease (AMP PD)](https://amp-pd.org/).
- Data used for replication were obtained from the [Parkinson's Progression Markers Initiative (PPMI)](https://www.ppmi-info.org/access-data-specimens/data).
- Individual-level data are controlled-access and are not included in this repository. Researchers must obtain the appropriate data access permissions before reproducing these analyses.

### Helpful links

- [GP2 Website](https://gp2.org/)
  - [GP2 Cohort Dashboard](https://gp2.org/cohort-dashboard-advanced/)
- [Introduction to GP2](https://movementdisorders.onlinelibrary.wiley.com/doi/10.1002/mds.28494)
  - [Other GP2 Manuscripts (PubMed)](https://pubmed.ncbi.nlm.nih.gov/?term=%22global+parkinson%27s+genetics+program%22)
- [AMP PD](https://amp-pd.org/)
- [PPMI Data Access](https://www.ppmi-info.org/access-data-specimens/data)
- [NULISAseq Neuro220 Panel data sheet (Alamar Biosciences)](https://alamarbio.com/support-center/file/7b77214d-afca-4048-93c8-f540a5a1befc/Data-Sheet-NULISAseq-Neuro-220-Panel.pdf/)

---

# Repository orientation

<pre>
├── LICENSE.txt
├── analyses/
│   ├── 00_config.R
│   ├── 01_load_filter.R
│   ├── 02a_merge.R
│   ├── 02b_sample_control_cv.R
│   ├── 03_differential_abundance.R
│   ├── 04_quality_control.R
│   ├── 05_combine_da_results.R
│   ├── 06a_meta.R
│   ├── 06b_interaction.R
│   ├── 07_replication.R
│   ├── 08_treatment.R
│   ├── 09_tables.R
│   ├── 10_figures.R
│   └── environment.yml
├── sample_swap_check/
│   └── 00_sample_swap_check.ipynb
└── README.md
</pre>

## Analysis scripts

### Languages: R, Python

The primary analyses are implemented in R, with a Python notebook for genotype–proteomic concordance checks. All R analysis scripts source `00_config.R`, which contains file paths, cohort-specific settings, quality control thresholds, and protein annotations.

### Running the analyses

1. **Configure the environment:** Create and activate the software environment using `analyses/environment.yml` (see Software below).
2. **Configure data paths:** Update the paths and settings in `00_config.R` or provide local paths in an untracked `paths_local.R` file.
3. **Sample identity checks:** Run `sample_swap_check/00_sample_swap_check.ipynb` to identify samples with discordant *APOE* genotype and APOE4 protein measurements. The resulting sample exclusion list is used in downstream analyses.
4. **Cohort-specific analyses:** Run scripts `01` through `04` from within `analyses/` for each cohort and the required plate correction settings, as specified by `COHORT` and `PLATE_CORRECTION` in `00_config.R`.
5. **Combined analyses:** Run scripts `05` through `10` across cohorts. Run `06a_meta.R` separately with `META_INPUT` set to `"plate_none"` and `"plate_adj"` to generate meta-analysis results under both plate correction approaches.

### Script descriptions

| Directory | Script | Description |
|---|---|---|
| `sample_swap_check/` | `00_sample_swap_check.ipynb` | Assesses concordance between APOE4 protein measurements and *APOE* genotypes using PLINK to identify potential sample mix-ups |
| `analyses/` | `00_config.R` | Central configuration containing data paths, cohort definitions, analysis parameters, QC thresholds, and protein annotations |
| `analyses/` | `01_load_filter.R` | Loads normalized protein quantification (NPQ) values, retains plasma study samples, and assesses protein detectability |
| `analyses/` | `02a_merge.R` | Integrates proteomic measurements with phenotype, age, and sex information from the GP2 release or cohort-specific manifests |
| `analyses/` | `02b_sample_control_cv.R` | Calculates intra-plate and inter-plate coefficients of variation (CVs) using sample control wells |
| `analyses/` | `03_differential_abundance.R` | Performs cohort-specific differential protein abundance analyses comparing PD cases and controls, adjusting for age, sex, and plate according to the specified model |
| `analyses/` | `04_quality_control.R` | Evaluates cohort-specific proteomic data quality, plate effects, and principal component analysis (PCA) |
| `analyses/` | `05_combine_da_results.R` | Consolidates cohort-specific differential abundance results for downstream meta-analysis |
| `analyses/` | `06a_meta.R` | Performs random-effects and fixed-effects meta-analyses of differential protein abundance across the five discovery cohorts |
| `analyses/` | `06b_interaction.R` | Evaluates interactions between PD status and age or sex using pooled data across cohorts |
| `analyses/` | `07_replication.R` | Performs independent replication of proteins identified in the discovery meta-analysis using PPMI data |
| `analyses/` | `08_treatment.R` | Evaluates associations with dopaminergic treatment and generates Figure 4 and eTables 3 and 5 |
| `analyses/` | `09_tables.R` | Generates manuscript Table 1 and eTables 1g, 1h, 4, and 6 |
| `analyses/` | `10_figures.R` | Generates manuscript Figures 2 and 3 and eFigures 1, 2, 4, 5, and 6 |
| `analyses/` | `environment.yml` | Defines the Conda environment and software dependencies required for the analyses |

---

# Software

## Environment setup

The software environment can be reproduced using the `environment.yml` file provided in `analyses/`.

From the root of the repository, run:

```bash
cd analyses

conda env create -f environment.yml
conda activate proteomics
```

The version of `metafor` used in these analyses (5.2-1) is installed separately from CRAN:

```bash
Rscript -e 'remotes::install_version("metafor", version = "5.2-1", repos = "https://cloud.r-project.org")'
```

## Software and dependencies

| Software | Version(s) | Resource URL | RRID | Notes |
|---|---|---|---|---|
| R | 4.5.2 | https://www.r-project.org/ | RRID:SCR_001905 | Primary statistical analyses |
| tidyverse | 2.0.0 | https://CRAN.R-project.org/package=tidyverse | RRID:SCR_019186 | Data manipulation and processing |
| ggplot2 | 4.0.3 | https://ggplot2.tidyverse.org/ | RRID:SCR_014601 | Data visualization |
| limma | 3.66.0 | https://bioconductor.org/packages/limma | RRID:SCR_010943 | Differential abundance analyses |
| lme4 | 2.0-1 | https://CRAN.R-project.org/package=lme4 | RRID:SCR_015654 | Mixed-effects modeling |
| metafor | 5.2-1 | https://www.metafor-project.org/ | RRID:SCR_003450 | Meta-analysis |
| SummarizedExperiment | 1.40.0 | https://bioconductor.org/packages/SummarizedExperiment | – | Management of proteomic data |
| readxl | 1.5.0 | https://CRAN.R-project.org/package=readxl | – | Importing Excel files |
| ggrepel | 0.9.8 | https://CRAN.R-project.org/package=ggrepel | – | Figure annotations |
| patchwork | 1.3.2 | https://CRAN.R-project.org/package=patchwork | – | Combining figure panels |
| Python | 3.10.13 | https://www.python.org/ | RRID:SCR_008394 | Genotype–proteomic concordance QC |
| pandas | – | https://pandas.pydata.org/ | RRID:SCR_018214 | Data handling |
| NumPy | – | https://numpy.org/ | RRID:SCR_008633 | Numerical operations |
| seaborn | – | https://seaborn.pydata.org/ | RRID:SCR_018132 | Data visualization |
| Matplotlib | – | https://matplotlib.org/ | RRID:SCR_008624 | Data visualization |
| PLINK | – | https://www.cog-genomics.org/plink/2.0/ | RRID:SCR_001757 | Genotype extraction and QC |
| BioRender | – | https://www.biorender.com/ | RRID:SCR_018361 | Manuscript illustrations |

## AI use disclosure

Generative AI (Claude, Anthropic) was used to assist with code development and documentation in this repository. The study design, analytical methods, parameter selection, and scientific interpretation are the authors' own. The authors have reviewed, edited, and tested the code and take full responsibility for its accuracy and the reported results.
