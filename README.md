FEAR CONDITIONING EEG/MEG META-ANALYSIS
=======================================

This repository contains the R scripts and extracted study-level data
accompanying a systematic review and meta-analysis of neural oscillatory
activity during human fear conditioning and extinction, as assessed using
electroencephalography (EEG) and magnetoencephalography (MEG).

The review examines spectral findings across frequency bands during fear
acquisition, extinction learning and extinction recall. The materials are
provided to facilitate transparency, reproducibility and reuse of the
analyses.

REPOSITORY CONTENTS
-------------------

01_StackedBarplot_FearAcquisition.R
  Generates descriptive stacked barplots of spectral findings during fear acquisition.

02_StackedBarplots_FearExtinction.R
  Generates descriptive stacked barplots of spectral findings during extinction.

03_MetaAnalysis_FearAcquisition.R
  Calculates effect sizes and performs meta-analyses of fear acquisition
  outcomes, including forest plots.

04_MetaAnalysis_FearExtinction.R
  Calculates effect sizes and performs meta-analyses of fear extinction and
  recall outcomes, including forest plots.

Data_MetaAnalysis_FearAcqui*
  Extracted study-level input data for the fear acquisition meta-analyses.

Data_MetaAnalysis_FearExtinc*
  Extracted study-level input data for the extinction and recall meta-
  analyses.

ANALYTICAL APPROACH
-------------------

The descriptive stacked barplots summarize the direction of reported spectral findings
(increase, decrease or no reported effect) across frequency bands. The number
of studies not assessing each frequency band is displayed separately.

For the quantitative synthesis, within-subject effect sizes (Cohen's d_z and
Hedges' g_z) are calculated from extracted test statistics where sufficient
information is available. Random-effects meta-analyses are performed for
eligible frequency bands and conditioning phases. Multilevel models and
cluster-robust variance estimation are used where applicable to account for
dependent effect sizes within studies. Forest plots visualize individual
effect sizes and pooled estimates where available.

The included datasets contain extracted study-level information rather than
raw EEG/MEG recordings. Further details on study eligibility, data extraction
and statistical methods are provided in the associated manuscript.

REPRODUCING THE ANALYSES
------------------------

Requirements:

The scripts were written in R. RStudio may be used to run them. R version 4.1
or later is required for the native pipe operator used in the scripts.

Install the required packages if they are not already installed:

install.packages(c(
  "dplyr", "readr", "readxl", "stringr", "tibble",
  "metafor", "clubSandwich", "ggplot2", "tidyr",
  "scales", "patchwork"
))

Instructions:

1. Download or clone this repository.
2. Keep the R scripts and corresponding input datasets in the same local
   folder.
3. Open the scripts in R or RStudio.
4. In the meta-analysis scripts, adjust the input folder path to the folder
   containing the downloaded datasets. Verify that the input filenames
   specified in the scripts match the downloaded files. Adjust any output
   paths as necessary.
5. Run the desired scripts. The stacked barplots scripts can be run independently; the
   meta-analysis scripts require the corresponding input datasets.

The scripts are numbered to distinguish the descriptive visualizations from
the quantitative meta-analyses.

CITATION
--------

If you use these data, scripts or figures, please cite the associated
systematic review and meta-analysis. The full publication reference and DOI
will be added when available.

LICENSE
-------

The R scripts are provided under the MIT License (see the LICENSE file).
Materials originating from included studies remain subject to any applicable
third-party rights.

CONTACT
-------

For questions regarding the analyses or materials, please contact Karlijn
Hendriks or open an issue in this repository.
