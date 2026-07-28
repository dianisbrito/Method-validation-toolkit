# Method Validation Toolkit — Interactive Statistical Dashboards (R Shiny)

**Author:** Diana Brito Hoyos — Biologist & Biostatistician | Data Analyst

This repository contains a set of interactive R Shiny applications built to support **statistical validation of analytical/diagnostic methods**, in the context of **ISO/IEC 17025** (General requirements for the competence of testing and calibration laboratories) and **ISO 17034** (General requirements for the competence of reference material producers).

> ⚠️ **Note on data:** all example datasets used in these apps are simulated or use openly available taxonomic information. No confidential, proprietary, or institutional data is included. 

---

## Why this matters

Method validation under 17025/17034 requires quantitative, defensible evidence of a method's performance — not just a pass/fail judgment. That means calculating parameters like sensitivity, specificity, limit of detection, intermediate precision, and measurement uncertainty, and being able to communicate them clearly to auditors, clients, and lab staff. These apps were built to make that process faster, reproducible, and easier to interpret — turning raw classification or replicate data into audit-ready statistical reports.

## Modules

### 1. [`sensitivity-specificity-calculator/`](./sensitivity-specificity-calculator) 🔗 [Live demo](https://lxcbd2-diana-brito.shinyapps.io/sensitivity-specificity-calculator/)
Calculates analytical sensitivity, specificity, and overall accuracy from qualitative diagnostic classification data (true/false positives/negatives), with:
- Wilson confidence intervals (recommended by AOAC for proportions)
- Automated interpretation against configurable acceptance thresholds
- Optional Kappa concordance scale
- One-click PDF report generation

**Standard relevance:** direct evidence of a qualitative method's diagnostic performance — a core requirement for method validation under 17025.

### 2. [`qpcr-validation-stats/`](./qpcr-validation-stats) 🔗 [Live demo](https://lxcbd2-diana-brito.shinyapps.io/qpcr-validation-stats2/)
Statistical validation suite for qPCR-based detection/quantification methods:
- Limit of Detection (LOD) via logistic regression on replicate dilution series
- Intermediate precision via nested ANOVA / variance component estimation
- Measurement uncertainty propagation (GUM approach)
- Automated normality/assumption checks

**Standard relevance:** LOD, precision, and uncertainty are explicit validation parameters required for molecular diagnostic methods under 17025.

### 3. [`taguchi-experimental-design/`](./taguchi-experimental-design)  🔗 [Live demo](https://lxcbd2-diana-brito.shinyapps.io/taguchi-experimental-design/)
Generates Taguchi orthogonal array experimental designs (L4 through L36, including mixed-level designs) and analyzes signal-to-noise ratios to identify optimal factor levels.
- Automatic selection of orthogonal array based on number of factors/levels
- Main effects and ANOVA on S/N ratios
- Quadratic interpolation for numeric factors
- Automated HTML/PDF reporting

**Standard relevance:** used upstream of formal validation, to efficiently identify optimal experimental/operational conditions before running confirmatory validation trials — reducing the number of experiments needed while maximizing information gained.

---

## Tech stack

`R` · `Shiny` · `shinydashboard` · `ggplot2` · `dplyr` · `DT` · `pagedown` (HTML→PDF reporting)

## Running locally

Each module is a self-contained `app.R`. From R/RStudio:

```r
# install dependencies once
install.packages(c("shiny", "shinydashboard", "DT", "corrplot", "ggplot2",
                    "dplyr", "readxl", "gridExtra", "stringr", "pagedown"))

shiny::runApp("sensitivity-specificity-calculator")
# or
shiny::runApp("qpcr-validation-stats")
# or
shiny::runApp("taguchi-experimental-design")
```

## About the author

Biologist with 12+ years of experience integrating remote sensing, advanced statistics, and scientific programming across public health, agriculture, and environmental research. See full profile on [GitHub](https://github.com/dianisbrito/dianisbrito)
