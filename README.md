# EpiControl
[![DOI](https://zenodo.org/badge/835755516.svg)](https://doi.org/10.5281/zenodo.23041519)

This code is related to the paper (preprint -- in publication):

Sandor Beregi, Sangeeta Bhatia, Anne Cori and Kris V. Parag, **EpiControl: a data-driven tool for optimising epidemic interventions and automating scenario planning to support real-time response**, MEDRXIV/2025/340271, [Link](https://www.medrxiv.org/content/10.1101/2025.11.17.25340271v2)

### Relationship to the manuscript figures

The EpiControl package contains the main modelling and control functions used in the manuscript. The following vignettes demonstrate the principal analysis and simulation workflows underlying Figures 2–5. They generate comparable simulation outputs but are not intended to recreate the exact numerical realisations displayed in the published figures.

- **Figure 2 – COVID-19 ICU control:**  
  [Threshold-based control](https://sandorberegi.github.io/EpiControl/articles/Report9_threshold_based.html) demonstrates the Report 9-style threshold controller used as the comparator in Figure 2, while [Optimal control of ICU cases](https://sandorberegi.github.io/EpiControl/articles/Report9_MPC.html) demonstrates the EpiControl model-predictive control approach used in the same figure.

- **Figure 3 – Vaccination and variant emergence:**  
  [COVID-19 vaccination and new variant](https://sandorberegi.github.io/EpiControl/articles/vaccine_variants_MPC.html) demonstrates the workflow used to investigate adaptive control during vaccination and the emergence of the Delta variant.

- **Figure 4 – Control using different surveillance information:**  
  [Epidemic control based on deaths](https://sandorberegi.github.io/EpiControl/articles/control_est_D.html) demonstrates the death-data-only control workflow forming part of the comparison in Figure 4. Figure 4 additionally compares control using infections, infection and death data, and reported case data.

- **Figure 5 – Larger intervention spaces:**  
  [COVID-19 control with a larger NPI space](https://sandorberegi.github.io/EpiControl/articles/multiple_NPIs.html) demonstrates the workflow underlying Figure 5, including control with larger intervention spaces and uncertainty in intervention effects.

The exact numerical source data underlying the published figures are provided with the article in the Source Data file (made available upon publication).

The related methodology is also used in:
Sandor Beregi, Kris V. Parag, **Optimal algorithms for controlling infectious diseases in real time using noisy infection data**. 
PLOS Computational Biology 21 (9), e1013426, [Link](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1013426)

This code was initially adapted from the [Epicont.jl]([src/EpiCont.jl](https://github.com/sandorberegi/Epidemic-control-with-noisy-real-time-data)) Julia package.

Dependencies are the following:

The code requires R version >4.0.0.

Packages:

| Package     | Version |
|-------------|---------|
| dplyr       | 1.1.4   |
| ggplot2    | 3.5.1   |
| knitr      | 1.45    |
| pbapply    | 1.7-2   |
| rmarkdown  | 2.26    |
| stats      | 4.3.1   |
| testthat   | 3.2.1.1 |
| utils      | 4.3.1   |
| VGAM       | 1.1-10  |


This software was created using MacOS, latest tested version: MacOS Tahoe 26.2.
If you run into issues with this software under any other OS please do not hesitate to report it to us.

## Installation

This package is developed as an **R package hosted on GitHub**.

To install it, you need the **remotes** package:

```r
install.packages("remotes")

remotes::install_github("sandorberegi/EpiControl")

```
If you want to build vignettes locally:

```r
remotes::install_github(
  "sandorberegi/EpiControl",
  build_vignettes = TRUE
)
```

On a standard desktop or laptop computer with a recent version of R (≥ 4.3) and an internet connection, installation typically takes:

less than a minute if all dependencies are already installed.

Examples (vignettes) demonstrating use and expected outputs can be found here: https://sandorberegi.github.io/EpiControl/
