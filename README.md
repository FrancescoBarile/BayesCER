# BayesCER

This repository hosts the R package **BayesCER**, which implements the methodology proposed in the published article:

> Barile, F., Capozio, S., & Nipoti, B. (2027). *Efficient Bayesian Inference for Multiple Network Data*. **Statistics & Probability Letters**, 243, 111044. [DOI: 10.1016/j.spl.2026.111044](https://doi.org/10.1016/j.spl.2026.111044)


The repository illustrates the simulation study presented in the article. The code is implemented in R and relies on the **BayesCER** package, which is included in this repository.

## Installation

Before running the code, please install the **BayesCER** package from the repository.

## Reproduction code

Once the package has been installed, run the following script from the root directory of the repository:

```r
source("inst/reproduction/run_simulation_study.R")
```

The script runs the simulation study described in the article. The complete simulation study involves a substantially larger number of simulations and may require considerable computational time.
Once the code has been executed, run the following script to reproduce the plots showed in the article.

```r
source("inst/reproduction/plots.R")
```

## Running the Example

The simulation results is precomputed and included with the package for illustration in the vignette. This avoids rerunning the simulations when building the vignette.
To load the simulation results run:
```r
data("sim_data_result", package = "BayesCER")
```

To view the vignette, download the HTML file and open it in a web browser, or run:

```r
browseURL("doc/Simulation.html")
```

