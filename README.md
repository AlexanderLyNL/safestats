# Safestats: an R package for safe, anytime-valid inference.

<!-- badges: start -->
  [![R-CMD-check](https://github.com/AlexanderLyNL/safestats/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/AlexanderLyNL/safestats/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/AlexanderLyNL/safestats/graph/badge.svg)](https://app.codecov.io/gh/AlexanderLyNL/safestats)
<!-- badges: end -->

```Safestats``` is for designing and applying **safe** hypothesis tests. It can be used for designing hypothesis tests 
in the prospective or randomised controlled trial (RCT) setting, where the tests can be used under optional stopping 
allowing experiments to be stopped early without the loss of statistical validity. The 'pilot' functions in the package 
also enable using the safe tests in the observational/ retrospective setting. For examples and explanation about which 
test to choose for which study setup, our ```vignette``` can be used (see below). The current version includes safe 
t-tests and tests of two proportions. The initial paper on the theory of safe testing and a worked-out example for the 
t-test can be found [in this paper](https://arxiv.org/abs/1906.07801). More on the theory behind the development of the 
safe tests for proportions can be found [here](https://arxiv.org/abs/2106.02693).

## Installation
The main package can be found on CRAN. To install run the following in R:
```
install.packages("safestats")
```
The development version can be found on [Github](https://github.com/AlexanderLyNL/safestats/tree/development), which 
can be installed with the `pak` package from [CRAN](https://cran.r-project.org/package=pak) by entering in `R`:

```{r pak, eval=FALSE}
pak::pak("AlexanderLyNL/safestats@development")
```

## Usage
Load the safestats package:
```
library("safestats")
```
For an extensive overview of all functions and their usage, we recommend following the safestats vignette tutorial:
```
browseVignettes("safestats")
```

## Funding
The contribution of Alexander Ly to this software package is part of the project 
"Increasing Scientific Efficiency with Sequential Methods" with file number VI.Veni.211G.040 of the NWO Talent 
Programme Veni. This project is (partly) financed by the Dutch Research Council (NWO) under grant 
[https://doi.org/10.61686/SBVXT25071](https://doi.org/10.61686/SBVXT25071). It is also partially supported by the 
[PROACT EU-Response consortium](https://proact-response.eu/), which received funding from the European Union's Horizon 
Europe research and innovation programme under grant agreement No 101156304. Views and opinioins expressed are those of 
the author(s) only and do not necessarily reflect those of the European Union or the Health and Digital Executive 
Agency. Neither the European Union nor the granting authority can be held responsible for them. 
