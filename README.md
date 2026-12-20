# npcausal

This package provides a variety of tools for nonparametric estimation of causal effects across a wide range of settings. The methods are based on the theory of influence functions, and can incorporate flexible machine learning and high-dimensional regression tools, while still yielding inference in the form of confidence intervals and hypothesis tests. Many of the methods are doubly robust.

## Installing

To install and load this package in R from GitHub, run the following commands:

```
install.packages("devtools")
library(devtools) 
install_github("ehkennedy/npcausal")
library(npcausal)
```

## Bug fixes (December 2026)

Corrected an error in `att()` in the normalization of the untreated 
contribution to the ATT estimator and its influence function. Thanks 
to Stijn Vansteelandt for identifying and reporting this error.

Corrected an error in `ipsi()` in outcome alignment in the longitudinal 
random forest implementation, and an indexing error affecting data with
unordered subject identifiers. Thanks to Alec McClean for identifying 
and reporting this error.

Corrected an error in `ctseff()' involving interpolation of the estimated 
conditional treatment density. Thanks to GitHub user @sophi890 for 
identifying and reporting this error.

The above errors could affect point estimates and inference. Users of 
the affected implementations are encouraged to reinstall the package 
and rerun their analyses.
