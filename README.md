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

An error in the normalization of the untreated contribution to the
ATT estimator and its influence function has been corrected in `att()`.
This error could affect both point estimates and standard errors.
Users who previously used `att()` are encouraged to reinstall the
package and rerun their analyses. Thanks to Stijn Vansteelandt for 
identifying and reporting this error.

Also corrected an outcome alignment error in the longitudinal random
forest implementation and an indexing error affecting data with
unordered subject identifiers. These errors could affect point
estimates and inference. Users of the affected implementations
are encouraged to reinstall the package and rerun their analyses.
Thanks to Alec McClean for identifying and reporting this error.
