# Drift Markov Model

[![PLMLab build status](https://plmlab.math.cnrs.fr/lmrs/statistique/drimmR/badges/master/pipeline.svg)](https://plmlab.math.cnrs.fr/lmrs/statistique/drimmR/-/pipelines) [![CRAN versions](https://www.r-pkg.org/badges/version/drimmR)](https://CRAN.R-project.org/package=drimmR) [![CRAN logs](https://cranlogs.r-pkg.org/badges/drimmR)](https://CRAN.R-project.org/package=drimmR) [![RDocumentation](https://api.rdocumentation.org/badges/version/drimmR)](https://www.rdocumentation.org/packages/drimmR)

## Description

Performs the drifting Markov models (DMM) which are 
non-homogeneous Markov models designed for modeling the heterogeneities of
sequences in a more flexible way than homogeneous Markov chains or even 
hidden Markov models. In this context, we developed an R package dedicated to 
the estimation, simulation and the exact computation of associated reliability 
of drifting Markov models. The implemented methods are described in:

* Vergne, N. (2008). Drifting Markov models with polynomial drift and applications to DNA sequences. Statistical applications in genetics and molecular biology, 7(1). doi:10.2202/1544-6115.1326. [Journal version](https://www.degruyter.com/document/doi/10.2202/1544-6115.1326/html)

* Barbu, V. S., & Vergne, N. (2019). Reliability and survival analysis for drifting Markov models: modeling and estimation. Methodology and Computing in Applied Probability, 21(4), 1407-1429. doi:10.1007/s11009-018-9682-8. [Journal version](https://link.springer.com/content/pdf/10.1007/s11009-018-9682-8.pdf)

## Contribute

The reference repository is at [PLMLab](https://plmlab.math.cnrs.fr/lmrs/statistique/drimmR/). It is mirrored on [GitHub](https://github.com/nicolasv-dev/drimmR), where anyone can [open an issue](https://github.com/nicolasv-dev/drimmR/issues) to report a problem, ask a question or propose a change. See [CONTRIBUTING.md](CONTRIBUTING.md).

## Install

* Install from CRAN:

```R
install.packages('drimmR')
```

* Install latest development version from `git`:

```R
if (!require("devtools")) {
  install.packages("devtools")
}
devtools::install_git("https://plmlab.math.cnrs.fr/lmrs/statistique/drimmR", dependencies = TRUE, build_vignettes = FALSE)
```

## Getting started

```R
library("drimmR")
data(lambda, package = "drimmR")
dmm <- fit_dmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq", fit.method="sum")
simulate(dmm, sequence_size = 100)
```

## License

GPL v3
