---
title: 'drimmR: An R package for drifting Markov models'
tags:
  - R
  - statistics
  - Markov-chains
  - non-homogeneous
  - sequence
  - estimation
  - reliability
authors:
  - name: Vlad Stefan Barbu
    orcid: 0000-0002-0840-016X
    affiliation: "1, 3"
  - name: Georges Sadaka
    orcid: 0000-0003-4708-3598
    affiliation: 1
  - name: Alexandre Seiller
    orcid: 0000-0003-1656-5746
    affiliation: 2
  - name: Nicolas Vergne
    orcid: 0000-0001-5757-074X
    affiliation: 1
affiliations:
 - name: Laboratory of Mathematics Raphaël Salem (LMRS), UMR CNRS 6085, University of Rouen Normandy, France
   index: 1
 - name: Laboratory of Mathematics Blaise Pascal (LMBP), UMR CNRS 6620, Université Clermont Auvergne (UCA), Clermont-Ferrand, France
   index: 2
 - name: Centre for Demographic Research "Vladimir Trebici", "Costin C. Kiritescu" National Institute of Economic Research of Romanian Academy, Romania
   index: 3
date: 3 December 2026
year: 2026
citation_author: Barbu et al.
journal: JOSS
bibliography: paper.bib
output: rticles::joss_article
---

# Summary

`drimmR` performs estimation, simulation and reliability analysis of drifting Markov models (DMMs), non-homogeneous Markov models designed to model the heterogeneities of sequences more flexibly than homogeneous Markov chains [@Vergne:2008; @Barbu:2019]. In a DMM, the transition matrix changes along the sequence as a linear (or polynomial) function of two (or several) Markov transition matrices. For a linear drifting Markov chain of order 1 and length $n$, between the transition matrices $\Pi_0$ and $\Pi_1$, the transition matrix at position $t$ is

$$\Pi_{\frac{t}{n}} = \left(1 - \frac{t}{n}\right) \Pi_0 + \frac{t}{n} \Pi_1, \qquad t = 0, \ldots, n.$$

Polynomial drifting Markov chains of order $k$ and degree $d$ combine $d+1$ transition matrices of order $k$ with Lagrange polynomials. This gives a smooth non-homogeneity with far fewer parameters than a general non-homogeneous chain. Negative entries, possible when $d > 1$, are set to 0 and the rows normalized.

A model, an object of S3 class `dmm`, is either specified by `dmm()` or estimated by `fit_dmm()` from one or several sequences, complete or incomplete, of equal or different lengths. For a specified or estimated model, the package can:

* simulate sequences (method `simulate()` of `stats`);
* display, summarize and plot the model (`print()`, `summary()`, `plot()`);
* compute the log-likelihood, AIC and BIC of any sequences (methods `logLik()`, `AIC()`, `BIC()` of `stats`);
* compute transition matrices, stationary laws and distributions at a position or along the sequence (`transition_matrix()`, `stationary_law()`, `state_distribution()`, `stationary_distributions()`, `distributions()`);
* compute probabilities of words along a sequence (`word_probability()` and related functions);
* compute exact reliability, availability, maintainability and BMP- and RG-failure rates [@Roy:1992] (`reliability()`, `availability()`, `maintainability()`, `failure_rate()`).

# Statement of need

Many models of sequences assume homogeneity with respect to time or position, which is inappropriate in most applications, while general non-homogeneous processes have too many parameters to be estimated. DMMs offer a compromise: a non-homogeneity of a known, controlled shape. They are used in reliability, survival analysis and bioinformatics, in particular for DNA sequences.

`drimmR` is, to our knowledge, the first `R` package dedicated to DMMs. It estimates and simulates linear and polynomial drifting Markov chains of any order from one or several sequences, and computes the associated reliability measures [@Barbu:2019] and the probabilities of words along a sequence, important quantities for the analysis of DNA sequences.

# State of the field

For semi-Markov models, the `semiMarkov` package [@Listwon:2015] performs maximum likelihood estimation for parametric continuous-time semi-Markov processes, and `SMM` [@SMM:2018] and its successor `smmR` [@smmR:2023] estimate and simulate discrete-time semi-Markov processes, `smmR` also computing reliability measures. Hidden semi-Markov models are handled by `hsmm` [@Bulla:2010] and `mhsmm` [@OConnell:2011]. None of these packages deals with DMMs. Outside `R`, the `C++` software `drimmC` (<https://github.com/nicolasv-dev/drimmC>) and its web interface `webdrimm` (<https://github.com/nicolasv-dev/webdrimm>) estimate DMMs, but cannot be used from `R`.

# Software design

`drimmR` is written in `R` around the S3 class `dmm`, which stores the state space, the order, the degree, the length, the points of support and the initial law. Models created by `dmm()` and estimated by least squares by `fit_dmm()` [@Vergne:2008] are handled in the same way by all the functions, and work with the generic functions of `R`. The log-likelihood methods take the sequences as an argument, so that training, new or simulated sequences can be evaluated. All the functions check their arguments and give error messages naming the argument and its allowed values.

Three choices keep the code short and generic. The transition matrix at any position is obtained from the points of support and the Lagrange polynomials, so that every degree is handled in the same way. A chain of order $k$ is treated as a chain of order 1 on the words of length $k$, so that distributions, stationary laws and the reliability measures of @Barbu:2019 are computed by the same matrix recursions for every order. The transition matrices of a range of positions are computed at once by one matrix product, so that, e.g., the distributions along the 48,502 positions of the `lambda` sequence take less than a second.

The results are checked by unit tests against exact values obtained by enumerating all the sequences of small models.

# Example

We create a linear drifting Markov chain of order 1 and length $n = 10{,}000$ between $\Pi_0$ and $\Pi_1$ (`drimmR` 1.2.1 or later is installed from CRAN with `install.packages("drimmR")`, and the development version with `remotes::install_github("nicolasv-dev/drimmR")`):

```r
library(drimmR)
set.seed(42)
states <- c("a", "c", "g", "t")
Pi0 <- matrix(c(0.25, 0.25, 0.25, 0.25,
                0.10, 0.40, 0.40, 0.10,
                0.30, 0.20, 0.20, 0.30,
                0.40, 0.10, 0.10, 0.40), nrow = 4, byrow = TRUE)
Pi1 <- matrix(c(0.70, 0.10, 0.10, 0.10,
                0.10, 0.70, 0.10, 0.10,
                0.10, 0.10, 0.70, 0.10,
                0.10, 0.10, 0.10, 0.70), nrow = 4, byrow = TRUE)
model <- dmm(states = states, init = rep(0.25, 4), matrices = list(Pi0, Pi1),
             order = 1, degree = 1, length = 10000)
transition_matrix(model, pos = 5000)
```

```
      a     c     g     t
a 0.475 0.175 0.175 0.175
c 0.100 0.550 0.250 0.100
g 0.200 0.150 0.450 0.200
t 0.250 0.100 0.100 0.550
```

We simulate 10 complete sequences $X_0, \ldots, X_n$ and estimate the model from them:

```r
seqs <- simulate(model, nsim = 10)
estimate <- fit_dmm(seqs, order = 1, degree = 1, states = states, init.estim = "freq")
```

The package provides the genome of the bacteriophage lambda (`lambda`, 48,502 nucleotides). We fit a linear model of order 1 and summarize it, with the goodness of fit of the sequence:

```r
data(lambda, package = "drimmR")
dmm <- fit_dmm(lambda, order = 1, degree = 1, states = states, init.estim = "freq")
summary(dmm, lambda)
```

```
Drifting Markov model of order 1 and degree 1 (length n = 48501)
States: a c g t 
Number of parameters: 24 

Stationary laws of the states:
               a      c      g      t
pos 0     0.2180 0.2586 0.3196 0.2038
pos 24250 0.2540 0.2340 0.2647 0.2472
pos 48501 0.2919 0.2105 0.2071 0.2904

Goodness of fit:
           length    loglik      AIC      BIC
sequence 1  48502 -66482.78 133013.6 133224.5
```

Considering `a` and `c` as working states, the reliability $R(l) = \mathbb{P}(X_0, \ldots, X_l \in \{a, c\})$ is computed by:

```r
reliability(dmm, k1 = 0, k2 = 5, upstates = c("a", "c"))[[1]]
```

```
     positions reliability
[1,]         0  0.48855717
[2,]         1  0.24114479
[3,]         2  0.11889977
[4,]         3  0.05862420
[5,]         4  0.02890501
[6,]         5  0.01425181
```

`plot(dmm)` draws the transition probabilities along the sequence.

# Research impact statement

`drimmR` implements the DMMs of @Vergne:2008 and the reliability measures of @Barbu:2019. It has been on CRAN since 2021 and was downloaded more than 17,000 times from the RStudio CRAN mirror between 2021 and November 2026. DMMs estimated with `drimmR` have been used to study the acquisition of motor skills [@Komar:2023; @Kalligeris:2024; @Seifert:2025].

# AI usage disclosure

Claude (Anthropic, model Claude Opus 5.5, used through Claude Code) was used from version 1.1.0 of the package: to identify and fix bugs, write unit tests, vectorize the computations, write the methods `print()`, `summary()` and `plot()` and the argument checks, update the documentation, and draft parts of this paper. Earlier versions (1.0.x) were developed without generative AI. The authors reviewed and validated all AI-generated content and made the design decisions; the changes were checked with the unit tests and `R CMD check` on several platforms.

# Acknowledgements

We acknowledge the project AStERiCs _Apprentissage Statistique à l'Echelle pour la Représentation et la Classification non-supervisées_ (RIN project funded by the Normandy Region), DAISI on Biomedical Data Classification (co-financed by the European Union with the European Regional Development Fund (ERDF) and by the Normandy Region), and the French Agence Nationale de la Recherche (ANR), under grant ANR-21-CE40-005 (project HSMM-INCA). We thank Geoffray Brelurut, Annthomy Gilles, Arnaud Lefebvre, Corentin Lothodé and Victor Mataigne for their contributions to the first versions of the package.

# References
