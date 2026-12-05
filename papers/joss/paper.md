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

This package performs estimation, simulation and reliability analysis of drifting Markov models (DMMs), a class of non-homogeneous Markov models designed for modeling the heterogeneities of sequences in a more flexible way than homogeneous Markov chains or even hidden Markov models [@Vergne:2008; @Barbu:2019]. In a drifting Markov model, the transition matrix is not constant along the sequence: it is a linear (or polynomial) function of two (or several) Markov transition matrices. For a linear drifting Markov chain of order 1 and length $n$, between the transition matrices $\Pi_0$ and $\Pi_1$, the transition matrix at position $t$ is

$$\Pi_{\frac{t}{n}} = \left(1 - \frac{t}{n}\right) \Pi_0 + \frac{t}{n} \Pi_1, \qquad t = 0, \ldots, n.$$

More generally, polynomial drifting Markov chains of order $k$ and degree $d$ are considered, where the transition matrix is a combination of $d+1$ Markov transition matrices of order $k$ weighted by Lagrange polynomials. One thus obtains a "smooth" non-homogeneity, with sensibly fewer parameters than in the general non-homogeneous case. Since some Lagrange polynomials take negative values when $d > 1$, the resulting matrix may contain negative entries; these are set to 0 and each row is normalized, so that the transition matrix at any position is always a stochastic matrix.

Drifting Markov models are specified by using the function `dmm()`, starting from the $d+1$ transition matrices (points of support), the initial law of the $k$ first states, the order, the degree and the length of the chain. This function returns an object of S3 class `dmm`.

Drifting Markov models are estimated by using the function `fitdmm()`, which also returns an object of S3 class `dmm`. The estimation can be done on the basis of one or several sample paths, complete or incomplete, coming from drifting Markov chains of the same length or of different lengths. Several methods are proposed to estimate the initial law, i.e., the law of the first $k$ states (`"stationary"`, the default, `"mle"`, `"freq"`, `"prod"`, `"unif"`), which can also be given by the user.

Based on a specified or estimated model (an object of class `dmm`), it is possible to:

* simulate one or several sequences with the method `simulate()` (of the generic function `stats::simulate()`), the $k$ first states being drawn according to the initial law;
* display the model with `print()`, summarize it with `summary()` (stationary laws at the beginning, in the middle and at the end of the sequence and, for given sequences, log-likelihood, AIC and BIC) and plot the transition probabilities or the stationary laws along the sequence with `plot()`;
* compute the log-likelihood, AIC and BIC of any sequences under the model (methods `logLik()`, `AIC()`, `BIC()` of the `stats` package);
* evaluate the transition matrix, the stationary law and the distribution of the chain at a given position or along the whole sequence (methods `getTransitionMatrix()`, `getStationaryLaw()`, `getDistribution()`, and functions `stationary_distributions()`, `distributions()`);
* compute the probabilities of appearance of one or several words along a sequence (functions `word_probability()`, `word_probabilities()`, `words_probabilities()`, `lengthWord_probabilities()`);
* compute exact reliability, availability, maintainability and failure rates (BMP-failure rate and RG-failure rate [@Roy:1992]) (functions `reliability()`, `availability()`, `maintainability()`, `failureRate()`).

The transition matrices of a range of positions are computed at once, in a vectorized way, so that the distributions, stationary laws, reliability measures and word probabilities along a whole sequence of several tens of thousands of positions are obtained in a few seconds at most.

# Statement of need

Many mathematical models assume homogeneity with respect to time, which is inappropriate in most applications. On the other hand, considering general non-homogeneous processes can be unrealistic from a practical point of view, because of the large number of parameters to estimate. Drifting Markov models offer a compromise: they take into account a non-homogeneity of a known, controlled shape. They are versatile tools that can be applied in many fields of science such as reliability, survival analysis, bioinformatics (in particular DNA sequence analysis), engineering, etc.

The package `drimmR` is, to our knowledge, the first `R` package dedicated to drifting Markov models. It performs estimation and simulation of linear and polynomial drifting Markov chains of any order, starting from one or several sample paths, complete or incomplete, of the same length or of different lengths. It also provides the exact computation of associated reliability measures (reliability or survival function, availability, maintainability, failure rates) [@Barbu:2019], as well as the probabilities of appearance of words along a sequence, which are important quantities for the analysis of OMICS data in general and DNA sequences in particular.

# State of the field

Few `R` packages have been developed to handle models of Markov, semi-Markov or hidden semi-Markov type that are useful in reliability or DNA analysis. For semi-Markov models we have the `semiMarkov` `R` package [@Listwon:2015] that performs maximum likelihood estimation for parametric continuous-time semi-Markov processes, the `SMM` `R` package [@SMM:2018] and its object-oriented successor `smmR` [@smmR:2023] which perform parametric and non-parametric estimation and simulation for multi-state discrete-time semi-Markov processes, with the computation of reliability measures for `smmR`.

Some `R` packages are also dedicated to hidden semi-Markov models, implementing estimation and prediction methods. Among them, we can cite the `hsmm` `R` package [@Bulla:2010] and the `mhsmm` `R` package [@OConnell:2011].

None of these packages deals with drifting Markov models. Outside `R`, the `C++` software `drimmC` (<https://github.com/nicolasv-dev/drimmC>) and its web interface `webdrimm` (<https://github.com/nicolasv-dev/webdrimm>) simulate and estimate drifting Markov models and compute associated reliability indicators, but they cannot be used from `R` scripts.

# Software design

`drimmR` is written in `R` and organized around a single S3 class, `dmm`, which stores the state space, the order $k$, the degree $d$, the length $n$, the $d+1$ points of support and the initial law of the $k$ first states. A model is created either from parameters (`dmm()`) or by least-squares estimation from data (`fitdmm()`) [@Vergne:2008]; every other function takes a `dmm` object, so that specified and estimated models are handled in the same way.

Three design choices keep the code short and generic. First, the transition matrix at position $t$ is always obtained from the points of support and the Lagrange polynomials, with negative entries set to 0 and rows normalized, so that the model is defined for any degree. Second, a chain of order $k$ is treated as a chain of order 1 on the words of length $k$: distributions, stationary laws and the reliability measures of @Barbu:2019 are then computed by the same matrix recursions for every order. Third, the transition matrices of a range of positions are computed at once, by one matrix product between the polynomial coefficients and the points of support; this vectorization replaced the former parallel computations and removed four dependencies, while computing, e.g., the distributions along the 48,502 positions of the `lambda` sequence in less than a second.

The results are checked by unit tests against exact values obtained by enumerating all the sequences of small models, and they agree with those of `drimmC` up to its printing precision.

# Example

This paper describes version 1.2.0 of `drimmR`, which adds the methods `print()`, `summary()` and `plot()`. It is installed from CRAN:

```r
install.packages("drimmR")
```

Load the library:

```r
library(drimmR)
set.seed(42)
```

Then, let us create a **dmm** object representing a linear drifting Markov chain of order 1 and length $n = 10{,}000$ between the transition matrices $\Pi_0$ and $\Pi_1$:

```r
states <- c("a", "c", "g", "t") # State space
init <- c(0.25, 0.25, 0.25, 0.25) # Initial distribution
Pi0 <- matrix(c(0.25, 0.25, 0.25, 0.25,
                0.10, 0.40, 0.40, 0.10,
                0.30, 0.20, 0.20, 0.30,
                0.40, 0.10, 0.10, 0.40), nrow = 4, byrow = TRUE)
Pi1 <- matrix(c(0.70, 0.10, 0.10, 0.10,
                0.10, 0.70, 0.10, 0.10,
                0.10, 0.10, 0.70, 0.10,
                0.10, 0.10, 0.10, 0.70), nrow = 4, byrow = TRUE)
model <- dmm(states = states, init = init, matrices = list(Pi0, Pi1),
             order = 1, degree = 1, length = 10000)
```

The transition matrix in the middle of the sequence is $\Pi_{\frac{1}{2}} = \frac{1}{2} \Pi_0 + \frac{1}{2} \Pi_1$:

```r
getTransitionMatrix(model, pos = 5000)
```

```
      a     c     g     t
a 0.475 0.175 0.175 0.175
c 0.100 0.550 0.250 0.100
g 0.200 0.150 0.450 0.200
t 0.250 0.100 0.100 0.550
```

After that, we are able to simulate $H = 10$ complete sequences $X_0, \ldots, X_n$, that is of $n + 1 = 10{,}001$ states (the default of `simulate()`):

```r
H <- 10
seqs <- simulate(model, nsim = H)
```

Thanks to the `drimmR` package, we can estimate any drifting Markov model with one or several sequences:

```r
estimate <- fitdmm(sequences = seqs, order = 1, degree = 1, states = states,
                   init.estim = "freq")
```

The package also provides the DNA sequence of the bacteriophage lambda (`lambda`, 48,502 nucleotides). Let us estimate a linear drifting Markov model of order 1 on this sequence:

```r
data(lambda, package = "drimmR")
dmm <- fitdmm(sequences = lambda, order = 1, degree = 1, states = states,
              init.estim = "freq", fit.method = "sum")
```

Considering `a` and `c` as working states, the reliability $R(l) = \mathbb{P}(X_0, \ldots, X_l \in \{a, c\})$ of the system between positions 0 and 5 is computed by (the plot is also returned with `plot = TRUE`):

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

$R(0)$ is the probability that the system starts in a working state.

The fitted model is displayed with `print(dmm)`. Its summary gives the stationary laws at the beginning, in the middle and at the end of the sequence and, for the given sequences, the log-likelihood, AIC and BIC:

```r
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

`plot(dmm)` draws the transition probabilities along the sequence, one panel per starting state, and `plot(dmm, what = "stationary")` the stationary laws.

The availability, maintainability and failure rates are obtained in the same way with `availability()`, `maintainability()` and `failureRate()`.

# Research impact statement

`drimmR` implements the drifting Markov models of @Vergne:2008 and the reliability measures of @Barbu:2019. It has been available on CRAN since 2021 and was downloaded more than 17,000 times from the RStudio CRAN mirror between 2021 and November 2026. Drifting Markov models estimated with `drimmR` have been used to study the acquisition of motor skills: the narrowing of the coordination solution space during motor learning [@Komar:2023], the persistent dynamics of visual-motor skill [@Kalligeris:2024] and, more generally, the dynamics of skill acquisition [@Seifert:2025].

# AI usage disclosure

Generative AI was used for versions 1.1.0 and 1.2.0 of the package and for the revision of this paper. Claude (Anthropic, model Claude Opus 5.5, used through Claude Code) helped to identify and fix bugs (initial law, order of the states, log-likelihood, distributions of order $k \geq 2$, reliability measures), to write the unit tests, to vectorize the computations, to write the methods `print()`, `summary()` and `plot()`, to update the vignette, and to draft the sections "Software design", "Research impact statement" and this section of the paper. Earlier versions (1.0.x) were developed without generative AI. The authors reviewed, modified and validated all AI-generated content and made the design decisions; the changes were checked with the unit tests, `R CMD check` on several platforms and a comparison with `drimmC`.

# Acknowledgements

We acknowledge the project AStERiCs _Apprentissage Statistique à l'Echelle pour la Représentation et la Classification non-supervisées_ (RIN project funded by the Normandy Region), DAISI on Biomedical Data Classification (co-financed by the European Union with the European Regional Development Fund (ERDF) and by the Normandy Region). We acknowledge the support of the French Agence Nationale de la Recherche (ANR), under grant ANR-21-CE40-005 (project HSMM-INCA).

We also acknowledge Geoffray Brelurut, Annthomy Gilles, Arnaud Lefebvre, Corentin Lothodé and Victor Mataigne for their contributions to the first versions of the package and to the web interface `webdrimm`.

# References
