## Reproduces the outputs printed in paper.md (to be compared after any package change)
library(drimmR)
set.seed(42)

states <- c("a", "c", "g", "t")
init <- c(0.25, 0.25, 0.25, 0.25)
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
print(transition_matrix(model, pos = 5000))

H <- 10
seqs <- simulate(model, nsim = H)
estimate <- fit_dmm(sequences = seqs, order = 1, degree = 1, states = states,
                   init_estim = "freq")

data(lambda, package = "drimmR")
dmm <- fit_dmm(sequences = lambda, order = 1, degree = 1, states = states,
              init_estim = "freq", fit_method = "sum")
print(reliability(dmm, k1 = 0, k2 = 5, upstates = c("a", "c"))$values)
print(dmm)
print(summary(dmm, lambda))
