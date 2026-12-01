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
print(getTransitionMatrix(model, pos = 5000))

H <- 10
seqs <- simulate(model, nsim = H, model_size = 10001)
estimate <- fitdmm(sequences = seqs, order = 1, degree = 1, states = states,
                   init.estim = "freq")

data(lambda, package = "drimmR")
dmm <- fitdmm(sequences = lambda, order = 1, degree = 1, states = states,
              init.estim = "freq", fit.method = "sum")
print(reliability(dmm, k1 = 0, k2 = 5, upstates = c("a", "c"))[[1]])
print(dmm)
print(summary(dmm, lambda))
