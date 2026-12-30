# Parameters with everything switched off, to test one process at a time
baseParms <- function(S, w = rep(1, S)) {
  z <- matrix(0, S, S)
  list(w = w, r = rep(0, S), K = rep(0, S), a = z, h = z, q = 0, omega = z + 1, delta = z,
       e = rep(1, S), x = rep(0, S), d = rep(0, S), s = rep(0, S), m = rep(0, S))
}
chain <- function(S) {
  metaW <- matrix(FALSE, S, S)
  for (i in seq_len(S - 1)) metaW[i, i + 1] <- TRUE
  metaW
}
massBalance <- function(out) {
  b <- out$balance
  change <- colSums(out$B) - sum(out$B[, 1])
  change - (b[, "production"] + b[, "immigration"] - b[, "respiration"] - b[, "export"])
}

test_that("mass is conserved in a random web with all processes", {
  set.seed(3)
  S <- 15
  metaW <- matrix(FALSE, S, S)
  metaW[upper.tri(metaW)] <- runif(S * (S - 1) / 2) < 0.2
  w <- sort(10^runif(S, -1, 2))
  parms <- generateBiomassParms(metaW, w, K = 2000, m = 0.05, temperature = 16,
                                constants = list(r0 = 0.02, d0 = 0.001, Ropt = 10))
  out <- metaWebNetAssemblyBiomass(metaW, parms, ini = 0, time = 500, tau = 0.1)
  expect_true(all(out$B >= 0))
  expect_equal(unname(massBalance(out)), rep(0, 500), tolerance = 1e-6)
  expect_gt(sum(out$flows$biomass), 0)
  expect_equal(out$S, unname(colSums(out$B > 0)))
  expect_equal(out$L[500], sum(out$A))
})

test_that("predation moves to the consumer what the prey loses", {
  p <- baseParms(2)
  p$a[1, 2] <- 1e-4
  p$e <- c(0.4, 1)
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(chain(2), p, ini = c(1000, 100), time = 5, tau = 0.1)
  eaten <- sum(out$flows$biomass)
  expect_equal(1000 - out$B[1, 5], eaten)
  expect_equal(out$B[2, 5] - 100, 0.4 * eaten)
  expect_equal(unname(out$balance[5, "export"]), 0.6 * eaten)
})

test_that("immigration and death give a Poisson number of individuals", {
  p <- baseParms(1, w = 2)
  p$d <- 0.1
  p$m <- 10
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(matrix(FALSE), p, ini = 200, time = 20000, tau = 0.1)
  N <- out$B[1, ] / 2
  expect_equal(mean(N), 100, tolerance = 0.03)
  expect_equal(var(N), 100, tolerance = 0.15)
})

test_that("with small individuals the simulation follows the deterministic model", {
  p <- baseParms(2, w = c(0.01, 0.02))
  p$r <- c(0.5, 0)
  p$K <- c(1000, 0)
  p$a[1, 2] <- 0.002
  p$h[1, 2] <- 0.5
  p$delta[2, 2] <- 0.01
  p$e <- c(0.8, 0.8)
  p$x <- c(0, 0.2)
  p$d <- c(0.05, 0.02)
  B <- c(500, 50)
  dt <- 0.001
  for (i in 1:200000) {
    phi <- 0.002 * B[1] * B[2] / (1 + 0.01 * max(B[2] - 0.02, 0) + 0.002 * 0.5 * B[1])
    B <- B + dt * c(0.5 * B[1] * (1 - B[1] / 1000) - phi - 0.05 * B[1],
                    0.8 * phi - (0.2 + 0.02) * B[2])
  }
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(chain(2), p, ini = c(500, 50), time = 201, tau = 0.01)
  expect_equal(rowMeans(out$B[, 150:201]), B, tolerance = 0.05)
})

test_that("a lone immigrant survives its first steps and starves later", {
  p <- baseParms(2)
  p$x <- c(0, 0.5)
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(chain(2), p, ini = c(0, 1), time = 5, tau = 0.1)
  expect_gt(out$B[2, 2], 0)
  expect_equal(out$B[2, 5], 0)
  expect_equal(unname(massBalance(out)), rep(0, 5))
})

test_that("diet proportions follow the functional response", {
  metaW <- matrix(FALSE, 3, 3)
  metaW[1, 3] <- metaW[2, 3] <- TRUE
  p <- baseParms(3, w = c(0.1, 0.1, 1))
  p$a[1, 3] <- 1e-5
  p$a[2, 3] <- 2e-5
  p$h[1:2, 3] <- 0.01
  p$e <- rep(0, 3)
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(metaW, p, ini = c(1e5, 2e5, 1000), time = 2, tau = 0.01)
  diet <- out$flows$biomass / sum(out$flows$biomass)
  expect_equal(diet, c(1, 4) / 5, tolerance = 0.02)
  expect_equal(sum(out$flows$biomass), sum(out$B[1:2, 1] - out$B[1:2, 2]))
})

test_that("a producer above the carrying capacity goes back to it without mortality", {
  p <- baseParms(1)
  p$r <- 0.5
  p$K <- 1000
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(matrix(FALSE), p, ini = 3000, time = 100, tau = 0.1)
  expect_equal(mean(out$B[1, 50:100]), 1000, tolerance = 0.05)
})

test_that("generated parameters give the individual feeding rates of Schneider et al.", {
  metaW <- chain(2)
  w <- c(0.1, 25)
  p <- generateBiomassParms(metaW, w, K = 1000, m = 0, temperature = 16.2,
                            constants = list(r0 = 1))
  N <- c(5000, 8)
  R <- (25 / 0.1) / 100
  a <- 0.1 * 0.1^0.25 * 25^0.25 * (R * exp(1 - R))^0.5
  h <- 7.5 * 0.1^0.25 * 25^(-0.25)
  cj <- 1 * 25^0.5
  perPredator <- a * N[1] / (1 + cj * (N[2] - 1) + a * h * N[1])
  B <- N * w
  phi <- p$omega[1, 2] * p$a[1, 2] * B[1] * B[2] /
    (1 + p$delta[2, 2] * (B[2] - w[2]) + p$omega[1, 2] * p$a[1, 2] * p$h[1, 2] * B[1])
  expect_equal(phi, perPredator * N[2] * w[1])
  expect_equal(p$x[2], exp(23.05) * 25^0.695 * exp(-0.686 / (8.617e-05 * 289.35)) * 3 / (7 * 25))
  expect_equal(p$r, c(0.1^(-0.25), 0))
  expect_equal(p$e, c(0.45, 0.85))
})

test_that("same seed gives the same result and invalid arguments an error", {
  metaW <- chain(2)
  expect_error(generateBiomassParms(metaW, c(1, 10), 100, 0.1, 15), "r0")
  expect_error(generateBiomassParms(metaW, c(1, 10), 100, 0.1, 15, list(r0 = 1, zz = 1)), "unknown")
  p <- generateBiomassParms(metaW, c(1, 10), 100, 0.1, 15, list(r0 = 0.1))
  set.seed(5)
  a <- metaWebNetAssemblyBiomass(metaW, p, 0, 50, 0.1)
  set.seed(5)
  b <- metaWebNetAssemblyBiomass(metaW, p, 0, 50, 0.1)
  expect_identical(a, b)
  expect_error(metaWebNetAssemblyBiomass(metaW, p[-1], 0, 10), "lacks")
  expect_error(metaWebNetAssemblyBiomass(metaW, p, -1, 10), "ini")
  expect_error(metaWebNetAssemblyBiomass(metaW, p, 0, 10, tau = 0.3), "integer")
  p$r[2] <- 1
  p$K[2] <- 10
  expect_error(metaWebNetAssemblyBiomass(metaW, p, 0, 10), "consumers")
})

# Detritus cycle: plant (1), fresh (2) and aged detritus (3), detritivore (4)
cycleParms <- function() {
  p <- baseParms(4, w = c(0.01, 0.01, 0.01, 0.02))
  p$r <- c(0.2, 0, 0, 0)
  p$K <- c(1000, 0, 0, 0)
  p$a[2:3, 4] <- c(0.002, 0.001)
  p$h[2:3, 4] <- 0.5
  p$e <- c(0.5, 0.6, 0.4, 0.8)
  p$x <- c(0, 0, 0, 0.05)
  p$d <- c(0.05, 0.03, 0.02, 0.02)
  p$s <- c(0, 0, 0, 1e-4)
  p$toDetritus <- p$unassimilated <- matrix(0, 4, 4)
  p$toDetritus[c(1, 4), 2] <- 1
  p$toDetritus[2, 3] <- 0.7
  p$unassimilated[2:3, 3] <- 0.9
  p
}
cycleWeb <- function() {
  metaW <- matrix(FALSE, 4, 4)
  metaW[2:3, 4] <- TRUE
  metaW
}

test_that("a detritus cycle with zeros gives the same result as no cycle", {
  p <- cycleParms()
  p$toDetritus[] <- p$unassimilated[] <- 0
  p0 <- p[setdiff(names(p), c("toDetritus", "unassimilated"))]
  ini <- c(500, 100, 100, 50)
  set.seed(2)
  a <- metaWebNetAssemblyBiomass(cycleWeb(), p0, ini, 50, 0.1)
  set.seed(2)
  b <- metaWebNetAssemblyBiomass(cycleWeb(), p, ini, 50, 0.1)
  expect_named(a, c("B", "S", "L", "A", "flows", "balance"))
  expect_identical(a, b[names(a)])
  expect_equal(b$detritus$input, rep(0, 4))
})

test_that("the detritus cycle conserves mass and each node receives its fraction", {
  p <- cycleParms()
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(cycleWeb(), p, c(500, 100, 100, 50), 200, 0.1)
  expect_equal(unname(massBalance(out)), rep(0, 200), tolerance = 1e-6)
  dt <- out$detritus
  expect_equal(dt$input, c(0, dt$deaths[1] + dt$deaths[4],
                           0.7 * dt$deaths[2] + 0.9 * sum(dt$unassimilated[2:3]), 0))
  expect_equal(unname(out$balance[200, "export"]),
               sum(dt$deaths) + sum(dt$unassimilated) - sum(dt$input))
  eaten <- function(i) sum(out$flows$biomass[out$flows$resource == i])
  expect_equal(dt$unassimilated[2:3], c(0.4 * eaten(2), 0.6 * eaten(3)))
})

test_that("a closed detritus cycle exports nothing, and one matrix is enough", {
  p <- baseParms(2)
  p$d <- c(0.1, 0)
  p$toDetritus <- matrix(c(0, 0, 1, 0), 2)
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(matrix(FALSE, 2, 2), p, c(1000, 0), 200, 0.1)
  expect_equal(colSums(out$B), rep(1000, 200))
  expect_equal(out$B[, 200], c(0, 1000))
  expect_equal(unname(out$balance[200, "export"]), 0)
})

test_that("the detritus cycle follows the deterministic model", {
  p <- cycleParms()
  B <- c(500, 100, 100, 50)
  dt <- 0.002
  for (i in 1:150000) {
    f <- c(0.002, 0.001) * B[2:3]
    phi <- f * B[4] / (1 + 0.5 * sum(f))
    dead <- p$d * B + p$s * B^2
    B <- B + dt * c(0.2 * B[1] * (1 - B[1] / 1000) - dead[1],
                    dead[1] + dead[4] - phi[1] - dead[2],
                    0.7 * dead[2] + 0.9 * (0.4 * phi[1] + 0.6 * phi[2]) - phi[2] - dead[3],
                    0.6 * phi[1] + 0.4 * phi[2] - 0.05 * B[4] - dead[4])
  }
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(cycleWeb(), p, c(500, 100, 100, 50), 301, 0.02)
  expect_equal(rowMeans(out$B[, 251:301]), B, tolerance = 0.05)
})

test_that("invalid detritus cycles give an error", {
  p <- cycleParms()
  run <- function(p) metaWebNetAssemblyBiomass(cycleWeb(), p, 10, 5, 0.1)
  bad <- p; bad$toDetritus[1, 3] <- 0.5
  expect_error(run(bad), "add up to 1")
  bad <- p; bad$toDetritus[2, 4] <- 0.1
  expect_error(run(bad), "no resources")
  bad <- p; bad$unassimilated[2, 1] <- 0.1
  expect_error(run(bad), "r = 0")
  bad <- p; bad$unassimilated <- matrix(0, 2, 2)
  expect_error(run(bad), "square matrix")
})

test_that("detritus received in small amounts is not lost by the extinction threshold", {
  p <- baseParms(2, w = c(0.01, 1))
  p$d <- c(0.01, 0)
  p$toDetritus <- matrix(c(0, 0, 1, 0), 2)
  set.seed(1)
  out <- metaWebNetAssemblyBiomass(matrix(FALSE, 2, 2), p, c(20, 0), 201, 0.1)
  expect_gt(out$B[2, 201], 0)
  expect_equal(out$B[2, 201], out$detritus$input[2])
  expect_equal(unname(out$balance[201, "export"]), 0)
})
