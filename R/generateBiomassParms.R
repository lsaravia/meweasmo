#' Parameters of the biomass assembly model from body masses
#'
#' Builds the parameters needed by [metaWebNetAssemblyBiomass()] from the meta-web and the body
#' mass of each species, using the allometric relations of Schneider et al. (2012).
#'
#' The species without resources in `metaW` are producers, the others are consumers. With
#' \eqn{w_i} the body mass of resource \eqn{i}, \eqn{w_j} that of consumer \eqn{j} and
#' \eqn{R = (w_j/w_i)/R_{opt}}{R = (w_j/w_i)/Ropt}, the parameters per individual are
#' \itemize{
#' \item attack rate \eqn{a^{ind}_{ij} = a_0 w_i^{1/4} w_j^{1/4} (R e^{1-R})^\gamma}{a_ind = a0 w_i^(1/4) w_j^(1/4) (R exp(1-R))^gamma},
#' \item handling time \eqn{h^{ind}_{ij} = h_0 w_i^{1/4} w_j^{-1/4}}{h_ind = h0 w_i^(1/4) w_j^(-1/4)},
#' \item intraspecific interference \eqn{c_j = c_0 w_j^{1/2}}{c_j = c0 w_j^(1/2)},
#' }
#' and they are converted to biomass with \eqn{a_{ij} = a^{ind}_{ij}/w_j}{a = a_ind/w_j},
#' \eqn{h_{ij} = h^{ind}_{ij} w_j/w_i}{h = h_ind w_j/w_i} and \eqn{\delta_{jj} = c_j/w_j}{delta_jj = c_j/w_j}.
#' The metabolic rate of consumers follows Ehnes et al. (2011) as used by Schneider et al.,
#' \eqn{x_j = e^{23.05} w_j^{0.695} e^{-0.686/(kT)} \; 3/(7 w_j)}{x = exp(23.05) w^0.695 exp(-0.686/(kT)) 3/(7 w)}
#' per hour. The intrinsic growth rate of producers is \eqn{r_0 w^{-1/4}}{r0 w^(-1/4)} and the
#' natural mortality of all species \eqn{d_0 w^{-1/4}}{d0 w^(-1/4)}.
#'
#' **Units.** Body masses and biomasses are in mg. The constants `a0`, `h0` and the metabolic
#' rate are per hour; `timeUnit` gives the number of hours in one time unit of the simulation.
#' `r0`, `d0` and `m` are given directly per time unit. The defaults of `a0` and `c0` were
#' chosen by Schneider et al. for their microcosms (0.09 m2) and depend on the area and habitat.
#'
#' @param metaW Logical (or 0/1) square matrix, `metaW[i, j]` is `TRUE` if species `j` consumes `i`.
#' @param w Numeric vector with the body mass of each species, in mg.
#' @param K Carrying capacity (biomass) of the producers: a single value or a vector with one value
#'          per species (ignored for consumers).
#' @param m Immigration rate, individuals per time unit: a single value or one per species.
#' @param temperature Temperature in degrees Celsius, used for the metabolic rate.
#' @param constants Named list of constants that replace the defaults. `r0` (growth rate of
#'          producers) depends on the ecosystem and has no default, it is required. The others are
#'          `d0 = 0`, `a0 = 0.1`, `h0 = 7.5`, `c0 = 1`, `Ropt = 100` (a single value or one per
#'          species), `gamma = 0.5`, `ePlant = 0.45`, `eAnimal = 0.85` (assimilation efficiency
#'          when the resource is a producer or a consumer), `q = 0` (Hill exponent, 0 is a type II
#'          functional response) and `timeUnit = 1`.
#'
#' @return A list with `w`, `r`, `K`, `a`, `h`, `q`, `omega`, `delta`, `e`, `x`, `d`, `s` and `m`,
#'         as described in [metaWebNetAssemblyBiomass()]. Any element can be modified before the
#'         simulation. By default each consumer divides its effort equally among its resources
#'         (`omega`), and there is no density dependent mortality (`s = 0`).
#'
#' @references
#'
#' 1. Schneider, F. D., Scheu, S. & Brose, U. (2012). Body mass constraints on feeding rates
#' determine the consequences of predator loss. Ecology Letters, 15, 436-443.
#' https://doi.org/10.1111/j.1461-0248.2012.01750.x
#'
#' 2. Ehnes, R. B., Rall, B. C. & Brose, U. (2011). Phylogenetic grouping, curvature and metabolic
#' scaling in terrestrial invertebrates. Ecology Letters, 14, 993-1000.
#'
#' @seealso [metaWebNetAssemblyBiomass()]
#' @examples
#' # plant <- herbivore <- predator
#' metaW <- matrix(FALSE, 3, 3)
#' metaW[1, 2] <- metaW[2, 3] <- TRUE
#' parms <- generateBiomassParms(metaW, w = c(0.1, 1, 100), K = 5000, m = 0.01,
#'                               temperature = 16, constants = list(r0 = 0.005))
#' str(parms)
#' @export
generateBiomassParms <- function(metaW, w, K, m, temperature, constants = list()) {
  metaW <- as.matrix(metaW) != 0
  S <- nrow(metaW)
  if (ncol(metaW) != S) stop("metaW must be a square matrix")
  if (length(w) != S || any(!(w > 0))) stop("w must have a positive body mass for each species")

  def <- list(r0 = NULL, d0 = 0, a0 = 0.1, h0 = 7.5, c0 = 1, Ropt = 100, gamma = 0.5,
              ePlant = 0.45, eAnimal = 0.85, q = 0, timeUnit = 1)
  unknown <- setdiff(names(constants), names(def))
  if (length(unknown) > 0) stop("unknown constants: ", paste(unknown, collapse = ", "))
  if (is.null(constants$r0))
    stop("constants$r0 is required: the growth rate of producers depends on the ecosystem")
  k <- utils::modifyList(def, constants)

  expand <- function(v, name) {
    if (!length(v) %in% c(1, S)) stop(name, " must have length 1 or nrow(metaW)")
    rep_len(v, S)
  }
  K <- expand(K, "K")
  m <- expand(m, "m")
  Ropt <- expand(k$Ropt, "Ropt")

  producer <- colSums(metaW) == 0
  wi <- matrix(w, S, S)                 # resource mass, by row
  wj <- matrix(w, S, S, byrow = TRUE)   # consumer mass, by column
  R <- (wj / wi) / matrix(Ropt, S, S, byrow = TRUE)

  aInd <- k$a0 * wi^0.25 * wj^0.25 * (R * exp(1 - R))^k$gamma * k$timeUnit
  hInd <- k$h0 * wi^0.25 * wj^(-0.25) / k$timeUnit

  # metabolic rate per hour (Ehnes et al. 2011), k Boltzmann constant in eV/K
  x <- exp(23.05) * w^0.695 * exp(-0.686 / (8.617e-05 * (temperature + 273.15))) * 3 / (7 * w)

  delta <- diag(ifelse(producer, 0, k$c0 * w^0.5 / w), S)
  nres <- colSums(metaW)
  omega <- sweep(metaW * 1, 2, pmax(nres, 1), "/")

  list(w = w,
       r = ifelse(producer, k$r0 * w^(-0.25), 0),
       K = ifelse(producer, K, 0),
       a = ifelse(metaW, aInd / wj, 0),
       h = ifelse(metaW, hInd * wj / wi, 0),
       q = k$q,
       omega = omega,
       delta = delta,
       e = ifelse(producer, k$ePlant, k$eAnimal),
       x = ifelse(producer, 0, x * k$timeUnit),
       d = k$d0 * w^(-0.25),
       s = rep(0, S),
       m = m)
}
