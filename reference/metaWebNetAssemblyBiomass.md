# Stochastic assembly from a meta-web with biomass dynamics

Simulates the assembly of a local food web from a regional meta-web,
where the state of each species is its biomass and the dynamics follow a
bioenergetic consumer-resource model with demographic stochasticity. In
contrast to
[`metaWebNetAssemblyGLV()`](https://lsaravia.github.io/meweasmo/reference/metaWebNetAssemblyGLV.md),
which counts individuals, species of different body mass can be combined
and biomass is conserved.

## Usage

``` r
metaWebNetAssemblyBiomass(metaW, parms, ini, time, tau = 0.01, theta = 0.5)
```

## Arguments

- metaW:

  Logical (or 0/1) square matrix, `metaW[i, j]` is `TRUE` if species `j`
  consumes `i`. Species without resources are producers.

- parms:

  List of parameters, see
  [`generateBiomassParms()`](https://lsaravia.github.io/meweasmo/reference/generateBiomassParms.md):

  - `w`: body mass of each species.

  - `r`, `K`: intrinsic growth rate and carrying capacity of producers
    (0 for consumers).

  - `a`, `h`: matrices of attack rates and handling times,
    `[resource, consumer]`.

  - `q`: Hill exponent (0 for type II).

  - `omega`: matrix with the fraction of the effort of each consumer on
    each resource.

  - `delta`: matrix of interference, `delta[s, j]` the effect of `s` on
    consumer `j`.

  - `e`: assimilation efficiency when each species is the resource.

  - `x`, `d`, `s`: metabolic rate, natural mortality and density
    dependent mortality.

  - `m`: immigration rate in individuals per unit of time.

- ini:

  Initial biomass of each species, or a single value for all (0 for an
  empty community).

- time:

  Number of time points, the initial condition is the first one.

- tau:

  Size of the integration step, `1/tau` should be an integer.

- theta:

  Extinction threshold as a fraction of the body mass.

## Value

A list with:

- `B`: matrix species x time with the biomass.

- `S`, `L`: number of species present and of links among them at each
  time.

- `A`: adjacency matrix of the links at the last time.

- `flows`: data frame with the biomass consumed through each link in
  each time unit (`time`, `resource`, `consumer`, `biomass`), only
  non-zero values.

- `balance`: matrix with the cumulative `production`, `immigration`,
  `respiration` and `export` at each time. The change of the total
  biomass is `production + immigration - respiration - export`.

## Details

The biomass of resource \\i\\ consumed by \\j\\ per unit of time is
\$\$\Phi\_{ij} = \frac{\omega\_{ij} a\_{ij} B_i^{1+q}}{1 +
\delta\_{jj}(B_j - w_j)\_+ + \sum\_{s \neq j} \delta\_{sj} B_s + \sum_k
\omega\_{kj} a\_{kj} h\_{kj} B_k^{1+q}} B_j\$\$ and the deterministic
part of the model is, for producers and consumers, \$\$\frac{dB_i}{dt} =
r_i B_i (1 - B_i/K_i) - \sum_j \Phi\_{ij} - d_i B_i - s_i B_i^2 + m_i
w_i\$\$ \$\$\frac{dB_j}{dt} = \sum_i e_i \Phi\_{ij} - \sum_k
\Phi\_{jk} - x_j B_j - d_j B_j - s_j B_j^2 + m_j w_j\$\$

**Stochasticity.** It is a tau-leap method by processes. Production,
deaths, predation and immigration happen in packets of one individual
(of mass \\w_i\\; for predation, one prey) and the number of events in a
step of size `tau` is Poisson distributed. Metabolism is continuous,
without random draws. All rates are computed with the state at the start
of the step. The losses of each species are drawn together, limited to
the available biomass and then split among causes, so the order of the
consumers does not matter. When the logistic term is negative (\\B_i \>
K_i\\) it is sampled as deaths. A species with less than `theta * w`
biomass at the end of a step goes extinct.

Choose `tau` so that the greatest per capita rate times `tau` is below
0.1; small species usually set it. A warning is given if it is greater
than 1.

The assimilated fraction of the consumption goes to the consumer; the
rest, the non-predatory deaths and the remains of extinct populations
leave the system (`export`). A detritus pool and non-trophic
interactions are not yet implemented.

## References

1.  Kefi, S., Miele, V., Wieters, E. A., Navarrete, S. A. &
    Berlow, E. L. (2016). How structured is the entangled bank? PLOS
    Biology, 14, e1002527. https://doi.org/10.1371/journal.pbio.1002527

2.  Schneider, F. D., Scheu, S. & Brose, U. (2012). Body mass
    constraints on feeding rates determine the consequences of predator
    loss. Ecology Letters, 15, 436-443.

## See also

[`generateBiomassParms()`](https://lsaravia.github.io/meweasmo/reference/generateBiomassParms.md),
[`metaWebNetAssemblyGLV()`](https://lsaravia.github.io/meweasmo/reference/metaWebNetAssemblyGLV.md)

## Examples

``` r
metaW <- matrix(FALSE, 3, 3)
metaW[1, 2] <- metaW[2, 3] <- TRUE
parms <- generateBiomassParms(metaW, w = c(0.1, 1, 100), K = 5000, m = 0.01,
                              temperature = 16, constants = list(r0 = 0.005))
set.seed(1)
out <- metaWebNetAssemblyBiomass(metaW, parms, ini = 0, time = 500, tau = 0.1)
matplot(t(out$B), type = "l", lty = 1, xlab = "Time", ylab = "Biomass")
```
