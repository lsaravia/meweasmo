# Parameters of the biomass assembly model from body masses

Builds the parameters needed by
[`metaWebNetAssemblyBiomass()`](https://lsaravia.github.io/meweasmo/reference/metaWebNetAssemblyBiomass.md)
from the meta-web and the body mass of each species, using the
allometric relations of Schneider et al. (2012).

## Usage

``` r
generateBiomassParms(metaW, w, K, m, temperature, constants = list())
```

## Arguments

- metaW:

  Logical (or 0/1) square matrix, `metaW[i, j]` is `TRUE` if species `j`
  consumes `i`.

- w:

  Numeric vector with the body mass of each species, in mg.

- K:

  Carrying capacity (biomass) of the producers: a single value or a
  vector with one value per species (ignored for consumers).

- m:

  Immigration rate, individuals per time unit: a single value or one per
  species.

- temperature:

  Temperature in degrees Celsius, used for the metabolic rate.

- constants:

  Named list of constants that replace the defaults. `r0` (growth rate
  of producers) depends on the ecosystem and has no default, it is
  required. The others are `d0 = 0`, `a0 = 0.1`, `h0 = 7.5`, `c0 = 1`,
  `Ropt = 100` (a single value or one per species), `gamma = 0.5`,
  `ePlant = 0.45`, `eAnimal = 0.85` (assimilation efficiency when the
  resource is a producer or a consumer), `q = 0` (Hill exponent, 0 is a
  type II functional response) and `timeUnit = 1`.

## Value

A list with `w`, `r`, `K`, `a`, `h`, `q`, `omega`, `delta`, `e`, `x`,
`d`, `s` and `m`, as described in
[`metaWebNetAssemblyBiomass()`](https://lsaravia.github.io/meweasmo/reference/metaWebNetAssemblyBiomass.md).
Any element can be modified before the simulation. By default each
consumer divides its effort equally among its resources (`omega`), and
there is no density dependent mortality (`s = 0`).

## Details

The species without resources in `metaW` are producers, the others are
consumers. With \\w_i\\ the body mass of resource \\i\\, \\w_j\\ that of
consumer \\j\\ and \\R = (w_j/w_i)/R\_{opt}\\, the parameters per
individual are

- attack rate \\a^{ind}\_{ij} = a_0 w_i^{1/4} w_j^{1/4} (R
  e^{1-R})^\gamma\\,

- handling time \\h^{ind}\_{ij} = h_0 w_i^{1/4} w_j^{-1/4}\\,

- intraspecific interference \\c_j = c_0 w_j^{1/2}\\,

and they are converted to biomass with \\a\_{ij} = a^{ind}\_{ij}/w_j\\,
\\h\_{ij} = h^{ind}\_{ij} w_j/w_i\\ and \\\delta\_{jj} = c_j/w_j\\. The
metabolic rate of consumers follows Ehnes et al. (2011) as used by
Schneider et al., \\x_j = e^{23.05} w_j^{0.695} e^{-0.686/(kT)} \\ 3/(7
w_j)\\ per hour. The intrinsic growth rate of producers is \\r_0
w^{-1/4}\\ and the natural mortality of all species \\d_0 w^{-1/4}\\.

**Units.** Body masses and biomasses are in mg. The constants `a0`, `h0`
and the metabolic rate are per hour; `timeUnit` gives the number of
hours in one time unit of the simulation. `r0`, `d0` and `m` are given
directly per time unit. The defaults of `a0` and `c0` were chosen by
Schneider et al. for their microcosms (0.09 m2) and depend on the area
and habitat.

## References

1.  Schneider, F. D., Scheu, S. & Brose, U. (2012). Body mass
    constraints on feeding rates determine the consequences of predator
    loss. Ecology Letters, 15, 436-443.
    https://doi.org/10.1111/j.1461-0248.2012.01750.x

2.  Ehnes, R. B., Rall, B. C. & Brose, U. (2011). Phylogenetic grouping,
    curvature and metabolic scaling in terrestrial invertebrates.
    Ecology Letters, 14, 993-1000.

## See also

[`metaWebNetAssemblyBiomass()`](https://lsaravia.github.io/meweasmo/reference/metaWebNetAssemblyBiomass.md)

## Examples

``` r
# plant <- herbivore <- predator
metaW <- matrix(FALSE, 3, 3)
metaW[1, 2] <- metaW[2, 3] <- TRUE
parms <- generateBiomassParms(metaW, w = c(0.1, 1, 100), K = 5000, m = 0.01,
                              temperature = 16, constants = list(r0 = 0.005))
str(parms)
#> List of 13
#>  $ w    : num [1:3] 0.1 1 100
#>  $ r    : num [1:3] 0.00889 0 0
#>  $ K    : num [1:3] 5000 0 0
#>  $ a    : num [1:3, 1:3] 0 0 0 0.0279 0 ...
#>  $ h    : num [1:3, 1:3] 0 0 0 42.2 0 ...
#>  $ q    : num 0
#>  $ omega: num [1:3, 1:3] 0 0 0 1 0 0 0 1 0
#>  $ delta: num [1:3, 1:3] 0 0 0 0 1 0 0 0 0.1
#>  $ e    : num [1:3] 0.45 0.85 0.85
#>  $ x    : num [1:3] 0 0.00485 0.00119
#>  $ d    : num [1:3] 0 0 0
#>  $ s    : num [1:3] 0 0 0
#>  $ m    : num [1:3] 0.01 0.01 0.01
```
