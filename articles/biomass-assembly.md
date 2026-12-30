# Assembly with biomass dynamics

[`metaWebNetAssemblyGLV()`](https://lsaravia.github.io/meweasmo/reference/metaWebNetAssemblyGLV.md)
counts individuals, so an individual of a plant and one of a top
predator weigh the same.
[`metaWebNetAssemblyBiomass()`](https://lsaravia.github.io/meweasmo/reference/metaWebNetAssemblyBiomass.md)
uses the **biomass** of each species as its state: biomass is what moves
from resource to consumer, and body mass sets the rates.

## The model

Species without resources in the meta-web are producers, the others
consumers. The biomass of resource $`i`$ consumed by $`j`$ per unit of
time follows a functional response with handling time $`h`$ and
interference among consumers (Beddington-DeAngelis):

``` math
\Phi_{ij} = \frac{\omega_{ij}\,a_{ij}\,B_i^{1+q}}
{1 + \delta_{jj}\,(B_j - w_j)_+ + \sum_k \omega_{kj}\,a_{kj}\,h_{kj}\,B_k^{1+q}}\; B_j
```

where $`w_j`$ is the body mass of $`j`$, so a lone individual does not
interfere with itself ($`\sum_k`$ runs over the resources of $`j`$;
interference among different species can be added in $`\delta`$).
Producers grow logistically, consumers gain the assimilated fraction
$`e_i`$ of what they eat and pay their metabolism $`x_j`$:

``` math
\frac{dB_i}{dt} = r_i B_i\left(1 - \frac{B_i}{K_i}\right) - \sum_j \Phi_{ij} - d_i B_i + m_i w_i
```

``` math
\frac{dB_j}{dt} = \sum_i e_i \Phi_{ij} - \sum_k \Phi_{jk} - (x_j + d_j)\, B_j + m_j w_j
```

The simulation is stochastic. Immigration, production, deaths and
predation happen in packets of one individual, and the number of events
in each step of size `tau` is Poisson distributed; metabolism is
continuous. A species with less than half an individual goes extinct.
Rare species are therefore noisy and can disappear and come back, while
abundant ones behave almost deterministically.

## A small meta-web

Four producers, six herbivores and four carnivores, each consumer with
two or three resources in the level below. Body masses are in mg.

``` r

library(meweasmo)
set.seed(10)
n <- c(4, 6, 4)
level <- rep(1:3, n)
S <- sum(n)
w <- c(10^runif(n[1], -1, 0), 10^runif(n[2], 0.5, 1.2), 10^runif(n[3], 1.8, 2.4))
metaW <- matrix(FALSE, S, S)
for (j in which(level > 1)) {
  below <- which(level == level[j] - 1)
  metaW[sample(below, 2 + rbinom(1, 1, 0.5)), j] <- TRUE
}
round(w, 2)
#>  [1]   0.32   0.20   0.27   0.49   3.63   4.55   4.92   4.90   8.53   6.32
#> [11] 155.24 138.24  73.81 143.73
```

## Parameters from body masses

[`generateBiomassParms()`](https://lsaravia.github.io/meweasmo/reference/generateBiomassParms.md)
follows the allometric relations of Schneider et al. (2012). Only the
growth rate of producers, `r0`, has no default, because it depends on
the ecosystem.

The defaults of the attack rate (`a0`) and of the interference (`c0`)
were chosen for microcosms of 0.09 m², and their rates are per hour.
Here the time unit is one day (`timeUnit = 24`) and the system is 100
times larger, so `a0` and `c0` are divided by 100 while the carrying
capacity and the immigration refer to the whole area. `r0`, `d0` and `m`
are given directly per day.

``` r

area <- 100
pars <- function(m = 0.02, K = 1000 * area) {
  generateBiomassParms(metaW, w, K = K, m = m, temperature = 20,
                       constants = list(r0 = 0.5, d0 = 0.01, timeUnit = 24,
                                        a0 = 0.1 / area, c0 = 1 / area))
}
p <- pars()
data.frame(level = level, w = w, r = p$r, x = p$x)[c(1, 5, 11), ]
#>    level           w         r          x
#> 1      1   0.3217201 0.6638966 0.00000000
#> 5      2   3.6273977 0.0000000 0.11429049
#> 11     3 155.2363419 0.0000000 0.03634408
```

> **Check the mass ratios.** The handling time of these relations,
> expressed per unit of biomass, grows as $`(w_j/w_i)^{3/4}`$. It was
> fitted to predators of animal prey: with producers whose “individuals”
> are much smaller than the herbivores, the herbivores cannot eat fast
> enough to pay their metabolism and starve. For producers, take `w` as
> the size of the packet a herbivore handles, or change `parms$h` by
> hand.

## One assembly

We start from an empty community. Species arrive by immigration, 0.02
individuals per day each.

``` r

set.seed(2)
out <- metaWebNetAssemblyBiomass(metaW, p, ini = 0, time = 1000, tau = 0.05)

cols <- c("forestgreen", "darkorange", "firebrick")
B <- out$B
B[B == 0] <- NA
matplot(t(B), type = "l", lty = 1, log = "y", col = cols[level],
        xlab = "Time (days)", ylab = "Biomass (mg)")
legend("bottomright", c("Producers", "Herbivores", "Carnivores"), col = cols, lty = 1, bty = "n")
```

![Biomass of each species through time, on a logarithmic scale, coloured
by trophic level.](biomass-assembly_files/figure-html/run-1.png)

Gaps in a line are local extinctions followed by a new colonization. The
two herbivores that reach a high biomass are those that none of the
carnivores eats; the others are kept rare by predation. The number of
species and of links of the local food web at each time are in `out$S`
and `out$L`:

``` r

matplot(cbind(out$S, out$L), type = "l", lty = 1, col = c("black", "grey60"),
        xlab = "Time (days)", ylab = "Number")
legend("bottomright", c("Species", "Links"), col = c("black", "grey60"), lty = 1, bty = "n")
```

![Number of species and of links through
time.](biomass-assembly_files/figure-html/richness-1.png)

Mass is conserved: the change in total biomass equals what entered
(production and immigration) minus what left (respiration and export,
which includes non-predatory deaths and what was not assimilated).

``` r

bal <- out$balance[1000, ]
c(change = sum(out$B[, 1000]),
  budget = unname(bal["production"] + bal["immigration"] - bal["respiration"] - bal["export"]))
#>   change   budget 
#> 472159.1 472159.1
```

## Diets

`out$flows` has the biomass consumed through each link in each time
unit, so the simulated diets can be compared with observed ones (from
stomach contents, for instance). The proportion of each resource in the
diet of a consumer depends on its preference, the attack rate **and**
the biomass of the resource, so a diet is not a preference:

``` math
p_{ij} = \frac{\omega_{ij}\,a_{ij}\,B_i^{1+q}}{\sum_k \omega_{kj}\,a_{kj}\,B_k^{1+q}}
```

For the second half of the simulation, for one herbivore:

``` r

j <- 5
late <- out$flows[out$flows$time > 500 & out$flows$consumer == j, ]
simulated <- tapply(late$biomass, late$resource, sum) / sum(late$biomass)
res <- as.integer(names(simulated))
available <- p$omega[res, j] * p$a[res, j] * rowMeans(out$B[res, 501:1000, drop = FALSE])
round(data.frame(resource = res, w = w[res], simulated = as.vector(simulated),
                 formula = available / sum(available)), 3)
#>   resource     w simulated formula
#> 1        2 0.203     0.552   0.552
#> 2        3 0.267     0.448   0.448
```

## Immigration and richness

With the same meta-web and parameters, we vary the immigration rate and
average the richness over the second half of five simulations:

``` r

m <- c(0.002, 0.02, 0.2, 2)
richness <- sapply(m, function(mi) {
  replicate(5, mean(metaWebNetAssemblyBiomass(metaW, pars(m = mi), 0, 1000, tau = 0.05)$S[501:1000]))
})
plot(rep(m, each = 5), as.vector(richness), log = "x", pch = 1,
     xlab = "Immigration rate (individuals per day)", ylab = "Mean number of species")
lines(m, colMeans(richness))
```

![Mean number of species increases with the immigration
rate.](biomass-assembly_files/figure-html/immigration-1.png)

## Detritus

Without detritus, non-predatory deaths and the food that is not
assimilated leave the system. A detritus pool is one more node of the
meta-web, without resources and without growth, that the detritivores
eat like any other resource. There can be several pools, and two
matrices `[source, pool]` give the fraction of each flow that they
receive: `parms$toDetritus` ($`D`$) for the non-predatory deaths and
`parms$unassimilated` ($`U`$) for what is not assimilated. What is not
assigned leaves the system. For a pool $`k`$:

``` math
\frac{dB_k}{dt} = m_k w_k + \sum_i D_{ik}\,\text{deaths}_i + \sum_i U_{ik}\,(1 - e_i) \sum_j \Phi_{ij}
- \sum_j \Phi_{kj} - d_k B_k - s_k B_k^2
```

Here $`m_k w_k`$ is the input from outside and $`d_k`$ the decomposition
rate. The deaths of a species are $`d_i B_i + s_i B_i^2`$, the losses
above $`K_i`$ in producers and its remains if it goes extinct. When the
source is another pool they are what decomposes, so $`D`$ can also move
detritus from one pool to another.

We add to the meta-web a pool of fresh detritus (15), a pool of aged
detritus (16) and two detritivores (17, 18) that eat both and are eaten
by the carnivores:

``` r

fresh <- 15
aged <- 16
detritivores <- 17:18
living <- c(1:S, detritivores)

metaD <- matrix(FALSE, S + 4, S + 4)
metaD[1:S, 1:S] <- metaW
metaD[c(fresh, aged), detritivores] <- TRUE
metaD[detritivores, which(level == 3)] <- TRUE

wD <- c(w, 1, 1, 8, 12)     # for the pools, w is only the size of the packets
pd <- generateBiomassParms(metaD, wD, K = 1000 * area, m = 0.02, temperature = 20,
                           constants = list(r0 = 0.5, d0 = 0.01, timeUnit = 24,
                                            a0 = 0.1 / area, c0 = 1 / area))
pools <- c(fresh, aged)
pd$r[pools] <- 0
pd$m[pools] <- 0            # no input from outside
pd$s[pools] <- 0
pd$d[pools] <- c(0.1, 0.01) # decomposition rates, per day

pd$toDetritus <- pd$unassimilated <- matrix(0, S + 4, S + 4)
pd$toDetritus[living, fresh] <- 1      # the dead go to fresh detritus
pd$toDetritus[fresh, aged] <- 0.5      # half of what decomposes becomes aged
pd$unassimilated[, aged] <- 1          # faeces go to aged detritus
```

[`generateBiomassParms()`](https://lsaravia.github.io/meweasmo/reference/generateBiomassParms.md)
treats the pools as producers, because they have no resources, so their
growth, immigration and mortality have to be set by hand.

``` r

set.seed(2)
outD <- metaWebNetAssemblyBiomass(metaD, pd, ini = 0, time = 1000, tau = 0.05)

nodes <- c(fresh, aged, detritivores)
colsD <- c("tan3", "tan4", "purple", "orchid")
BD <- outD$B[nodes, ]
BD[BD == 0] <- NA
matplot(t(BD), type = "l", lty = 1, log = "y", col = colsD, xlab = "Time (days)", ylab = "Biomass (mg)")
legend("topleft", c("Fresh detritus", "Aged detritus", "Detritivore 17", "Detritivore 18"),
       col = colsD, lty = 1, bty = "n")
```

![Biomass of the two detritus pools and the two detritivores through
time.](biomass-assembly_files/figure-html/detritus-run-1.png)

The pools grow until what they receive balances decomposition and
consumption; aged detritus, that decomposes more slowly, ends up much
larger. The detritivores are far from depleting them: they are kept down
by the carnivores, with repeated outbreaks and local extinctions.

`outD$detritus` has the totals over the simulation of the deaths of each
node, what was eaten of it and not assimilated, and what it received
from the cycle:

``` r

round(outD$detritus[pools, ])
#>      deaths unassimilated    input
#> 15  4648920         40050  4774622
#> 16 16950419        312437 19837458
```

The mass balance holds, and `export` now has only what was not assigned
to a pool:

``` r

bal <- outD$balance[1000, ]
c(change = sum(outD$B[, 1000]),
  budget = unname(bal["production"] + bal["immigration"] - bal["respiration"] - bal["export"]))
#>  change  budget 
#> 2844336 2844336
```

The pools do not go extinct (`theta` is not applied to them), and they
are counted as species and as resources in `outD$S` and `outD$L`. Their
`w` should be small compared with their biomass: a pool smaller than one
packet loses biomass more slowly than its rates say. Nutrients are not
recycled, so the producers do not depend on the detritus.

## Choosing the step

`tau` must be small enough for the fastest per capita rate: the product
of both should be below 0.1, and small species usually set the limit. A
warning is given when it is greater than 1. To check a choice, halve
`tau` and compare the averages of several simulations.

## Not yet included

Non-trophic interactions are not implemented, see
[`vignette("multilayer-assembly")`](https://lsaravia.github.io/meweasmo/articles/multilayer-assembly.md).

## References

- Schneider, F. D., Scheu, S. & Brose, U. (2012). Body mass constraints
  on feeding rates determine the consequences of predator loss. *Ecology
  Letters*, 15, 436-443.
- Kéfi, S., Miele, V., Wieters, E. A., Navarrete, S. A. & Berlow, E. L.
  (2016). How structured is the entangled bank? *PLOS Biology*, 14,
  e1002527.
