# OUSSM1d

The **OUSSM1d** package implements the framework described in **"State Space Modeling of the Ornstein-Uhlenbeck Process with Measurement Error: An Application to Microbiome Data"** and **"On the Optimal Sampling Scheme for Ornstein-Uhlenbeck State-Space Models"** by Shanglun Li, Toby Kenney, and Hong Gu.

It provides a likelihood-based framework grounded in Ornstein-Uhlenbeck (OU) state-space modeling to analyze longitudinal data, with a specific focus on microbiome log-ratio transformed abundances. Additionally, it provides tools to generate OUSSM trajectories under various sampling schemes (e.g., with and without repeated measurements) to validate the relationship between sampling intervals and estimation accuracy.

## Key Features

* **OUSSM Implementation:** Explicitly models measurement error ($\sigma_\epsilon^2$) distinct from process noise ($\sigma^2$), which is critical for noisy sequencing data.
* **Profile Likelihood Inference:** Constructs confidence intervals for the mean reversion rate ($\theta$) that are more reliable than asymptotic approximations for short time series.
* **Structural Break Testing:** Includes likelihood ratio tests to detect regime switches (e.g., changes in mean reversion rates or equilibrium levels) following disruptions like antibiotic use or diet changes.
* **Diagnostic Tools:** Checks for normality and independence of residuals to validate model assumptions.
* **Sampling Design:** Recommends how often to sample, and how many technical replicates to take, to estimate mean reversion rates as precisely as possible, for one or many series; evaluates designs supplied by the user.

## Installation

You can install the development version of OUSSM1d from [GitHub](https://github.com/ShanglunLi/OUSSM1d) with:

``` r
# install.packages("devtools")
devtools::install_github("ShanglunLi/OUSSM1d")
```

## Quick Start Example

This example demonstrates how to simulate an OUSSM process and estimate its parameters using Maximum Likelihood Estimation (MLE).

``` r
library(OUSSM1d)

# 1. Simulate Data (mimicking a microbiome log-ratio series)
set.seed(123)
N <- 100
tn.diff <- rep(1, N) # Regular time intervals (e.g., daily sampling)

# Parameters based on paper simulations
true_params <- list(H=0.5, theta=0.5, sigma=1.0, mu=0.0)

sim_data <- simulation.OU(
  H = true_params$H, 
  theta = true_params$theta, 
  sigma = true_params$sigma, 
  tn.diff = tn.diff, 
  mu = true_params$mu, 
  N = N, 
  sim.num = 1
)

y <- sim_data$ytn[1,] # Extract the first simulated path

# 2. Estimate Parameters (MLE)
est_result <- estimation.OU(
  theta.init = 1.0, # Initial guess
  ytn = y, 
  N = N, 
  tn.diff = tn.diff
)

# View estimated parameters
print(est_result$result.para.dist)
```

## Planning a Study: Sampling Design

The design functions answer the question *how should I sample?* before the
study starts. They need only rough values of two quantities for each series
(OTU, taxon, or whatever is measured): the mean reversion rate (or the
half-life) and the noise ratio, the measurement error variance divided by the
stationary variance of the process. These can be guesses, values from the
literature, or estimates from a pilot study or a published data set
(`design.params.fit()`).

``` r
library(OUSSM1d)

# 1. What we believe about the series (time unit: days)
p <- design.params(half.life   = c(2, 5, 20),
                   noise.ratio = c(0.3, 0.5, 1),
                   weight      = c(1, 1, 2),       # optional relative weights
                   name        = c("fast", "medium", "slow"))

# 2. Best equally spaced design for 60 samples, in a study of at most 120 days
d <- design.optimal(p, N = 60, max.duration = 120)
d                      # best common design, near-optimal range, best design per series
plot(d)
design.schedule(d)     # sampling times; replicates are repeated times

# 3. How much is lost with a design we would rather use?
design.compare(list(daily = design.equal(60, 1),
                    weekly_with_reps = design.equal(60, 7, n.rep = 8)), p)

# 4. How sensitive is the recommendation to the assumed rates?
design.sensitivity(d)
```

Uncertainty about a series' parameters can be expressed by giving it several
rows with different values, each with a weight. From pilot data in long
format (one row per measurement; replicates as repeated times):

``` r
est <- design.params.fit(pilot, series = "taxon", time = "day", value = "log_abundance")
est$table              # estimates, profile intervals, model checks, exclusions
d <- design.optimal(est$params, N = 100, max.duration = 90)
```

The criterion is the asymptotic variance of the estimated log mean reversion
rate, computed exactly from the Fisher information of the OUSSM; for several
series the common design minimises the weighted geometric mean of these
variances. Only equally spaced designs with technical replicates are
optimised, since designs mixing several time gaps improve on a good single gap
by only a few percent; any other design can be evaluated with
`design.compare()` or `design.var()`.
