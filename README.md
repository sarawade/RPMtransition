
<!-- README.md is generated from README.Rmd. Please edit that file -->

# RPMtransition

<!-- badges: start -->
<!-- badges: end -->

**RPMtransition** computes the location of phase transitions in the
optimal a priori point estimate of the clustering under Bayesian random
partition models. It covers the Dirichlet process, the Pitman-Yor
process, overfitted mixtures, and mixtures of finite mixtures (MFM),
under several loss functions.

The package has one user-facing function, `RPMtransition()`.

The phase transition values can be used to specify hyperparameters of
the models.

## Installation

Install the development version from GitHub:

``` r
# install.packages("devtools")
devtools::install_github("sarawade/RPMtransition")
```

## Usage

``` r
library(RPMtransition)

# MAP transition for a Dirichlet process, for several sample sizes
RPMtransition(n = c(50, 100, 500), loss = "MAP", model = "DP")
#>     n loss model parameter parameter_name     method message
#> 1  50  MAP    DP  18.39397          alpha asymptotic        
#> 2 100  MAP    DP  36.78794          alpha asymptotic        
#> 3 500  MAP    DP 183.93972          alpha asymptotic
```

Other losses and models:

``` r
# Binder loss for a Pitman-Yor process with discount 0.25
RPMtransition(n = 100, loss = "Binder", model = "PY", sigma = 0.25)
#>     n   loss model parameter parameter_name method message
#> 1 100 Binder    PY       0.5          alpha  exact

# Lower bound of the variation of information, finite mixture with at most 20 components
RPMtransition(n = 100, loss = "VI.lb", model = "PY", sigma=0.25)
#>     n  loss model parameter parameter_name     method message
#> 1 100 VI.lb    PY       7.5          alpha asymptotic

# MAP transition for an MFM with a Poisson prior on the number of components
RPMtransition(n = 100, loss = "MAP", model = "MFM", prior = "poisson", prior_par = 80)
#>     n loss model parameter parameter_name  method
#> 1 100  MAP   MFM  2.599773          gamma numeric
#>                           message
#> 1 numerical integration performed
```

## Example: transition as a function of sample size

Above the boundary line for each loss, the optimal a priori estimate is
all singletons, while below the boundary line, it is one cluster. The
dashed lines indicate the effect setting a different value of $a$ in the
generalized version of the losses.

``` r
library(ggplot2)
#> Warning: package 'ggplot2' was built under R version 4.3.3
n_grid <- seq(10, 1000, by = 10)

get_curve <- function(loss, a = 1, b = 1, asymptotic = TRUE) {
  out <- RPMtransition(n = n_grid, loss = loss, model = "DP",
                       a = a, b = b, asymptotic = asymptotic)
  data.frame(n = n_grid, alpha = out$parameter, loss = loss, a = paste0("a = ", a))
}

df <- rbind(
  get_curve("MAP"),
  get_curve("VI.lb",  asymptotic = FALSE),
  get_curve("VI",     asymptotic = FALSE),
  get_curve("Binder"),
  get_curve("VI.lb",  a = 4, asymptotic = FALSE),
  get_curve("VI",     a = 4, asymptotic = FALSE),
  get_curve("Binder", a = 4)
)

df$loss <- factor(df$loss, levels = c("MAP", "VI.lb", "VI", "Binder"))
df$a    <- factor(df$a,    levels = c("a = 1", "a = 4"))

ggplot(df, aes(x = n, y = alpha, color = loss, linetype = a)) +
  geom_line(linewidth = 0.9) +
  scale_color_brewer(name = "Loss", palette = "Dark2") +
  scale_linetype_manual(name = "Loss\nparameters", values = c("a = 1" = "solid", "a = 4" = "dashed")) +
  scale_y_continuous(
    transform = "log1p",
    limits    = c(0, NA),
    breaks    = c(0, 1, 5, 10, 50, 100, 400),
    expand    = c(0,0)
  ) +
  scale_x_continuous(
    transform = "log1p",
    breaks    = c(10, 50, 100, 500, 1000),
    expand    = c(0, 0)
  ) +
  labs(title = "Transition boundary, Dirichlet process",
       x = "n", y = expression(alpha)) +
  theme_bw()
```

<img src="man/figures/README-transition-vs-n-1.png" width="100%" />

Another visualization of the transition boundary, with a side-by-side
comparison for each loss.

``` r

# Filter to a = 1 cases
df1 <- subset(df, a == "a = 1")

y_top <- max(df1$alpha) * 1.1   # one common upper limit for every panel

ggplot(df1, aes(x = n)) +
  geom_ribbon(aes(ymin = alpha, ymax = y_top, fill = "All singletons"), alpha = 0.3) +
  geom_ribbon(aes(ymin = 0,     ymax = alpha, fill = "One cluster"),   alpha = 0.3) +
  geom_line(aes(y = alpha), linewidth = 0.8) +
  facet_wrap(~ loss) +  
  scale_fill_manual(name = NULL,
                    values = c("All singletons" = "#E69F00", "One cluster" = "#56B4E9")) +
  scale_x_continuous(
    transform = "log1p",
    breaks    = c(10, 50, 100, 500, 1000),
    expand    = c(0, 0)
  ) +
  scale_y_continuous(
    transform = "log1p",
    limits    = c(0, NA),
    breaks    = c(0, 1, 5, 10, 50, 100, 400),
    expand    = c(0, 0)
  ) +
  labs(title = "Transition boundary, Dirichlet process", x = "n", y = expression(alpha)) +
  theme_bw() +
  theme(legend.position = "bottom")
```

<img src="man/figures/README-transition-v-n2-1.png" width="100%" />

Here is another example, exploring the effect of the discount paramter
$\sigma$ in the Pitman-Yor process.

``` r
n_grid     <- seq(10, 1000, by = 10)
sigma_grid <- seq(0, 0.8, by = 0.1)

get_py <- function(sigma) {
  out <- RPMtransition(n = n_grid, loss = "VI.lb", model = "PY",
                       sigma = sigma, asymptotic = FALSE)
  data.frame(n = n_grid, alpha = out$parameter, sigma = sigma)
}

df_py <- do.call(rbind, lapply(sigma_grid, get_py))
df_py$sigma <- factor(df_py$sigma)

ggplot(df_py, aes(x = n, y = alpha, color = sigma)) +
  geom_line(linewidth = 0.9) +
  scale_color_viridis_d(name = expression(sigma), end = 0.9) +
  labs(title = "Transition boundary, Pitman-Yor process (VI.lb)",
       x = "n", y = expression(alpha)) +
  theme_bw()
```

<img src="man/figures/README-unnamed-chunk-5-1.png" width="100%" />

## Output

Each call returns a data frame with one row per sample size:

| Column           | Meaning                                                                   |
|------------------|---------------------------------------------------------------------------|
| `n`              | Sample size                                                               |
| `loss`           | Loss function                                                             |
| `model`          | Random partition model                                                    |
| `parameter`      | Value of the transition parameter                                         |
| `parameter_name` | Name of that parameter: `alpha`, `gamma` or `tau`, depending on the model |
| `method`         | `asymptotic`, `exact` or `numeric`                                        |
| `message`        | Notes, e.g. when no transition exists or no analytic result is available  |

## Arguments

| Argument     | Description                                                                                     |
|--------------|-------------------------------------------------------------------------------------------------|
| `n`          | Sample size(s)                                                                                  |
| `loss`       | `"MAP"`, `"Binder"`, `"VI.lb"`, `"VI"` or `"approx EARI"`                                       |
| `model`      | `"DP"`, `"PY"`, `"OM"` or `"MFM"`                                                               |
| `asymptotic` | Use the asymptotic expression where available (default `TRUE`)                                  |
| `a`, `b`     | Weights of the two error types in the Binder and VI losses (default 1)                          |
| `sigma`      | Pitman-Yor discount parameter (required for `"PY"`)                                             |
| `prior`      | MFM prior on the number of components: `"uniform"`, `"gnedin"`, `"poisson"` or `"geometric"`    |
| `prior_par`  | MFM prior parameter: `Lmax` (uniform), `lambda` (Poisson) or `eta` (geometric)                  |
| `Lmax`       | Maximum number of components (required for `"OM"`)                                              |
| `L`          | Maximum number of clusters considered (default `n`; `Lmax` for OM, `prior_par` for uniform MFM) |
| `om_index`   | Index used by the OM transition under the MAP loss (default 1)                                  |
| `truncation` | Truncation level for numerical sums over the MFM prior (default 10000)                          |

See `?RPMtransition` for full details.

## Citation

If you use this package, please cite the accompanying paper (reference
coming soon).

## License

MIT. See `LICENSE.md`.
