# RPMtransition

<!-- badges: start -->
<!-- badges: end -->

**RPMtransition** computes the location of phase transitions in the optimal
point estimate of the clustering under Bayesian random partition models. It
covers the Dirichlet process, the Pitman-Yor process, finite mixtures with a
bounded number of components, and mixtures of finite mixtures (MFM), under
several loss functions.

The package has one user-facing function, `RPMtransition()`.

## Installation

Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("YOUR-USERNAME/RPMtransition")
```

## Usage

```r
library(RPMtransition)

# MAP transition for a Dirichlet process, for several sample sizes
RPMtransition(n = c(50, 100, 500), loss = "MAP", model = "DP")

# Binder loss for a Pitman-Yor process with discount 0.25
RPMtransition(n = 100, loss = "Binder", model = "PY", sigma = 0.25)

# Lower bound of the variation of information, finite mixture with at most 20 components
RPMtransition(n = 100, loss = "VI.lb", model = "OM", Lmax = 20)

# MAP transition for an MFM with a Poisson prior on the number of components
RPMtransition(n = 100, loss = "MAP", model = "MFM", prior = "poisson", prior_par = 1)
```

Each call returns a data frame with one row per sample size:

| Column           | Meaning                                                                 |
|------------------|-------------------------------------------------------------------------|
| `n`              | Sample size                                                             |
| `loss`           | Loss function                                                           |
| `model`          | Random partition model                                                  |
| `parameter`      | Value of the transition parameter                                       |
| `parameter_name` | Name of that parameter: `alpha`, `gamma` or `tau`, depending on the model |
| `method`         | `asymptotic`, `exact` or `numeric`                                      |
| `message`        | Notes, e.g. when no transition exists or no analytic result is available |

## Arguments

| Argument     | Description                                                                                      |
|--------------|--------------------------------------------------------------------------------------------------|
| `n`          | Sample size(s)                                                                                   |
| `loss`       | `"MAP"`, `"Binder"`, `"VI.lb"`, `"VI"` or `"approx EARI"`                                        |
| `model`      | `"DP"`, `"PY"`, `"OM"` or `"MFM"`                                                                |
| `asymptotic` | Use the asymptotic expression where available (default `TRUE`)                                   |
| `a`, `b`     | Weights of the two error types in the Binder and VI losses (default 1)                           |
| `sigma`      | Pitman-Yor discount parameter (required for `"PY"`)                                              |
| `prior`      | MFM prior on the number of components: `"uniform"`, `"gnedin"`, `"poisson"` or `"geometric"`     |
| `prior_par`  | MFM prior parameter: `Lmax` (uniform), `lambda` (Poisson) or `eta` (geometric)                   |
| `Lmax`       | Maximum number of components (required for `"OM"`)                                               |
| `L`          | Maximum number of clusters considered (default `n`; `Lmax` for OM, `prior_par` for uniform MFM)  |
| `om_index`   | Index used by the OM transition under the MAP loss (default 1)                                   |
| `truncation` | Truncation level for numerical sums over the MFM prior (default 10000)                           |

See `?RPMtransition` for full details.

## Citation

If you use this package, please cite the accompanying paper (add reference here).

## License

MIT. See `LICENSE.md`.
