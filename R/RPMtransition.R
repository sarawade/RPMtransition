#' Phase transitions for random partition models
#'
#' Computes the value of the parameters of random partition models at which the
#' optimal a priori point estimate of the clustering changes (the "transition"),
#' for a given sample size, loss function and prior on partitions.
#'
#' @param n Integer vector of sample sizes. One row of output is returned
#'   per element.
#' @param loss Loss function defining the point estimate. One of `"MAP"`,
#'   `"Binder"`, `"VI.lb"` (lower bound of the variation of information),
#'   `"VI"` (variation of information) or `"approx EARI"` (approximate
#'   expected adjusted Rand index).
#' @param model Random partition model. One of `"DP"` (Dirichlet process),
#'   `"PY"` (Pitman-Yor process), `"OM"` (overfitted mixture with a fixed upper
#'   bound `Lmax` on the number of components) or `"MFM"` (mixture of finite
#'   mixtures).
#' @param asymptotic Logical. If `TRUE` (default), use the asymptotic
#'   expression for the transition where one is available; otherwise use the
#'   exact expression.
#' @param a,b Positive numbers specifying the relative weights of the two
#'   error types in the Binder and VI losses. Both default to 1.
#' @param sigma Discount parameter of the Pitman-Yor process. Required when
#'   `model = "PY"`.
#' @param prior Prior on the number of components when `model = "MFM"`. One
#'   of `"uniform"`, `"gnedin"`, `"poisson"` or `"geometric"`.
#' @param prior_par Parameter of the MFM prior: the maximum number of
#'   components (`Lmax`) for `"uniform"`, the rate `lambda` for `"poisson"`
#'   and the success probability `eta` for `"geometric"`.
#' @param Lmax Maximum number of components. Required when `model = "OM"`.
#' @param L Maximum number of clusters considered. A single value or a
#'   vector of length `length(n)`. Defaults to `n`, except that it defaults
#'   to `Lmax` for `model = "OM"` and to `prior_par` for an MFM with a
#'   uniform prior.
#' @param om_index Integer between 1 and `Lmax - 2`; index used by the OM
#'   transition under the MAP loss. Defaults to 1.
#' @param truncation Truncation level for numerical sums over the prior on
#'   the number of components in MFM models. Defaults to 10000.
#'
#' @return A data frame with one row per element of `n` and columns
#'   `n`, `loss`, `model`, `parameter` (the transition value), `parameter_name`
#'   (`"alpha"`, `"gamma"` or `"tau"`, depending on the model), `method`
#'   (`"asymptotic"`, `"exact"` or `"numeric"`) and `message` (notes, for
#'   example when no transition exists or no analytic result is available).
#'
#' @examples
#' # MAP transition for a Dirichlet process
#' RPMtransition(n = c(50, 100, 500), loss = "MAP", model = "DP")
#'
#' # Binder loss for a Pitman-Yor process
#' RPMtransition(n = 100, loss = "Binder", model = "PY", sigma = 0.25)
#'
#' @export
RPMtransition <- function(
    n,
    loss = c(
      "MAP",
      "Binder",
      "VI.lb",
      "VI",
      "approx EARI"
    ),
    model = c(
      "DP",
      "PY",
      "OM",
      "MFM"
    ),
    asymptotic = TRUE,
    a = 1,
    b = 1,
    sigma = NULL,
    prior = NULL,
    prior_par = NULL,
    Lmax = NULL,
    L = NULL,
    om_index = 1,
    truncation = 10000
) {
  
  loss <- match.arg(loss)
  model <- match.arg(model)
  
  if (model == "MFM") {
    
    if (is.null(prior))
      stop("prior must be supplied for MFM.")
    
    prior <- match.arg(
      prior,
      c("uniform", "gnedin", "poisson", "geometric")
    )
  }
  
  if (model == "PY" && is.null(sigma))
    stop("sigma must be supplied for PY.")
  
  ###############################################################################
  # Default value of L
  ###############################################################################
  
  if (is.null(L)) {
    
    if (model == "OM") {
      
      if (is.null(Lmax))
        stop("Lmax must be supplied for OM.")
      
      L <- Lmax
      
    } else if (
      model == "MFM" &&
      !is.null(prior) &&
      prior == "uniform"
    ) {
      
      if (is.null(prior_par))
        stop(
          "For a uniform MFM prior, prior_par (= Lmax) must be supplied."
        )
      
      L <- prior_par
      
    } else {
      
      L <- n
      
    }
  }
  
  if (length(L) == 1)
    L <- rep(L, length(n))
  
  if (length(L) != length(n))
    stop("L must have length 1 or length(n).")
  
  out <- vector("list", length(n))
  
  for (ii in seq_along(n)) {
    
    nn <- n[ii]
    LL <- L[ii]
    
    parameter <- NA_real_
    parameter_name <- NA_character_
    message <- ""
    method <- ifelse(asymptotic, "asymptotic", "exact")
    
    ###########################################################################
    # MAP
    ###########################################################################
    
    if (loss == "MAP") {
      
      if (model == "DP") {
        
        if (LL != nn && asymptotic) {
          message <- "no asymptotic equivalence available"
          method <- "exact"
        }
        
        parameter <- .phase_map_dp(
          n = nn,
          L = LL,
          asymptotic = asymptotic
        )
        
        parameter_name <- "alpha"
        
      } else if (model == "PY") {
        
        if (is.null(sigma))
          stop("sigma must be supplied for PY.")
        
        if (LL != nn && asymptotic) {
          message <- "no asymptotic equivalence available"
          method <- "exact"
        }
        
        parameter <- .phase_map_py(
          n = nn,
          sigma = sigma,
          L = LL,
          asymptotic = asymptotic
        )
        
        parameter_name <- "alpha"
        
      } else if (model == "OM") {
        
        if (is.null(Lmax))
          stop("Lmax must be supplied for OM.")
        
        parameter <- .phase_map_om(
          n = nn,
          Lmax = Lmax, # Check about adding LL
          om_index = om_index
        )
        
        parameter_name <- "gamma"
        method <- "exact"
        
      } else if (model == "MFM") {
        
        if (is.null(prior))
          stop("prior must be supplied for MFM.")
        
        if (prior == "uniform") {
          
          parameter <- Inf
          parameter_name <- "gamma"
          message <- "no transition"
          
        } else if (prior == "gnedin") {
          
          if (LL != nn) {
            
            parameter <- NA
            message <- "transition unavailable"
            parameter_name <-"tau"
            method = ''
            
          } else {
          
          parameter <- .phase_map_gnedin(nn)
          
          parameter_name <- "tau"
          method <- "exact" }
          
        } else if (prior %in%
                   c("poisson",
                     "geometric")) {
          
          if (LL != nn) {
            
            parameter <- Inf
            message <- "no transition"
            parameter_name <-"gamma"
            method = 'exact'
            
          } else {
            
            parameter <- .phase_map_mfm(
              n = nn,
              prior = prior, # Check about adding LL
              prior_par = prior_par,
              truncation = truncation
            )
            
            if(is.na(parameter)) {parameter <- Inf}
            parameter_name <- "gamma"
            method <- "numeric"
            message <- "numerical integration performed"
          }
        }
      }
    }
    
    ###########################################################################
    # BINDER
    ###########################################################################
    
    else if (loss == "Binder") {
      
      if (model == "DP") {
        
        parameter <- .phase_binder_dp(a, b)
        parameter_name <- "alpha"
        method <- "exact"
        
      } else if (model == "PY") {
        
        if (is.null(sigma))
          stop("sigma must be supplied for PY.")
        
        parameter <- .phase_binder_py(
          sigma = sigma,
          a = a,
          b = b
        )
        
        parameter_name <- "alpha"
        method <- "exact"
        
      } else if (model == "OM") {
        
        if (is.null(Lmax))
          stop("Lmax must be supplied for OM.")
        
        parameter <- .phase_binder_om(
          Lmax = Lmax,
          a = a,
          b = b
        )
        
        parameter_name <- "gamma"
        method <- "exact"
        
      } else if (model == "MFM") {
        
        if (prior == "uniform") {
          
          parameter <- .phase_binder_mfm(
            prior = "uniform",
            prior_par = prior_par,
            a = a,
            b = b,
            truncation = truncation
          )
          
          parameter_name <- "gamma"
          method <- "exact"
          
        } else if (prior == "gnedin") {
          
          parameter <- .phase_binder_gnedin(
            a = a,
            b = b
          )
          
          parameter_name <- "tau"
          method <- "exact"
          
        } else {
          
          parameter <- .phase_binder_mfm(
            prior = prior,
            prior_par = prior_par,
            a = a,
            b = b,
            truncation = truncation
          )
          
          parameter_name <- "gamma"
          method <- "numeric"
        }
      }
    }
    
    ###########################################################################
    # VI LOWER BOUND
    ###########################################################################
    
    else if (loss == "VI.lb") {
      
      if (LL!=nn){
        parameter <- NA
        message <- "analytic result unavailable for this setting"
      }
      
      else if (model == "DP") {
        
        parameter <- .phase_vilb_dp(
          n = nn,
          a = a,
          b = b,
          asymptotic = asymptotic
        )
        
        parameter_name <- "alpha"
        
      } else if (model == "PY") {
        
        if (is.null(sigma))
          stop("sigma must be supplied for PY.")
        
        parameter <- .phase_vilb_py(
          n = nn,
          sigma = sigma,
          a = a,
          b = b,
          asymptotic = asymptotic
        )
        
        parameter_name <- "alpha"
        
      } else if (model == "OM") {
        
        if (is.null(Lmax))
          stop("Lmax must be supplied for OM.")
        
        parameter <- .phase_vilb_om(
          n = nn,
          Lmax = Lmax,
          a = a,
          b = b
        )
        
        parameter_name <- "gamma"
        
      } else if (model == "MFM") {
        
        if (prior == "uniform") {
          
          parameter <- NA
          parameter_name <- "gamma"
          message <- "no analytic results"
          
        } else if (prior == "gnedin") {
          
          parameter <- .phase_vilb_gnedin(
            n = nn,
            a = a,
            b = b
          )
          
          parameter_name <- "tau"
          method <- "exact"
          
          # message <-
          #   paste(
          #     "numerical integration performed",
          #     "(Gnedin prior with fixed truncation =",
          #     truncation,
          #     ")"
          #   )
          
        } else {
          
          parameter <- .phase_vilb_mfm(
            n = nn,
            prior = prior,
            prior_par = prior_par,
            a = a,
            b = b,
            truncation = truncation
          )
          
          parameter_name <- "gamma"
          method <- "numeric"
        }
      }
    }
    
    ###########################################################################
    # GENERALIZED VI
    ###########################################################################
    
    else if (loss == "VI") {
      
      if (LL!=nn){
        parameter <- NA
        message <- "analytic result unavailable for this setting"
      } else if (model == "DP") {
        
        parameter <- .phase_vi_dp(
          n = nn,
          a = a,
          b = b,
          asymptotic = asymptotic
        )
        
        parameter_name <- "alpha"
        
      } else if (model == "PY") {
        
        parameter <- .phase_vi_py(
          n = nn,
          sigma = sigma,
          a = a,
          b = b,
          asymptotic = asymptotic
        )
        
        parameter_name <- "alpha"
        
      } else {
        
        parameter <- NA
        message <- "analytic result unavailable for this setting"
      }
    }
    
    ###########################################################################
    # APPROXIMATE EARI
    ###########################################################################
    
    else if (loss == "approx EARI") {
      
      if (LL < nn) {
        
        parameter <- NA
        message <- "no transition"
        
      } else {
        
        if (model == "DP") {
          
          parameter <- .phase_map_dp(
            n = nn,
            L = nn,
            asymptotic = asymptotic
          )
          
          parameter_name <- "alpha"
          
        } else if (model == "PY") {
          
          parameter <- .phase_map_py(
            n = nn,
            sigma = sigma,
            L = nn,
            asymptotic = asymptotic
          )
          
          parameter_name <- "alpha"
          
        } else if (model == "MFM") {
          
          if (prior == "gnedin") {
            
            parameter <- .phase_map_gnedin(nn)
            parameter_name <- "tau"
            
          } else if (
            prior %in% c(
              "poisson",
              "geometric"
            )
          ) {
            
            parameter <- .phase_map_mfm(
              n = nn,
              prior = prior,
              prior_par = prior_par,
              truncation = truncation
            )
            
            parameter_name <- "gamma"
            
            message <-
              "same transition as MAP; numerical integration performed"
            
            method <- "numeric"
            
          } else {
            
            parameter <- NA
            message <- "no transition"
          }
        }
      }
    }
    
    out[[ii]] <- data.frame(
      n = nn,
      loss = loss,
      model = model,
      parameter = parameter,
      parameter_name = parameter_name,
      method = method,
      message = message,
      stringsAsFactors = FALSE
    )
  }
  
  do.call(rbind, out)
}