###############################################################################
# Weighted log-sum-exp
###############################################################################

.weighted_logsumexp <- function(log_x, weights) {
  
  m <- max(log_x)
  
  m + log(
    sum(weights * exp(log_x - m))
  )
}

###############################################################################
# Log-scale MFM expectation
###############################################################################

.mfm_log_expectation <- function(log_fun,
                                 prior,
                                 prior_par,
                                 truncation = 10000) {
  
  if (prior == "uniform") {
    
    L <- seq_len(prior_par)
    
    p <- rep(1 / prior_par,
             prior_par)
    
  } else if (prior == "poisson") {
    
    L <- seq_len(
      max(
        truncation,
        ceiling(
          prior_par + 10 * sqrt(prior_par)
        )
      )
    )
    
    p <- dpois(L - 1,
               lambda = prior_par)
    
  } else if (prior == "geometric") {
    
    L <- seq_len(truncation)
    
    p <- prior_par *
      (1 - prior_par)^(L - 1)
    
  } else if (prior == "gnedin") {
    
    Lvals <- seq_len(truncation)
    
    log_p <- .log_gnedin_pmf(
      Lvals,
      prior_par
    )
    
    m <- max(log_p)
    
    log_norm <-
      m +
      log(
        sum(
          exp(log_p - m)
        )
      )
    
    p <- exp(
      log_p - log_norm
    )
    
  } else {
    
    stop("Unknown prior.")
  }
  
  p <- p / sum(p)
  
  .weighted_logsumexp(
    log_x = log_fun(L),
    weights = p
  )
}


.phase_map_mfm <- function(n,
                           prior,
                           prior_par,
                           truncation = 10000) {
  
  objective <- function(gamma) {
    
    ###########################################################################
    # log(lhs)
    ###########################################################################
    
    log_lhs <-
      
      lgamma(n + gamma) +
      
      .mfm_log_expectation(
        
        log_fun = function(L) {
          
          log(L) -
            .log_rising_factorial(
              gamma * L,
              n
            )
        },
        
        prior = prior,
        prior_par = prior_par,
        truncation = truncation
      )
    
    ###########################################################################
    # log(rhs)
    ###########################################################################
    
    log_rhs <-
      
      n * log(gamma) +
      lgamma(gamma) +
      
      .mfm_log_expectation(
        
        log_fun = function(L) {
          
          out <- rep(-Inf,
                     length(L))
          
          idx <- (L >= n)
          
          out[idx] <-
            
            .log_rising_factorial(
              L[idx] - n + 1,
              n
            ) -
            
            .log_rising_factorial(
              gamma * L[idx],
              n
            )
          
          out
        },
        
        prior = prior,
        prior_par = prior_par,
        truncation = truncation
      )
    
    log_lhs - log_rhs
  }
  
  .safe_uniroot(
    objective,
    c(1e-8, 1e8)
  )
  # .safe_uniroot_expand <- function(objective,
  #                                  lower = 1e-8,
  #                                  upper = 1,
  #                                  max_upper = 1e20) {
  # 
  #   fl <- objective(lower)
  #   fu <- objective(upper)
  # 
  #   while (!is.na(fl) &&
  #          !is.na(fu) &&
  #          sign(fl) == sign(fu) &&
  #          upper < max_upper) {
  # 
  #     upper <- upper * 10
  #     fu <- objective(upper)
  #   }
  # 
  #   if (sign(fl) == sign(fu))
  #     return(NA_real_)
  # 
  #   uniroot(objective, c(lower, upper))$root
  # }
}