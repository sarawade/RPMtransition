.phase_binder_dp <- function(a=1,b=1){
  
  a/b
}

.phase_binder_py <- function(sigma,
                             a=1,
                             b=1){
  
  if(
    sigma >= a/(a+b)
  )
    return(Inf)
  
  a*(1-sigma)/b -
    sigma
}

.phase_binder_om <- function(Lmax,
                             a=1,
                             b=1){
  
  if(
    Lmax <=
    (a+b)/b
  )
    return(Inf)
  
  a /
    ((Lmax-1)*b-a)
}

.phase_binder_gnedin <- function(a=1,
                             b=1){
  
  if(
    2*a-b <= 0
  )
    return(1)
  b /
    (2*a-b)
}

.log_uniform_tie_prob <- function(gamma,
                                  Lmax) {
  
  log1p(gamma) -
    2 * log(gamma) -
    log(Lmax) +
    log(
      digamma(
        Lmax + 1 + 1 / gamma
      ) -
        digamma(
          1 + 1 / gamma
        )
    )
}

.log_pois_tie_prob <- function(gamma,
                               lambda) {
  
  integ <- integrate(
    function(t) {
      t^(1 / gamma) * exp(lambda * t)
    },
    lower = 0,
    upper = 1,
    rel.tol = 1e-10
  )$value
  
  log1p(gamma) -
    2 * log(gamma) -
    lambda +
    log(integ)
}

.log_geom_tie_prob <- function(gamma,
                               eta) {
  
  integ <- integrate(
    function(t) {
      t^(1 / gamma) /
        (1 - (1 - eta) * t)
    },
    lower = 0,
    upper = 1,
    rel.tol = 1e-10
  )$value
  
  log(eta) +
    log1p(gamma) -
    2 * log(gamma) +
    log(integ)
}

.phase_binder_mfm <- function(prior,
                              prior_par,
                              a = 1,
                              b = 1,
                              truncation = 10000) {
  
  target <- b / (a + b)
  
  log_target <- log(target)
  
  f <- function(theta) {
    
    # if (prior != "gnedin") {
    #   
    #   log_p <-
    #     
    #     .mfm_log_expectation(
    #       
    #       log_fun = function(L) {
    #         
    #         -log(theta * L + 1)
    #         
    #       },
    #       
    #       prior = prior,
    #       prior_par = prior_par,
    #       truncation = truncation
    #     )
    # }
    if (prior == "uniform") {
      log_p <- .log_uniform_tie_prob(
        gamma = theta,
        Lmax = prior_par
      )
    }
    if (prior == "poisson") {
      log_p <- .log_pois_tie_prob(
        gamma = theta,
        lambda = prior_par
      )
    }
    if (prior == "geometric") {
      log_p <- .log_geom_tie_prob(
        gamma = theta,
        eta = prior_par
      )
    }
    # log_lhs <-
    #   
    #   log1p(theta) -
    #   log(theta) +
    #   log_p
    # 
    # log_lhs - log_target
    log_p - log_target
  }
  
  .safe_uniroot(
    f,
    c(1e-4, 1e6)
  )
}