.phase_vilb_dp <- function(
    n,a=1,b=1,
    asymptotic=TRUE
){
  
  if(asymptotic){
    
    return(
      n^(a/(a+b))
    )
  }
  
  (n-n^(b/(a+b)))/
    (n^(b/(a+b))-1)
}

.phase_vilb_py <- function(
    n,sigma,
    a=1,b=1,
    asymptotic=TRUE
){
  
  if(asymptotic){
    
    return(
      (1-sigma)*
        n^(a/(a+b))
    )
  }
  
  (1-sigma)*(n-1)/
    (n^(b/(a+b))-1)-1
}

.phase_vilb_om <- function(
    n,
    Lmax,
    a=1,
    b=1
){
  
  c_n <-
    
    (n^(b/(a+b))-1)/
    (n-1)
  
  (1-c_n)/
    (Lmax*c_n-1)
}

.phase_vilb_gnedin <- function(n, a=1, b=1){
  
  c_n <-(n^(b/(a+b))-1)/(n-1)
  
  if(c_n >= 2) return(1)
  
  c_n/(2-c_n)
}


.phase_vilb_mfm <- function(
    n,
    prior,
    prior_par,
    a=1,
    b=1,
    truncation=10000
){
  
  target <-
    
    (n^(b/(a+b))-1)/
    (n-1)
  
  log_target <- log(target)
  
  f <- function(theta){
    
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
      
    log_p - log_target
  }
  
  .safe_uniroot(
    f,
    c(1e-4,1e6)
  )
}
