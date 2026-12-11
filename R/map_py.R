.phase_map_py <- function(n,
                          sigma,
                          L = n,
                          asymptotic = TRUE) {
  
  if (L == n && asymptotic) {
    
    sigma_n <- 1 - 2*log(n)/n
    
    if (sigma > sigma_n)
      return(0)
    
    if (sigma == 0)
      return(n/exp(1))
    
    if (sigma >= 1)
      return(0)
    
    f <- function(c) {
      
      (c+1)*log(c+1) -
        c*log(c) -
        log(1/sigma)
    }
    
    c_sigma <- uniroot(
      f,
      c(1e-10,1e6)
    )$root
    
    return(c_sigma*n/exp(1))
  }
  
  root_fun <- function(alpha){
    
    exp( log(alpha) + lgamma(n-sigma) - lgamma(n-L+1-sigma) - sum(log(alpha + (0:(L-1))*sigma))) - 1
  }
  
  r <- .safe_uniroot(
    root_fun,
    c(1e-12,1e8)
  )
  
  if (is.na(r))
    return(0)
  
  r
}