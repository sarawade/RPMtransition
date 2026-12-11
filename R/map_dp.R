.phase_map_dp <- function(n,
                          L = n,
                          asymptotic = TRUE) {
  
  if (L == n && asymptotic) {
    return(n/exp(1))
  }
  
  exp((lgamma(n)  - lgamma(n-L+1))*(1/(L-1)))
}