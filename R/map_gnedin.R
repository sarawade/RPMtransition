.log_gnedin_boundary <- function(tau, n) {
  
  log(n) +
    .log_rising_factorial(
      tau,
      n - 1
    ) -
    .log_rising_factorial(
      1 - tau,
      n - 1
    )
}

.log_gnedin_pmf <- function(L, tau) {
  
  log(tau) +
    lgamma(L - tau) -
    lgamma(1 - tau) -
    lgamma(L + 1)
}

.gnedin_pmf <- function(L, tau) {
  
  exp(
    .log_gnedin_pmf(L, tau)
  )
}



.phase_map_gnedin <- function(n) {
  
  uniroot(
    
    function(tau)
      .log_gnedin_boundary(
        tau,
        n
      ),
    
    c(
      1e-10,
      1 - 1e-10
    )
    
  )$root
}