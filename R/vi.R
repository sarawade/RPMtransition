.phase_vi_dp <- function(
    n,
    a = 1,
    b = 1,
    asymptotic = TRUE
){
  
  if(asymptotic){
    
    return(
      exp(-.euler_gamma) *
        n^(a/(a+b))
    )
  }
  
  i_vec <- seq_len(n)
  
  log_num <-
    lgamma(n + 1) -
    lgamma(n - i_vec + 1)
  
  objective <- function(alpha){
    
    log_ratio <-
      
      log_num -
      lgamma(n + alpha) +
      lgamma(n + alpha - i_vec)
    
    rhs <-
      
      (1 + a/b) *
      alpha *
      sum(
        exp(log_ratio) *
          log(i_vec)
      )
    
    n * log(n) - rhs
  }
  
  .safe_uniroot(
    objective,
    lower = 1e-8,
    upper = 1e8
  )
}