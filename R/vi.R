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


.phase_vi_py <- function(
    n,
    sigma,
    a = 1,
    b = 1,
    asymptotic = TRUE
){
  
  # stopifnot(n >= 2, sigma >= 0, sigma < 1, a > 0, b > 0)
  
  if(asymptotic){
    
    return(
      exp(digamma(1 - sigma)) *
        n^(a/(a+b))
    )
  }
  
  i_vec <- seq_len(n)
  
  # part of log(i * E[m_i]) that does not depend on alpha
  log_const <-
    log(i_vec) +
    lchoose(n, i_vec) +
    lgamma(i_vec - sigma) -
    lgamma(1 - sigma)
  
  objective <- function(alpha){
    
    log_weight <-
      
      log_const +
      lgamma(alpha + sigma + n - i_vec) -
      lgamma(alpha + sigma) +
      lgamma(alpha + 1) -
      lgamma(alpha + n)
    
    rhs <-
      
      (1 + a/b) *
      sum(
        exp(log_weight) *
          log(i_vec)
      )
    
    n * log(n) - rhs
  }
  
  .safe_uniroot(
    objective,
    lower = -sigma + 1e-8,
    upper = 1e8
  )
}