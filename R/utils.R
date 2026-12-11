###############################################################################
# Utilities
###############################################################################

.euler_gamma <- -digamma(1)

.rising_factorial <- function(x, n) {
  gamma(x + n) / gamma(x)
}

.log_rising_factorial <- function(x, n) {
  lgamma(x + n) - lgamma(x)
}

.safe_uniroot <- function(f,
                          interval,
                          ...) {
  
  out <- try(
    uniroot(
      f,
      interval,
      ...
    ),
    silent = TRUE
  )
  
  if (inherits(out, "try-error")) {
    return(NA_real_)
  }
  
  out$root
}