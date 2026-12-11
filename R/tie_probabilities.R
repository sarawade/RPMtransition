###############################################################################
# Tie probabilities
###############################################################################

.tie_prob_dp <- function(alpha) {
  1/(1 + alpha)
}

.tie_prob_py <- function(alpha,
                         sigma) {
  
  (1-sigma)/(1+alpha)
}

.tie_prob_om <- function(gamma,
                         Lmax) {
  
  (gamma + 1)/(gamma*Lmax + 1)
}