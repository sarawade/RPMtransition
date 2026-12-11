.phase_map_om <- function(n,
                          Lmax,
                          om_index = 1) {
  
  if (om_index < 1)
    stop("om_index must be >=1")
  
  if (om_index > Lmax-2)
    stop("om_index must be <= Lmax-2")
  
  k <- om_index
  
  (n-k)/(Lmax-k-1)
}