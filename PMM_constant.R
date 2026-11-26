
# Observed log-likelihood function
# x: Gametocyte density
# y: Number of infected mosquitoes
# w: Number of dissected mosquitoes
# limit: Detection limit of gametocyte density
# theta_01: Mixing probability - Non-Transmitter (below limit)
# theta_02: Mixing probability - Cryptic Transmitter (below limit)
# theta_11: Mixing probability - Non-Transmitter (above limit)
# theta_pois: Poisson regression parameters

# 3-class PMM
ll_pmm_3g <- function( x, y, w, limit, theta_01, theta_02, theta_11, theta_pois ){
  x0 <- ifelse( x==limit, 1, 0 )
  x1 <- ifelse( x>limit, 1, 0 )
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  f2 <- dpois( y, exp( theta_pois[3] + log(w) ) )
  eps_s <- 1e-12 # Avoid log(0)
  mix1 <- ( 1 - theta_01 - theta_02 )*f0 + theta_01*f1 + theta_02*f2
  mix2 <- ( 1 - theta_11 )*f0 + theta_11*f1
  mix1 <- pmax( mix1, eps_s )
  mix2 <- pmax( mix2, eps_s )
  func1 <- sum( x0 * log(mix1) )
  func2 <- sum( x1 * log(mix2) )
  return( func1 + func2 )
}

# 2-class PMM
ll_pmm_2g <- function( x, y, w, limit, theta_01, theta_11, theta_pois ){
  x0 <- ifelse( x==limit, 1, 0 )
  x1 <- ifelse( x>limit, 1, 0 )
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  eps_s <- 1e-12 # Avoid log(0)
  mix1 <- (1 - theta_01)*f0 + theta_01*f1
  mix2 <- (1 - theta_11)*f0 + theta_11*f1
  mix1 <- pmax(mix1, eps_s)
  mix2 <- pmax(mix2, eps_s)
  func1 <- sum(x0 * log(mix1))
  func2 <- sum(x1 * log(mix2))
  return( func1 + func2 )
}

################################################################################

# Posterior probability

# Regular Transmitter: 3-class PMM
r0_pmm_3g <- function( x, y, w, limit, theta_01, theta_02, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  f2 <- dpois( y, exp( theta_pois[3] + log(w) ) )
  r0 <- ifelse( x==limit, 
                (1-theta_01-theta_02)*f0 / ( (1-theta_01-theta_02)*f0 + theta_01*f1 + theta_02*f2 ),
                (1-theta_11)*f0 / ( (1-theta_11)*f0 + theta_11*f1 ) )
  return(r0)
}

# Regular Transmitter: 2-class PMM
r0_pmm_2g <- function( x, y, w, limit, theta_01, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  r0 <- ifelse( x==limit, 
                (1-theta_01)*f0 / ( (1-theta_01)*f0 + theta_01*f1 ),
                (1-theta_11)*f0 / ( (1-theta_11)*f0 + theta_11*f1 ) )
  return(r0)
}

# Non-Transmitter: 3-class PMM
r1_pmm_3g <- function( x, y, w, limit, theta_01, theta_02, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  f2 <- dpois( y, exp( theta_pois[3] + log(w) ) )
  r1 <- ifelse( x==limit, 
                theta_01*f1 / ( (1-theta_01-theta_02)*f0 + theta_01*f1 + theta_02*f2 ),
                theta_11*f1 / ( (1-theta_11)*f0 + theta_11*f1 ) )
  return(r1)
}

# Non-Transmitter: 2-class PMM
r1_pmm_2g <- function( x, y, w, limit, theta_01, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  r1 <- ifelse( x==limit, 
                theta_01*f1 / ( (1-theta_01)*f0 + theta_01*f1 ),
                theta_11*f1 / ( (1-theta_11)*f0 + theta_11*f1 ) )
  return(r1)
}

# Cryptic Transmitter: 3-class PMM
r2_pmm_3g <- function( x, y, w, limit, theta_01, theta_02, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  f2 <- dpois( y, exp( theta_pois[3] + log(w) ) )
  r2 <- ifelse( x==limit, 
                theta_02*f2 / ( (1-theta_01-theta_02)*f0 + theta_01*f1 + theta_02*f2 ),
                0 )
  return(r2)
}

################################################################################

# Identify latent classes
# r0: Posterior probability - Regular Transmitter
# r1: Posterior probability - Non-Transmitter
# r2: Posterior probability - Cryptic Transmitter

# 3-class PMM
group_3g <- function( x, limit, r0, r1, r2 ){
  group <- rep( NA, length(x) )
  group[x==limit] <- apply( cbind(r0[x==limit], r1[x==limit], r2[x==limit]), 1, which.max ) - 1
  group[x>limit] <- ifelse( r0[x>limit]>=r1[x>limit], 0, 1 )
  return(group)
}

# 2-class PMM
group_2g <- function( x, r0, r1 ){
  ifelse(r0>=r1, 0, 1)
}

################################################################################

# EM algorithm

# 3-class PMM
pmm_em_3g <- function( x, y, w, limit, theta_01, theta_02, theta_11, theta_pois, max.iter=1e+3, eps=1e-6 ){
  require(numDeriv)
  
  # Initialize model parameters
  theta_01_old <- theta_01
  theta_02_old <- theta_02
  theta_11_old <- theta_11
  theta_pois_old <- theta_pois
  
  # Initialize posterior probabilities
  # r0_old <- r0_pmm_3g( x, y, w, limit, theta_01_old, theta_02_old, theta_11_old, theta_pois_old )
  r1_old <- r1_pmm_3g( x, y, w, limit, theta_01_old, theta_02_old, theta_11_old, theta_pois_old )
  r2_old <- r2_pmm_3g( x, y, w, limit, theta_01_old, theta_02_old, theta_11_old, theta_pois_old )
  r0_old <- 1 - r1_old - r2_old
  
  # Calculate initial observed log-likelihood
  llh_old <- ll_pmm_3g( x, y, w, limit, theta_01_old, theta_02_old, theta_11_old, theta_pois_old )
  
  # Iterations
  for( i in 1:max.iter ){
    x0 <- ifelse( x==limit, 1, 0 )
    x1 <- ifelse( x>limit, 1, 0 )
    
    # Update mixing probabilities and Poisson parameters
    theta_01_new <- theta_02_new <- theta_11_new <- theta_pois_new <- c()
    theta_01_new <- sum( x0*r1_old ) / sum( x0 )
    theta_02_new <- sum( x0*r2_old ) / sum( x0 )
    theta_11_new <- sum( x1*r1_old ) / sum( x1 )
    fit_glm0 <- glm( y~x, weights=r0_old, offset=log(w), family="poisson" )
    fit_glm2 <- glm( y~1, weights=r2_old, offset=log(w), family="poisson" )
    theta_pois_new[c(1:2)] <- coef(fit_glm0)
    theta_pois_new[3] <- coef(fit_glm2)
    
    # Update posterior probabilities
    # r0_new <- r0_pmm_3g( x, y, w, limit, theta_01_new, theta_02_new, theta_11_new, theta_pois_new )
    r1_new <- r1_pmm_3g( x, y, w, limit, theta_01_new, theta_02_new, theta_11_new, theta_pois_new )
    r2_new <- r2_pmm_3g( x, y, w, limit, theta_01_new, theta_02_new, theta_11_new, theta_pois_new )
    r0_new <- 1 - r1_new - r2_new
    
    # Check convergence
    llh_new <- ll_pmm_3g( x, y, w, limit, theta_01_new, theta_02_new, theta_11_new, theta_pois_new )
    if( abs( llh_new - llh_old ) < eps ) break 
    
    # Update parameters for the next iteration
    theta_01_old <- theta_01_new
    theta_02_old <- theta_02_new
    theta_11_old <- theta_11_new
    theta_pois_old <- theta_pois_new
    r0_old <- r0_new
    r1_old <- r1_new
    r2_old <- r2_new
    llh_old <- llh_new
  }
  
  # Observed log-likelihood for Hessian calculation
  thetas <- c( theta_01_new, theta_02_new, theta_11_new, theta_pois_new )
  obs_ll <- function( thetas ){
    x0 <- ifelse( x==limit, 1, 0 )
    x1 <- ifelse( x>limit, 1, 0 )
    f0 <- dpois( y, exp( thetas[4] + thetas[5]*x + log(w) ) )
    f1 <- ifelse( y==0, 1, 0 )
    f2 <- dpois( y, exp( thetas[6] + log(w) ) )
    eps_s <- 1e-12
    mix1 <- (1 - thetas[1] - thetas[2])*f0 + thetas[1]*f1 + thetas[2]*f2
    mix2 <- (1 - thetas[3])*f0 + thetas[3]*f1
    mix1 <- pmax( mix1, eps_s )
    mix2 <- pmax( mix2, eps_s )
    func1 <- sum( x0 * log(mix1) )
    func2 <- sum( x1 * log(mix2) )
    return( func1 + func2 )
  }
  
  # Calculate standard errors (SEs) using the observed information matrix
  H <- hessian(obs_ll, thetas)
  SE <- tryCatch({sqrt(diag(solve(-H)))}, error=function(e) rep(NA, length(thetas)))
  if(any(is.na(SE))){
    obs_ll_ab <- function(theta_ab){
      th <- thetas
      th[4:5] <- theta_ab
      obs_ll(th)
    } # Fallback estimation when SEs are unavailable
    fit_ab <- optim(thetas[4:5], obs_ll_ab, control=list(fnscale=-1), hessian=T)
    H_ab <- fit_ab$hessian
    SE_ab <- sqrt(diag(solve(-H_ab)))
    SE <- rep(NA, length(thetas))
    SE[4:5] <- SE_ab
  }
  
  # Calculate Wald confidence intervals and p-values
  Lower <- thetas - qnorm(1-0.05/2)*SE
  Upper <- thetas + qnorm(1-0.05/2)*SE
  p <- 2*( 1 - pnorm( abs(thetas/SE) ) )
  
  # Organize mixing probability estimates
  Pars_est <- data.frame( Est = thetas[1:3], SE = SE[1:3], Lower = Lower[1:3], Upper = Upper[1:3] )
  Pars_est$Lower <- ifelse( Pars_est$Lower<0, 0, Pars_est$Lower)
  Pars_est$Upper <- ifelse( Pars_est$Upper>1, 1, Pars_est$Upper)
  rownames(Pars_est) <- c("pi01", "pi02", "pi11")
  
  # Organize Poisson regression estimates
  Pars_pois <- data.frame( Est = thetas[4:6], SE = SE[4:6], Lower = Lower[4:6], Upper = Upper[4:6], p = p[4:6] )
  rownames(Pars_pois) <- c("alpha", "beta", "mu")
  
  # Output
  results <- list(iter = i, parameters_est = Pars_est, parameters_pois = Pars_pois,
                  log_likelihood = llh_new, r0 = r0_new, r1 = r1_new, r2 = r2_new,
                  fit_glm0 = fit_glm0, fit_glm2 = fit_glm2)
  return(results)
}

# 2-class PMM
pmm_em_2g <- function( x, y, w, limit, theta_01, theta_11, theta_pois, max.iter=1e+3, eps=1e-6 ){
  require(numDeriv)
  
  # Initialize model parameters
  theta_01_old <- theta_01
  theta_11_old <- theta_11
  theta_pois_old <- theta_pois[1:2]
  
  # Initialize posterior probabilities
  # r0_old <- r0_pmm_2g( x, y, w, limit, theta_01_old, theta_11_old, theta_pois_old )
  r1_old <- r1_pmm_2g( x, y, w, limit, theta_01_old, theta_11_old, theta_pois_old )
  r0_old <- 1 - r1_old
  
  # Calculate initial observed log-likelihood
  llh_old <- ll_pmm_2g( x, y, w, limit, theta_01_old, theta_11_old, theta_pois_old )
  
  # Iterations
  for( i in 1:max.iter ){
    x0 <- ifelse( x==limit, 1, 0 )
    x1 <- ifelse( x>limit, 1, 0 )
    
    # Update mixing probabilities and Poisson parameters
    theta_01_new <- theta_11_new <- theta_pois_new <- c()
    theta_01_new <- sum( x0*r1_old ) / sum( x0 )
    theta_11_new <- sum( x1*r1_old ) / sum( x1 )
    fit_glm0 <- glm( y~x, weights=r0_old, offset=log(w), family="poisson" )
    theta_pois_new <- coef(fit_glm0)
    
    # Update posterior probabilities
    # r0_new <- r0_pmm_2g( x, y, w, limit, theta_01_new, theta_11_new, theta_pois_new )
    r1_new <- r1_pmm_2g( x, y, w, limit, theta_01_new, theta_11_new, theta_pois_new )
    r0_new <- 1 - r1_new
    
    # Check convergence
    llh_new <- ll_pmm_2g( x, y, w, limit, theta_01_new, theta_11_new, theta_pois_new )
    if( abs( llh_new - llh_old ) < eps ) break 
    
    # Update parameters for the next iteration
    theta_01_old <- theta_01_new
    theta_11_old <- theta_11_new
    theta_pois_old <- theta_pois_new
    r0_old <- r0_new
    r1_old <- r1_new
    llh_old <- llh_new
  }
  
  # Observed log-likelihood for Hessian calculation
  thetas <- c( theta_01_new, theta_11_new, theta_pois_new )
  obs_ll <- function( thetas ){
    x0 <- ifelse( x==limit, 1, 0 )
    x1 <- ifelse( x>limit, 1, 0 )
    f0 <- dpois( y, exp( thetas[3] + thetas[4]*x + log(w) ) )
    f1 <- ifelse( y==0, 1, 0 )
    eps_s <- 1e-12
    mix1 <- (1 - thetas[1])*f0 + thetas[1]*f1
    mix2 <- (1 - thetas[2])*f0 + thetas[2]*f1
    mix1 <- pmax( mix1, eps_s )
    mix2 <- pmax( mix2, eps_s )
    func1 <- sum( x0 * log(mix1) )
    func2 <- sum( x1 * log(mix2) )
    return( func1 + func2 )
  }
  
  # Calculate standard errors (SEs) using the observed information matrix
  H <- numDeriv::hessian( obs_ll, thetas )
  SE <- tryCatch({sqrt(diag(solve(-H)))}, error=function(e) rep(NA, length(thetas)))
  if(any(is.na(SE)) || any(is.nan(SE))){
    fit <- optim(thetas, obs_ll, control=list(fnscale=-1), hessian=T)
    H2 <- fit$hessian
    SE <- tryCatch({sqrt(diag(solve(-H2)))}, error=function(e) rep(NA, length(thetas)))}
  
  # Calculate Wald confidence intervals and p-values
  Lower <- thetas - qnorm(1-0.05/2)*SE
  Upper <- thetas + qnorm(1-0.05/2)*SE
  p <- 2*( 1 - pnorm( abs(thetas/SE) ) )
  
  # Organize mixing probability estimates
  Pars_est <- data.frame( Est = thetas[1:2], SE = SE[1:2], Lower = Lower[1:2], Upper = Upper[1:2] )
  Pars_est$Lower <- ifelse( Pars_est$Lower<0, 0, Pars_est$Lower)
  Pars_est$Upper <- ifelse( Pars_est$Upper>1, 1, Pars_est$Upper)
  rownames(Pars_est) <- c("pi01", "pi11")
  
  # Organize Poisson regression estimates
  Pars_pois <- data.frame( Est = thetas[3:4], SE = SE[3:4], Lower = Lower[3:4], Upper = Upper[3:4], p = p[3:4] )
  rownames(Pars_pois) <- c("alpha", "beta")
  
  # Output
  results <- list(iter = i, parameters_est = Pars_est, parameters_pois = Pars_pois,
                  log_likelihood = llh_new, r0 = r0_new, r1 = r1_new, 
                  fit_glm0 = fit_glm0)
  return(results)
}

################################################################################

# Unified interface
pmm_em <- function( x, y, w, limit, theta_01, theta_02=NULL, theta_11, theta_pois, groups, max.iter=1e+3, eps=1e-6 ){
  if( groups==3 ){
    if( is.null(theta_02) ) stop( "theta_02 is required for the 3-class PMM" )
    pmm_em_3g( x, y, w, limit, theta_01, theta_02, theta_11, theta_pois, max.iter, eps )
  }else if( groups==2 ){
    pmm_em_2g( x, y, w, limit, theta_01, theta_11, theta_pois, max.iter, eps )
  }else{
    stop( "Unsupported number of groups" )
  }
}

