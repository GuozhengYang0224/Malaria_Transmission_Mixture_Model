
# Observed log-likelihood function
# x: Gametocyte density
# z0: Covariate matrix for classification (below limit)
# z1: Covariate matrix for classification (above limit)
# y: Number of infected mosquitoes
# w: Number of dissected mosquitoes
# limit: Detection limit of gametocyte density
# theta_01: Logistic regression coefs - Non-Transmitter (below limit)
# theta_02: Logistic regression coefs - Cryptic Transmitter (below limit)
# theta_11: Logistic regression coefs - Non-Transmitter (above limit)
# theta_pois: Poisson regression parameters

# 3-class PMM
ll_pmmc_3g <- function( x, z0, z1, y, w, limit, theta_01, theta_02, theta_11, theta_pois ){ 
  x0 <- ifelse( x==limit, 1, 0 )
  x1 <- ifelse( x>limit, 1, 0 )
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  f2 <- dpois( y, exp( theta_pois[3] + log(w) ) )
  # pi00 <- 1 / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi01 <- exp( z0 %*% theta_01 ) / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi02 <- exp( z0 %*% theta_02 ) / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi00 <- 1 - pi01 - pi02
  # pi10 <- 1 / ( 1 + exp( z1 %*% theta_11 ) )
  pi11 <- exp( z1 %*% theta_11 ) / ( 1 + exp( z1 %*% theta_11 ) ) 
  pi10 <- 1 - pi11
  eps_s <- 1e-12 # Avoid log(0)
  mix1 <- pi00*f0 + pi01*f1 + pi02*f2
  mix2 <- pi10*f0 + pi11*f1
  mix1 <- pmax(mix1, eps_s)
  mix2 <- pmax(mix2, eps_s)
  func1 <- sum(x0 * log(mix1))
  func2 <- sum(x1 * log(mix2))
  return( func1 + func2 )
}

# 2-class PMM
ll_pmmc_2g <- function( x, z0, z1, y, w, limit, theta_01, theta_11, theta_pois ){
  x0 <- ifelse( x==limit, 1, 0 )
  x1 <- ifelse( x>limit, 1, 0 )
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  # pi00 <- 1 / ( 1 + exp( z0 %*% theta_01 ) )
  pi01 <- exp( z0 %*% theta_01 ) / ( 1 + exp( z0 %*% theta_01 ) )
  pi00 <- 1 - pi01
  # pi10 <- 1 / ( 1 + exp( z1 %*% theta_11 ) )
  pi11 <- exp( z1 %*% theta_11 ) / ( 1 + exp( z1 %*% theta_11 ) ) 
  pi10 <- 1 - pi11
  eps_s <- 1e-12 # Avoid log(0)
  mix1 <- pi00*f0 + pi01*f1
  mix2 <- pi10*f0 + pi11*f1
  mix1 <- pmax(mix1, eps_s)
  mix2 <- pmax(mix2, eps_s)
  func1 <- sum(x0 * log(mix1))
  func2 <- sum(x1 * log(mix2))
  return( func1 + func2 )
}

################################################################################

# Posterior probability

# Regular Transmitter: 3-class PMM
r0_pmmc_3g <- function( x, z0, z1, y, w, limit, theta_01, theta_02, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  f2 <- dpois( y, exp( theta_pois[3] + log(w) ) )
  # pi00 <- 1 / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi01 <- exp( z0 %*% theta_01 ) / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi02 <- exp( z0 %*% theta_02 ) / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi00 <- 1 - pi01 - pi02
  # pi10 <- 1 / ( 1 + exp( z1 %*% theta_11 ) )
  pi11 <- exp( z1 %*% theta_11 ) / ( 1 + exp( z1 %*% theta_11 ) )
  pi10 <- 1 - pi11
  r0 <- ifelse( x==limit, 
                pi00*f0 / ( pi00*f0 + pi01*f1 + pi02*f2 ),
                pi10*f0 / ( pi10*f0 + pi11*f1 ) )
  return(r0)
}

# Regular Transmitter: 2-class PMM
r0_pmmc_2g <- function( x, z0, z1, y, w, limit, theta_01, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  # pi00 <- 1 / ( 1 + exp( z0 %*% theta_01 ) )
  pi01 <- exp( z0 %*% theta_01 ) / ( 1 + exp( z0 %*% theta_01 ) )
  pi00 <- 1 - pi01
  # pi10 <- 1 / ( 1 + exp( z1 %*% theta_11 ) )
  pi11 <- exp( z1 %*% theta_11 ) / ( 1 + exp( z1 %*% theta_11 ) )
  pi10 <- 1 - pi11
  r0 <- ifelse( x==limit, 
                pi00*f0 / ( pi00*f0 + pi01*f1 ),
                pi10*f0 / ( pi10*f0 + pi11*f1 ) )
  return(r0)
}

# Non-Transmitter: 3-class PMM
r1_pmmc_3g <- function( x, z0, z1, y, w, limit, theta_01, theta_02, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  f2 <- dpois( y, exp( theta_pois[3] + log(w) ) )
  # pi00 <- 1 / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi01 <- exp( z0 %*% theta_01 ) / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi02 <- exp( z0 %*% theta_02 ) / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi00 <- 1 - pi01 - pi02
  # pi10 <- 1 / ( 1 + exp( z1 %*% theta_11 ) )
  pi11 <- exp( z1 %*% theta_11 ) / ( 1 + exp( z1 %*% theta_11 ) )
  pi10 <- 1 - pi11
  r1 <- ifelse( x==limit, 
                pi01*f1 / ( pi00*f0 + pi01*f1 + pi02*f2 ),
                pi11*f1 / ( pi10*f0 + pi11*f1 ) )
  return(r1)
}

# Non-Transmitter: 2-class PMM
r1_pmmc_2g <- function( x, z0, z1, y, w, limit, theta_01, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  # pi00 <- 1 / ( 1 + exp( z0 %*% theta_01 ) )
  pi01 <- exp( z0 %*% theta_01 ) / ( 1 + exp( z0 %*% theta_01 ) )
  pi00 <- 1 - pi01
  # pi10 <- 1 / ( 1 + exp( z1 %*% theta_11 ) )
  pi11 <- exp( z1 %*% theta_11 ) / ( 1 + exp( z1 %*% theta_11 ) )
  pi10 <- 1 - pi11
  r1 <- ifelse( x==limit, 
                pi01*f1 / ( pi00*f0 + pi01*f1 ),
                pi11*f1 / ( pi10*f0 + pi11*f1 ) )
  return(r1)
}

# Cryptic Transmitter: 3-class PMM
r2_pmmc_3g <- function( x, z0, y, w, limit, theta_01, theta_02, theta_11, theta_pois ){
  f0 <- dpois( y, exp( theta_pois[1] + theta_pois[2]*x + log(w) ) )
  f1 <- ifelse( y==0, 1, 0 )
  f2 <- dpois( y, exp( theta_pois[3] + log(w) ) )
  # pi00 <- 1 / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi01 <- exp( z0 %*% theta_01 ) / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi02 <- exp( z0 %*% theta_02 ) / ( 1 + exp( z0 %*% theta_01 ) + exp( z0 %*% theta_02 ) )
  pi00 <- 1 - pi01 - pi02
  r2 <- ifelse( x==limit, 
                pi02*f2 / ( pi00*f0 + pi01*f1 + pi02*f2 ),
                0 )
  return(r2)
}

################################################################################

# Iteratively reweighted least squares (IRLS) for logistic regression
# X: Covariate matrix
# Y: Response matrix (Classification probabilities)
# beta0: Initial coefficients

# Multinomial logistic regression
mlogit_irls <- function( X, Y, beta0, max.iter=1e+3, eps=1e-6 ){
  Y <- as.matrix( Y )
  X <- as.matrix( X )
  K <- ncol(Y) + 1
  z <- diag( K-1 ) %x% X
  Y_td <- matrix( Y, nc=1 )
  beta_old <- beta0
  
  # Newton-Raphson iterations
  for( i in 1:max.iter ){
    
    # Predicted class probabilities
    f <- X %*% matrix( beta_old, nc=K-1 )
    prob <- exp(f) / ( 1 + rowSums(exp(f)) )
    P_td <- matrix( prob, nc=1 )
    
    # Hessian matrix
    H_list <- vector( 'list', nrow(X) )
    for( h in 1:nrow(X) ){
      ph <- matrix(prob[h, ], ncol=1)
      xh <- matrix(X[h, ], ncol=1)
      H_list[[h]] <- ( diag(as.vector(ph)) - ph %*% t(ph) ) %x% ( xh %*% t(xh) )
    }
    H <- -Reduce( '+', H_list )
    H_inv <- solve( H )
    
    # Update regression coefficients
    beta_new <- beta_old - H_inv %*% t(z) %*% ( Y_td - P_td )
    
    # Check convergence
    if ( max( abs( beta_new - beta_old ) ) <= eps) {
      return( beta_new )
    }
    beta_old <- beta_new
  }
}

# Logistic regression
logit_irls <- function( X, Y, beta0, max.iter=1e+3, eps=1e-6 ){
  Y <- as.matrix( Y )
  X <- as.matrix( X )
  beta_old <- beta0
  
  # Newton-Raphson iterations
  for( i in 1:max.iter ){
    
    # Predicted class probabilities
    f <- X %*% matrix( beta_old, nc=1 )
    prob <- as.vector( plogis(f) )
    
    # Gradient and Hessian
    W <- diag(  as.vector( prob*(1-prob) ) )
    der_1 <- t(X) %*% ( Y - prob )
    der_2 <- -t(X) %*% W %*% X
    
    # Update regression coefficients
    beta_new <- beta_old - solve(der_2) %*% der_1
    
    # Check convergence
    if ( max( abs( beta_new - beta_old ) ) <= eps) {
      return( beta_new )
    }
    beta_old <- beta_new
  }
}

################################################################################

# EM algorithm

# 3-class PMM
pmmc_em_3g <- function( x, z0, z1, y, w, limit, theta_01, theta_02, theta_11, theta_pois, max.iter=1e+3, eps=1e-6 ){
  require(numDeriv)
  
  # Initialize model parameters
  theta_01_old <- theta_01
  theta_02_old <- theta_02
  theta_11_old <- theta_11
  theta_pois_old <- theta_pois
  
  # Initialize posterior probabilities
  # r0_old <- r0_pmmc_3g( x, z0, z1, y, w, limit, theta_01_old, theta_02_old, theta_11_old, theta_pois_old )
  r1_old <- r1_pmmc_3g( x, z0, z1, y, w, limit, theta_01_old, theta_02_old, theta_11_old, theta_pois_old )
  r2_old <- r2_pmmc_3g( x, z0, y, w, limit, theta_01_old, theta_02_old, theta_11_old, theta_pois_old )
  r0_old <- 1 - r1_old - r2_old
  
  # Calculate initial observed log-likelihood
  llh_old <- ll_pmmc_3g( x, z0, z1, y, w, limit, theta_01_old, theta_02_old, theta_11_old, theta_pois_old )
  
  # Iterations
  for( i in 1:max.iter ){
    theta_01_new <- theta_02_new <- theta_11_new <- theta_pois_new <- c()
    ml <- mlogit_irls( X=z0[x==limit,,drop=F], Y=cbind(r1_old, r2_old)[x==limit,,drop=F], beta0=c(theta_01_old, theta_02_old) )
    
    # Update multinomial logistic and Poisson regression coefficients
    theta_01_new <- ml[1:(length(ml)/2)]
    theta_02_new <- ml[(length(ml)/2+1):length(ml)]
    theta_11_new <- logit_irls( X=z1[x>limit,,drop=F], Y=r1_old[x>limit], beta0=theta_11_old )
    fit_glm0 <- glm( y~x, weights=r0_old, offset=log(w), family="poisson" )
    fit_glm2 <- glm( y~1, weights=r2_old, offset=log(w), family="poisson" )
    theta_pois_new[c(1:2)] <- coef(fit_glm0)
    theta_pois_new[3] <- coef(fit_glm2)
    
    # Update posterior probabilities
    # r0_new <- r0_pmmc_3g( x, z0, z1, y, w, limit, theta_01_new, theta_02_new, theta_11_new, theta_pois_new )
    r1_new <- r1_pmmc_3g( x, z0, z1, y, w, limit, theta_01_new, theta_02_new, theta_11_new, theta_pois_new )
    r2_new <- r2_pmmc_3g( x, z0, y, w, limit, theta_01_new, theta_02_new, theta_11_new, theta_pois_new )
    r0_new <- 1 - r1_new - r2_new
    
    # Check convergence
    llh_new <- ll_pmmc_3g( x, z0, z1, y, w, limit, theta_01_new, theta_02_new, theta_11_new, theta_pois_new )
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
    f0 <- dpois( y, exp( thetas[length(thetas)-2] + thetas[length(thetas)-1]*x + log(w) ) )
    f1 <- ifelse( y==0, 1, 0 )
    f2 <- dpois( y, exp( thetas[length(thetas)] + log(w) ) )
    pi00 <- 1 / ( 1 + exp( z0 %*% thetas[1:ncol(z0)] ) + exp( z0 %*% thetas[(ncol(z0)+1):(ncol(z0)*2)] ) )
    pi01 <- exp( z0 %*% thetas[1:ncol(z0)] ) / ( 1 + exp( z0 %*% thetas[1:ncol(z0)] ) + exp( z0 %*% thetas[(ncol(z0)+1):(ncol(z0)*2)] ) )
    pi02 <- exp( z0 %*% thetas[(ncol(z0)+1):(ncol(z0)*2)] ) / ( 1 + exp( z0 %*% thetas[1:ncol(z0)] ) + exp( z0 %*% thetas[(ncol(z0)+1):(ncol(z0)*2)] ) )
    pi10 <- 1 / ( 1 + exp( z1 %*% thetas[(ncol(z0)*2+1):(ncol(z0)*2+ncol(z1))] ) )
    pi11 <- exp( z1 %*% thetas[(ncol(z0)*2+1):(ncol(z0)*2+ncol(z1))] ) / ( 1 + exp( z1 %*% thetas[(ncol(z0)*2+1):(ncol(z0)*2+ncol(z1))] ) ) 
    eps_s <- 1e-12
    mix1 <- pi00*f0 + pi01*f1 + pi02*f2
    mix2 <- pi10*f0 + pi11*f1
    mix1 <- pmax(mix1, eps_s)
    mix2 <- pmax(mix2, eps_s)
    func1 <- sum(x0 * log(mix1))
    func2 <- sum(x1 * log(mix2))
    return( func1 + func2 )
  }
  
  # Calculate standard errors (SEs) using the observed information matrix
  H <- numDeriv::hessian( obs_ll, thetas )
  SE <- sqrt( diag( solve( -H ) ) )
  
  # Calculate Wald confidence intervals and p-values
  Lower <- thetas - qnorm(1-0.05/2)*SE
  Upper <- thetas + qnorm(1-0.05/2)*SE
  p <- 2*( 1 - pnorm( abs(thetas/SE) ) )
  len <- length(thetas)
  idx_pois <- (len - 2):len
  idx_logit <- setdiff(1:len, idx_pois)
  OR <- exp( thetas[idx_logit] )
  OR_SE <- OR*SE[idx_logit]
  OR_lower <- OR*exp( -qnorm(1-0.05/2)*SE[idx_logit] )
  OR_upper <- OR*exp( qnorm(1-0.05/2)*SE[idx_logit] )
  
  # Organize logistic regression coefficients and odds ratios
  Pars_est <- data.frame( Est = thetas[idx_logit], SE = SE[idx_logit], Lower = Lower[idx_logit], Upper = Upper[idx_logit], p = p[idx_logit])
  rownames(Pars_est) <- c(paste0("eta01", 0:(ncol(z0)-1)), 
                          paste0("eta02", 0:(ncol(z0)-1)), 
                          paste0("eta11", 0:(ncol(z1)-1)))
  Pars_OR <- data.frame( OR = OR, OR_SE = OR_SE, OR_lower = OR_lower, OR_upper = OR_upper, p = p[idx_logit] )
  rownames(Pars_OR) <- c(paste0("eta01", 0:(ncol(z0)-1)), 
                         paste0("eta02", 0:(ncol(z0)-1)), 
                         paste0("eta11", 0:(ncol(z1)-1)))
  
  # Organize Poisson regression estimates
  Pars_pois <- data.frame( Est = thetas[idx_pois], SE = SE[idx_pois], Lower = Lower[idx_pois], Upper = Upper[idx_pois], p = p[idx_pois] )
  rownames(Pars_pois) <- c("alpha", "beta", "mu")
  
  # Output
  results <- list(iter = i,parameters_est = Pars_est, parameters_OR = Pars_OR, parameters_pois = Pars_pois,
                  log_likelihood = llh_new, r0 = r0_new, r1 = r1_new, r2 = r2_new, 
                  fit_glm0 = fit_glm0, fit_glm2 = fit_glm2)
  return(results)
}

# 2-class PMM
pmmc_em_2g <- function( x, z0, z1, y, w, limit, theta_01, theta_11, theta_pois, max.iter=1e+3, eps=1e-6 ){
  require(numDeriv)
  
  # Initialize model parameters
  theta_01_old <- theta_01
  theta_11_old <- theta_11
  theta_pois_old <- theta_pois[1:2]
  
  # Initialize posterior probabilities
  # r0_old <- r0_pmmc_2g( x, z0, z1, y, w, limit, theta_01_old, theta_11_old, theta_pois_old )
  r1_old <- r1_pmmc_2g( x, z0, z1, y, w, limit, theta_01_old, theta_11_old, theta_pois_old )
  r0_old <- 1 - r1_old
  
  # Calculate initial observed log-likelihood
  llh_old <- ll_pmmc_2g( x, z0, z1, y, w, limit, theta_01_old, theta_11_old, theta_pois_old )
  
  # Iterations
  for( i in 1:max.iter ){
    
    # Update logistic and Poisson regression coefficients
    theta_01_new <- theta_11_new <- theta_pois_new <- c()
    theta_01_new <- logit_irls( X=z0[x==limit,,drop=F], Y=r1_old[x==limit], beta0=theta_01_old )
    theta_11_new <- logit_irls( X=z1[x>limit,,drop=F], Y=r1_old[x>limit], beta0=theta_11_old )
    fit_glm0 <- glm( y~x, weights=r0_old, offset=log(w), family="poisson" )
    theta_pois_new <- coef(fit_glm0)
    
    # Update posterior probabilities
    # r0_new <- r0_pmmc_2g( x, z0, z1, y, w, limit, theta_01_new, theta_11_new, theta_pois_new )
    r1_new <- r1_pmmc_2g( x, z0, z1, y, w, limit, theta_01_new, theta_11_new, theta_pois_new )
    r0_new <- 1 - r1_new
    
    # Check convergence
    llh_new <- ll_pmmc_2g( x, z0, z1, y, w, limit, theta_01_new, theta_11_new, theta_pois_new )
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
    f0 <- dpois( y, exp( thetas[length(thetas)-1] + thetas[length(thetas)]*x + log(w) ) )
    f1 <- ifelse( y==0, 1, 0 )
    pi00 <- 1 / ( 1 + exp( z0 %*% thetas[1:ncol(z0)] ) )
    pi01 <- exp( z0 %*% thetas[1:ncol(z0)] ) / ( 1 + exp( z0 %*% thetas[1:ncol(z0)] ) )
    pi10 <- 1 / ( 1 + exp( z1 %*% thetas[(ncol(z0)+1):(ncol(z0)+ncol(z1))] ) )
    pi11 <- exp( z1 %*% thetas[(ncol(z0)+1):(ncol(z0)+ncol(z1))] ) / ( 1 + exp( z1 %*% thetas[(ncol(z0)+1):(ncol(z0)+ncol(z1))] ) ) 
    eps_s <- 1e-12
    mix1 <- pi00*f0 + pi01*f1
    mix2 <- pi10*f0 + pi11*f1
    mix1 <- pmax(mix1, eps_s)
    mix2 <- pmax(mix2, eps_s)
    func1 <- sum(x0 * log(mix1))
    func2 <- sum(x1 * log(mix2))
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
  len <- length(thetas)
  idx_pois <- (len - 1):len
  idx_logit <- setdiff(1:len, idx_pois)
  OR <- exp( thetas[idx_logit] )
  OR_SE <- OR*SE[idx_logit]
  OR_lower <- OR*exp( -qnorm(1-0.05/2)*SE[idx_logit] )
  OR_upper <- OR*exp( qnorm(1-0.05/2)*SE[idx_logit] )
  
  # Organize logistic regression coefficients and odds ratios
  Pars_est <- data.frame( Est = thetas[idx_logit], SE = SE[idx_logit], Lower = Lower[idx_logit], Upper = Upper[idx_logit], p = p[idx_logit])
  rownames(Pars_est) <- c(paste0("eta01", 0:(ncol(z0)-1)), 
                          paste0("eta11", 0:(ncol(z1)-1)))
  Pars_OR <- data.frame( OR = OR, OR_SE = OR_SE, OR_lower = OR_lower, OR_upper = OR_upper, p = p[idx_logit])
  rownames(Pars_OR) <- c(paste0("eta01", 0:(ncol(z0)-1)), 
                         paste0("eta11", 0:(ncol(z1)-1)))
  
  # Organize Poisson regression estimates
  Pars_pois <- data.frame( Est = thetas[idx_pois], SE = SE[idx_pois], Lower = Lower[idx_pois], Upper = Upper[idx_pois], p = p[idx_pois] )
  rownames(Pars_pois) <- c("alpha", "beta")
  
  # Output
  results <- list(iter = i, parameters_est = Pars_est, parameters_OR = Pars_OR, parameters_pois = Pars_pois,
                  log_likelihood = llh_new, r0 = r0_new, r1 = r1_new, 
                  fit_glm0 = fit_glm0)
  return(results)
}

################################################################################

# Unified interface
pmmc_em <- function( x, z0, z1, y, w, limit, theta_01, theta_02=NULL, theta_11, theta_pois, groups, max.iter=1e+3, eps=1e-6 ){
  if( groups==3 ){
    if( is.null(theta_02) ) stop( "theta_02 is required for the 3-class PMM" )
    pmmc_em_3g( x, z0, z1, y, w, limit, theta_01, theta_02, theta_11, theta_pois, max.iter, eps )
  }else if( groups==2 ){
    pmmc_em_2g( x, z0, z1, y, w, limit, theta_01, theta_11, theta_pois, max.iter, eps )
  }else{
    stop("Unsupported number of groups")
  }
}


