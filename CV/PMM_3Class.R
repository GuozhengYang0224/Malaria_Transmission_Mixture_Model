
# 3-class PMM

# Fit using the training set
fit_pmm3_cv <- function(train, limit){
  pmm_em(x=train$log_game, y=train$positive, w=train$dissected, limit=limit,
         theta_01=.5, theta_02=.1, theta_11=.4, theta_pois=c(-4.0, 1.0, -2.0), groups=3)
}

# Predict the held-out observation
predict_pmm3_cv <- function(fit, test, limit){
  x <- test$log_game
  y <- test$positive
  w <- test$dissected
  theta <- fit$parameters_pois[,1]
  p <- fit$parameters_est$Est
  # Class-specific expected counts
  mu0 <- exp(theta[1] + theta[2]*x + log(w))
  mu2 <- exp(theta[3] + log(w))
  # Prior class membership probabilities
  pi0 <- ifelse(x <= limit, 1-p[1]-p[2], 1-p[3])
  pi1 <- ifelse(x <= limit, p[1], p[3])
  pi2 <- ifelse(x <= limit, p[2], 0)
  
  # Predicted mean count
  pred_mean <- pi0*mu0 + pi2*mu2
  # MSE
  mixMSE <- (y-pred_mean)^2
  
  # Posterior class membership probabilities
  prob0 <- pi0*dpois(y, lambda=mu0)
  prob1 <- pi1*as.numeric(y==0)
  prob2 <- pi2*dpois(y, lambda=mu2)
  denom <- prob0 + prob1 + prob2
  r0 <- prob0/denom
  r1 <- prob1/denom
  r2 <- prob2/denom
  
  # Assign transmitter class
  Group <- ifelse(x<=limit, which.max(c(r0, r1, r2))-1L, ifelse(r0>=r1, 0L, 1L))
  
  return(list(mixMSE=mixMSE, Group=Group, r0=r0, r1=r1, r2=r2))
}

