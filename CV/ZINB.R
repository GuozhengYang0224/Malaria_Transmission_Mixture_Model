
# ZINB
fit_zinb_cv <- function(train){
  require(pscl)
  pscl::zeroinfl(positive ~ log_game | 1, offset=log(dissected), dist="negbin", data=train)
}

# Prediction on test set
predict_zinb_cv <- function(fit, test){
  y <- test$positive
  mu <- predict(fit, newdata=test, type="count")
  pi1 <- predict(fit, newdata=test, type="zero")
  pi0 <- 1-pi1
  k_nb <- fit$theta
  
  # Predicted mean count
  pred_mean <- pi0*mu
  # MSE
  mixMSE <- ( y-pred_mean )^2
  
  # Posterior class membership probabilities
  prob0 <- pi0*dnbinom(y, mu=mu, size=k_nb)
  prob1 <- pi1*as.numeric(y==0)
  denom <- prob0 + prob1
  r0 <- prob0/denom
  r1 <- prob1/denom
  # Assign transmitter class
  Group <- ifelse(r0>=r1, 0L, 1L)
  
  return(list(mixMSE=mixMSE, Group=Group, r0=r0, r1=r1))
}



