
# Model evaluation

# Akaike Information Criterion (AIC)
aic_func <- function(loglike, k) {2*k - 2*loglike}
# Bayesian Information Criterion (BIC)
bic_func <- function(loglike, k, n) {k*log(n) - 2*loglike}

################################################################################

# MSE (fitted values weighted by classification probability)

# 3-class models
mse_mix_3g <- function(x, y, w, limit, theta, theta01, theta02, theta11){
  e0 <- exp(theta[1] + theta[2]*x + log(w))
  e1 <- 0
  e2 <- exp(theta[3] + log(w))
  p0 <- ifelse(x <= limit, 1-theta01-theta02, 1-theta11)
  p1 <- ifelse(x <= limit, theta01, theta11)
  p2 <- ifelse(x <= limit, theta02, 0)
  fit <- p0*e0 + p1*e1 + p2*e2
  return(mean((y-fit)^2))
}

# 2-class models
mse_mix_2g <- function(x, y, w, limit, theta, theta01, theta11){
  e0 <- exp(theta[1] + theta[2]*x + log(w))
  e1 <- 0
  p0 <- ifelse(x <= limit, 1-theta01, 1-theta11)
  p1 <- ifelse(x <= limit, theta01, theta11)
  fit <- p0*e0 + p1*e1
  return(mean((y-fit)^2))
}

# Zero-inflated models
mse_mix_zi <- function(fit, y){
  mu <- predict(fit, type="count")
  p <- predict(fit, type="zero")
  fitted <- (1-p)*mu
  return(mean((y-fitted)^2))
}

################################################################################

# Shannon entropy of posterior classification probabilities
shannon_entropy <- function( r0, r1, r2=NULL, norm=T ){
  if(is.null(r2)){
    prob <- cbind(r0, r1)
  }else{
    prob <- cbind(r0, r1, r2)
  }
  entropy <- -rowSums(ifelse(prob>0, prob*log(prob), 0))
  if(norm){
    entropy <- entropy/log(ncol(prob))
  }
  return(mean(entropy))
}

################################################################################


