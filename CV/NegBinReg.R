
# Negative binomial regression
fit_nb_cv <- function( train ){
  require(MASS)
  MASS::glm.nb(positive~log_game+offset(log(dissected)), data=train)
}

# Prediction on test set
predict_nb_cv <- function(fit, test){
  y <- test$positive
  mu <- predict(fit, newdata=test, type="response")
  k_nb <- fit$theta
  
  # MSE
  mixMSE <- ( y-mu )^2
  
  return(list(mixMSE=mixMSE))
}




