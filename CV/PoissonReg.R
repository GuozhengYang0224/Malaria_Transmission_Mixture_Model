
# Poisson regression
fit_pois_cv <- function(train){
  glm(positive~log_game+offset(log(dissected)), data=train, family="poisson")
}

# Prediction on test set
predict_pois_cv <- function(fit, test){
  y <- test$positive
  mu <- predict(fit, newdata=test, type="response")
  
  # MSE
  mixMSE <- ( y-mu )^2
  
  return(list(mixMSE=mixMSE))
}


