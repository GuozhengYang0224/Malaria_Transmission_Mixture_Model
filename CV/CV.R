
# K-fold cross-validation
kfold_cv <- function(data, fit_fun, predict_fun, k=10, seed=123){
  set.seed(seed)
  n <- nrow(data)
  fold <- sample(rep(1:k, length.out=n))
  results <- data.frame(ID=seq_len(n), Fold=fold, observed=data$positive,
                        mixMSE=NA_real_, success=F, Group=NA_integer_)
  
  for(j in 1:k){
    train <- data[fold!=j,,drop=F]
    test <- data[fold==j,,drop=F]
    # Fit model using the training folds
    fit <- tryCatch(fit_fun(train), error=function(e) NULL)
    if(!is.null(fit)){
      for(i in which(fold==j)){
        pred <- tryCatch(predict_fun(fit, data[i,,drop=F]),
                         error=function(e) NULL)
        if(!is.null(pred)){
          # Out-of-sample MSE
          if(length(pred$mixMSE)==1 && is.finite(pred$mixMSE)){
            results$mixMSE[i] <- pred$mixMSE
            results$success[i] <- T
          }
          # Out-of-sample classification
          if(!is.null(pred$Group) && length(pred$Group)==1 &&
             !is.na(pred$Group) && pred$Group %in% 0:2){
            results$Group[i] <- as.integer(pred$Group)
          }
        }
      }
    }
    counts <- as.integer(table(factor(results$Group[fold==j], levels=0:2)))
    # Check if all observations are successfully classified
    cat("Completed folds:", j, "/", k,
        "*** Successful obs:", sum(results$success[fold==j]), "/", nrow(test),
        "*** Classified groups:", paste(counts, collapse="/"), "\n")
  }
  counts <- as.integer(table(factor(results$Group, levels=0:2)))
  output <- data.frame(Obs_Success=paste0(sum(results$success), "/", n),
                       G0=counts[1], G1=counts[2], G2=counts[3],
                       mixMSE=if(any(results$success)) mean(results$mixMSE, na.rm=T) else NA_real_)
  
  return(list(output=output, results=results, failures=results[!results$success,]))
}



