
rm(list=ls())

source("PMM_constant.R")
source("PMM_covariate.R")
source("NBMM_constant.R")
source("NBMM_covariate.R")
source("Model Evaluation/Model_evaluation.R")
source("CV/CV.R")
source("CV/PoissonReg.R")
source("CV/NegBinReg.R")
source("CV/ZIP.R")
source("CV/ZINB.R")
source("CV/PMM_3Class.R")
source("CV/PMM_2Class.R")
source("CV/NBMM_3Class.R")
source("CV/NBMM_2Class.R")

library(tidyverse)
library(ggplot2)
library(pscl)
library(MASS)

data <- read.csv( "Data/Uganda.csv" )
head(data)
nrow(data) # 125

# Transform the gametocyte density to make it start from 0
limit <- 0.1
data$log_game <- ifelse( data$gametocyte<=limit, log(limit,10), log(data$gametocyte,10) )
nrow(data)

# Drop obs missing gametocyte density
data <- data[which(!is.na(data$gametocyte)),]
nrow(data) # 125

################################################################################

# Poisson regression
pr <- glm( positive ~ log_game, offset=log(dissected), family="poisson", data=data )

# Zero-inflated Poisson regression
zip <- zeroinfl(positive ~ log_game | 1, offset=log(dissected), dist="poisson", data=data)

# Negative binomial regression
nb <- glm.nb(positive ~ log_game + offset(log(dissected)), data=data, control=glm.control(maxit=20000, epsilon=1e-6))

# Zero-inflated negative binomial regression
zinb <- zeroinfl(positive ~ log_game | 1, offset=log(dissected), dist="negbin", data=data)

################################################################################

# PMM with constant probabilities: three groups
fit_pmm_3g <- pmm_em( x=data$log_game, y=data$positive, w=data$dissected, 
                      limit=log(limit, 10), 
                      theta_01=0.5, theta_02=0.1, theta_11=0.4, theta_pois=c(-4.0, 1.0, -2.0),
                      groups=3 )
fit_pmm_3g$parameters_est
fit_pmm_3g$parameters_pois

data$pmm_g3 <- group_3g( data$log_game, limit=log(limit, 10), fit_pmm_3g$r0, fit_pmm_3g$r1, fit_pmm_3g$r2 )

################################################################################

# PMM with constant probabilities: two groups
fit_pmm_2g <- pmm_em( x=data$log_game, y=data$positive, w=data$dissected, 
                      limit=log(limit, 10),
                      theta_01=0.5, theta_11=0.4, theta_pois=c(-4.0, 1.0, -2.0),
                      groups=2 )
fit_pmm_2g$parameters_est
fit_pmm_2g$parameters_pois

data$pmm_g2 <- group_2g( data$log_game, fit_pmm_2g$r0, fit_pmm_2g$r1 )

################################################################################

# NBMM with constant probabilities: three groups
fit_nbmm_3g <- nbmm_em( x=data$log_game, y=data$positive, w=data$dissected, 
                        limit=log(limit, 10), k_nb=1,
                        theta_01=0.8, theta_02=0.05, theta_11=0.4, theta_nb=c(-4.0, 1.0, -2.0),
                        groups=3 )
fit_nbmm_3g$parameters_est
fit_nbmm_3g$parameters_nb
fit_nbmm_3g$parameters_disp

data$nbmm_g3 <- group_3g( data$log_game, limit=log(limit, 10), fit_nbmm_3g$r0, fit_nbmm_3g$r1, fit_nbmm_3g$r2 )

################################################################################

# NBMM with constant probabilities: two groups
fit_nbmm_2g <- nbmm_em( x=data$log_game, y=data$positive, w=data$dissected, 
                        limit=log(limit, 10), k_nb=1,
                        theta_01=0.8, theta_02=0.05, theta_11=0.8, theta_nb=c(-4.0, 1.0, -2.0),
                        groups=2 )
fit_nbmm_2g$parameters_est
fit_nbmm_2g$parameters_nb
fit_nbmm_2g$parameters_disp

data$nbmm_g2 <- group_2g( data$log_game, fit_nbmm_2g$r0, fit_nbmm_2g$r1 )

################################################################################

# An empty data frame to store Model Evaluation
fit_df <- as.data.frame(matrix(NA, nc=7, nr=8))
rownames(fit_df) <- c("Pois", "ZIP", "PMM3", "PMM2", "NegBin", "ZINB", "NBMM3", "NBMM2")
colnames(fit_df) <- c("AIC", "BIC", "mixMSE", "Entropy", "G0", "G1", "G2")

# Poisson regression
fit_df["Pois", "AIC"] <- AIC(pr)
fit_df["Pois", "BIC"] <- BIC(pr)
fit_df["Pois", "mixMSE"] <- mean((data$positive-predict(pr, type="response"))^2)

# Zero-inflated Poisson regression
fit_df["ZIP", "AIC"] <- AIC(zip)
fit_df["ZIP", "BIC"] <- BIC(zip)
fit_df["ZIP", "mixMSE"]  <- mse_mix_zi( zip, data$positive )
mu_zip <- predict(zip, type="count")
p_zip <- predict(zip, type="zero")
r1_zip <- ifelse(data$positive==0, p_zip/(p_zip+(1-p_zip)*dpois(0,lambda=mu_zip)),0)
fit_df["ZIP", "Entropy"] <- shannon_entropy(1-r1_zip, r1_zip)
data$zip_g <- ifelse(r1_zip > 0.5, 1, 0)
fit_df["ZIP", c("G0","G1","G2")] <- c(sum(data$zip_g==0), sum(data$zip_g==1), 0)

# Negative binomial regression
fit_df["NegBin", "AIC"] <- AIC(nb)
fit_df["NegBin", "BIC"] <- BIC(nb)
fit_df["NegBin", "mixMSE"] <- mean((data$positive-predict(nb, type="response"))^2)

# Zero-inflated negative binomial regression
fit_df["ZINB", "AIC"] <- AIC(zinb)
fit_df["ZINB", "BIC"] <- BIC(zinb)
fit_df["ZINB", "mixMSE"]  <- mse_mix_zi( zinb, data$positive )
mu_zinb <- predict(zinb, type="count")
p_zinb <- predict(zinb, type="zero")
r1_zinb <- ifelse(data$positive==0, p_zinb/(p_zinb+(1-p_zinb)*dnbinom(0, mu=mu_zinb, size=zinb$theta)), 0)
fit_df["ZINB", "Entropy"] <- shannon_entropy(1-r1_zinb, r1_zinb)
fit_df["ZINB", c("G0","G1","G2")] <- c(sum(r1_zinb<=.5), sum(r1_zinb>.5), 0)

# 3-class PMM 
fit_df["PMM3", "AIC"] <- aic_func( fit_pmm_3g$log_likelihood, 6 )
fit_df["PMM3", "BIC"] <- bic_func( fit_pmm_3g$log_likelihood, 6, nrow(data) )
fit_df["PMM3", "mixMSE"] <- mse_mix_3g(data$log_game, data$positive, data$dissected,
                                       theta = fit_pmm_3g$parameters_pois[,1],
                                       theta01 = fit_pmm_3g$parameters_est$Est[1],
                                       theta02 = fit_pmm_3g$parameters_est$Est[2],
                                       theta11 = fit_pmm_3g$parameters_est$Est[3],
                                       limit = log(limit, 10))
fit_df["PMM3", "Entropy"] <- shannon_entropy(fit_pmm_3g$r0, fit_pmm_3g$r1, fit_pmm_3g$r2)
fit_df["PMM3", c("G0","G1","G2")] <- as.integer(table(factor(data$pmm_g3, levels=0:2)))

# 2-class PMM
fit_df["PMM2", "AIC"] <- aic_func( fit_pmm_2g$log_likelihood, 4 )
fit_df["PMM2", "BIC"] <- bic_func( fit_pmm_2g$log_likelihood, 4, nrow(data) )
fit_df["PMM2", "mixMSE"] <- mse_mix_2g(data$log_game, data$positive, data$dissected,
                                       theta = fit_pmm_2g$parameters_pois[,1],
                                       theta01 = fit_pmm_2g$parameters_est$Est[1],
                                       theta11 = fit_pmm_2g$parameters_est$Est[2],
                                       limit = log(limit, 10))
fit_df["PMM2", "Entropy"] <- shannon_entropy(fit_pmm_2g$r0, fit_pmm_2g$r1)
fit_df["PMM2", c("G0","G1","G2")] <- c(as.integer(table(factor(data$pmm_g2, levels=0:1))), 0)

# 3-class NBMM
fit_df["NBMM3", "AIC"] <- aic_func( fit_nbmm_3g$log_likelihood, 7 )
fit_df["NBMM3", "BIC"] <- bic_func( fit_nbmm_3g$log_likelihood, 7, nrow(data) )
fit_df["NBMM3", "mixMSE"] <- mse_mix_3g(data$log_game, data$positive, data$dissected,
                                        theta = fit_nbmm_3g$parameters_nb[,1],
                                        theta01 = fit_nbmm_3g$parameters_est$Est[1],
                                        theta02 = fit_nbmm_3g$parameters_est$Est[2],
                                        theta11 = fit_nbmm_3g$parameters_est$Est[3],
                                        limit = log(limit, 10))
fit_df["NBMM3", "Entropy"] <- shannon_entropy(fit_nbmm_3g$r0, fit_nbmm_3g$r1, fit_nbmm_3g$r2)
fit_df["NBMM3", c("G0","G1","G2")] <- as.integer(table(factor(data$nbmm_g3, levels=0:2)))

# 2-class NBMM 
fit_df["NBMM2", "AIC"] <- aic_func( fit_nbmm_2g$log_likelihood, 5 )
fit_df["NBMM2", "BIC"] <- bic_func( fit_nbmm_2g$log_likelihood, 5, nrow(data) )
fit_df["NBMM2", "mixMSE"] <- mse_mix_2g(data$log_game, data$positive, data$dissected,
                                        theta = fit_nbmm_2g$parameters_nb[,1],
                                        theta01 = fit_nbmm_2g$parameters_est$Est[1],
                                        theta11 = fit_nbmm_2g$parameters_est$Est[2],
                                        limit = log(limit, 10))
fit_df["NBMM2", "Entropy"] <- shannon_entropy(fit_nbmm_2g$r0, fit_nbmm_2g$r1)
fit_df["NBMM2", c("G0","G1","G2")] <- c(as.integer(table(factor(data$nbmm_g2, levels=0:1))), 0)

# Output: Model Evaluation
fit_df[c("AIC", "BIC")] <- lapply(fit_df[c("AIC", "BIC")], function(x) sprintf("%.0f", x))
fit_df["mixMSE"] <- lapply(fit_df["mixMSE"], function(x) sprintf("%.1f", x))
fit_df["Entropy"] <- lapply(fit_df["Entropy"], function(x) sprintf("%.3f", x))
print(fit_df)

################################################################################

# An empty data frame to store Model Evaluation - CV
fit_df_cv <- as.data.frame(matrix(NA, nc=5, nr=8))
rownames(fit_df_cv) <- c("Pois", "ZIP", "PMM3", "PMM2", "NegBin", "ZINB", "NBMM3", "NBMM2")
colnames(fit_df_cv) <- c("Obs_Success", "G0", "G1", "G2", "mixMSE")

# Poisson regression
cv_pr <- kfold_cv(data=data, fit_fun=fit_pois_cv, predict_fun=predict_pois_cv, k=10, seed=123)
fit_df_cv["Pois",] <- cv_pr$output[1,]

# ZIP regression
fit_zip_cv <- function( train ){
  fit <- pscl::zeroinfl(positive ~ log_game | 1, offset=log(dissected), dist="poisson", data=train,
                        control=zeroinfl.control(method="Nelder-Mead", maxit=20000, reltol=1e-6))
  return(fit)
}
cv_zip <- kfold_cv(data=data, fit_fun=fit_zip_cv, predict_fun=predict_zip_cv, k=10, seed=123)
fit_df_cv["ZIP",] <- cv_zip$output[1,]

# Negative binomial regression
fit_nb_cv <- function( train ){
  MASS::glm.nb(positive ~ log_game + offset(log(dissected)), data=train,
               control=glm.control(maxit=20000, epsilon=1e-6))
}
cv_nb <- kfold_cv(data=data, fit_fun=fit_nb_cv, predict_fun=predict_nb_cv, k=10, seed=123)
fit_df_cv["NegBin",] <- cv_nb$output[1,]

# ZINB regression
cv_zinb <- kfold_cv(data=data, fit_fun=fit_zinb_cv, predict_fun=predict_zinb_cv, k=10, seed=123)
fit_df_cv["ZINB",] <- cv_zinb$output[1,]

# 3-class PMM
cv_pmm3 <- kfold_cv(data=data, fit_fun=function(train) fit_pmm3_cv(train, log(limit, 10)),
                    predict_fun=function(fit, test) predict_pmm3_cv(fit, test, log(limit, 10)),
                    k=10, seed=123)
fit_df_cv["PMM3",] <- cv_pmm3$output[1,]

# 2-class PMM
cv_pmm2 <- kfold_cv(data=data, fit_fun=function(train) fit_pmm2_cv(train, log(limit, 10)),
                    predict_fun=function(fit, test) predict_pmm2_cv(fit, test, log(limit, 10)),
                    k=10, seed=123)
fit_df_cv["PMM2",] <- cv_pmm2$output[1,]

# 3-class NBMM
cv_nbmm3 <- kfold_cv(data=data, fit_fun=function(train) fit_nbmm3_cv(train, log(limit, 10)),
                     predict_fun=function(fit, test) predict_nbmm3_cv(fit, test, log(limit, 10)),
                     k=10, seed=123)
fit_df_cv["NBMM3",] <- cv_nbmm3$output[1,]

# 2-class NBMM
cv_nbmm2 <- kfold_cv(data=data, fit_fun=function(train) fit_nbmm2_cv(train, log(limit, 10)),
                     predict_fun=function(fit, test) predict_nbmm2_cv(fit, test, log(limit, 10)),
                     k=10, seed=123)
fit_df_cv["NBMM2",] <- cv_nbmm2$output[1,]

# Output: Model Evaluation - CV
fit_df_cv["mixMSE"] <- lapply(fit_df_cv["mixMSE"], function(x) sprintf("%.1f", as.numeric(x)))
print(fit_df_cv)




