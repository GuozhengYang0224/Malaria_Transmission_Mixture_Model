
rm(list=ls())

library(MASS)

source("PMM_constant.R")
source("PMM_covariate.R")
source("NBMM_constant.R")
source("NBMM_covariate.R")

# Generate simulation data
set.seed(123)

sim_rep <- 1000
sim_limit <- 0
sim_pi01 <- 0.4
sim_pi02 <- 0.2
sim_pi11 <- 0.8
sim_alpha <- 2.0
sim_k <- 5.0

# Run all simulation scenarios
for( sim_N in c(300, 600, 1200) ){
  for( sim_beta in c(0.0, 0.8) ){
    for( sim_mu in c(3.5, 4.0) ){
      cat("Simulation: N =", sim_N, "Beta =", sim_beta, "Mu =", sim_mu, "\n")
      SIM <- vector('list', sim_rep)
      sim_df <- data.frame( x=rep(NA, sim_N), y=rep(NA, sim_N), z=rep(NA, sim_N) )
      for( i in 1:sim_rep ){
        SIM[[i]] <- sim_df
        SIM[[i]]$x <- runif( n=sim_N, min=-4, max=3 )
        SIM[[i]]$x <- ifelse( SIM[[i]]$x<=sim_limit, sim_limit, SIM[[i]]$x )
        for( j in 1:sim_N ){
          if( SIM[[i]]$x[j]==0 ){
            mn <- rmultinom( 1, 1, c( (1-sim_pi01-sim_pi02), sim_pi01, sim_pi02 ) )
            SIM[[i]]$z[j] <- which(mn==1)-1
            if( SIM[[i]]$z[j]==0 ){
              SIM[[i]]$y[j] <- rnegbin( 1, exp(sim_alpha+sim_beta*SIM[[i]]$x[j]), theta=sim_k )
            }else if( SIM[[i]]$z[j]==1 ){
              SIM[[i]]$y[j] <- 0
            }else if( SIM[[i]]$z[j]==2 ){
              SIM[[i]]$y[j] <- rpois( 1, exp(sim_mu) )
            }
          }else if( SIM[[i]]$x[j]>0 ){
            SIM[[i]]$z[j] <- rbinom( 1, 1, sim_pi11 )
            if( SIM[[i]]$z[j]==0 ){
              SIM[[i]]$y[j] <- rnegbin( 1, exp(sim_alpha+sim_beta*SIM[[i]]$x[j]), theta=sim_k )
            }else if( SIM[[i]]$z[j]==1 ){
              SIM[[i]]$y[j] <- 0
            }
          }
        }
      }
      # Run EM algorithm on the simulation data
      SIM_theta0 <- c( sim_pi01, sim_pi02, sim_pi11, sim_alpha, sim_beta, sim_mu, sim_k )
      SIM_theta <- SIM_se <- SIM_lower <- SIM_upper <- matrix( NA, length(SIM_theta0), sim_rep )
      SIM_iters <- SIM_accuracy <- rep( NA, sim_rep )
      SIM_r0 <- SIM_r1 <- SIM_r2 <- SIM_cluster <- matrix( NA, sim_N, sim_rep )
      for( i in 1:sim_rep ){
        test <- nbmm_em ( SIM[[i]]$x, SIM[[i]]$y, w=rep(1,sim_N), limit=sim_limit,
                          theta_01=sim_pi01, theta_02=sim_pi02, theta_11=sim_pi11,
                          theta_nb=c( sim_alpha, sim_beta, sim_mu ), k_nb=sim_k,
                          groups=3 )
        SIM_theta[,i] <- c( test$parameters_est$Est, test$parameters_nb$Est, test$parameters_disp$Est )
        SIM_se[,i] <- c( test$parameters_est$SE, test$parameters_nb$SE, test$parameters_disp$SE )
        SIM_lower[,i] <- c( test$parameters_est$Lower, test$parameters_nb$Lower, test$parameters_disp$Lower )
        SIM_upper[,i] <- c( test$parameters_est$Upper, test$parameters_nb$Upper, test$parameters_disp$Upper )
        SIM_iters[i] <- test$iter
        SIM_r0[,i] <- test$r0
        SIM_r1[,i] <- test$r1
        SIM_r2[,i] <- test$r2
        SIM_cluster[,i] <- group_3g( SIM[[i]]$x, sim_limit, test$r0, test$r1, test$r2 )
        SIM_accuracy[i] <- sum(SIM[[i]]$z==SIM_cluster[,i]) / sim_N
      }
      SIM_results <- data.frame(N = sim_N,
                                Init = SIM_theta0,
                                Bias = apply( SIM_theta, 1, mean, na.rm=T )-SIM_theta0,
                                ESE = apply( SIM_theta, 1, sd, na.rm=T ),
                                ASE = apply( SIM_se, 1, mean, na.rm=T ),
                                CP = rowSums( SIM_theta0>=SIM_lower & SIM_theta0<=SIM_upper, na.rm=T )/sim_rep,
                                AAR = mean( SIM_accuracy, na.rm=T ),
                                Div = sum( SIM_iters==1000, na.rm=T ))
      rownames(SIM_results) <- c( "pi01", "pi02", "pi11", "alpha", "beta", "mu", "k" )
      save(SIM_results, file=sprintf("Simulation/NBMM/NBMM_N%04d_beta%02d_mu%02d.rda",
                                     sim_N, round(sim_beta*10), round(sim_mu*10)))  
    }
  }
}


