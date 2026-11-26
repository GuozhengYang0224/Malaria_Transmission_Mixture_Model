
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
sim_eta010 <- -1.2
sim_eta020 <- -1.5
sim_eta110 <- -0.8
sim_alpha <- 2.0
sim_beta <- 0.8
sim_mu <- 4.0
sim_k <- 5.0

# Run all simulation scenarios
for( sim_N in c(300, 600, 1200) ){
  for( sim_eta011 in c(0.0, 1.5) ){
    for( sim_eta021 in c(0.0, 1.8) ){
      for( sim_eta111 in c(0.0, 1.2) ){
        cat("Simulation: N =", sim_N, "eta011 =", sim_eta011, "eta021 =", sim_eta021, "eta111 =", sim_eta111, "\n")
        sim_eta01 <- matrix( c(sim_eta010, sim_eta011), nc=1 )
        sim_eta02 <- matrix( c(sim_eta020, sim_eta021), nc=1 )
        sim_eta11 <- matrix( c(sim_eta110, sim_eta111), nc=1 )
        SIM <- vector('list', sim_rep)
        SIM <- lapply( SIM, function(x) data.frame( x=rep(NA, sim_N), y=rep(NA, sim_N), z=rep(NA, sim_N) ) )
        SIM_x_td <- vector('list', sim_rep)
        SIM_x_td <- lapply( SIM_x_td, function(x) matrix( rep(NA, 2*sim_N), nc=2 ) )
        for( i in 1:sim_rep ){
          SIM[[i]]$x <- runif( n=sim_N, min=-4, max=3 )
          SIM[[i]]$x <- ifelse( SIM[[i]]$x<=sim_limit, sim_limit, SIM[[i]]$x )
          SIM_x_td[[i]][,1] <- 1
          SIM_x_td[[i]][,2] <- runif( n=sim_N )
          for( j in 1:sim_N ){
            if( SIM[[i]]$x[j]==0 ){
              pi01 <- exp(SIM_x_td[[i]][j,] %*% sim_eta01) / ( 1 + exp(SIM_x_td[[i]][j,] %*% sim_eta01) + exp(SIM_x_td[[i]][j,] %*% sim_eta02) )
              pi02 <- exp(SIM_x_td[[i]][j,] %*% sim_eta02) / ( 1 + exp(SIM_x_td[[i]][j,] %*% sim_eta01) + exp(SIM_x_td[[i]][j,] %*% sim_eta02) )
              mn <- rmultinom( 1, 1, c( (1-pi01-pi02), pi01, pi02 ) )
              SIM[[i]]$z[j] <- which(mn==1)-1
              if( SIM[[i]]$z[j]==0 ){
                SIM[[i]]$y[j] <- rnegbin( 1, exp(sim_alpha+sim_beta*SIM[[i]]$x[j]), theta=sim_k )
              }else if( SIM[[i]]$z[j]==1 ){
                SIM[[i]]$y[j] <- 0
              }else if( SIM[[i]]$z[j]==2 ){
                SIM[[i]]$y[j] <- rpois( 1, exp(sim_mu) )
              }
            }else if( SIM[[i]]$x[j]>0 ){
              pi11 <- exp(SIM_x_td[[i]][j,] %*% sim_eta11) / ( 1 + exp(SIM_x_td[[i]][j,] %*% sim_eta11) )
              SIM[[i]]$z[j] <- rbinom( 1, 1, pi11 )
              if( SIM[[i]]$z[j]==0 ){
                SIM[[i]]$y[j] <- rnegbin( 1, exp(sim_alpha+sim_beta*SIM[[i]]$x[j]), theta=sim_k )
              }else if( SIM[[i]]$z[j]==1 ){
                SIM[[i]]$y[j] <- 0
              }
            }
          }
        }
        # Run EM algorithm on the simulation data
        SIM_theta0 <- c( sim_eta010, sim_eta011, sim_eta020, sim_eta021, sim_eta110, sim_eta111,
                         sim_alpha, sim_beta, sim_mu, sim_k )
        SIM_theta <- SIM_se <- SIM_lower <- SIM_upper <- matrix( NA, length(SIM_theta0), sim_rep )
        SIM_iters <- SIM_accuracy <- rep( NA, sim_rep )
        SIM_r0 <- SIM_r1 <- SIM_r2 <- SIM_cluster <- matrix( NA, sim_N, sim_rep )
        for( i in 1:sim_rep ){
          test <- nbmmc_em ( SIM[[i]]$x, SIM_x_td[[i]], SIM_x_td[[i]], SIM[[i]]$y, w=rep(1,sim_N), limit=sim_limit,
                             theta_01=c( sim_eta010, sim_eta011 ),
                             theta_02=c( sim_eta020, sim_eta021 ),
                             theta_11=c( sim_eta110, sim_eta111 ),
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
        rownames(SIM_results) <- c( "eta010", "eta011", "eta020", "eta021", "eta110", "eta111",
                                    "alpha", "beta", "mu", "k" )
        SIM_results
        save(SIM_results, file=sprintf("Simulation/NBMMC/NBMMC_N%04d_eta%02d_eta%02d_eta%02d.rda",
                                       sim_N, round(sim_eta011*10), round(sim_eta021*10), round(sim_eta111*10)))
      }
    }
  }
}




