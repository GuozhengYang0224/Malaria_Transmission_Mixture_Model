
rm(list=ls())

source("PMM_constant.R")
source("PMM_covariate.R")
source("NBMM_constant.R")
source("NBMM_covariate.R")

library(tidyverse)
library(ggplot2)
library(pscl)
library(MASS)

data <- read.csv( "Data/Cameroon.csv" )
nrow(data) # 140

# Data cleaning: Age & Sex
sum(is.na(data$age))
sum(is.na(data$sex))
data <- data[which(!is.na(data$gametocyte)),] # NA: gam density
data <- data[which(!is.na(data$dissected)),] # NA: dissection
data <- data[which(!is.na(data$positive)),] # NA: positive

nrow(data) # 124

# Detection limit
limit <- 5
data$log_game <- ifelse( data$gametocyte<=limit, log(limit,10), log(data$gametocyte,10) )

# Age>=7 : 1 
data$age7 <- ifelse(data$age>=7, 1, 0)

################################################################################

# Summary statistics

# Age
median(data$age)
range(data$age)
sum(data$age<5) # 0
sum(data$age>=5 & data$age<=10) # 92
sum(data$age>=11 & data$age<=18) # 32
sum(data$age>=19) # 0

# Male: 1 vs Female: 0
data$sex[data$sex==2] <- 0
table(data$sex)
prop.table(table(data$sex))

# Infectiousness
sum(data$positive>0)
sum(data$positive)
sum(data$dissected)

# Mean dissection
mean(data$dissected)

# Parasite positivity: 103/118=87%
sum(data$asexual>0, na.rm=T)
sum(!is.na(data$asexual))
sum(data$asexual>0, na.rm=T) / sum(!is.na(data$asexual))

# Gametocyte positivity: 123/124=99%
sum(data$gametocyte>0)
sum(data$gametocyte>0) / nrow(data)

################################################################################

# Poisson regression
pr <- glm( positive ~ log_game, offset=log(dissected), family="poisson", data=data )

# Negative binomial regression
nb <- glm.nb(positive ~ log_game + offset(log(dissected)), data=data)

################################################################################

# PMM with constant probabilities: two groups
fit_pmm_2g <- pmm_em( x=data$log_game, y=data$positive, w=data$dissected, 
                      limit=log(5, 10),
                      theta_01=0.5, theta_11=0.4, theta_pois=c(-2.0, 1.0, -2.0),
                      groups=2 )
fit_pmm_2g$parameters_est
fit_pmm_2g$parameters_pois
data$pmm_g2 <- group_2g( data$log_game, fit_pmm_2g$r0, fit_pmm_2g$r1 )

# Infxn rate of non-transmitters
max(data$positive[which(data$pmm_g2 == 1)])

# Iterations
fit_pmm_2g$iter

# Average maximum posterior probability by transmitter type
max_prob <- pmax(fit_pmm_2g$r0, fit_pmm_2g$r1)
round(mean(max_prob[data$pmm_g2 == 0]), 2)  # Regular transmitters
round(mean(max_prob[data$pmm_g2 == 1]), 2)  # Non-transmitters

################################################################################

# Plot: Poisson regression
fit_x <- seq(log(5, 10), 5, .01)
new_data_pr <- data.frame(log_game=fit_x, dissected=1)
pred_link_pr <- predict(pr, newdata=new_data_pr, type="link", se.fit=T)
fit_line_pr <- data.frame(fit_x = fit_x,
                          fit_linear = pred_link_pr$fit,
                          fit_rate = exp(pred_link_pr$fit),
                          fit_low = exp(pred_link_pr$fit - qnorm((1+0.95)/2) * pred_link_pr$se.fit),
                          fit_up = exp(pred_link_pr$fit + qnorm((1+0.95)/2) * pred_link_pr$se.fit))

set.seed(123)
plot_pr <- ggplot()+
  geom_line( data=fit_line_pr, aes( x=fit_x, y=fit_rate ), linewidth=1.5, color="hotpink4" )+
  geom_ribbon( data=fit_line_pr, aes( x=fit_x, y=fit_rate, ymin=fit_low, ymax=fit_up ), alpha=0.4, fill="lightpink", na.rm=T )+
  geom_point(data=data, aes(x=log_game, y=(positive / dissected)), fill="cadetblue2", shape=21, size=8, stroke=1.5, alpha=.8, position=position_jitter(width=.02, height=.02, seed=123))+
  # geom_jitter( data=data, aes( x=log_game, y=(positive/dissected)), fill="cadetblue2", shape=21, size=8, stroke=1.5, alpha=0.8, width=.02, height=.02 )+
  scale_x_continuous( breaks=seq(0,4,1), limits=c(.6,3.4), 
                      labels=c("1","10",expression(10^2),expression(10^3),expression(10^4)) )+
  scale_y_continuous( name="Mosquito infection rate (%)", breaks=seq(0,1,.2), labels=seq(0,100,20) )+
  labs( x=expression("Total gametocyte density /uL"), 
        title="Cameroon", 
        subtitle="Stone et al. (2018)" )+
  coord_cartesian(ylim=c(-.02,1))+
  theme_bw()+
  theme(plot.title = element_text(size=30, face="bold", hjust=.5),
        plot.subtitle = element_text(size=20, hjust=.5),
        axis.title.x=element_text(size=35, margin=margin(t=10)),
        axis.title.y=element_text(size=35, margin=margin(r=0)),
        axis.text.x=element_text(color="black", size=25, vjust=0),
        axis.text.y=element_text(color="black", size=25),
        panel.grid.major.x=element_line(linewidth=.8, linetype="dashed"),
        panel.grid.major.y=element_line(linewidth=.8, linetype="dashed"),
        panel.grid.minor.x=element_blank(),
        panel.grid.minor.y=element_blank(),
        panel.border=element_rect(linewidth=1.5, fill=NA))
plot_pr

################################################################################

# Plot: Negative binomial regression
fit_x <- seq(log(5, 10), 5, .01)
new_data_nb <- data.frame(log_game=fit_x, dissected=1)
pred_link_nb <- predict(nb, newdata=new_data_nb, type="link", se.fit=T)
fit_line_nb <- data.frame(fit_x = fit_x,
                          fit_linear = pred_link_nb$fit,
                          fit_rate = exp(pred_link_nb$fit),
                          fit_low = exp(pred_link_nb$fit - qnorm((1+0.95)/2) * pred_link_nb$se.fit),
                          fit_up = exp(pred_link_nb$fit + qnorm((1+0.95)/2) * pred_link_nb$se.fit))

set.seed(123)
plot_nb <- ggplot()+
  geom_line( data=fit_line_nb, aes( x=fit_x, y=fit_rate ), linewidth=1.5, color="goldenrod2" )+
  geom_ribbon( data=fit_line_nb, aes( x=fit_x, y=fit_rate, ymin=fit_low, ymax=fit_up ), alpha=0.4, fill="khaki3", na.rm=T )+
  geom_point(data=data, aes(x=log_game, y=(positive / dissected)), fill="cadetblue2", shape=21, size=8, stroke=1.5, alpha=.8, position=position_jitter(width=.02, height=.02, seed=123))+
  # geom_jitter( data=data, aes( x=log_game, y=(positive/dissected)), fill="cadetblue2", shape=21, size=8, stroke=1.5, alpha=0.8, width=.02, height=.02 )+
  scale_x_continuous( breaks=seq(0,4,1), limits=c(.6,3.4), 
                      labels=c("1","10",expression(10^2),expression(10^3),expression(10^4)) )+
  scale_y_continuous( name="Mosquito infection rate (%)", breaks=seq(0,1,.2), labels=seq(0,100,20) )+
  labs( x=expression("Total gametocyte density /uL"), 
        title="Cameroon", 
        subtitle="Stone et al. (2018)" )+
  coord_cartesian(ylim=c(-.02,1))+
  theme_bw()+
  theme(plot.title = element_text(size=30, face="bold", hjust=.5),
        plot.subtitle = element_text(size=20, hjust=.5),
        axis.title.x=element_text(size=35, margin=margin(t=10)),
        axis.title.y=element_text(size=35, margin=margin(r=0)),
        axis.text.x=element_text(color="black", size=25, vjust=0),
        axis.text.y=element_text(color="black", size=25),
        panel.grid.major.x=element_line(linewidth=.8, linetype="dashed"),
        panel.grid.major.y=element_line(linewidth=.8, linetype="dashed"),
        panel.grid.minor.x=element_blank(),
        panel.grid.minor.y=element_blank(),
        panel.border=element_rect(linewidth=1.5, fill=NA))
plot_nb

################################################################################

# Plot: PMM
fit_line_pmm <- data.frame(fit_x=seq(log(5, 10), 5, .01),
                           fit_linear=NA,
                           fit_rate=NA,
                           fit_low=NA,
                           fit_up=NA)
fit_line_pmm$fit_linear <- fit_pmm_2g$parameters_pois$Est[1] + fit_pmm_2g$parameters_pois$Est[2]*fit_line_pmm$fit_x
fit_line_pmm$fit_rate <- exp( fit_line_pmm$fit_linear )
vcov_pmm <- vcov(fit_pmm_2g$fit_glm0)
se_linear_pmm <- sqrt(vcov_pmm[1,1]+fit_line_pmm$fit_x^2*vcov_pmm[2,2]+2*fit_line_pmm$fit_x*vcov_pmm[1,2])
fit_line_pmm$fit_up <- exp( fit_line_pmm$fit_linear + qnorm((1+0.95)/2)*se_linear_pmm )
fit_line_pmm$fit_low <- exp( fit_line_pmm$fit_linear - qnorm((1+0.95)/2)*se_linear_pmm )

set.seed(123)
plot_pmm2 <- ggplot()+
  geom_line( data=fit_line_pmm, aes( x=fit_x, y=fit_rate ), linewidth=1.5, color="steelblue4" )+
  geom_ribbon( data=fit_line_pmm, aes( x=fit_x, y=fit_rate, ymin=fit_low, ymax=fit_up ), alpha=0.4, fill="lightskyblue", na.rm=T )+
  geom_point(data=data, aes(x=log_game, y=(positive / dissected), fill=as.factor(pmm_g2)), shape=21, size=8, stroke=1.5, alpha=.8, position=position_jitter(width=.02, height=.02, seed=123))+
  # geom_jitter( data=data, aes( x=log_game, y=(positive/dissected), fill=as.factor(pmm_g2) ), shape=21, size=8, stroke=1.5, alpha=0.8, width=.02, height=.02 )+
  scale_x_continuous( breaks=seq(0,4,1), limits=c(.6,3.4), 
                      labels=c("1","10",expression(10^2),expression(10^3),expression(10^4)) )+
  scale_y_continuous( name="Mosquito infection rate (%)", breaks=seq(0,1,.2), labels=seq(0,100,20) )+
  labs( x=expression("Total gametocyte density /uL"), 
        title="Cameroon", 
        subtitle="Stone et al. (2018)" )+
  coord_cartesian(ylim=c(-.02,1))+
  scale_fill_manual( name="Infection mechanism", 
                     breaks=c("0", "1"), 
                     labels=c("Regular transmitter", "Non-transmitter"), 
                     values=c("skyblue2", "lightgreen") )+
  theme_bw()+
  theme(plot.title = element_text(size=30, face="bold", hjust=.5),
        plot.subtitle = element_text(size=20, hjust=.5),
        axis.title.x=element_text(size=35, margin=margin(t=10)),
        axis.title.y=element_text(size=35, margin=margin(r=0)),
        axis.text.x=element_text(color="black", size=25, vjust=0),
        axis.text.y=element_text(color="black", size=25),
        legend.position=c(0.22, 0.9),
        legend.title=element_blank(),
        #legend.title=element_text(size=25, face="bold"), 
        legend.text=element_text(size=20),
        legend.background=element_rect(fill="transparent",linetype=1, size=0.5, colour=1),
        panel.grid.major.x=element_line(linewidth=.8, linetype="dashed"),
        panel.grid.major.y=element_line(linewidth=.8, linetype="dashed"),
        panel.grid.minor.x=element_blank(),
        panel.grid.minor.y=element_blank(),
        panel.border=element_rect(linewidth=1.5, fill=NA))
plot_pmm2

################################################################################

# Combine curves
set.seed(123)
plot_pr_nb_pmm2 <- ggplot()+
  geom_line( data=fit_line_nb, aes( x=fit_x, y=fit_rate ), linewidth=1.5, color="goldenrod2" )+
  geom_ribbon( data=fit_line_nb, aes( x=fit_x, y=fit_rate, ymin=fit_low, ymax=fit_up ), alpha=0.4, fill="khaki3", na.rm=T )+
  geom_line( data=fit_line_pr, aes( x=fit_x, y=fit_rate ), linewidth=1.5, color="hotpink4" )+
  geom_ribbon( data=fit_line_pr, aes( x=fit_x, y=fit_rate, ymin=fit_low, ymax=fit_up ), alpha=0.4, fill="lightpink", na.rm=T )+
  geom_line( data=fit_line_pmm, aes( x=fit_x, y=fit_rate ), linewidth=1.5, color="steelblue4" )+
  geom_ribbon( data=fit_line_pmm, aes( x=fit_x, y=fit_rate, ymin=fit_low, ymax=fit_up ), alpha=0.4, fill="lightskyblue", na.rm=T )+
  geom_point(data=data, aes(x=log_game, y=(positive / dissected), fill=as.factor(pmm_g2)), shape=21, size=8, stroke=1.5, alpha=.8, position=position_jitter(width=.02, height=.02, seed=123))+
  # geom_jitter( data=data, aes( x=log_game, y=(positive/dissected), fill=as.factor(pmm_g2) ), shape=21, size=8, stroke=1.5, alpha=0.8, width=.02, height=.02 )+
  scale_x_continuous( breaks=seq(0,4,1), limits=c(.6,3.4), 
                      labels=c("1","10",expression(10^2),expression(10^3),expression(10^4)) )+
  scale_y_continuous( name="Mosquito infection rate (%)", breaks=seq(0,1,.2), labels=seq(0,100,20) )+
  labs( x=expression("Total gametocyte density /uL"), 
        title="Cameroon", 
        subtitle="Stone et al. (2018)" )+
  coord_cartesian(ylim=c(-.02,1))+
  scale_fill_manual( name="Infection mechanism", 
                     breaks=c("0", "1"), 
                     labels=c("Regular transmitter", "Non-transmitter"), 
                     values=c("skyblue2", "lightgreen") )+
  theme_bw()+
  theme(plot.title = element_text(size=30, face="bold", hjust=.5),
        plot.subtitle = element_text(size=20, hjust=.5),
        axis.title.x=element_text(size=35, margin=margin(t=10)),
        axis.title.y=element_text(size=35, margin=margin(r=0)),
        axis.text.x=element_text(color="black", size=25, vjust=0),
        axis.text.y=element_text(color="black", size=25),
        legend.position=c(0.22, 0.9),
        legend.title=element_blank(),
        #legend.title=element_text(size=25, face="bold"), 
        legend.text=element_text(size=20),
        legend.background=element_rect(fill="transparent",linetype=1, size=0.5, colour=1),
        panel.grid.major.x=element_line(linewidth=.8, linetype="dashed"),
        panel.grid.major.y=element_line(linewidth=.8, linetype="dashed"),
        panel.grid.minor.x=element_blank(),
        panel.grid.minor.y=element_blank(),
        panel.border=element_rect(linewidth=1.5, fill=NA))
plot_pr_nb_pmm2

saveRDS(plot_pr_nb_pmm2, "Figures/Cameroon_Comb.rds")

################################################################################

# Classification results

# At or below the detection limit: 5
sum(data$log_game==log(5, 10))
table(data$pmm_g2[data$log_game==log(5, 10)])
# Regular transmitter: 2/5=40%
sum(data$pmm_g2[data$log_game==log(5, 10)]==0)
sum(data$pmm_g2[data$log_game==log(5, 10)]==0) / sum(data$log_game==log(5, 10))
# Non-transmitter: 3/5=60%
sum(data$pmm_g2[data$log_game==log(5, 10)]==1)
sum(data$pmm_g2[data$log_game==log(5, 10)]==1) / sum(data$log_game==log(5, 10))

# Above the detection limit: 119
sum(data$log_game>log(5, 10))
table(data$pmm_g2[data$log_game>log(5, 10)])
# Regular transmitter: 91/119=76%
sum(data$pmm_g2[data$log_game>log(5, 10)]==0)
sum(data$pmm_g2[data$log_game>log(5, 10)]==0) / sum(data$log_game>log(5, 10))
# Non-transmitter: 28/119=24%
sum(data$pmm_g2[data$log_game>log(5, 10)]==1)
sum(data$pmm_g2[data$log_game>log(5, 10)]==1) / sum(data$log_game>log(5, 10))

################################################################################

# Covariate-dependent probabilities: two groups
camr_z0 <- matrix(rep(1, nrow(data)), nc=1)
camr_z1 <- cbind( 1, data$age/10, data$sex)
fit_pmmc_2g <- pmmc_em( data$log_game, camr_z0, camr_z1, data$positive, w=data$dissected, 
                        limit=log(5, 10),
                        theta_01=c( -2 ), 
                        theta_02=c( 0 ), 
                        theta_11=c( -2, 0, .5 ), 
                        theta_pois=c( -2.5, 1, -1 ),
                        groups=2 )

fit_pmmc_2g$parameters_est
fit_pmmc_2g$parameters_OR
fit_pmmc_2g$parameters_pois

