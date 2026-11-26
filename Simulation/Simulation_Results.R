
rm(list=ls())

load_as <- function(file, dfname){
  tmp <- load(file)
  df <- get(tmp)
  cols <- c("Bias","ESE","ASE","CP","AAR")
  df[cols] <- lapply(df[cols], round, 3)
  assign(dfname, df, envir=.GlobalEnv)
}

################################################################################
# PMM

load_as("Simulation/PMM/PMM_N0300_beta00_mu35.rda", "PMM_N0300_beta00_mu35")
load_as("Simulation/PMM/PMM_N0600_beta00_mu35.rda", "PMM_N0600_beta00_mu35")
load_as("Simulation/PMM/PMM_N1200_beta00_mu35.rda", "PMM_N1200_beta00_mu35")
PMM_N0300_beta00_mu35
PMM_N0600_beta00_mu35
PMM_N1200_beta00_mu35

load_as("Simulation/PMM/PMM_N0300_beta00_mu40.rda", "PMM_N0300_beta00_mu40")
load_as("Simulation/PMM/PMM_N0600_beta00_mu40.rda", "PMM_N0600_beta00_mu40")
load_as("Simulation/PMM/PMM_N1200_beta00_mu40.rda", "PMM_N1200_beta00_mu40")
PMM_N0300_beta00_mu40
PMM_N0600_beta00_mu40
PMM_N1200_beta00_mu40

load_as("Simulation/PMM/PMM_N0300_beta08_mu35.rda", "PMM_N0300_beta08_mu35")
load_as("Simulation/PMM/PMM_N0600_beta08_mu35.rda", "PMM_N0600_beta08_mu35")
load_as("Simulation/PMM/PMM_N1200_beta08_mu35.rda", "PMM_N1200_beta08_mu35")
PMM_N0300_beta08_mu35
PMM_N0600_beta08_mu35
PMM_N1200_beta08_mu35

load_as("Simulation/PMM/PMM_N0300_beta08_mu40.rda", "PMM_N0300_beta08_mu40")
load_as("Simulation/PMM/PMM_N0600_beta08_mu40.rda", "PMM_N0600_beta08_mu40")
load_as("Simulation/PMM/PMM_N1200_beta08_mu40.rda", "PMM_N1200_beta08_mu40")
PMM_N0300_beta08_mu40
PMM_N0600_beta08_mu40
PMM_N1200_beta08_mu40

################################################################################
# NBMM

load_as("Simulation/NBMM/NBMM_N0300_beta00_mu35.rda", "NBMM_N0300_beta00_mu35")
load_as("Simulation/NBMM/NBMM_N0600_beta00_mu35.rda", "NBMM_N0600_beta00_mu35")
load_as("Simulation/NBMM/NBMM_N1200_beta00_mu35.rda", "NBMM_N1200_beta00_mu35")
NBMM_N0300_beta00_mu35
NBMM_N0600_beta00_mu35
NBMM_N1200_beta00_mu35

load_as("Simulation/NBMM/NBMM_N0300_beta00_mu40.rda", "NBMM_N0300_beta00_mu40")
load_as("Simulation/NBMM/NBMM_N0600_beta00_mu40.rda", "NBMM_N0600_beta00_mu40")
load_as("Simulation/NBMM/NBMM_N1200_beta00_mu40.rda", "NBMM_N1200_beta00_mu40")
NBMM_N0300_beta00_mu40
NBMM_N0600_beta00_mu40
NBMM_N1200_beta00_mu40

load_as("Simulation/NBMM/NBMM_N0300_beta08_mu35.rda", "NBMM_N0300_beta08_mu35")
load_as("Simulation/NBMM/NBMM_N0600_beta08_mu35.rda", "NBMM_N0600_beta08_mu35")
load_as("Simulation/NBMM/NBMM_N1200_beta08_mu35.rda", "NBMM_N1200_beta08_mu35")
NBMM_N0300_beta08_mu35
NBMM_N0600_beta08_mu35
NBMM_N1200_beta08_mu35

load_as("Simulation/NBMM/NBMM_N0300_beta08_mu40.rda", "NBMM_N0300_beta08_mu40")
load_as("Simulation/NBMM/NBMM_N0600_beta08_mu40.rda", "NBMM_N0600_beta08_mu40")
load_as("Simulation/NBMM/NBMM_N1200_beta08_mu40.rda", "NBMM_N1200_beta08_mu40")
NBMM_N0300_beta08_mu40
NBMM_N0600_beta08_mu40
NBMM_N1200_beta08_mu40

################################################################################
# PMMC

load_as("Simulation/PMMC/PMMC_N0300_eta00_eta00_eta00.rda", "PMMC_N0300_eta00_eta00_eta00")
load_as("Simulation/PMMC/PMMC_N0600_eta00_eta00_eta00.rda", "PMMC_N0600_eta00_eta00_eta00")
load_as("Simulation/PMMC/PMMC_N1200_eta00_eta00_eta00.rda", "PMMC_N1200_eta00_eta00_eta00")
PMMC_N0300_eta00_eta00_eta00
PMMC_N0600_eta00_eta00_eta00
PMMC_N1200_eta00_eta00_eta00

load_as("Simulation/PMMC/PMMC_N0300_eta15_eta00_eta00.rda", "PMMC_N0300_eta15_eta00_eta00")
load_as("Simulation/PMMC/PMMC_N0600_eta15_eta00_eta00.rda", "PMMC_N0600_eta15_eta00_eta00")
load_as("Simulation/PMMC/PMMC_N1200_eta15_eta00_eta00.rda", "PMMC_N1200_eta15_eta00_eta00")
PMMC_N0300_eta15_eta00_eta00
PMMC_N0600_eta15_eta00_eta00
PMMC_N1200_eta15_eta00_eta00

load_as("Simulation/PMMC/PMMC_N0300_eta00_eta18_eta00.rda", "PMMC_N0300_eta00_eta18_eta00")
load_as("Simulation/PMMC/PMMC_N0600_eta00_eta18_eta00.rda", "PMMC_N0600_eta00_eta18_eta00")
load_as("Simulation/PMMC/PMMC_N1200_eta00_eta18_eta00.rda", "PMMC_N1200_eta00_eta18_eta00")
PMMC_N0300_eta00_eta18_eta00
PMMC_N0600_eta00_eta18_eta00
PMMC_N1200_eta00_eta18_eta00

load_as("Simulation/PMMC/PMMC_N0300_eta00_eta00_eta12.rda", "PMMC_N0300_eta00_eta00_eta12")
load_as("Simulation/PMMC/PMMC_N0600_eta00_eta00_eta12.rda", "PMMC_N0600_eta00_eta00_eta12")
load_as("Simulation/PMMC/PMMC_N1200_eta00_eta00_eta12.rda", "PMMC_N1200_eta00_eta00_eta12")
PMMC_N0300_eta00_eta00_eta12
PMMC_N0600_eta00_eta00_eta12
PMMC_N1200_eta00_eta00_eta12

load_as("Simulation/PMMC/PMMC_N0300_eta15_eta18_eta00.rda", "PMMC_N0300_eta15_eta18_eta00")
load_as("Simulation/PMMC/PMMC_N0600_eta15_eta18_eta00.rda", "PMMC_N0600_eta15_eta18_eta00")
load_as("Simulation/PMMC/PMMC_N1200_eta15_eta18_eta00.rda", "PMMC_N1200_eta15_eta18_eta00")
PMMC_N0300_eta15_eta18_eta00
PMMC_N0600_eta15_eta18_eta00
PMMC_N1200_eta15_eta18_eta00

load_as("Simulation/PMMC/PMMC_N0300_eta15_eta00_eta12.rda", "PMMC_N0300_eta15_eta00_eta12")
load_as("Simulation/PMMC/PMMC_N0600_eta15_eta00_eta12.rda", "PMMC_N0600_eta15_eta00_eta12")
load_as("Simulation/PMMC/PMMC_N1200_eta15_eta00_eta12.rda", "PMMC_N1200_eta15_eta00_eta12")
PMMC_N0300_eta15_eta00_eta12
PMMC_N0600_eta15_eta00_eta12
PMMC_N1200_eta15_eta00_eta12

load_as("Simulation/PMMC/PMMC_N0300_eta00_eta18_eta12.rda", "PMMC_N0300_eta00_eta18_eta12")
load_as("Simulation/PMMC/PMMC_N0600_eta00_eta18_eta12.rda", "PMMC_N0600_eta00_eta18_eta12")
load_as("Simulation/PMMC/PMMC_N1200_eta00_eta18_eta12.rda", "PMMC_N1200_eta00_eta18_eta12")
PMMC_N0300_eta00_eta18_eta12
PMMC_N0600_eta00_eta18_eta12
PMMC_N1200_eta00_eta18_eta12

load_as("Simulation/PMMC/PMMC_N0300_eta15_eta18_eta12.rda", "PMMC_N0300_eta15_eta18_eta12")
load_as("Simulation/PMMC/PMMC_N0600_eta15_eta18_eta12.rda", "PMMC_N0600_eta15_eta18_eta12")
load_as("Simulation/PMMC/PMMC_N1200_eta15_eta18_eta12.rda", "PMMC_N1200_eta15_eta18_eta12")
PMMC_N0300_eta15_eta18_eta12
PMMC_N0600_eta15_eta18_eta12
PMMC_N1200_eta15_eta18_eta12

################################################################################
# NBMMC

load_as("Simulation/NBMMC/NBMMC_N0300_eta00_eta00_eta00.rda", "NBMMC_N0300_eta00_eta00_eta00")
load_as("Simulation/NBMMC/NBMMC_N0600_eta00_eta00_eta00.rda", "NBMMC_N0600_eta00_eta00_eta00")
load_as("Simulation/NBMMC/NBMMC_N1200_eta00_eta00_eta00.rda", "NBMMC_N1200_eta00_eta00_eta00")
NBMMC_N0300_eta00_eta00_eta00
NBMMC_N0600_eta00_eta00_eta00
NBMMC_N1200_eta00_eta00_eta00

load_as("Simulation/NBMMC/NBMMC_N0300_eta15_eta00_eta00.rda", "NBMMC_N0300_eta15_eta00_eta00")
load_as("Simulation/NBMMC/NBMMC_N0600_eta15_eta00_eta00.rda", "NBMMC_N0600_eta15_eta00_eta00")
load_as("Simulation/NBMMC/NBMMC_N1200_eta15_eta00_eta00.rda", "NBMMC_N1200_eta15_eta00_eta00")
NBMMC_N0300_eta15_eta00_eta00
NBMMC_N0600_eta15_eta00_eta00
NBMMC_N1200_eta15_eta00_eta00

load_as("Simulation/NBMMC/NBMMC_N0300_eta00_eta18_eta00.rda", "NBMMC_N0300_eta00_eta18_eta00")
load_as("Simulation/NBMMC/NBMMC_N0600_eta00_eta18_eta00.rda", "NBMMC_N0600_eta00_eta18_eta00")
load_as("Simulation/NBMMC/NBMMC_N1200_eta00_eta18_eta00.rda", "NBMMC_N1200_eta00_eta18_eta00")
NBMMC_N0300_eta00_eta18_eta00
NBMMC_N0600_eta00_eta18_eta00
NBMMC_N1200_eta00_eta18_eta00

load_as("Simulation/NBMMC/NBMMC_N0300_eta00_eta00_eta12.rda", "NBMMC_N0300_eta00_eta00_eta12")
load_as("Simulation/NBMMC/NBMMC_N0600_eta00_eta00_eta12.rda", "NBMMC_N0600_eta00_eta00_eta12")
load_as("Simulation/NBMMC/NBMMC_N1200_eta00_eta00_eta12.rda", "NBMMC_N1200_eta00_eta00_eta12")
NBMMC_N0300_eta00_eta00_eta12
NBMMC_N0600_eta00_eta00_eta12
NBMMC_N1200_eta00_eta00_eta12

load_as("Simulation/NBMMC/NBMMC_N0300_eta15_eta18_eta00.rda", "NBMMC_N0300_eta15_eta18_eta00")
load_as("Simulation/NBMMC/NBMMC_N0600_eta15_eta18_eta00.rda", "NBMMC_N0600_eta15_eta18_eta00")
load_as("Simulation/NBMMC/NBMMC_N1200_eta15_eta18_eta00.rda", "NBMMC_N1200_eta15_eta18_eta00")
NBMMC_N0300_eta15_eta18_eta00
NBMMC_N0600_eta15_eta18_eta00
NBMMC_N1200_eta15_eta18_eta00

load_as("Simulation/NBMMC/NBMMC_N0300_eta15_eta00_eta12.rda", "NBMMC_N0300_eta15_eta00_eta12")
load_as("Simulation/NBMMC/NBMMC_N0600_eta15_eta00_eta12.rda", "NBMMC_N0600_eta15_eta00_eta12")
load_as("Simulation/NBMMC/NBMMC_N1200_eta15_eta00_eta12.rda", "NBMMC_N1200_eta15_eta00_eta12")
NBMMC_N0300_eta15_eta00_eta12
NBMMC_N0600_eta15_eta00_eta12
NBMMC_N1200_eta15_eta00_eta12

load_as("Simulation/NBMMC/NBMMC_N0300_eta00_eta18_eta12.rda", "NBMMC_N0300_eta00_eta18_eta12")
load_as("Simulation/NBMMC/NBMMC_N0600_eta00_eta18_eta12.rda", "NBMMC_N0600_eta00_eta18_eta12")
load_as("Simulation/NBMMC/NBMMC_N1200_eta00_eta18_eta12.rda", "NBMMC_N1200_eta00_eta18_eta12")
NBMMC_N0300_eta00_eta18_eta12
NBMMC_N0600_eta00_eta18_eta12
NBMMC_N1200_eta00_eta18_eta12

load_as("Simulation/NBMMC/NBMMC_N0300_eta15_eta18_eta12.rda", "NBMMC_N0300_eta15_eta18_eta12")
load_as("Simulation/NBMMC/NBMMC_N0600_eta15_eta18_eta12.rda", "NBMMC_N0600_eta15_eta18_eta12")
load_as("Simulation/NBMMC/NBMMC_N1200_eta15_eta18_eta12.rda", "NBMMC_N1200_eta15_eta18_eta12")
NBMMC_N0300_eta15_eta18_eta12
NBMMC_N0600_eta15_eta18_eta12
NBMMC_N1200_eta15_eta18_eta12






