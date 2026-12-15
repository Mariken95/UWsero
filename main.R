setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
rm(list=ls())


library(questionr)
library(rstan)
library(rmutil)
library(MASS)
library(reshape2)
library(binom)
library(tidyverse)
library(patchwork)
library(bayesplot)
library(loo)

# Load data and functions ----
# pick dataset: all titers = dataMCMC, 20+ titers = dataMCMC3, 40+ titers = dataMCMC2

data_csv=read.csv('../Data/dataMCMC2.csv', sep=',')
N=length(data_csv$USUV_obs)
m=max(data_csv$USUV_obs) # max value of USUV_obs & WNV_obs

# use simulated data instead
data_csv <- read.csv('../Data/simulatedData3.csv', sep=',')
N=length(data_csv$USUV_obs)
m=max(data_csv$USUV_obs) # max value of USUV_obs & WNV_obs
# songthrush
# data_csv=read.csv('../Data/dataMCMC_songthrush_MCMC_40.csv', sep=',')

# source('loadAll.R')

# reduce size of dataset for test runs
# data_csv <- data_csv[1:600,]

## MCMC  ----
version <- "baseline"
# version <- "s1"
# version <- "s2"
# version <- "s3"

rstan_options("auto_write" = TRUE) # avoid unnecessary recompilation
source('launch_MCMC.R')

save(x=fit, file="../Output/identifiability/id_20260212/sim_3.rds")
save(x=fit, file="../Output/fits/20260312_1.rds")

# ## extract the chains 
# load(file="../Output/fits/20241114_2.rds")
# Chains= rstan::extract(fit)






