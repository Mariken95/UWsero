
# stan_model_baseline <- stan_model(file = 'PoissonModel.stan')
# stan_model_baseline <- stan_model(file = 'PoissonModel_normal_priors.stan')

# in use
if (version == "baseline") {
  stan_model_baseline <- stan_model(file = 'PoissonModel_normal_priors_constrained_s.stan')
  # stan_model_baseline <- stan_model(file = 'PoissonModel_normal_priors_equalAlpha.stan')
  # stan_model_baseline <- stan_model(file = 'PoissonModel_beta_priors_constrained_s.stan')
} else if (version == "s1") {
  stan_model_s1 <- stan_model(file = 'PoissonModel_normal_priors_constrained_s_sens1.stan') # seroprev wnv is 0 in period 1
} else if (version == "s2") {
  stan_model_s2 <- stan_model(file = 'PoissonModel_normal_priors_constrained_s_sens2.stan') # no cross reactivity
} else if (version == "s3") {
  stan_model_s3 <- stan_model(file = 'PoissonModel_normal_priors_constrained_s_sens3.stan') # fixed seroprev
}



if (version=="s2") {
  data=  list(USUV_obs =  data_csv$USUV_obs,
              WNV_obs = data_csv$WNV_obs,
              period = data_csv$period,
              location = data_csv$location,  
              m=max(data_csv$USUV_obs), # no of possible values of USUV_obs & WNV_obs. 9 when using all titers, 8 when using 20+, 7 when using 40+
              N=length(data_csv$USUV_obs),
              ages=data_csv$age,
              pWU = 0,
              pUW = 0,
              alphaWU = 0.0001,
              alphaUW = 0.0001)
} else if (version=="s3") {
  # when running model using fixed seroprevalence from standard classification, use these values to set seroprevalence
  load("../Data/prevDataPeriodLocation_20250430.RData") 
  
  data=  list(USUV_obs =  data_csv$USUV_obs,
              WNV_obs = data_csv$WNV_obs,
              period = data_csv$period,
              location = data_csv$location,  
              m=max(data_csv$USUV_obs), # no of possible values of USUV_obs & WNV_obs. 9 when using all titers, 8 when using 20+, 7 when using 40+
              N=length(data_csv$USUV_obs),
              ages=data_csv$age,
              pU1 = prev.perPL[1, 1], 
              pU2 = prev.perPL[2, 1], 
              pU3 = prev.perPL[3, 1], 
              pU4 = prev.perPL[4, 1], 
              pW1 = prev.perPL[5, 1], 
              pW2 = prev.perPL[6, 1], 
              pW3 = prev.perPL[7, 1], 
              pW4 = prev.perPL[8, 1])
  
} else {
  data=  list(USUV_obs =  data_csv$USUV_obs,
              WNV_obs = data_csv$WNV_obs,
              period = data_csv$period,
              location = data_csv$location,  
              m=max(data_csv$USUV_obs), # no of possible values of USUV_obs & WNV_obs. 9 when using all titers, 8 when using 20+, 7 when using 40+
              N=length(data_csv$USUV_obs),
              ages=data_csv$age)
}

# init = list(list(s1U=2,
#                  s1W=3.9,
#                  alphaUW=0.5,
#                  alphaWU=0.5,
#                  pUW=0.8,
#                  pWU=0.2,
#                  qU=0.23,
#                  qW=0.43,
#                  perU = -0.6,
#                  perW=-0.1,
#                  locU = -0.2,
#                  locW =-0.3))


# fewer iterations for testing

if (version == "baseline") {
  fit <- sampling(stan_model_baseline, data = data, chains = 3, cores=3,iter=2000) #, control = list(adapt_delta = 0.99))
} else if (version == "s1") {
  fit <- sampling(stan_model_s1, data = data, chains = 3, cores=3,iter=2000)
} else if (version == "s2") {
  fit <- sampling(stan_model_s2, data = data, chains = 3, cores=3,iter=2000)
} else if (version == "s3") {
  fit <- sampling(stan_model_s3, data = data, chains = 3, cores=3,iter=2000)
}

 
