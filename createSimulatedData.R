# Create simulated data to validate inference

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

source('loadAll.R') # load 'simulate_titers' function


# Create dataset ----------------------------------------------------------

# variables: age, period, region, N (no of observations), m (max value of titer)
N = 1742 # same length as real data

simData <- data.frame(period = sample(x=c(1,2), size=N, replace=T),
                      location = sample(x=c(1,2), size=N, replace=T),
                      age = sample(x=c(1,2), size=N, replace=T),
                      N = rep(N, times=N),
                      m = rep(7, times=N)) # 7 for 40+ titers, 8 for 20+ titers



# Set parameters ----------------------------------------------------------


# * set 1 -----------------------------------------------------------------

params1 <- data.frame(qU = 0.2, # foi
                      qW = 0.5,
                      perU = 0, # coefficient 
                      perW = 0.5,
                      locU = 0.2, # coefficient 
                      locW = -0.3,
                      s1U = 2, # Titre response as consequence of homologous infection
                      s1W = 3,
                      pUW = 0.8, # Probability of cross-reactive response in USUV titre due to WNV infection
                      pWU = 0.2,
                      alphaUW = 0.7,
                      alphaWU = 0.2)

params1$sUW = params1$s1W * params1$alphaUW # Extent of cross-reactive response in USUV titre due to WNV infection
params1$sWU = params1$s1U * params1$alphaWU

simTiter1 <- simulate_titers(params = params1, data=simData, output.type="individual")
simulatedData1 <- as.data.frame(cbind(simTiter1[,1:2], simData[,1:3]))
colnames(simulatedData1) <- c("USUV_obs", "WNV_obs", "period", "location", "age")

write.csv(x=simulatedData1, file="../Data/simulatedData1.csv", row.names = F)


# * set 2 -----------------------------------------------------------------

params2 <- data.frame(qU = 0.3, # foi
                      qW = 0.05,
                      perU = 0.5, # coefficient 
                      perW = -0.5,
                      locU = -0.2, # coefficient 
                      locW = 0.7,
                      s1U = 4, # Titre response as consequence of homologous infection
                      s1W = 2,
                      pUW = 0.2, # Probability of cross-reactive response in USUV titre due to WNV infection
                      pWU = 0.1,
                      alphaUW = 0.5,
                      alphaWU = 0.5)

params2$sUW = params2$s1W * params2$alphaUW # Extent of cross-reactive response in USUV titre due to WNV infection
params2$sWU = params2$s1U * params2$alphaWU

simTiter2 <- simulate_titers(params = params2, data=simData, output.type="individual")
simulatedData2 <- as.data.frame(cbind(simTiter2[,1:2], simData[,1:3]))
colnames(simulatedData2) <- c("USUV_obs", "WNV_obs", "period", "location", "age")

write.csv(x=simulatedData2, file="../Data/simulatedData2.csv", row.names = F)

# * set 3 -----------------------------------------------------------------

params3 <- data.frame(qU = 0.1, # foi
                      qW = 0.2,
                      perU = -0.6, # coefficient 
                      perW = 0.2,
                      locU = -0.2, # coefficient 
                      locW = 1,
                      s1U = 5, # Titre response as consequence of homologous infection
                      s1W = 3,
                      pUW = 0.6, # Probability of cross-reactive response in USUV titre due to WNV infection
                      pWU = 0.5,
                      alphaUW = 0.7,
                      alphaWU = 0.3)

params3$sUW = params3$s1W * params3$alphaUW # Extent of cross-reactive response in USUV titre due to WNV infection
params3$sWU = params3$s1U * params3$alphaWU
                      
simTiter3 <- simulate_titers(params = params3, data=simData, output.type="individual")
simulatedData3 <- as.data.frame(cbind(simTiter3[,1:2], simData[,1:3]))
colnames(simulatedData3) <- c("USUV_obs", "WNV_obs", "period", "location", "age")

write.csv(x=simulatedData3, file="../Data/simulatedData3.csv", row.names = F)
