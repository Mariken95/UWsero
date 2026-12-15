
 
# Parameter estimates ---------------------------------------------------

output.mean.ZTP <- function(Lambda){
  m = Lambda/(1-exp(-Lambda))
  mean <- mean(m)
  lb <- quantile(m,probs = 0.025)
  ub <- quantile(m,probs = 0.975)
  return(c(mean, lb, ub))
  }

output.mean <- function(p){
  mean <- mean(p)
  lb <- quantile(p,probs = 0.025)
  ub <- quantile(p,probs = 0.975)
  return(c(mean, lb, ub))
}


# Seroprevalencd ----------------------------------------------------------

#### calculate difference between model and data

calc.diff <- function(combined_data) {
  combined_data$ratio <- NA
  combined_data$se <- NA
  
    for (ii in 1:8) {
      print(ii)

      # Compute ratio
      seroprev_sim <- combined_data[ii,1] 
      seroprev_obs <- combined_data[ii+8,1] 
      R <- seroprev_sim / seroprev_obs
      
      print(R)
      
      # Compute standard error of the ratio
      total.samples <- combined_data[ii+8,5]
      print(total.samples)
      SE_R <- sqrt(seroprev_sim*(1-seroprev_sim)/total.samples + seroprev_obs*(1-seroprev_obs)/total.samples)
      print(SE_R)

      combined_data$ratio[ii] <- R
      combined_data$se[ii] <- SE_R
          
    }      
    
     return(combined_data)

  }    
#   
# calc.diff <- function(combined_data) {
#   Z <- 1.96
#   combined_data$ratio <- NA
#   combined_data$se <- NA
#   
#   for (ii in 1:8) {
#     print(ii)
#     # Compute standard errors
#     SE_sim <- (combined_data[ii,3] - combined_data[ii,2]) / (2 * Z)
#     SE_obs <- (combined_data[ii+8, 3] - combined_data[ii+8, 2]) / (2 * Z)
#     
#     # Compute ratio
#     seroprev_sim <- combined_data[ii,1] 
#     seroprev_obs <- combined_data[ii+8,1] 
#     R <- seroprev_sim / seroprev_obs
#     
#     print(R)
#     
#     # Compute standard error of the ratio
#     total.samples <- combined_data[ii+8,5]
#     print(total.samples)
#     # SE_R <- R * sqrt((SE_sim / seroprev_sim)^2 + (SE_obs / seroprev_obs)^2)
#     SE_R <- sqrt(seroprev_sim*(1-seroprev_sim)/total.samples + seroprev_obs*(1-seroprev_obs)/total.samples)
#     print(SE_R)
#     
#     combined_data$ratio[ii] <- R
#     combined_data$se[ii] <- SE_R
#     
#     # Confidence interval for the ratio (normal approximation)
#     # CI_R <- c(R - Z * SE_R, R + Z * SE_R)
#     
#   }      
#   
#   return(combined_data)
#   
#   
# } 

  # if (disease=="USUV") {
  #   seroprev_sim <- mean(combined_data$mean[1:4]) 
  #   seroprev_obs <- mean(combined_data$mean[9:12]) 
  #   
  #   CI_sim <- c(mean(combined_data$lb[1:4]), mean(combined_data$ub[1:4]))  # Lower and Upper CI for seroprevalence.x
  #   CI_obs <- c(mean(combined_data$lb[9:12]), mean(combined_data$ub[9:12]))  # Lower and Upper CI for seroprevalence.y
  #   
  # } else if (disease=="WNV") {
  #   seroprev_sim <- mean(combined_data$mean[5:8]) 
  #   seroprev_obs <- mean(combined_data$mean[13:16]) 
  #   
  #   CI_sim <- c(mean(combined_data$lb[5:8]), mean(combined_data$ub[5:8]))  # Lower and Upper CI for seroprevalence.x
  #   CI_obs <- c(mean(combined_data$lb[13:16]), mean(combined_data$ub[13:16]))  # Lower and Upper CI for seroprevalence.y
  #   
  # } else if (disease=="combined"){
  #   seroprev_sim <- mean(combined_data$mean[1:8]) 
  #   seroprev_obs <- mean(combined_data$mean[9:16]) 
  #   
  #   CI_sim <- c(mean(combined_data$lb[1:8]), mean(combined_data$ub[1:8]))  # Lower and Upper CI for seroprevalence.x
  #   CI_obs <- c(mean(combined_data$lb[9:16]), mean(combined_data$ub[9:16]))  # Lower and Upper CI for seroprevalence.y
  #   
  # }
  #   # Compute standard errors
  #   Z <- 1.96
  #   SE_sim <- (CI_sim[2] - CI_sim[1]) / (2 * Z)
  #   SE_obs <- (CI_obs[2] - CI_obs[1]) / (2 * Z)
  #   
  #   # Compute ratio
  #   R <- (seroprev_sim / seroprev_obs) 
  #   
  #   # Compute standard error of the ratio
  #   SE_R <- R * sqrt((SE_sim / seroprev_sim)^2 + (SE_obs / seroprev_obs)^2)
  #   
  #   # Confidence interval for the ratio (normal approximation)
  #   CI_R <- c(R - Z * SE_R, R + Z * SE_R)
  #   return(c(R, CI_R))


# * FOI -------------------------------------------------------------------

calc.true.prevalence <- function(FOI.obs, p.mortality) {
  prev.obs  <- 1-exp(-FOI.obs)
  
  prev.true <- prev.obs/(1-p.mortality+prev.obs*p.mortality)
  FOI.true = -log(1-prev.true)
  
  return(c(FOI.true,prev.true,FOI.obs, prev.obs))
}


# Characterisation antibody response -----------------------------------


# Joint antibody distribution --------------------------------------

calc.joint.ABdistribution <- function(prev.usuv, prev.wnv) {
  # load all three individual distributions
  # multiply each distribution by its prevalence
  
  # usuv antibody response
  usuv.df <- readRDS(paste0("../Output/fits/simulations/abResponseUSUV_", run, ".rds", sep=""))
  usuv.df <- usuv.df[,1:5]
  # divide by total number of simulations to get probability distribution
  usuv.df$norm.sim <- usuv.df$mean / sum(usuv.df$mean) 
  # probability to observe this titer due to usuv and not due to wnv
  usuv.df$prev.adj.usuv <- usuv.df$norm.sim * prev.usuv * (1-prev.wnv)
  
  # wnv antibody response
  wnv.df <- readRDS(paste0("../Output/fits/simulations/abResponseWNV_", run, ".rds", sep=""))
  wnv.df <- wnv.df[,1:5]
  # divide by total number of simulations to get probability distribution
  wnv.df$norm.sim <- wnv.df$mean / sum(wnv.df$mean) 
  # probability to observe this titer due to wnv and not due to usuv
  usuv.df$prev.adj.wnv <- wnv.df$norm.sim * prev.wnv * (1-prev.usuv)
  
  # both antibody response
  both.df <- readRDS(paste0("../Output/fits/simulations/abResponseBOTH_", run, ".rds", sep=""))
  both.df <- both.df[,1:5]
  # divide by total number of simulations to get probability distribution
  both.df$norm.sim <- both.df$mean / sum(both.df$mean) 
  # probability to observe this titer due to infections with both 
  usuv.df$prev.adj.both <- both.df$norm.sim * prev.usuv * prev.wnv
  
  
  # sum up values per cell
  usuv.df$sum <- usuv.df$prev.adj.usuv + usuv.df$prev.adj.wnv + usuv.df$prev.adj.both
  
  # normalise so all cells sum up to 1 with (<40, <40) being equal to (1-prev.usuv) * (1-prev.wnv)
  usuv.df$sum.norm <- usuv.df$sum
  usuv.df$sum.norm[1] <- (1-prev.usuv) * (1-prev.wnv)
  usuv.df$sum.norm[2:64] <- usuv.df$sum.norm[2:64] * ((1-usuv.df$sum.norm[1]) / sum(usuv.df$sum))
  sum(usuv.df$sum.norm)
  
  return(usuv.df)
}


# Classification --------------------------------------------------------

# use antibody response distribution and multiply each entry by the virus-specific prevalence 
# then normalise each cell to calculate the origin of each infection

calc.diagnostic.heatmap <- function(prev.usuv, prev.wnv) {
  
  # usuv antibody response
  usuv.df <- readRDS(paste0("../Output/fits/simulations/abResponseUSUV_", run, ".rds", sep=""))
  usuv.df <- usuv.df[,1:5]
  # divide by total number of simulations to get probability distribution
  usuv.df$norm.sim <- usuv.df$mean / sum(usuv.df$mean) 
  # probability to observe this titer due to usuv and not due to wnv
  usuv.df$prev.adj.usuv <- usuv.df$norm.sim * prev.usuv * (1-prev.wnv)
  
  # wnv antibody response
  wnv.df <- readRDS(paste0("../Output/fits/simulations/abResponseWNV_", run, ".rds", sep=""))
  wnv.df <- wnv.df[,1:5]
  # divide by total number of simulations to get probability distribution
  wnv.df$norm.sim <- wnv.df$mean / sum(wnv.df$mean) 
  # probability to observe this titer due to wnv and not due to usuv
  usuv.df$prev.adj.wnv <- wnv.df$norm.sim * prev.wnv * (1-prev.usuv)
  
  # both antibody response
  both.df <- readRDS(paste0("../Output/fits/simulations/abResponseBOTH_", run, ".rds", sep=""))
  both.df <- both.df[,1:5]
  # divide by total number of simulations to get probability distribution
  both.df$norm.sim <- both.df$mean / sum(both.df$mean) 
  # probability to observe this titer due to infections with both 
  usuv.df$prev.adj.both <- both.df$norm.sim * prev.usuv * prev.wnv
  
  # normalise such that each value shows the probability that observation is due to infection with X
  usuv.df$prev.adj.usuv.norm <- usuv.df$prev.adj.usuv / (usuv.df$prev.adj.usuv + usuv.df$prev.adj.wnv + usuv.df$prev.adj.both)
  usuv.df$prev.adj.wnv.norm <- usuv.df$prev.adj.wnv / (usuv.df$prev.adj.usuv + usuv.df$prev.adj.wnv + usuv.df$prev.adj.both)
  usuv.df$prev.adj.both.norm <- usuv.df$prev.adj.both / (usuv.df$prev.adj.usuv + usuv.df$prev.adj.wnv + usuv.df$prev.adj.both)
  
  # determine which infection is most likely
  usuv.df <- usuv.df %>%
    mutate(dominant = case_when(
      prev.adj.wnv.norm > prev.adj.usuv.norm & prev.adj.wnv.norm > prev.adj.both.norm ~ "WNV",
      prev.adj.usuv.norm > prev.adj.wnv.norm & prev.adj.usuv.norm > prev.adj.both.norm ~ "USUV",
      prev.adj.both.norm > prev.adj.wnv.norm & prev.adj.both.norm > prev.adj.usuv.norm ~ "Both",
      TRUE ~ "Tie"))
  
  # add default classification
  usuv.df <- usuv.df %>%
    # translate to real titer values to be able to determine 4-fold difference
    mutate(usuvTiter.real = case_when(usuvTiter == 0 ~ 20,
                                      usuvTiter == 1 ~ 40,
                                      usuvTiter == 2 ~ 80,
                                      usuvTiter == 3 ~ 160,
                                      usuvTiter == 4 ~ 320,
                                      usuvTiter == 5 ~ 640,
                                      usuvTiter == 6 ~ 1280,
                                      usuvTiter == 7 ~ 2560),
           wnvTiter.real = case_when(wnvTiter == 0 ~ 20,
                                     wnvTiter == 1 ~ 40,
                                     wnvTiter == 2 ~ 80,
                                     wnvTiter == 3 ~ 160,
                                     wnvTiter == 4 ~ 320,
                                     wnvTiter == 5 ~ 640,
                                     wnvTiter == 6 ~ 1280,
                                     wnvTiter == 7 ~ 2560)) %>%
    mutate(default.classif = case_when(
      # mutate(SeroResultWNV = frnt_wnv >= 80 & frnt_wnv >= 4*frnt_usuv, 1, 0)) %>%
      wnvTiter.real >= 80 & wnvTiter.real >= 4*usuvTiter.real ~ "WNV",
      # mutate(SeroResultUsutu = frnt_usuv >= 160 & frnt_usuv >= 4*frnt_wnv, 1, 0)) %>%
      usuvTiter.real >= 160 & usuvTiter.real >= 4*wnvTiter.real ~ "USUV",
      
      wnvTiter.real >= 80 & usuvTiter.real >= 160 & (wnvTiter.real < 4*usuvTiter.real | usuvTiter.real < 4*wnvTiter.real) ~ "Both",
      
      TRUE ~ "Negative"))
  
  return(usuv.df)
}


# * binary -----------------------------------------------------------
calc.diagnostic.heatmap.binary <- function(prev.usuv, prev.wnv) {
  
  # usuv antibody response
  usuv.df <- readRDS(paste0("../Output/fits/simulations/abResponseUSUV_", run, ".rds", sep=""))
  usuv.df <- usuv.df[,1:5]
  # divide by total number of simulations to get probability distribution
  usuv.df$norm.sim <- usuv.df$mean / sum(usuv.df$mean) 
  # probability to observe this titer due to usuv and not due to wnv
  usuv.df$prev.adj.usuv <- usuv.df$norm.sim * prev.usuv * (1-prev.wnv)
  
  # wnv antibody response
  wnv.df <- readRDS(paste0("../Output/fits/simulations/abResponseWNV_", run, ".rds", sep=""))
  wnv.df <- wnv.df[,1:5]
  # divide by total number of simulations to get probability distribution
  wnv.df$norm.sim <- wnv.df$mean / sum(wnv.df$mean) 
  # probability to observe this titer due to wnv and not due to usuv
  usuv.df$prev.adj.wnv <- wnv.df$norm.sim * prev.wnv * (1-prev.usuv)
  
  # both antibody response
  both.df <- readRDS(paste0("../Output/fits/simulations/abResponseBOTH_", run, ".rds", sep=""))
  both.df <- both.df[,1:5]
  # divide by total number of simulations to get probability distribution
  both.df$norm.sim <- both.df$mean / sum(both.df$mean) 
  # probability to observe this titer due to infections with both 
  usuv.df$prev.adj.both <- both.df$norm.sim * prev.usuv * prev.wnv
  
  # normalise such that each value shows the probability that observation is due to infection with X
  usuv.df$prev.adj.usuv.norm <- (usuv.df$prev.adj.usuv + usuv.df$prev.adj.both) / (usuv.df$prev.adj.usuv + usuv.df$prev.adj.wnv + usuv.df$prev.adj.both)
  usuv.df$prev.adj.wnv.norm <- (usuv.df$prev.adj.wnv + usuv.df$prev.adj.both) / (usuv.df$prev.adj.usuv + usuv.df$prev.adj.wnv + usuv.df$prev.adj.both)

  # determine which infection is most likely
  usuv.df <- usuv.df %>%
    mutate(dominant = case_when(
      prev.adj.wnv.norm > prev.adj.usuv.norm ~ "WNV",
      prev.adj.usuv.norm > prev.adj.wnv.norm ~ "USUV",
      TRUE ~ "Tie"))
  
  return(usuv.df)
}

# * calculate sens/spec -------------------------------------------

## sensitivity usutu
# all green and blue numbers in green and blue cells / (all green and blue numbers in green and blue cells + all green and blue numbers in pink cells)

## specificity usutu
# all pink numbers in pink cells / ( all pink numbers in pink cells + all pink numbers in green and blue cells)

calc.metrics.usuv <- function(heatmap.df) {
  
  TP.usuv <- heatmap.df %>%
    filter(dominant == "USUV" | dominant == "Both") %>%
    mutate(TP.usuv = sum.norm * (prev.adj.usuv.norm +  prev.adj.both.norm))
  TP.usuv <- sum(TP.usuv$TP.usuv)
  # print(TP.usuv)
  
  FN.usuv <- heatmap.df %>%
    filter(dominant == "WNV" | dominant == "Negative") %>%
    mutate(FN.usuv = sum.norm * (prev.adj.usuv.norm +  prev.adj.both.norm))
  FN.usuv <- sum(FN.usuv$FN.usuv)
  
  TN.usuv <- heatmap.df %>%
    filter(dominant == "WNV" | dominant == "Negative") %>%
    mutate(TN.usuv = sum.norm * (prev.adj.wnv.norm))
  TN.usuv <- sum(TN.usuv$TN.usuv)
  # also count the negatives in the 0,0 cell
  TN.usuv <- TN.usuv + heatmap.df$sum.norm[1]
  
  FP.usuv <- heatmap.df %>%
    filter(dominant == "USUV" | dominant == "Both") %>%
    mutate(FP.usuv = sum.norm * (prev.adj.wnv.norm))
  FP.usuv <- sum(FP.usuv$FP.usuv)
  
  sensitivity <- TP.usuv / (TP.usuv + FN.usuv)
  specificity <- TN.usuv / (TN.usuv + FP.usuv)
  
  return(c(sensitivity, specificity))
}

calc.metrics.wnv <- function(heatmap.df) {
  
  TP.wnv <- heatmap.df %>%
    filter(dominant == "WNV" | dominant == "Both") %>%
    mutate(TP.wnv = sum.norm * (prev.adj.wnv.norm +  prev.adj.both.norm))
  TP.wnv <- sum(TP.wnv$TP.wnv)
  print(TP.wnv)
  
  FN.wnv <- heatmap.df %>%
    filter(dominant == "USUV" | dominant == "Negative" ) %>%
    mutate(FN.wnv = sum.norm * (prev.adj.wnv.norm +  prev.adj.both.norm))
  FN.wnv <- sum(FN.wnv$FN.wnv)
  print(FN.wnv)
  print(TP.wnv / (TP.wnv + FN.wnv))
  
  TN.wnv <- heatmap.df %>%
    filter(dominant == "USUV" | dominant == "Negative") %>%
    mutate(TN.wnv = sum.norm * (prev.adj.usuv.norm))
  TN.wnv <- sum(TN.wnv$TN.wnv)
  # also count the negatives in the 0,0 cell
  TN.wnv <- TN.wnv + heatmap.df$sum.norm[1]
  
  FP.wnv <- heatmap.df %>%
    filter(dominant == "WNV" | dominant == "Both") %>%
    mutate(FP.wnv = sum.norm * (prev.adj.usuv.norm))
  FP.wnv <- sum(FP.wnv$FP.wnv)
  
  sensitivity <- TP.wnv / (TP.wnv + FN.wnv)
  specificity <- TN.wnv / (TN.wnv + FP.wnv)
  
  # return(c(sensitivity, specificity))
  return(c(sensitivity, specificity, TP.wnv, FN.wnv, TN.wnv, FP.wnv))
}


analyse.diagnostic.perf <- function(prev.usuv.scenario, prev.wnv.scenario, # for which possible prevalence to analyse performance
                                    prev.usuv.result, prev.wnv.results, # for which prevalence to optimise classification (best estimate)
                                    classification) { # which algorithm to use, default/classic or model-based
# browser()
  
  # calculate frequency and diagnosis for specific prevalence
  print(prev.wnv.scenario)
  joint.dist <- calc.joint.ABdistribution(prev.usuv=prev.usuv.scenario, prev.wnv=prev.wnv.scenario)
  joint.dist <- joint.dist[,c(4,5,11)]
  
  heatmap.df <- calc.diagnostic.heatmap(prev.usuv=prev.usuv.scenario, prev.wnv=prev.wnv.scenario)
  heatmap.df <- heatmap.df[,c(4,5, 10:13)]
  heatmap.df$sum.norm <- joint.dist$sum.norm
  
  # calculate diagnosis baesd on pre-specified prevalence 
  heatmap.class <- calc.diagnostic.heatmap(prev.usuv=prev.usuv.result, prev.wnv=prev.wnv.result) # classification used pre-determine prev

  if (classification=="model-based fixed") {
  # fixed classification algorithm to estimated prevalence
      # print(sum(heatmap.df$dominant=="USUV"))
  heatmap.df$dominant <- heatmap.class$dominant # use classification of 0.1/0.05 heatmap
      # print(sum(heatmap.df$dominant=="USUV"))
  
  } else if (classification=="default") {
  # use classification based on standard algorithm
  heatmap.df$dominant <- heatmap.class$default.classif
  }
  
  # set NaN prevalences to 0 (the case for all negatives with 0,0 titer)
  heatmap.df$prev.adj.usuv.norm <- ifelse(is.nan(heatmap.df$prev.adj.usuv.norm), 0,  heatmap.df$prev.adj.usuv.norm)
  heatmap.df$prev.adj.wnv.norm <- ifelse(is.nan(heatmap.df$prev.adj.wnv.norm), 0,  heatmap.df$prev.adj.wnv.norm)
  heatmap.df$prev.adj.both.norm <- ifelse(is.nan(heatmap.df$prev.adj.both.norm), 0,  heatmap.df$prev.adj.both.norm)
  
  usuv.metrics <- calc.metrics.usuv(heatmap.df = heatmap.df)
  wnv.metrics <- calc.metrics.wnv(heatmap.df = heatmap.df)
  
  results <- as.data.frame(cbind(prev.usuv.scenario, usuv.metrics[1], usuv.metrics[2], 
                                 prev.wnv.scenario, wnv.metrics[1], wnv.metrics[2]))
  colnames(results) <- c("prev.usuv", "sens.usuv", "spec.usuv", "prev.wnv", "sens.wnv", "spec.wnv")

  # results <- as.data.frame(cbind(prev.usuv.scenario, usuv.metrics[1], usuv.metrics[2], 
  #                                prev.wnv.scenario, wnv.metrics[1], wnv.metrics[2],
  #                                wnv.metrics[3], wnv.metrics[4], wnv.metrics[5], wnv.metrics[6]))
  # colnames(results) <- c("prev.usuv", "sens.usuv", "spec.usuv", "prev.wnv", "sens.wnv", "spec.wnv",
  #                        "TP.wnv", "FN.wnv", "TN.wnv", "FP.wnv")

    return(results)
}


# ARCHIVE -----------------------------------------------------------------


# # * Simulated sens spec calculation ---------------------------------------------------
# 
# # Function to classify infections based on titer thresholds. 
# # using same classification for all prevalences
# classify_infections.fixed <- function(data, usuv_threshold, wnv_threshold) {
#   data$pred_usuv <- ifelse(data$usuvTiter >= usuv_threshold | data$usuvTiter==1 & data$wnvTiter==0, 1, 0)
#   data$pred_wnv <- ifelse((data$wnvTiter >= wnv_threshold & data$usuvTiter < usuv_threshold) | data$wnvTiter>6, 1, 0)
#   return(data)
# }
# 
# # using classification specific to prevalence
# classify_infections.update <- function(data, diagnostic.heatmap) {
#   # browser()
#   data <- left_join(x=data, y=diagnostic.heatmap, by=c("usuvTiter", "wnvTiter"))
#   data <- data %>% select(usuvTiter, wnvTiter, usuv.infection, wnv.infection, dominant)
#   data$pred_usuv <- ifelse(data$dominant == "USUV" | data$dominant == "Both", 1, 0)
#   data$pred_usuv <- ifelse(data$dominant == "Tie", 2, data$pred_usuv) # don't count <40 titers
#   
#   data$pred_wnv <- ifelse(data$dominant == "WNV" | data$dominant == "Both", 1, 0)
#   data$pred_wnv <- ifelse(data$dominant == "Tie", 2, data$pred_wnv) # don't count <40 titers
#   
#   return(data)
# }
# # Function to calculate sensitivity and specificity
# calc_metrics <- function(true_labels, predicted_labels) {
#   TP <- sum(true_labels == 1 & predicted_labels == 1)
#   TN <- sum(true_labels == 0 & predicted_labels == 0)
#   FP <- sum(true_labels == 0 & predicted_labels == 1)
#   FN <- sum(true_labels == 1 & predicted_labels == 0)
#   
#   sensitivity <- TP / (TP + FN)
#   specificity <- TN / (TN + FP)
#   
#   return(list(sensitivity = sensitivity, specificity = specificity))
# }
# 
# # Wrapper to simulate data, classify, and calculate metrics
# analyze_diagnostic_performance <- function(params, data, usuv_threshold, wnv_threshold, prev.usuv=NA, prev.wnv=NA) {
#   # browser()
#   simulated_data <- simulate_titers(params, data, prev.usuv, prev.wnv, output.type="individual")
#   
#   heatmap.df <- calc.diagnostic.heatmap(prev.usuv, prev.wnv) # fix classification
#   
#   # Apply classification algorithm
#   classified_data <- classify_infections.fixed(simulated_data, usuv_threshold, wnv_threshold)
#   # classified_data <- classify_infections.update(simulated_data, heatmap.df)
#   
#   # Calculate metrics for Usutu
#   usuv_metrics <- calc_metrics(classified_data$usuv.infection, classified_data$pred_usuv)
#   
#   # Calculate metrics for WNV
#   wnv_metrics <- calc_metrics(classified_data$wnv.infection, classified_data$pred_wnv)
#   
#   results <- as.data.frame(cbind(prev.usuv, usuv_metrics$sensitivity, usuv_metrics$specificity, 
#                                  prev.wnv, wnv_metrics$sensitivity, wnv_metrics$specificity))
#   colnames(results) <- c("prev.usuv", "sens.usuv", "spec.usuv", "prev.wnv", "sens.wnv", "spec.wnv")
#   return(results)
# }


# ** run ------------------------------------------------------------------

# posteriorSample <- as.data.frame(t(colMeans(posterior)))
# 
# # run once for one prevalence
# result.prev <- analyze_diagnostic_performance(params = posteriorSample, data=data.sim, 
#                                               prev.usuv=0.1, prev.wnv=0.8, 
#                                               usuv_threshold = 2, wnv_threshold = 1)
# print(result.prev)
# 
# # run one for a set of prevalences
# result.prev <- data.frame()
# for (ii in c(0.05, 0.1, 0.2)) {
#   for (jj in c(0.05, 0.1, 0.2)) {
#     result.ii <- analyze_diagnostic_performance(params = posteriorSample, data=data.sim, 
#                                                 prev.usuv=jj, prev.wnv=ii, 
#                                                 usuv_threshold = 2, wnv_threshold = 1)
#     
#     result.prev <- rbind(result.prev, result.ii)
#   }
# }
# 
# # run many times for a set of prevalences
# prevalence_values <- c(0.05, 0.1, 0.2)
# n_simulations <- 100  # Adjust as needed
# 
# # Create an empty list to store results
# all_results <- list()
# 
# # Loop over prevalence values
# for (prev_usuv in prevalence_values) {
#   for (prev_wnv in prevalence_values) {
#     
#     # Create a temporary list to store simulation results
#     sim_results <- list()
#     
#     for (sim in 1:n_simulations) {
#       sim_results[[sim]] <- analyze_diagnostic_performance(params = posteriorSample, data = data.sim, 
#                                                            prev.usuv = prev_usuv, prev.wnv = prev_wnv, 
#                                                            usuv_threshold = 2, wnv_threshold = 1)
#     }
#     
#     # Combine simulations into a single data frame and compute mean for all metrics
#     sim_results_df <- bind_rows(sim_results) %>%
#       summarise(across(everything(), mean, na.rm = TRUE)) %>%
#       mutate(prev.usuv = prev_usuv, prev.wnv = prev_wnv)
#     
#     # Store in the results list
#     all_results <- append(all_results, list(sim_results_df))
#   }
# }
# 
# # Combine all results into a final data frame
# result.prev <- bind_rows(all_results)
# 
# 
# 
# # ** plot -----------------------------------------------------------------
# 
# # sensitivity
# df_long <- result.prev %>%
#   pivot_longer(cols = c(sens.usuv, sens.wnv), names_to = "virus", values_to = "sensitivity")
# 
# # Plot
# ggplot(df_long, aes(x = prev.wnv, y = sensitivity, color = virus, linetype = factor(prev.usuv))) +
#   geom_line(linewidth = 1.2) +
#   geom_point(size = 3) +
#   scale_color_manual(values = c("sens.usuv" = "yellowgreen", "sens.wnv" = "hotpink3"),
#                      labels = c("Usutu Virus", "West Nile Virus")) +
#   ylim(0.7,1) +
#   labs(
#     x = "WNV prevalence",
#     y = "Sensitivity",
#     color = "Virus",
#     linetype = "USUV prevalence"
#   ) +
#   theme_bw() +
#   theme()
# 
# ggsave(paste0("../Output/Plots/results/", run, "_sensitivity.prevs.simulated.fixedclass.png"), width=7, height=4, bg="white")
# 
# # specificity
# df_long <- result.prev %>%
#   pivot_longer(cols = c(spec.usuv, spec.wnv), names_to = "virus", values_to = "specificity")
# 
# # Plot
# ggplot(df_long, aes(x = prev.wnv, y = specificity, color = virus, linetype = factor(prev.usuv))) +
#   geom_line(linewidth = 1.2) +
#   geom_point(size = 3) +
#   scale_color_manual(values = c("spec.usuv" = "yellowgreen", "spec.wnv" = "hotpink3"),
#                      labels = c("Usutu Virus", "West Nile Virus")) +
#   ylim(0.7,1) +
#   labs(
#     x = "WNV prevalence",
#     y = "Specificity",
#     color = "Virus",
#     linetype = "USUV prevalence"
#   ) +
#   theme_bw() +
#   theme()
# 
# ggsave(paste0("../Output/Plots/results/", run, "_specificity.prevs.simulated.fixedclass.png"), width=7, height=4, bg="white")
# 
