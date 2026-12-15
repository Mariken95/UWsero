
# print("USUV response")
# mean.and.var.ZTP(Chains$s1U)
# print("WNV response")
# mean.and.var.ZTP(Chains$s1W)
#  
# print("seroprev USUV")
# PU= 1-exp(-Chains$qU)
# mean.and.ci(PU,digits=2)
# 
# print("seroprev WNV")
# PW= 1-exp(-Chains$qW)
# mean.and.ci(PW)
# 
# print("prob WNV -> USUV ")
# mean.and.ci(Chains$pWU)
# 
# print("prob USUV -> WNV ")
# mean.and.ci(Chains$pUW)
# 
# cat("s WNV -> USUV (increase in USUV due to WNV \ngiven cross-reactive response happens) ")
# mean.and.var.ZTP(Chains$sWU)
# 
# cat("s USUV -> WNV (increase in WNV due to USUV \ngiven cross-reactive response happens)")
# mean.and.var.ZTP(Chains$sUW)
#  
# mean.increase.crossreactivity <- function(Lambda, p){
#   X=c()
#   for(k in 1:length(p)){
#     m = Lambda[k]/(1-exp(-Lambda[k]))
#     X[k] =p[k]*m
#   }
#   print('Mean')
#   mean.and.ci(X,digits = 3)
# 
# }
# 
# print("Increase in USUV due to WNV infection")
# mean.increase.crossreactivity(Chains$sWU,Chains$pWU)
# 
# print("Increase in WNV due to USUV infection")
# mean.increase.crossreactivity(Chains$sUW,Chains$pUW)
# 
# print("Period 2 USUV OR")
# mean.and.ci(exp(Chains$perU) )
# print("Period 2 WNV OR")
# mean.and.ci(exp(Chains$perW) )
# print("Location 2 USUV OR")
# mean.and.ci(exp(Chains$locU) )
# print("Location 2 WNV OR")
# mean.and.ci(exp(Chains$locW) )
#  
# 
# n1=length(which(data_csv$location==1 & data_csv$period==1))
# n2=length(which(data_csv$location==2 & data_csv$period==1))
# 
# n3=length(which(data_csv$location==1 & data_csv$period==2))
# n4=length(which(data_csv$location==2 & data_csv$period==2))
# 
# n = n1+n2+n3+n4
# 
# n1=n1/n
# n2=n2/n
# n3=n3/n
# n4=n4/n
# print("Weighted USUV FOI")
# A1=1-exp(-Chains$qU)
# A2=1-exp(-Chains$qU*exp(Chains$locU) ) 
# A3=1-exp(-Chains$qU*exp(Chains$perU) ) 
# A4=1-exp(-Chains$qU*exp(Chains$locU)*exp(Chains$perU) )
# 
# mean.and.ci(n1*A1+n2*A2+n3*A3+n4*A4,digits = 3)
# 
# print("Weighted WNV FOI")
# A1=1-exp(-Chains$qW)
# A2=1-exp(-Chains$qW*exp(Chains$locW) ) 
# A3=1-exp(-Chains$qW*exp(Chains$perW) ) 
# A4=1-exp(-Chains$qW*exp(Chains$locW)*exp(Chains$perW) )
# 
# mean.and.ci(n1*A1+n2*A2+n3*A3+n4*A4)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
library(tidyverse)

source("functions_results.R")
run <- "20250811_1"
load(paste0(file = "../Output/fits/", run, ".rds"))
Chains= rstan::extract(fit)


# Parameter estimates ---------------------------------------------------

# Main response parameters
sU <- output.mean.ZTP(Chains$s1U)
sW <- output.mean.ZTP(Chains$s1W)
sUW <- output.mean.ZTP(Chains$sUW)
sWU <- output.mean.ZTP(Chains$sWU)
pWU <- output.mean(Chains$pWU)
pUW <- output.mean(Chains$pUW)

outputParams <- as.data.frame(rbind(sU, sW, sUW, sWU, pWU, pUW))
colnames(outputParams) <- c("mean", "lb", "ub")
outputParams$param <- c("USUV -> USUV \nresponse", "WNV -> WNV \nresponse", 
                        "USUV -> WNV \nresponse", "WNV -> USUV \nresponse", 
                        "Probability of \nWNV -> USUV \nresponse", "Probability of \nUSUV -> WNV \nresponse")
outputParams <- outputParams %>% 
  mutate(param = factor(param, levels=c("USUV -> USUV \nresponse", "WNV -> WNV \nresponse", 
                                        "WNV -> USUV \nresponse", "USUV -> WNV \nresponse", 
                                        "Probability of \nWNV -> USUV \nresponse", "Probability of \nUSUV -> WNV \nresponse"))) 

p1 <-
ggplot(data=outputParams[1:2,]) +
  geom_point(aes(x=mean, y=reorder(param, desc(param))), size=3) +
  geom_linerange(aes(xmin = lb, xmax = ub, y=param)) +
  xlab("Titre") + ylab("") +
  scale_x_continuous(breaks=c(1, 2, 3, 4, 5, 6, 7),
                   labels=c("40", "80", "160", "320", "640", "1280", "2560"),
                   limits = c(1, 7)) +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())

p2 <-
ggplot(data=outputParams[5:6,]) +
  geom_point(aes(x=mean, y=reorder(param, desc(param))), size=3) +
  geom_linerange(aes(xmin = lb, xmax = ub, y=param)) +
  xlim(0,1) +
  xlab("Probability") + ylab("") +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())

p3 <-
  ggplot(data=outputParams[3:4,]) +
  geom_point(aes(x=mean, y=reorder(param, desc(param))), size=3) +
  geom_linerange(aes(xmin = lb, xmax = ub, y=param)) +
  xlab("Titre") + ylab("") +
  scale_x_continuous(breaks=c(1, 2, 3, 4, 5, 6, 7),
                     labels=c("40", "80", "160", "320", "640", "1280", "2560"),
                     limits = c(1, 7)) +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())

param.plots <- (p1 + p2 +p3)  
  # plot_layout(heights = c(2, 1)) + 
  # plot_annotation(tag_levels = 'A') 
param.plots 

ggsave(filename=paste0("../Output/Plots/results/", run, "_params_cols.png", sep=""), 
       plot=param.plots, 
       width=12, height=2, bg="white")

# for s2
# param.plots <- p1
# param.plots 
# ggsave(filename=paste0("../Output/Plots/results/", run, "_params.png", sep=""), 
#        plot=param.plots, 
#        width=6, height=2, bg="white")

# analyses for text
20*2^sU
20*2^sW

20*2^sUW
20*2^sWU


# * Seroprevalence --------------------------------------------------------

# ** mean comparison ------------------------------------------------------

prevU1 <- output.mean(Chains$pU1) # period 1, south
prevU2 <- output.mean(Chains$pU2) # period 2, south
prevU3 <- output.mean(Chains$pU3) # period 1, north
prevU4 <- output.mean(Chains$pU4) # period 2, north

prevW1 <- output.mean(Chains$pW1) # period 1, south
prevW2 <- output.mean(Chains$pW2) # period 2, south
prevW3 <- output.mean(Chains$pW3) # period 1, north
prevW4 <- output.mean(Chains$pW4) # period 2, north

prevs <- as.data.frame(rbind(prevU1, prevU2, prevU3, prevU4, prevW1, prevW2, prevW3, prevW4))
colnames(prevs) <- c("mean", "lb", "ub")
prevs$region <- c("South", "South", "North", "North", 
                   "South", "South", "North", "North")
prevs$period <- c("1", "2", "1", "2",
                         "1", "2", "1", "2")
prevs$disease <- c("USUV", "USUV", "USUV", "USUV", 
                   "WNV", "WNV", "WNV", "WNV")
# prevs$combined_label <- c("Period 1 \nSouth", "Period 2 \nSouth", "Period 1 \nNorth", "Period 2 \nNorth", 
#                           "Period 1 \nSouth", "Period 2 \nSouth", "Period 1 \nNorth", "Period 2 \nNorth")
prevs$combined_label <- c("South \nPeriod 1", "South \nPeriod 2", "North \nPeriod 1", "North \nPeriod 2", 
                          "South \nPeriod 1", "South \nPeriod 2", "North \nPeriod 1", "North \nPeriod 2")
prevs$colour_groups <- c("Model-based \nclassification: USUV\n", "Model-based \nclassification: USUV\n", 
                         "Model-based \nclassification: USUV\n", "Model-based \nclassification: USUV\n", 
                         "Model-based \nclassification: WNV\n", "Model-based \nclassification: WNV\n", 
                         "Model-based \nclassification: WNV\n", "Model-based \nclassification: WNV\n")

load("../Data/prevDataPeriodLocation_20250430.RData") # prevalence from data using classic algorithm
# load("../Data/prevDataPeriodLocation_songthrush.RData") # prevalence from data using classic algorithm

# Add a 'type' column to differentiate 'mean' and 'percent'
prevs$type <- "sim"
prevs$total.pos <- NA # add those columns so that they can be merged with observed data
prevs$total.samples <- NA
prev.perPL$type <- "obs"
prev.perPL$colour_groups <- "Threshold-based classification"

# Combine both datasets for simpler plotting
combined_data <- rbind(prevs[, c("mean", "lb", "ub", "disease", "total.samples", "total.pos", "combined_label", "type", "colour_groups")],
                       prev.perPL[, c("mean", "lb", "ub", "disease", "total.samples", "total.pos", "combined_label", "type", "colour_groups")])


ggplot(data=combined_data) +
# ggplot(data=prevs) + # only model-based results
  facet_wrap(~disease) +
  geom_point(aes(x=combined_label, y=mean, group=type, colour=colour_groups), 
             position = position_dodge2(width = 0.6), size=3) +
  geom_linerange(aes(ymin = lb, ymax = ub, x=combined_label, group=type, colour=colour_groups),
                 position = position_dodge2(width = 0.6)) +
  xlab("") + ylab("Proportion of positive samples") +
  scale_colour_manual(values=c("yellowgreen", "hotpink3", "black")) +
  theme_bw() +
  theme(legend.title = element_blank(),
        panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
        strip.background = element_rect(fill="white"))

ggsave(filename=paste0("../Output/Plots/results/", run, "_seroprev.png", sep=""), 
       width=7, height=4, bg="white")


# analyses for text

# ##  mean seroprev
# mean(combined_data$mean[1:4]) # 0.107
# mean(combined_data$mean[5:8]) # 0.042
# mean(combined_data$mean[9:16]) # 0.047
# #### calculate difference between model and data
# 
# calc.diff(disease="USUV", combined_data=combined_data)
# calc.diff(disease="WNV", combined_data=combined_data)
# 
# with.diff <- calc.diff(combined_data=combined_data)
# 
# #### calculate difference between USUV and WNV 
# 
# 
# # Given estimates and their confidence intervals
# sero_usuv <- c(Chains$pU1, Chains$pU2, Chains$pU3, Chains$pU4)
# sero_wnv <- c(Chains$pW1, Chains$pW2, Chains$pW3, Chains$pW4)
# 
# mean(sero_usuv) ; mean(sero_wnv)
# 
# ratio <- sero_usuv / sero_wnv
# mean(ratio)
# 
# # Equal-tailed 95% credible interval:
# quantile(ratio, c(0.025, 0.975), na.rm = TRUE)

# ** full posteriors ------------------------------------------------------

prevU1 <- Chains$pU1 # period 1, south
prevU2 <- Chains$pU2 # period 2, south
prevU3 <- Chains$pU3 # period 1, north
prevU4 <- Chains$pU4 # period 2, north

prevW1 <- Chains$pW1 # period 1, south
prevW2 <- Chains$pW2 # period 2, south
prevW3 <- Chains$pW3 # period 1, north
prevW4 <- Chains$pW4 # period 2, north

prevs <- as.data.frame(c(prevU1, prevU2, prevU3, prevU4, prevW1, prevW2, prevW3, prevW4))
colnames(prevs) <- c("seroprevalence")

prevs$region <- c(rep("South", times=3000*2), rep("North", times=3000*2), rep("South", times=3000*2), rep("North", times=3000*2))

prevs$period <- c(rep("1", times=3000), rep("2", times=3000), rep("1", times=3000), rep("2", times=3000),
                  rep("1", times=3000), rep("2", times=3000), rep("1", times=3000), rep("2", times=3000))

prevs$disease <- c(rep("USUV", times=3000*4), rep("WNV", times=3000*4))

prevs$combined_label <- c(rep("South \nPeriod 1", times=3000), rep( "South \nPeriod 2", times=3000), rep("North \nPeriod 1", times=3000), rep("North \nPeriod 2", times=3000),
                          rep("South \nPeriod 1", times=3000), rep( "South \nPeriod 2", times=3000), rep("North \nPeriod 1", times=3000), rep("North \nPeriod 2", times=3000))
  
prevs$colour_groups <- c(rep("Model estimate: USUV", times=3000*4), rep("Model estimate: WNV", times=3000*4))

# load("../Data/prevDataPeriodLocation_20250430.RData") # prevalence from data using classic algorithm
load("../Data/prevDataPeriodLocation_20260519.RData") # prevalence from data using classic algorithm
# load("../Data/prevDataPeriodLocation_songthrush.RData") # prevalence from data using classic algorithm

# Add a 'type' column to differentiate 'mean' and 'percent'
prevs$type <- "sim"
prev.perPL$type <- "obs"
prev.perPL$colour_groups <- "Threshold-based algorithm"

prev.perPL$combined_label <- factor(prev.perPL$combined_label,
                                    levels = names(sort(table(prev.perPL$combined_label), decreasing = TRUE)))

prevs$combined_label <- factor(prevs$combined_label,
                               levels = levels(prev.perPL$combined_label))

ggplot(data=prev.perPL) +
  facet_wrap(~disease) +
  geom_point(aes(x=as.numeric(combined_label)-0.22, y=mean, group=type, colour=colour_groups),size=3) +
  geom_linerange(aes(ymin = lb, ymax = ub, x=as.numeric(combined_label)-0.22, group=type, colour=colour_groups)) +
  geom_violin(data=prevs, aes(x=as.numeric(combined_label)+0.2, y=seroprevalence, fill=colour_groups, group=combined_label)) +
  xlab("") + ylab("Proportion of positive samples") +
  scale_colour_manual(values=c("black" )) +
  scale_fill_manual(values=c("yellowgreen", "hotpink3", "black" )) +
  theme_bw() +
  theme(legend.title = element_blank(),
        panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
        strip.background = element_rect(fill="white"))

ggsave(filename=paste0("../Output/Plots/results/", run, "_seroprev_violin.png", sep=""),
       width=7, height=4, bg="white")


# analyses for text

mean.sim <- prevs %>% group_by(combined_label, disease) %>% summarise(meanprev = mean(seroprevalence))
combined <- left_join(x=prev.perPL, y=mean.sim, by=c("disease", "combined_label"))
combined$ratio <- combined$meanprev / combined$mean
combined$weight <- combined$ratio * combined$total.samples

sum(combined$weight[1:4]) / sum(combined$total.samples[1:4])
sum(combined$weight[5:8]) / sum(combined$total.samples[5:8])

# difference between usuv and wnv prev
modelprev.comp <- as.data.frame(c(prevU1, prevU2, prevU3, prevU4))
modelprev.comp$wnv <- c(prevW1, prevW2, prevW3, prevW4)
colnames(modelprev.comp) <- c("usuv", "wnv")
modelprev.comp$diff <- modelprev.comp$usuv / modelprev.comp$wnv
mean(modelprev.comp$diff)
quantile(modelprev.comp$diff, c(0.025, 0.5, 0.975), na.rm = TRUE)


# * FOI -------------------------------------------------------------------

FOI.usuv.uncorrected1 <- Chains$qU
FOI.usuv.uncorrected2 <- Chains$qU*exp(Chains$perU)
FOI.usuv.uncorrected3 <- Chains$qU*exp(Chains$locU)
FOI.usuv.uncorrected4 <- Chains$qU*exp(Chains$locU)*exp(Chains$perU)
FOI.wnv1 <- Chains$qW
FOI.wnv2 <- Chains$qW*exp(Chains$perW)
FOI.wnv3 <- Chains$qW*exp(Chains$locW)
FOI.wnv4 <- Chains$qW*exp(Chains$locW)*exp(Chains$perW)


# load posterior of mortality rate
load("../Data/posteriorD.Rda")
mort <- posterior.allchains$disIndMortality
mort <- mort / (mort + 0.25) # convert rate to probability, using competing risk (recovery rate 0.25)
median(mort); min(mort) ;max(mort)

# calculate corrected FOI
# FOI.usuv.corrected1 <- vector()
AR.usuv.corrected1 <- vector()
I = 0
for (i in 1:length(FOI.usuv.uncorrected1)) {
  for (j in 1:length(mort)) {
    I = I + 1
    # FOI.usuv.corrected1[I] <- calc.true.prevalence(FOI.usuv.uncorrected1[i], mort[j])[1] # [1] to get FOI.true. [2] to get prev.true (attack rate)
    AR.usuv.corrected1[I] <- calc.true.prevalence(FOI.usuv.uncorrected1[i], mort[j])[2] # [1] to get FOI.true. [2] to get prev.true (attack rate)
  }
}
# FOI.usuv.corrected2 <- vector()
AR.usuv.corrected2 <- vector()
I = 0
for (i in 1:length(FOI.usuv.uncorrected2)) {
  for (j in 1:length(mort)) {
    I = I + 1
    # FOI.usuv.corrected2[I] <- calc.true.prevalence(FOI.usuv.uncorrected2[i], mort[j])[1]
    AR.usuv.corrected2[I] <- calc.true.prevalence(FOI.usuv.uncorrected2[i], mort[j])[2]
  }
}
# FOI.usuv.corrected3 <- vector()
AR.usuv.corrected3 <- vector()
I = 0
for (i in 1:length(FOI.usuv.uncorrected3)) {
  for (j in 1:length(mort)) {
    I = I + 1
    # FOI.usuv.corrected3[I] <- calc.true.prevalence(FOI.usuv.uncorrected3[i], mort[j])[1]
    AR.usuv.corrected3[I] <- calc.true.prevalence(FOI.usuv.uncorrected3[i], mort[j])[2]
  }
}
# FOI.usuv.corrected4 <- vector()
AR.usuv.corrected4 <- vector()
I = 0
for (i in 1:length(FOI.usuv.uncorrected4)) {
  for (j in 1:length(mort)) {
    I = I + 1
    # FOI.usuv.corrected4[I] <- calc.true.prevalence(FOI.usuv.uncorrected4[i], mort[j])[1]
    AR.usuv.corrected4[I] <- calc.true.prevalence(FOI.usuv.uncorrected4[i], mort[j])[2]
  }
}

# transform FOI WNV to AR 
AR.wnv1 <- 1-exp(-FOI.wnv1) 
AR.wnv2 <- 1-exp(-FOI.wnv2) 
AR.wnv3 <- 1-exp(-FOI.wnv3) 
AR.wnv4 <- 1-exp(-FOI.wnv4) 


# compare corrected usuv vs wnv
ARs <- as.data.frame(cbind(AR.usuv.corrected1, AR.usuv.corrected2, AR.usuv.corrected3, AR.usuv.corrected4, 
                            AR.wnv1, AR.wnv2, AR.wnv3, AR.wnv4))

ARs <- ARs %>% pivot_longer(cols=c(1:8), names_to = "version", values_to = "estimate")
ARs$virus <- rep(c("USUV", "USUV", "USUV", "USUV", "WNV", "WNV", "WNV", "WNV"), times=nrow(ARs)/8)
ARs$combined_label <- rep(c("South \nPeriod 1", "South \nPeriod 2", "North \nPeriod 1", "North \nPeriod 2"), times=nrow(ARs)/4)

# ggplot(data=ARs[1:10000,]) +
ggplot(data=ARs) +
  facet_wrap(~virus, ncol=2) +
  geom_violin(aes(x=combined_label, y=estimate, fill=virus), scale="width")  +
  xlab("") + ylab("Attack rate") +
  scale_fill_manual(values=c("yellowgreen", "hotpink3")) +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
        strip.background = element_rect(fill="white"))

ggsave(filename=paste0("../Output/Plots/results/", run, "_AR_correction.png", sep=""), 
       width=5, height=4, bg="white")




# compare all
FOIs <- as.data.frame(cbind(FOI.usuv.uncorrected1, FOI.usuv.uncorrected2, FOI.usuv.uncorrected3, FOI.usuv.uncorrected4,
                            FOI.usuv.corrected1, FOI.usuv.corrected2, FOI.usuv.corrected3, FOI.usuv.corrected4, 
                            FOI.wnv1, FOI.wnv2, FOI.wnv3, FOI.wnv4))

FOIs <- FOIs %>% pivot_longer(cols=c(1:12), names_to = "version", values_to = "estimate")
FOIs$combined_label <- rep(c("Period 1 \nSouth", "Period 2 \nSouth", "Period 1 \nNorth", "Period 2 \nNorth"), times=21600000/4)

# ggplot(data=FOIs[1:100,]) +
ggplot(data=FOIs) +
  facet_wrap(~combined_label, ncol=4) +
  geom_violin(aes(x=version, y=estimate, fill=version), scale="width")  +
  xlab("") + ylab("FOI") +
  scale_fill_manual(values=c(rep("yellowgreen", times=8), rep("hotpink3", times=4))) +
  scale_x_discrete(breaks=c("FOI.usuv.uncorrected1", "FOI.usuv.corrected1", "FOI.wnv1"),
                   labels=c("USUV \nnot corrected \nfor mortality", "USUV \n corrected \nfor mortality", "WNV")) +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
        strip.background = element_rect(fill="white"))

ggsave(filename=paste0("../Output/Plots/results/", run, "_FOI_correction.png", sep=""), 
       width=9, height=3, bg="white")


# analyses for text
# calculate difference between USUV and WNV 

# Given estimates and their confidence intervals
ar_usuv <- c(AR.usuv.corrected1, AR.usuv.corrected2, AR.usuv.corrected3, AR.usuv.corrected4)
ar_wnv <- c(AR.wnv1, AR.wnv2, AR.wnv3, AR.wnv4)

mean(ar_usuv) ; mean(ar_wnv)

ratio <- ar_usuv / ar_wnv
mean(ratio)

# Equal-tailed 95% credible interval:
quantile(ratio, c(0.025, 0.975), na.rm = TRUE)



# Characterisation antibody response -----------------------------------

# * calculation -----------------------------------------------------------

# simulation with prev fixed to 100% or 0%

source('loadAll.R')

run <- "20250811_1"
# run <- "20250128_13"
titer.cutoff <- 40

if (titer.cutoff == 40) {
  data=read.csv('../Data/dataMCMC2.csv', sep=',')
  m=7
} else if(titer.cutoff == 20) {
  data=read.csv('../Data/dataMCMC3.csv', sep=',')
  m=8
}

# use real dataset without titers with 1000 observations
data.sim <- data[1:1000,3:5]
data.sim$N <- nrow(data.sim)
data.sim$m <- m 


# load posterior
load(paste0(file = "../Output/fits/", run, ".rds"))
posterior <- as.data.frame(rstan::extract(fit))

# create output dataframe
output.df <- as.data.frame(cbind(rep(c(0:m), each=m+1), rep(c(0:m), times=m+1)))
colnames(output.df) <- c("usuvTiter", "wnvTiter")

# simulate titers
set.seed(5)
for (ii in 1:200){
  posteriorSample <- posterior[sample(x=1:nrow(posterior), size=1),]
  # print(posteriorSample)
  # set prev (1-0 or 0-1 is virus-specific ab response, 1-1 is both)
  sim <- simulate_titers(params = posteriorSample, data=data.sim, prev.usuv=0, prev.wnv=1, output.type="grouped") 
  colnames(sim) <- c("usuvTiter", "wnvTiter", paste0("sim", ii, sep=""))
  
  # print(sim)
  output.df <- left_join(x=output.df, y=sim, by=c("usuvTiter", "wnvTiter"))
  output.df[is.na(output.df)] <- 0  # set any NA to zero. NAs occur if a specific titer never occured in the 'sim' dataset
  
}

# calculate 95% CI
output.df <- output.df %>% 
  rowwise(.) %>%
  mutate(mean = mean(c_across(c(all_of(grep("sim", names(.), fixed=TRUE)))))) %>%
  mutate(lb = quantile(c_across(c(all_of(grep("sim", names(.), fixed=TRUE)))), c(0.025, 0.975))[1]) %>%
  mutate(ub = quantile(c_across(c(all_of(grep("sim", names(.), fixed=TRUE)))), c(0.025, 0.975))[2]) %>%
  relocate(mean, lb, ub)

saveRDS(object=output.df, file=paste0("../Output/fits/simulations/abResponseWNV_", run, ".rds", sep=""))
saveRDS(object=output.df, file=paste0("../Output/fits/simulations/abResponseUSUV_", run, ".rds", sep=""))
saveRDS(object=output.df, file=paste0("../Output/fits/simulations/abResponseBOTH_", run, ".rds", sep=""))


# * plot ------------------------------------------------------------------
output.df <- readRDS(paste0("../Output/fits/simulations/abResponseWNV_", run, ".rds", sep=""))
output.df <- readRDS(paste0("../Output/fits/simulations/abResponseUSUV_", run, ".rds", sep=""))
output.df <- readRDS(paste0("../Output/fits/simulations/abResponseBOTH_", run, ".rds", sep=""))


# ** heatmap --------------------------------------------------------------

results <- output.df[,1:5]
# divide by total number of simulations to get probability distribution
results$norm.sim <- results$mean / sum(results$mean) 

ggplot(results, aes(x = wnvTiter, y = usuvTiter, fill=norm.sim)) +
  geom_tile(color = "black") + 
  # scale_fill_gradientn( # usuv
  #   "Probability",
  #   colours = c("white", "yellowgreen"),
  #   values = scales::rescale(c(0, 0.1)),
  #   limits = c(0, 0.1)) +

  scale_fill_gradientn( # wnv
    "Probability",
    colours = c("white", "pink", "hotpink3"),
    values = scales::rescale(c(0, 0.01, 0.3)),
    limits = c(0, 0.3)) +
  # 
  # scale_fill_gradientn( # both
  #   "Probability",
  #   colours = c("white", "deepskyblue4"),
  #   values = scales::rescale(c(0, 0.05)),
  #   limits = c(0, 0.05)) +
  
    geom_text(aes(label =  round(norm.sim, digits=2) ), color = "black", size = 3.5) +
  scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  scale_y_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  labs(x = "WNV FRNT", y = "USUV FRNT") +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.minor = element_blank(), panel.grid.major = element_blank(),
        axis.text = element_text(size = 11) )

#wnv
ggsave(paste0("../Output/Plots/results/", run, "_AbResponseWNV.png"), width=4, height=4, bg="white")
# usuv
ggsave(paste0("../Output/Plots/results/", run, "_AbResponseUSUV.png"), width=4, height=4, bg="white")
# both
ggsave(paste0("../Output/Plots/results/", run, "_AbResponseBOTH.png"), width=4, height=4, bg="white")



# ** histograms -----------------------------------------------------------

#WNV simulation
output.df <- readRDS(paste0("../Output/fits/simulations/abResponseWNV_", run, ".rds", sep=""))

usuv.hist <- output.df %>% group_by(usuvTiter) %>%
  summarise(total = sum(mean)) %>% # check whether this should be mean or median
  mutate(prob = total/sum(total))

ggplot(data=usuv.hist, aes(x=usuvTiter, y=prob)) +
  geom_col(fill="hotpink3") +
  scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  labs(x = "USUV FRNT", y = "Probability") +
  ylim(0, 1) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 10),  
        axis.text.y = element_text(size = 10, angle = 360-40, hjust=0.5),
        axis.title.y = element_text(size=10, angle=270),
        axis.title.x = element_text(size=10),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank()) 
  
ggsave(paste0("../Output/Plots/results/", run, "_histAbResponseUSUV_to_WNV.png"), width=3.5, height=2.5, bg="white")

wnv.hist <- output.df %>% group_by(wnvTiter) %>%
  summarise(total = sum(mean)) %>%
  mutate(prob = total/sum(total))

ggplot(data=wnv.hist, aes(x=wnvTiter, y=prob)) +
  geom_col(fill="hotpink3") +
  scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  labs(x = "WNV FRNT", y = "Probability") +
  ylim(0, 1) +
  theme_bw() +
  theme(axis.text = element_text(size = 10), 
        axis.title = element_text(size=10),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank()) 

ggsave(paste0("../Output/Plots/results/", run, "_histAbResponseWNV_to_WNV.png"), width=3.5, height=2.5, bg="white")



#USUV simulation
output.df <- readRDS(paste0("../Output/fits/simulations/abResponseUSUV_", run, ".rds", sep=""))

usuv.hist <- output.df %>% group_by(usuvTiter) %>%
  summarise(total = sum(mean)) %>%
  mutate(prob = total/sum(total))

ggplot(data=usuv.hist, aes(x=usuvTiter, y=prob)) +
  geom_col(fill="yellowgreen") +
  scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  labs(x = "USUV FRNT", y = "Probability") +
  ylim(0, 1) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 10),  
        axis.text.y = element_text(size = 10, angle = 360-40, hjust=0.5),
        axis.title.y = element_text(size=10, angle=270),
        axis.title.x = element_text(size=10),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank()) 

ggsave(paste0("../Output/Plots/results/", run, "_histAbResponseUSUV_to_USUV.png"), width=3.5, height=2.5, bg="white")

wnv.hist <- output.df %>% group_by(wnvTiter) %>%
  summarise(total = sum(mean)) %>%
  mutate(prob = total/sum(total))

ggplot(data=wnv.hist, aes(x=wnvTiter, y=prob)) +
  geom_col(fill="yellowgreen") +
  scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  labs(x = "WNV FRNT", y = "Probability") +
  ylim(0, 1) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 10),  
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size=10),
        axis.title.x = element_text(size=10),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank()) 

ggsave(paste0("../Output/Plots/results/", run, "_histAbResponseWNV_to_USUV.png"), width=3.5, height=2.5, bg="white")


# * standardisation -------------------------------------------------------

# # standardise to get mean 0 sd 1
# # (value-mean) / sd
# 
# output.df <- readRDS(paste0("../Output/fits/simulations/abResponseWNV_", run, ".rds", sep=""))
# 
# results <- output.df[,1:5]
# # divide by total number of simulations to get probability distribution
# results$norm.sim <- results$mean / sum(results$mean) 
# results$stand <- (results$norm.sim - mean(results$norm.sim)) / sd(results$norm.sim)
# 
# output.df <- readRDS(paste0("../Output/fits/simulations/abResponseUSUV_", run, ".rds", sep=""))
# output.df <- readRDS(paste0("../Output/fits/simulations/abResponseBOTH_", run, ".rds", sep=""))
# 
# 
# ggplot(results, aes(x = wnvTiter, y = usuvTiter, fill=stand)) +
#   geom_tile(color = "white") + 
# 
# scale_fill_gradientn( 
#   "Probability",
#   colours = c("white", "hotpink3"),
#   values = scales::rescale(c(-1, 1)),
#   limits = c(-1, 1)) +
#   
#   geom_text(aes(label =  round(stand, digits=2) ), color = "black", size = 3.5) +
#   scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
#                      labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
#   scale_y_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
#                      labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
#   labs(x = "WNV FRNT", y = "USUV FRNT") +
#   theme_minimal() +
#   theme(legend.position = "none", panel.grid.minor = element_blank(),
#         axis.text = element_text(size = 10) )



# Classification --------------------------------------------------------

# use antibody response distribution and multiply each entry by the virus-specific prevalence 
# then normalise each cell to calculate the origin of each infection

# * Joint antibody distribution --------------------------------------

# seroprevalence from model estimates. see 'seroprevalence' - analyses for text
prev.usuv.result <- mean(c(Chains$pU1, Chains$pU2, Chains$pU3, Chains$pU4)) # 0.108
prev.wnv.result <- mean(c(Chains$pW1, Chains$pW2, Chains$pW3, Chains$pW4)) #0.042

joint.dist <- calc.joint.ABdistribution(prev.usuv=prev.usuv.result, prev.wnv=prev.wnv.result)

ggplot(joint.dist, aes(x = wnvTiter, y = usuvTiter, fill=sum.norm)) +
  geom_tile(color = "white") + 
  scale_fill_gradientn( 
    "Probability",
    colours = c("white", "grey80", "grey40"),
    values = scales::rescale(c(0, 0.01, 0.9)),
    limits = c(0, 0.82)) +
  
  geom_text(aes(label =  round(sum.norm, digits=3) ), color = "black", size = 3) +
  scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  scale_y_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  labs(x = "WNV FRNT", y = "USUV FRNT") +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.minor = element_blank(),
        axis.text = element_text(size = 10) )

ggsave(paste0("../Output/Plots/results/", run, "_AbResponse_calcPrev.png"), width=4, height=4, bg="white")

ggsave(paste0("../Output/Plots/results/", run, "_AbResponse_0.1u_0.2w.png"), width=4, height=4, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_AbResponse_0.1u_0.05w.png"), width=4, height=4, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_AbResponse_0.05u_0.1w.png"), width=4, height=4, bg="white")



# * diagnostic heatmap ----------------------------------------------------

heatmap.df <- calc.diagnostic.heatmap(prev.usuv=prev.usuv.result, prev.wnv=prev.wnv.result)

saveRDS(object=heatmap.df, file=paste0("../Output/fits/simulations/classification_", run, ".rds", sep=""))

# * plot

tile_colors <- c("WNV" = "hotpink3", "USUV" = "yellowgreen", "Both" = "deepskyblue4", "Tie" = "grey70")

# merge with frequency of each titer combination
joint.dist <- calc.joint.ABdistribution(prev.usuv=prev.usuv.result, prev.wnv=prev.wnv.result)
joint.dist <- joint.dist[,c(4,5,11)]
joint.dist <- joint.dist[c(-1),] #remove 0-0 combination bc too large

heatmap.df <- left_join(x=heatmap.df, y=joint.dist, by=c("usuvTiter", "wnvTiter"))

ggplot(heatmap.df, aes(x = wnvTiter, y = usuvTiter, fill=dominant)) +
  geom_tile(colour="black", alpha=0.2) + 
  
  # add bubble based on frequency of titer combination
  # geom_point(aes(size = sum.norm), shape = 21, fill = "white", color = "black", alpha = 0.7) +
  
  geom_text(aes(label = round(prev.adj.wnv.norm, digits=2), color = "hotpink3"), vjust = -1, size = 3) +  
  geom_text(aes(label = round(prev.adj.usuv.norm, digits=2), color = "yellowgreen"), size = 3) +
  geom_text(aes(label = round(prev.adj.both.norm, digits=2), color = "deepskyblue4"), vjust = 2, size = 3) + 
  
  scale_fill_manual(values = tile_colors) +
  scale_size_continuous(range = c(0, 15), name = "Frequency") +  # Bubble size scale
  
  scale_color_identity() + 
  
  scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  scale_y_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  labs(x = "WNV FRNT", y = "USUV FRNT") +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.minor = element_blank(), panel.grid.major = element_blank(),
        axis.text = element_text(size = 10) )

ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisCalcPrev.png"), width=5, height=5, bg="white")

ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.2u_0.05w_analytical.png"), width=5, height=5, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.05u_0.1w_analytical.png"), width=5, height=5, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.1u_0.05w_analytical.png"), width=5, height=5, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.1u_0.1w_analytical.png"), width=5, height=5, bg="white")

ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.1u_0.2w_analytical_bubble.png"), width=5, height=5, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.1u_0.05w_analytical_bubble.png"), width=5, height=5, bg="white")


# # * plot binary
# heatmap.df <- calc.diagnostic.heatmap.binary(prev.usuv=0.1, prev.wnv=0.1)
# 
# # probability of usuv infection
# ggplot(heatmap.df, aes(x = wnvTiter, y = usuvTiter, fill=usuvTiter)) +
#   geom_tile(colour="black", alpha=0.8) + 
#   
#   geom_text(aes(label = round(prev.adj.usuv.norm, digits=2)), size = 3) +
# 
#   scale_fill_gradient(low = "white", high = "yellowgreen") +
# 
#   scale_color_identity() + 
#   
#   scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
#                      labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
#   scale_y_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
#                      labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
#   labs(x = "WNV FRNT", y = "USUV FRNT") +
#   theme_minimal() +
#   theme(legend.position = "none", panel.grid.minor = element_blank(), panel.grid.major = element_blank(),
#         axis.text = element_text(size = 10) )
# 
# ggsave(paste0("../Output/Plots/results/", run, "_probUSUVPrev0.1u_0.1w.png"), width=5, height=5, bg="white")
# 
# # probability of wnv infection
# ggplot(heatmap.df, aes(x = wnvTiter, y = usuvTiter, fill=wnvTiter)) +
#   geom_tile(colour="black", alpha=0.8) + 
#   
#   geom_text(aes(label = round(prev.adj.wnv.norm, digits=2)), size = 3) +
#   
#   scale_fill_gradient(low = "white", high = "hotpink3") +
#   
#   scale_color_identity() + 
#   
#   scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
#                      labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
#   scale_y_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
#                      labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
#   labs(x = "WNV FRNT", y = "USUV FRNT") +
#   theme_minimal() +
#   theme(legend.position = "none", panel.grid.minor = element_blank(), panel.grid.major = element_blank(),
#         axis.text = element_text(size = 10) )
# 
# ggsave(paste0("../Output/Plots/results/", run, "_probWNVPrev0.1u_0.1w.png"), width=5, height=5, bg="white")

# * calculate sens/spec -------------------------------------------

## sensitivity usutu
# all green and blue numbers in green and blue cells / (all green and blue numbers in green and blue cells + all green and blue numbers in pink cells)

## specificity usutu
# all pink numbers in pink cells / ( all pink numbers in pink cells + all pink numbers in green and blue cells)

result <- analyse.diagnostic.perf(prev.usuv.scenario=prev.usuv.result, prev.wnv.scenario=prev.wnv.result, 
                                  prev.usuv.result=prev.usuv.result, prev.wnv.result=prev.wnv.result, 
                                  classification="model-based fixed")
print(result)


# loop over prevalences using model-based classification
result.prev.model <- data.frame()
for (ii in c(0.01, 0.05, 0.1, 0.15, 0.2)) {
  for (jj in c(0.01, 0.05, 0.1, 0.15, 0.2)) {
    # for (jj in c(0.1)) {
      result.ii <- analyse.diagnostic.perf(prev.usuv.scenario=jj, prev.wnv.scenario=ii, 
                                           prev.usuv.result=prev.usuv.result, prev.wnv.result=prev.wnv.result,
                                           classification="model-based fixed")

  result.prev.model <- rbind(result.prev.model, result.ii)
  }
}

# loop over prevalences using default classification
result.prev.def <- data.frame()
for (ii in c(0.01, 0.05, 0.1, 0.15, 0.2)) {
  for (jj in c(0.01, 0.05, 0.1, 0.15, 0.2)) {
    # for (jj in c(0.1)) {
    result.ii <- analyse.diagnostic.perf(prev.usuv.scenario=jj, prev.wnv.scenario=ii, 
                                         prev.usuv.result=prev.usuv.result, prev.wnv.result=prev.wnv.result,
                                         classification="default")
    
    result.prev.def <- rbind(result.prev.def, result.ii)
  }
}

# combine both classification methods
result.prev.model$classification <- "Model-based classification"
result.prev.def$classification <- "Standard classification"
result.prev <- rbind(result.prev.model, result.prev.def)

# * plot ------------------------------------------------------------------

# sensitivity
df_long <- result.prev %>%
  pivot_longer(cols = c(sens.usuv, sens.wnv), names_to = "virus", values_to = "sensitivity")

# wnv x axis
df_long %>% filter(prev.usuv==0.1) %>%
ggplot(aes(x = prev.wnv, y = sensitivity, color = virus, linetype=classification)) +
  geom_line(linewidth = 1.2) +
  geom_vline(xintercept = prev.wnv.result, linetype="dashed") +
  geom_point(size = 3) +
  scale_color_manual(values = c("sens.usuv" = "yellowgreen", "sens.wnv" = "hotpink3"),
                     labels = c("USUV", "WNV")) +
  scale_linetype_manual(values = c("Model-based classification" = "solid",
                                   "Standard classification" = "dotted")) +  
  ylim(0.6,1) +
  xlim(0, 0.2) +
  labs(
    x = "WNV prevalence",
    y = "Sensitivity"
  ) +
  theme_bw() +
  theme(axis.text = element_text(size = 14),  axis.title = element_text(size=14), 
        legend.position = "none",
        # legend.title = element_blank(), legend.text = element_text(size = 13),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

ggsave(paste0("../Output/Plots/results/", run, "_sensitivity_wnv.png"), width=6, height=4, bg="white")

# usuv x axis
df_long %>% filter(prev.wnv==0.05) %>%
  ggplot(aes(x = prev.usuv, y = sensitivity, color = virus, linetype=classification)) +
  geom_line(linewidth = 1.2) +
  geom_vline(xintercept = prev.usuv.result, linetype="dashed") +
  geom_point(size = 3) +
  scale_color_manual(values = c("sens.usuv" = "yellowgreen", "sens.wnv" = "hotpink3"),
                     labels = c("USUV", "WNV")) +
  scale_linetype_manual(values = c("Model-based classification" = "solid",
                                    "Standard classification" = "dotted")) +
  ylim(0.6,1) +
  xlim(0, 0.2) +
  labs(
    x = "USUV prevalence",
    y = "Sensitivity",
  ) +
  theme_bw() +
  theme(axis.text = element_text(size = 14),  axis.title = element_text(size=14), 
        legend.position = "none",
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

ggsave(paste0("../Output/Plots/results/", run, "_sensitivity_usuv.png"), width=6, height=4, bg="white")

# # combined plot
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
#   theme(axis.text = element_text(size = 12),  
#         axis.title = element_text(size=12), 
#         panel.grid.minor = element_blank(), panel.grid.major = element_blank())
# 
# ggsave(paste0("../Output/Plots/results/", run, "_sensitivity.png"), width=7, height=4, bg="white")
# 
# ggsave(paste0("../Output/Plots/results/", run, "_sensitivity.prevs.png"), width=7, height=4, bg="white")
# 
# ggsave(paste0("../Output/Plots/results/", run, "_sensitivity.prevs.fixedclass.png"), width=7, height=4, bg="white")

# specificity
df_long <- result.prev %>%
  pivot_longer(cols = c(spec.usuv, spec.wnv), names_to = "virus", values_to = "specificity")

# wnv x axis
df_long %>% filter(prev.usuv==0.1) %>%
  ggplot(aes(x = prev.wnv, y = specificity, color = virus, linetype=classification)) +
  geom_line(linewidth = 1.2) +
  geom_vline(xintercept = prev.wnv.result, linetype="dashed") +
  geom_point(size = 3) +
  scale_color_manual(values = c("spec.usuv" = "yellowgreen", "spec.wnv" = "hotpink3"),
                     labels = c("USUV", "WNV")) +
  scale_linetype_manual(values = c("Model-based classification" = "solid",
                                   "Standard classification" = "dotted")) +
  ylim(0.9,1) +
  xlim(0, 0.2) +
  labs(
    x = "WNV prevalence",
    y = "Specificity",
  ) +
  theme_bw() +
  theme(axis.text = element_text(size = 14),  axis.title = element_text(size=14), 
        legend.position = "none",
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

ggsave(paste0("../Output/Plots/results/", run, "_specificity_wnv.png"), width=6, height=4, bg="white")

# usuv x axis
df_long %>% filter(prev.wnv==0.05) %>%
  ggplot(aes(x = prev.usuv, y = specificity, color = virus, linetype=classification)) +
  geom_line(linewidth = 1.2) +
  geom_vline(xintercept = prev.usuv.result, linetype="dashed") +
  geom_point(size = 3) +
  scale_color_manual(values = c("spec.usuv" = "yellowgreen", "spec.wnv" = "hotpink3"),
                     labels = c("USUV", "WNV")) +
  scale_linetype_manual(values = c("Model-based classification" = "solid",
                                   "Standard classification" = "dotted")) +
  ylim(0.9,1) +
  xlim(0, 0.2) +
  labs(
    x = "USUV prevalence",
    y = "Specificity",
  ) +
  theme_bw() +
  theme(axis.text = element_text(size = 14), axis.title = element_text(size=14),
        legend.position = "none",
        # legend.text = element_text(size = 14),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

# ggsave(paste0("../Output/Plots/results/", run, "_specificity_legend.png"), width=5, height=3, bg="white")

ggsave(paste0("../Output/Plots/results/", run, "_specificity_usuv.png"), width=6, height=4, bg="white")


# combined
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
# ggsave(paste0("../Output/Plots/results/", run, "_specificity.png"), width=7, height=4, bg="white")
# 
# ggsave(paste0("../Output/Plots/results/", run, "_specificity.prevs.png"), width=7, height=4, bg="white")
# 
# ggsave(paste0("../Output/Plots/results/", run, "_specificity.prevs.fixedclass.png"), width=7, height=4, bg="white")


# ** plot separate elements -----------------------------------------------

# TP
df_long <- result.prev %>%
  pivot_longer(cols = c(TP.wnv), names_to = "virus", values_to = "TP")

# Plot
ggplot(df_long, aes(x = prev.wnv, y = TP, color = virus, linetype = factor(prev.usuv))) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  # scale_color_manual(values = c("sens.usuv" = "yellowgreen", "sens.wnv" = "hotpink3"),
                     # labels = c("Usutu Virus", "West Nile Virus")) +
  # ylim(0.7,1) +
  labs(
    x = "WNV prevalence",
    y = "TP rate",
    color = "Virus",
    linetype = "USUV prevalence"
  ) +
  theme_bw() +
  theme()

# FN
df_long <- result.prev %>%
  pivot_longer(cols = c(FN.wnv), names_to = "virus", values_to = "FN")

# Plot
ggplot(df_long, aes(x = prev.wnv, y = FN, color = virus, linetype = factor(prev.usuv))) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  # scale_color_manual(values = c("sens.usuv" = "yellowgreen", "sens.wnv" = "hotpink3"),
  # labels = c("Usutu Virus", "West Nile Virus")) +
  # ylim(0.7,1) +
  labs(
    x = "WNV prevalence",
    y = "FN rate",
    color = "Virus",
    linetype = "USUV prevalence"
  ) +
  theme_bw() +
  theme()

# TN
df_long <- result.prev %>%
  pivot_longer(cols = c(TN.wnv), names_to = "virus", values_to = "TN")

# Plot
ggplot(df_long, aes(x = prev.wnv, y = TN, color = virus, linetype = factor(prev.usuv))) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  # scale_color_manual(values = c("sens.usuv" = "yellowgreen", "sens.wnv" = "hotpink3"),
  # labels = c("Usutu Virus", "West Nile Virus")) +
  # ylim(0.7,1) +
  labs(
    x = "WNV prevalence",
    y = "TN rate",
    color = "Virus",
    linetype = "USUV prevalence"
  ) +
  theme_bw() +
  theme()

# FP
df_long <- result.prev %>%
  pivot_longer(cols = c(FP.wnv), names_to = "virus", values_to = "FP")

# Plot
ggplot(df_long, aes(x = prev.wnv, y = FP, color = virus, linetype = factor(prev.usuv))) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  # scale_color_manual(values = c("sens.usuv" = "yellowgreen", "sens.wnv" = "hotpink3"),
  # labels = c("Usutu Virus", "West Nile Virus")) +
  # ylim(0.7,1) +
  labs(
    x = "WNV prevalence",
    y = "FP rate",
    color = "Virus",
    linetype = "USUV prevalence"
  ) +
  theme_bw() +
  theme()



# ARCHIVE -----------------------------------------------------------------


# Classification ----------------------------------------------------------

# * simulation ------------------------------------------------------------

# simulation with prev fixed to chosen value

source('loadAll.R')

run <- "20250128_13"
titer.cutoff <- 40

if (titer.cutoff == 40) {
  data=read.csv('../Data/dataMCMC2.csv', sep=',')
  m=7
} else if(titer.cutoff == 20) {
  data=read.csv('../Data/dataMCMC3.csv', sep=',')
  m=8
}

# use real dataset without titers with 1000 observations
data.sim <- data[1:1000,3:5]
data.sim$N <- nrow(data.sim)
data.sim$m <- m 


# load posterior
load(paste0(file = "../Output/fits/", run, ".rds"))
posterior <- as.data.frame(rstan::extract(fit))

# create output dataframe
output.df <- as.data.frame(cbind(rep(c(0:m), each=m+1), rep(c(0:m), times=m+1)))
colnames(output.df) <- c("usuvTiter", "wnvTiter")

# simulate titers
set.seed(5)
for (ii in 1:100){
  posteriorSample <- posterior[sample(x=1:nrow(posterior), size=1),]
  # print(posteriorSample)
  sim <- simulate_titers(params = posteriorSample, data=data.sim, prev.usuv=0.1, prev.wnv=0.1, output.type="individual")
  
  # if both usuv and wnv infection - set both to 1 and individual infections to 0
  sim$both.infection <- ifelse(sim$usuv.infection==1 & sim$wnv.infection==1, 1, 0)
  sim$wnv.infection <- ifelse(sim$both.infection==1, 0, sim$wnv.infection)
  sim$usuv.infection <- ifelse(sim$both.infection==1, 0, sim$usuv.infection)
  
  sim <- sim %>% group_by(usuvTiter, wnvTiter) %>%
    summarise(prop.wnv = sum(wnv.infection==1) / n(),
              prop.usuv = sum(usuv.infection==1) / n(),
              prop.both = sum(both.infection==1) / n())
  
  colnames(sim) <- c("usuvTiter", "wnvTiter",
                     paste0("prop.wnv", ii, sep=""), paste0("prop.usuv", ii, sep=""), paste0("prop.both", ii, sep=""))
  
  # print(sim)
  output.df <- left_join(x=output.df, y=sim, by=c("usuvTiter", "wnvTiter"))
}

# calculate mean
output.df <- output.df %>% 
  rowwise(.) %>%
  mutate(mean_prop.wnv = mean(c_across(c(all_of(grep("prop.wnv", names(.), fixed=TRUE)))), na.rm=T)) %>%
  mutate(mean_prop.usuv = mean(c_across(c(all_of(grep("prop.usuv", names(.), fixed=TRUE)))), na.rm=T)) %>%
  mutate(mean_prop.both = mean(c_across(c(all_of(grep("prop.both", names(.), fixed=TRUE)))), na.rm=T)) %>%
  relocate(mean_prop.wnv, mean_prop.usuv, mean_prop.both)

saveRDS(object=output.df, file=paste0("../Output/fits/simulations/diagnosis0.1u_0.1w_", run, ".rds", sep=""))


# * analysis --------------------------------------------------------------

# for each titer combination, calculate probability that sample is pos for usuv, wnv, both
classif <- readRDS(paste0("../Output/fits/simulations/diagnosis0.1u_0.1w_", run, ".rds", sep=""))
classif <- readRDS(paste0("../Output/fits/simulations/diagnosis0.1u_0.05w_", run, ".rds", sep=""))
classif <- readRDS(paste0("../Output/fits/simulations/diagnosis0.05u_0.1w_", run, ".rds", sep=""))

classif <- classif[,1:5]

classif <- classif %>%
  mutate(dominant = case_when(
    mean_prop.wnv > mean_prop.usuv & mean_prop.wnv > mean_prop.both ~ "WNV",
    mean_prop.usuv > mean_prop.wnv & mean_prop.usuv > mean_prop.both ~ "USUV",
    mean_prop.both > mean_prop.wnv & mean_prop.both > mean_prop.usuv ~ "Both",
    TRUE ~ "Tie"))

tile_colors <- c("WNV" = "hotpink3", "USUV" = "yellowgreen", "Both" = "deepskyblue4", "Tie" = "grey70")

# merge with frequency of each titer combination
freq <- readRDS(paste0("../Output/fits/simulations/abResponse0.1u_0.05w_", run, ".rds", sep=""))
freq <- freq[c(-1),1:5] #remove 0-0 combination bc too large
classif <- left_join(x=classif, y=freq, by=c("usuvTiter", "wnvTiter"))

ggplot(classif, aes(x = wnvTiter, y = usuvTiter, fill=dominant)) +
  geom_tile(colour="black", alpha=0.2) + 
  
  # add bubble based on frequency of titer combination
  geom_point(aes(size = mean), shape = 21, fill = "white", color = "black", alpha = 0.7) +
  
  geom_text(aes(label = round(mean_prop.wnv, digits=2), color = "hotpink3"), vjust = -1, size = 3) +  
  geom_text(aes(label = round(mean_prop.usuv, digits=2), color = "yellowgreen"), size = 3) +
  geom_text(aes(label = round(mean_prop.both, digits=2), color = "deepskyblue4"), vjust = 2, size = 3) + 
  
  scale_fill_manual(values = tile_colors) +
  scale_size_continuous(range = c(0, 15), name = "Frequency") +  # Bubble size scale
  
  scale_color_identity() + 
  
  scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  scale_y_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  labs(x = "WNV FRNT", y = "USUV FRNT") +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.minor = element_blank(), panel.grid.major = element_blank(),
        axis.text = element_text(size = 10) )

ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.1u_0.1w.png"), width=5, height=5, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.05u_0.1w.png"), width=5, height=5, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.1u_0.05w.png"), width=5, height=5, bg="white")

ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisPrev0.1u_0.05w_bubble.png"), width=5, height=5, bg="white")


# Frequency joint titer distribution --------------------------------------

# * simulated -------------------------------------------------------------


# simulation with prev fixed to 100% or 0%

source('loadAll.R')

run <- "20250128_13"
titer.cutoff <- 40

if (titer.cutoff == 40) {
  data=read.csv('../Data/dataMCMC2.csv', sep=',')
  m=7
} else if(titer.cutoff == 20) {
  data=read.csv('../Data/dataMCMC3.csv', sep=',')
  m=8
}

# use real dataset without titers with 1000 observations
data.sim <- data[1:1000,3:5]
data.sim$N <- nrow(data.sim)
data.sim$m <- m 


# load posterior
load(paste0(file = "../Output/fits/", run, ".rds"))
posterior <- as.data.frame(rstan::extract(fit))

# create output dataframe
output.df <- as.data.frame(cbind(rep(c(0:m), each=m+1), rep(c(0:m), times=m+1)))
colnames(output.df) <- c("usuvTiter", "wnvTiter")

# simulate titers
set.seed(5)
for (ii in 1:200){
  posteriorSample <- posterior[sample(x=1:nrow(posterior), size=1),]
  # print(posteriorSample)
  sim <- simulate_titers(params = posteriorSample, data=data.sim, prev.usuv=0.05, prev.wnv=0.1, output.type="grouped")
  colnames(sim) <- c("usuvTiter", "wnvTiter", paste0("sim", ii, sep=""))
  
  # print(sim)
  output.df <- left_join(x=output.df, y=sim, by=c("usuvTiter", "wnvTiter"))
  output.df[is.na(output.df)] <- 0  # set any NA to zero. NAs occur if a specific titer never occured in the 'sim' dataset
  
}

# calculate 95% CI
output.df <- output.df %>% 
  rowwise(.) %>%
  mutate(mean = mean(c_across(c(all_of(grep("sim", names(.), fixed=TRUE)))))) %>%
  mutate(lb = quantile(c_across(c(all_of(grep("sim", names(.), fixed=TRUE)))), c(0.025, 0.975))[1]) %>%
  mutate(ub = quantile(c_across(c(all_of(grep("sim", names(.), fixed=TRUE)))), c(0.025, 0.975))[2]) %>%
  relocate(mean, lb, ub)

saveRDS(object=output.df, file=paste0("../Output/fits/simulations/abResponse0.05u_0.1w_", run, ".rds", sep=""))


# * plot ------------------------------------------------------------------

results <- output.df[,1:5]
# divide by total number of simulations to get probability distribution
results$norm.sim <- results$mean / sum(results$mean) 


ggplot(results, aes(x = wnvTiter, y = usuvTiter, fill=norm.sim)) +
  geom_tile(color = "white") + 
  scale_fill_gradientn( 
    "Probability",
    colours = c("white", "grey80", "grey40"),
    values = scales::rescale(c(0, 0.01, 0.9)),
    limits = c(0, 0.82)) +
  
  geom_text(aes(label =  round(norm.sim, digits=3) ), color = "black", size = 3) +
  scale_x_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  scale_y_continuous(breaks=c(0, 1, 2, 3, 4, 5, 6, 7),
                     labels=c("<40", "40", "80", "160", "320", "640", "1280", "2560")) +
  labs(x = "WNV FRNT", y = "USUV FRNT") +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.minor = element_blank(),
        axis.text = element_text(size = 10) )

ggsave(paste0("../Output/Plots/results/", run, "_AbResponse_0.05u_0.1w.png"), width=4, height=4, bg="white")

# * Simulated sens spec calculation ---------------------------------------------------

# Function to classify infections based on titer thresholds. 
# using same classification for all prevalences
classify_infections.fixed <- function(data, usuv_threshold, wnv_threshold) {
  data$pred_usuv <- ifelse(data$usuvTiter >= usuv_threshold | data$usuvTiter==1 & data$wnvTiter==0, 1, 0)
  data$pred_wnv <- ifelse((data$wnvTiter >= wnv_threshold & data$usuvTiter < usuv_threshold) | data$wnvTiter>6, 1, 0)
  return(data)
}

# using classification specific to prevalence
classify_infections.update <- function(data, diagnostic.heatmap) {
  # browser()
  data <- left_join(x=data, y=diagnostic.heatmap, by=c("usuvTiter", "wnvTiter"))
  data <- data %>% select(usuvTiter, wnvTiter, usuv.infection, wnv.infection, dominant)
  data$pred_usuv <- ifelse(data$dominant == "USUV" | data$dominant == "Both", 1, 0)
  data$pred_usuv <- ifelse(data$dominant == "Tie", 2, data$pred_usuv) # don't count <40 titers
  
  data$pred_wnv <- ifelse(data$dominant == "WNV" | data$dominant == "Both", 1, 0)
  data$pred_wnv <- ifelse(data$dominant == "Tie", 2, data$pred_wnv) # don't count <40 titers
  
  return(data)
}
# Function to calculate sensitivity and specificity
calc_metrics <- function(true_labels, predicted_labels) {
  TP <- sum(true_labels == 1 & predicted_labels == 1)
  TN <- sum(true_labels == 0 & predicted_labels == 0)
  FP <- sum(true_labels == 0 & predicted_labels == 1)
  FN <- sum(true_labels == 1 & predicted_labels == 0)
  
  sensitivity <- TP / (TP + FN)
  specificity <- TN / (TN + FP)
  
  return(list(sensitivity = sensitivity, specificity = specificity))
}

# Wrapper to simulate data, classify, and calculate metrics
analyze_diagnostic_performance <- function(params, data, usuv_threshold, wnv_threshold, prev.usuv=NA, prev.wnv=NA) {
  # browser()
  simulated_data <- simulate_titers(params, data, prev.usuv, prev.wnv, output.type="individual")
  
  heatmap.df <- calc.diagnostic.heatmap(prev.usuv, prev.wnv) # fix classification
  
  # Apply classification algorithm
  classified_data <- classify_infections.fixed(simulated_data, usuv_threshold, wnv_threshold)
  # classified_data <- classify_infections.update(simulated_data, heatmap.df)
  
  # Calculate metrics for Usutu
  usuv_metrics <- calc_metrics(classified_data$usuv.infection, classified_data$pred_usuv)
  
  # Calculate metrics for WNV
  wnv_metrics <- calc_metrics(classified_data$wnv.infection, classified_data$pred_wnv)
  
  results <- as.data.frame(cbind(prev.usuv, usuv_metrics$sensitivity, usuv_metrics$specificity, 
                                 prev.wnv, wnv_metrics$sensitivity, wnv_metrics$specificity))
  colnames(results) <- c("prev.usuv", "sens.usuv", "spec.usuv", "prev.wnv", "sens.wnv", "spec.wnv")
  return(results)
}


# ** run ------------------------------------------------------------------

posteriorSample <- as.data.frame(t(colMeans(posterior)))

# run once for one prevalence
result.prev <- analyze_diagnostic_performance(params = posteriorSample, data=data.sim, 
                                              prev.usuv=0.1, prev.wnv=0.8, 
                                              usuv_threshold = 2, wnv_threshold = 1)
print(result.prev)

# run one for a set of prevalences
result.prev <- data.frame()
for (ii in c(0.05, 0.1, 0.2)) {
  for (jj in c(0.05, 0.1, 0.2)) {
    result.ii <- analyze_diagnostic_performance(params = posteriorSample, data=data.sim, 
                                                prev.usuv=jj, prev.wnv=ii, 
                                                usuv_threshold = 2, wnv_threshold = 1)
    
    result.prev <- rbind(result.prev, result.ii)
  }
}

# run many times for a set of prevalences
prevalence_values <- c(0.05, 0.1, 0.2)
n_simulations <- 100  # Adjust as needed

# Create an empty list to store results
all_results <- list()

# Loop over prevalence values
for (prev_usuv in prevalence_values) {
  for (prev_wnv in prevalence_values) {
    
    # Create a temporary list to store simulation results
    sim_results <- list()
    
    for (sim in 1:n_simulations) {
      sim_results[[sim]] <- analyze_diagnostic_performance(params = posteriorSample, data = data.sim, 
                                                           prev.usuv = prev_usuv, prev.wnv = prev_wnv, 
                                                           usuv_threshold = 2, wnv_threshold = 1)
    }
    
    # Combine simulations into a single data frame and compute mean for all metrics
    sim_results_df <- bind_rows(sim_results) %>%
      summarise(across(everything(), mean, na.rm = TRUE)) %>%
      mutate(prev.usuv = prev_usuv, prev.wnv = prev_wnv)
    
    # Store in the results list
    all_results <- append(all_results, list(sim_results_df))
  }
}

# Combine all results into a final data frame
result.prev <- bind_rows(all_results)



# ** plot -----------------------------------------------------------------

# sensitivity
df_long <- result.prev %>%
  pivot_longer(cols = c(sens.usuv, sens.wnv), names_to = "virus", values_to = "sensitivity")

# Plot
ggplot(df_long, aes(x = prev.wnv, y = sensitivity, color = virus, linetype = factor(prev.usuv))) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = c("sens.usuv" = "yellowgreen", "sens.wnv" = "hotpink3"),
                     labels = c("Usutu Virus", "West Nile Virus")) +
  ylim(0.7,1) +
  labs(
    x = "WNV prevalence",
    y = "Sensitivity",
    color = "Virus",
    linetype = "USUV prevalence"
  ) +
  theme_bw() +
  theme()

ggsave(paste0("../Output/Plots/results/", run, "_sensitivity.prevs.simulated.fixedclass.png"), width=7, height=4, bg="white")

# specificity
df_long <- result.prev %>%
  pivot_longer(cols = c(spec.usuv, spec.wnv), names_to = "virus", values_to = "specificity")

# Plot
ggplot(df_long, aes(x = prev.wnv, y = specificity, color = virus, linetype = factor(prev.usuv))) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = c("spec.usuv" = "yellowgreen", "spec.wnv" = "hotpink3"),
                     labels = c("Usutu Virus", "West Nile Virus")) +
  ylim(0.7,1) +
  labs(
    x = "WNV prevalence",
    y = "Specificity",
    color = "Virus",
    linetype = "USUV prevalence"
  ) +
  theme_bw() +
  theme()

ggsave(paste0("../Output/Plots/results/", run, "_specificity.prevs.simulated.fixedclass.png"), width=7, height=4, bg="white")

