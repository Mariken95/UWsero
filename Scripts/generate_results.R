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


# * Seroprevalence --------------------------------------------------------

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

load("../Data/prevDataPeriodLocation_20260519.RData") # prevalence from data using classic algorithm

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
FOI.usuv.corrected1 <- vector()
I = 0
for (i in 1:length(FOI.usuv.uncorrected1)) {
  for (j in 1:length(mort)) {
    I = I + 1
    FOI.usuv.corrected1[I] <- calc.true.prevalence(FOI.usuv.uncorrected1[i], mort[j])[1] # [1] to get FOI.true. [2] to get prev.true (attack rate)
  }
}
FOI.usuv.corrected2 <- vector()
I = 0
for (i in 1:length(FOI.usuv.uncorrected2)) {
  for (j in 1:length(mort)) {
    I = I + 1
    FOI.usuv.corrected2[I] <- calc.true.prevalence(FOI.usuv.uncorrected2[i], mort[j])[1]
  }
}
FOI.usuv.corrected3 <- vector()
I = 0
for (i in 1:length(FOI.usuv.uncorrected3)) {
  for (j in 1:length(mort)) {
    I = I + 1
    FOI.usuv.corrected3[I] <- calc.true.prevalence(FOI.usuv.uncorrected3[i], mort[j])[1]
  }
}
FOI.usuv.corrected4 <- vector()
I = 0
for (i in 1:length(FOI.usuv.uncorrected4)) {
  for (j in 1:length(mort)) {
    I = I + 1
    FOI.usuv.corrected4[I] <- calc.true.prevalence(FOI.usuv.uncorrected4[i], mort[j])[1]
  }
}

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



# Characterisation antibody response -----------------------------------

# * calculation -----------------------------------------------------------

# simulation with prev fixed to 100% or 0%

source('functions_simulate.R')

run <- "20250811_1"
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
  summarise(total = sum(mean)) %>%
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

ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisCalcPrev.svg"), width=5, height=5, bg="white")

ggsave(paste0("../Output/Plots/results/", run, "_probDiagnosisCalcPrev.png"), width=5, height=5, bg="white")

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
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

ggsave(paste0("../Output/Plots/results/", run, "_sensitivity_wnv.svg"), width=6, height=4, bg="white")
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

ggsave(paste0("../Output/Plots/results/", run, "_sensitivity_usuv.svg"), width=6, height=4, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_sensitivity_usuv.png"), width=6, height=4, bg="white")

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

ggsave(paste0("../Output/Plots/results/", run, "_specificity_wnv.svg"), width=6, height=4, bg="white")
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
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

ggsave(paste0("../Output/Plots/results/", run, "_specificity_usuv.svg"), width=6, height=4, bg="white")
ggsave(paste0("../Output/Plots/results/", run, "_specificity_usuv.png"), width=6, height=4, bg="white")


