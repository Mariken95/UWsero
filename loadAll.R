

#USUV_obs, WNV_obs = the VNT for USUV and WNV (in a log scale with (10, 20, 40, 80, 160, 320, 640, 1280, 2560) --> (1,2,3,4,5,6,7,8,9) )
#period  = sampling period (2016-2019 = 1 or 2020-2022 = 2)
#location = locations of the sampling site (south = 1, north = 2). 


# USUVColor  = 'yellowgreen'
# WNVColor = 'hotpink3'

# quan1 <-function(X){
#   return(quantile(X,probs = 0.025))
# }
# 
# quan2 <-function(X){
#   return(quantile(X,probs = 0.975))
# }

# mean.and.ci<-function(X, digits=2){
#   print(paste0(round(mean(X), digits=digits) ," (", round(quan1(X), digits=digits), " - ", round(quan2(X), digits=digits), ")"))
# }
# 
# mean.and.var.ZTP <- function(Lambda){
#   m = Lambda/(1-exp(-Lambda))
#   v  =(Lambda+Lambda^2)/(1-exp(-Lambda))-(Lambda^2)/(1-exp(-Lambda))^2
#   print('Mean')
#   mean.and.ci(m)
#   print('s.d.')
#   mean.and.ci(sqrt(v))
# }

# density function for the response of the infecting virus. Zero-truncated Poisson distribution
dresponse <- function(  x,   lambda){
  if(x==0)
    a = 0
  if(x>0){
    a=dpois(x, lambda)/(1-exp(-lambda)) 
  } 
  return(a)
}

# random generation for the distribution of the response of the infecting virus
rresponse <- function( prob){
  a=0
  while(a==0){
    a=rpois(n=1, prob)
  } 
  return(a)
}

# density function for the cross-reactive response. Zero-truncated Poisson distribution
dcrossreactivity <- function(  x,   size,   lambda){
#  a = dresponse(x,lambda*(size)+0.01)
  a = dresponse(x,lambda)
  return(a)
}

# random generation for the distribution of the cross-reactive response
rcrossreactivity <- function( lambda, size ){
  #a = rresponse(lambda*(size)+0.01)
  a = rresponse(lambda)
  return(a)
}

simulate_titers <- function(params,data, prev.usuv=NA, prev.wnv=NA, output.type){
  
  period=data$period
  location=data$location
  N = max(data$N)
  xrealU = c()
  xrealW = c()
  rU = c()
  rW = c()
  xunobsU=c()
  xunobsW = c()
  QU=c()
  QW = c()
  MaxValue= max(data$m)
  
  if("qU" %in% names(params)) {
  qU=params$qU
  qW=params$qW
  perU=params$perU
  perW=params$perW
  locU=params$locU
  locW=params$locW
  }
  
  s1U=params$s1U
  s1W=params$s1W
  
  pUW=params$pUW
  pWU=params$pWU
  sUW=params$sUW
  sWU=params$sWU
  
  
  if (!is.null(prev.usuv)) { # when characterising antibody response to usuv infection
    pU1 = prev.usuv[1] 
    pU2 = prev.usuv[2]
    pU3 = prev.usuv[3]
    pU4 = prev.usuv[4]
    
  } else { # when running standard simulation
    pU1 = 1-exp(-qU) 
    pU2 = 1-exp(-qU*exp(perU)) 
    pU3 = 1-exp(-qU*exp(locU)) 
    pU4 = 1-exp(-qU*exp(perU)*exp(locU)) 
  }
  
  if (!is.null(prev.wnv)) { # when characterising antibody response to wnv infection
    pW1 = prev.wnv[1]
    pW2 = prev.wnv[2]
    pW3 = prev.wnv[3]
    pW4 = prev.wnv[4]
    
  } else { # when running standard simulation
    pW1 = 1-exp(-qW) 
    pW2 = 1-exp(-qW*exp(perW)) 
    pW3 = 1-exp(-qW*exp(locW)) 
    pW4 = 1-exp(-qW*exp(perW)*exp(locW)) 
  }
  
  print("prevalence usuv - wnv")
  print(pU1)
  print(pW1)
  
  # browser()
  
  for(i in 1:N){
    
    LOC = location[i]
    PER = period[i] 
    
    if(LOC==1 & PER==1){
      pU=pU1
      pW=pW1
    }
    if(LOC==1 & PER==2){
      pU=pU2
      pW=pW2
    }
    if(LOC==2 & PER==1){
      pU=pU3
      pW=pW3
    }
    if(LOC==2 & PER==2){
      pU=pU4
      pW=pW4
    }
    
    rU  = runif(n=1)<pU
    rW  = runif(n=1)<pW
    
    QU[i] = rU
    QW[i] = rW
    
    if(rU==FALSE & rW  == FALSE){
      xrealU[i] =0
      xrealW[i] = 0
    }  
    if(rU ==TRUE & rW == FALSE){  
      print("value s1U")
      print(s1U)

      xrealU[i] =  rresponse(prob =  s1U) 
      xrealW[i] =  0
      if(runif(n=1)<pUW){ # cross reactivity
        xrealW[i] =  rcrossreactivity( lambda = sUW,  size=  xrealU[i])
      }
    } 
    
    if(rU ==FALSE & rW == TRUE){
      xrealW[i] =  rresponse(prob =  s1W) 
      xrealU[i] =  0
      if(runif(n=1)<pWU){ # cross reactivity
        xrealU[i] =  rcrossreactivity( lambda = sWU, size=  xrealW[i])
      }
    }  
    
    if(rU ==TRUE & rW == TRUE){
      xU = rresponse(prob =  s1U) 
      xW=  rresponse(prob =  s1W) 
      xunobsU[i] = xU
      xunobsW[i] = xW
      
      xrealU[i]  = xU  
      xrealW[i]  = xW 
      
      if(runif(n=1)<pWU){ # cross reactivity
        xrealU[i]  = xU +   rcrossreactivity(lambda = sWU, size=xW)
      }
      if(runif(n=1)<pUW){ # cross reactivity
        xrealW[i]  = xW +   rcrossreactivity(lambda = sUW, size=xU)
      }
    } 
  }
  
  # browser()
  unique.titer=seq(0,MaxValue)
  xobsU= unique.titer[apply(as.array(xrealU),1,function(x) which.min(abs(x-unique.titer))) ]
  xobsW= unique.titer[apply(as.array(xrealW),1,function(x) which.min(abs(x-unique.titer))) ]
  #hist(xobsC)
  # return(cbind((xobsU),(xobsW),QU,QW))
  
  if (output.type=="grouped") {
  # when using for model adequacy without period & location OR for titer reponse
  
  output <- as.data.frame(cbind(xobsU, xobsW))
  colnames(output) <- c("usuvTiter", "wnvTiter")
  counts <- output %>% count(usuvTiter, wnvTiter)
  return(counts)
  
  } else if (output.type=="grouped.pl") {
  # when using for model adequacy with period & location
  
  output <- as.data.frame(cbind(xobsU, xobsW, data$period, data$location))
  colnames(output) <- c("usuvTiter", "wnvTiter", "period", "location")
  counts <- output %>% count(usuvTiter, wnvTiter, period, location)

  return(counts)

  } else if (output.type=="individual") {
  # when using for creating simulated data and for classification, don't collapse into table
  
  output <- as.data.frame(cbind(xobsU, xobsW, QU,QW))
  colnames(output) <- c("usuvTiter", "wnvTiter", "usuv.infection", "wnv.infection")

  return(output)
  }
}

