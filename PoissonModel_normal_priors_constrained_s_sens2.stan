functions{

  real gamma_discrete_cdf(int y1, real alpha, real beta, int maxv){
    real a;
    a=  (gamma_cdf(y1, alpha, beta)-gamma_cdf(y1-1,alpha,beta))/(gamma_cdf(maxv, alpha, beta));

    return(a);
  }

  real dresponse(int x, real lambda){
    real a;

    if(x==0)
    a = 0;
    if(x>0){
      a=exp(poisson_lpmf(x| lambda))/(1-exp(-lambda)) ;
    }
    return(a);
  }

  real dcrossreactivity(int x, int size, real lambda){
    real a;
    a = dresponse(x,lambda);
    return(a);
  }

  real likelihood_titer(real pU,real pW,
  int USUV, int  WNV, int m,
  real s1U, real s1W,
  real pUW, real pWU, real sUW, real sWU){

    real A;
    real B;
    real P00;
    real P10;
    real P01;
    real P11;
    real P0;
    real P1;
    real P2;
    real P3;
    real P4;
    real P5;
    real V1;

    V1=0;

    P00 =  (1-pU)*(1-pW);
    P10 =  pU*(1-pW);
    P01 =  (1-pU)*pW;
    P11 =  pU*pW;
    P0=0;
    P1=0;
    if(USUV==0){
      P0=1;
    }
    if(WNV==0){
      P1=1;
    }
    // Probability not infected
    A =  P00*P0*P1;

    // Probability  infected by USUV and not by WNV
    P2= dresponse(USUV, s1U);
    P5= dcrossreactivity(WNV, USUV,  sUW);
    A =  A+ P10*P2*(P5*pUW+P1*(1-pUW));

    // Probability  infected by WNV and not by USUV
    P3 = dcrossreactivity(USUV, WNV, sWU);
    P4= dresponse(WNV, s1W);
    A =  A+ P01*P4*(P3*pWU+P0*(1-pWU));
    
    // Probability  infected by both WNV and USUV
    // 1 if there is no cross reactivity
    B=(1-pUW)*(1-pWU)*P2*P4;
    
    // 2 if USUV induces a response in WNV but not the opposite
        V1=0;
    for(k in 0:WNV){
      V1=V1+dresponse(k,s1W)*dcrossreactivity(WNV-k, USUV, sUW) ;
    }
    B=B + pUW*(1-pWU)*P2*V1;
    
    // 3 if WNV induces a response in USUV but not the opposite
    V1=0;
    for(k in 0:USUV){
      V1=V1+dresponse(k,s1U)*dcrossreactivity(USUV-k, WNV,sWU) ;
    }
    B=B +(1-pUW)*pWU*P4*V1;
    
    // 4 if both USUV and WNV induce a cross-reactive response
    V1=0;
    for(kU in 0:USUV){
      for(kW in 0:WNV){
        V1=V1+dresponse(kU, s1U)*dresponse(kW, s1W)*dcrossreactivity(USUV-kU, kW,  sWU)*dcrossreactivity(WNV-kW, kU,  sUW);
      }
    }
    B=B + pUW*pWU*V1;
    
    A=A+B*P11;
    
    return(A);
  }
}

data {

  int N;  // number of data
  int m; // maximal observable titer
  int location[N];
  int period[N];
  int USUV_obs[N];
  int WNV_obs[N];
  real pUW;
  real pWU;
  real alphaUW;
  real alphaWU;

}

parameters {
  // real<lower=0> alpha;
  real<lower=0> s1U;
  real<lower=0> s1W;
  // real<lower=0, upper=1> alphaUW; // constrains the parameter sUW between 0 and s1W
  // real<lower=0, upper=1> alphaWU; // constrains the parameter sWU between 0 and s1U
  // real<lower=0, upper = 1> pUW;
  // real<lower=0, upper = 1> pWU;
  real<lower=0> qU;
  real<lower=0> qW;
  real perU;
  real perW;
  real locU;
  real locW;

}

transformed parameters{

  real<lower=0, upper = 1> pU1;
  real<lower=0, upper = 1> pU2;
  real<lower=0, upper = 1> pU3;
  real<lower=0, upper = 1> pU4;
  real<lower=0, upper = 1> pW1;
  real<lower=0, upper = 1> pW2;
  real<lower=0, upper = 1> pW3;
  real<lower=0, upper = 1> pW4;

  real<lower=0> sUW;
  real<lower=0> sWU;
  sUW= alphaUW*s1W;
  sWU= alphaWU*s1U;

  pU1 = 1-exp(-qU);
  pU2 = 1-exp(-qU*exp(perU));
  pU3 = 1-exp(-qU*exp(locU));
  pU4 = 1-exp(-qU*exp(perU)*exp(locU));


  pW1 = 1-exp(-qW);
  pW2 = 1-exp(-qW*exp(perW));
  pW3 = 1-exp(-qW*exp(locW));
  pW4 = 1-exp(-qW*exp(perW)*exp(locW)) ;

}

model {

  real L;
  int USUV;
  int WNV;
  int LOC;
  int PER;
  real A;
  real pU;
  real pW;
  s1U ~ normal(0,3) T[0,];
  s1W ~ normal(0,3) T[0,];
  // alphaWU ~ normal(0,1) T[0,];
  // alphaUW ~ normal(0,1) T[0,];
  //sWU ~ normal(0,3) T[0,];
  //sUW ~ normal(0,3) T[0,];
  qU ~  normal(0,3) T[0,];
  qW ~  normal(0,3) T[0,];
  perU ~ normal(0,3);
  perW ~ normal(0,3);
  locU ~ normal(0,3);
  locW ~ normal(0,3);
  // pWU ~  normal(0,1) T[0,];
  // pUW ~ normal(0,1) T[0,];
  

  for(i in 1:N){
    A = 0;
    USUV = USUV_obs[i];
    WNV = WNV_obs[i];
    LOC = location[i];
    PER = period[i];

    if(LOC==1 && PER==1){
      pU=pU1;
      pW=pW1;
    }
    if(LOC==1 && PER==2){
      pU=pU2;
      pW=pW2;
    }
    if(LOC==2 && PER==1){
      pU=pU3;
      pW=pW3;
    }
    if(LOC==2 && PER==2){
      pU=pU4;
      pW=pW4;
    } 

    A = likelihood_titer(pU, pW, USUV, WNV, m, s1U, s1W, pUW, pWU, sUW, sWU);
    target+= log(A);
  }
}

generated quantities {
  vector[N] log_lik;  // Declare a vector to store the log-likelihood for each observation
  
  for (i in 1:N) {
    real pU;
    real pW;
    int LOC = location[i];
    int PER = period[i];
    
    if (LOC == 1 && PER == 1) {
      pU = pU1;
      pW = pW1;
    }
    if (LOC == 1 && PER == 2) {
      pU = pU2;
      pW = pW2;
    }
    if (LOC == 2 && PER == 1) {
      pU = pU3;
      pW = pW3;
    }
    if (LOC == 2 && PER == 2) {
      pU = pU4;
      pW = pW4;
    }
    
    // Compute the likelihood for this observation
    real A = likelihood_titer(pU, pW, USUV_obs[i], WNV_obs[i], m, s1U, s1W, pUW, pWU, sUW, sWU);
    log_lik[i] = log(A);  // Store the log-likelihood for this observation
  }
}

