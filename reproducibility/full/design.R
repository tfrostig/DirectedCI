library(DirectedCI)
Rcpp::sourceCpp("simulate.cpp",cacheDir="build",env=environment())
source("../../Simulations and Figures/_shared/interval_metrics.R",local=TRUE)
source("../../Simulations and Figures/_shared/aggregate_metrics.R",local=TRUE)
N <- 2000000L
ct <- c(qnorm(.975),1.96)
grid <- lapply(1:2,function(i) t(readRDS(paste0("table",i,".rds"))))
zero <- -qnorm(.05*pnorm(-ct))
cutoffs <- function(p) {
  vapply(.05*((1:p)/p),function(a){
    d <- DirectedCI:::dp_marginal_regime_spec(1.3,a)
    m <- DirectedCI:::mp_marginal_regime_spec(1.3,a)
    c(d$z,d$c3,m$z_long,-d$c1)
  },numeric(4))
}
levels_by_p <- lapply(list("1"=1,"20"=20,"50"=50),cutoffs)
params <- tidyr::expand_grid(p=c(20,50),pi_1=c(.05,.1,.2,.5),rho=c(-.7,0,.7),
                             snr=c(-3,-1.5,-.5,0,.5,1.5,3),ct=ct[1])
mus <- seq(-4,4,.05)
measure <- c("mFCR","FCR","Length","WSD","SSD","min_effect")
cols <- c(as.vector(rbind(measure,paste0(measure,"_se"))),"misses","selected","nonempty","with_signal")
types <- rep(c("Standard","MP","DP+"),2)
run_one <- function(i,n=N) {
  set.seed(20261228+i,kind="Mersenne-Twister",normal.kind="Inversion")
  if(i<=nrow(params)) {
    b <- params[i,]
    z <- levels_by_p[[as.character(b$p)]]
    a <- selection(n,b$p,round(b$p*b$pi_1),b$snr,b$rho,b$ct,grid[[1]],zero[1],z)
    design <- as.data.frame(b)
    comparison <- "BY Adjusted"
  } else {
    mu <- mus[i-nrow(params)]
    a <- methods(n,mu,ct[2],grid[[2]],zero[2],levels_by_p[["1"]])
    design <- data.frame(Mus=mu)
    comparison <- "Marginal"
  }
  colnames(a) <- cols
  stopifnot(all(is.finite(a[,c(1:6,11:16)])),all(a[,9]<=a[,7],na.rm=TRUE))
  data.frame(type=types,setting=rep(c("Conditional",comparison),each=3),a,design,runs=n)
}
