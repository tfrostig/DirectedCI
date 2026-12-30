source("design.R")
verify <- function(i) {
  b <- params[i,]
  stopifnot(b$p==20,b$rho==.7,b$snr%in%c(0,3))
  k <- round(b$p*b$pi_1)
  ar <- mp_conditional_ar(3,ct=b$ct,r=1.3)$ar
  signal <- ar[is.finite(ar)]
  stopifnot(length(signal)==2L, signal[1]>=b$ct, signal[2]>signal[1])
  z <- mp_conditional_ar(0,ct=b$ct,r=1.3)$ar[4]
  dp <- sapply(1:20,function(j) dp_marginal_ar(0,1.3,alpha=.05*(j/20))$ar[3:4])
  standard <- qnorm(1-.025*((1:20)/20))
  set.seed(20261228+i,kind="Mersenne-Twister",normal.kind="Inversion")
  block <- function() {
    x <- matrix(rnorm(20000*20),20000,byrow=TRUE)
    for(j in 2:20) x[,j] <- b$rho*x[,j-1]+sqrt(1-b$rho^2)*x[,j]
    x[,1:k] <- x[,1:k]+b$snr
    s <- abs(x)>b$ct
    r <- pmax(1L,rowSums(s))
    if(b$snr==0) {
      miss <- cbind(rowSums(abs(x)>standard[r]),rowSums(s & (x<dp[1,r] | x>dp[2,r])))
    } else {
      v <- abs(x)>=z
      v[,1:k] <- x[,1:k]<signal[1] | x[,1:k]>signal[2]
      miss <- cbind(rowSums(v & s))
    }
    c(colSums(miss),colSums(miss/r))
  }
  sums <- rowSums(replicate(N/20000,block()))
  d <- read.csv("selection.csv")
  a <- d[6*(i-1)+if(b$snr==0) c(4,6) else 2,]
  print(cbind(a[c("type","setting","snr","pi_1","FCR")],independent=tail(sums,nrow(a))/N))
  stopifnot(all(head(sums,nrow(a))==a$misses),max(abs(tail(sums,nrow(a))/N-a$FCR))<1e-10)
}
for(i in c(60,63,84)) verify(i)
