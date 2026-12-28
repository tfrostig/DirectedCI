source("design.R")
validate <- function(i) {
  n <- if(i<=168) 24L else 10L
  q <- run_one(i,n)
  set.seed(20261228+i,kind="Mersenne-Twister",normal.kind="Inversion")
  if(i<=168) {
    p <- q$p[1]
    rho <- q$rho[1]
    mu <- ifelse(seq_len(p)<=round(q$pi_1[1]*p),q$snr[1],0)
    x <- matrix(rnorm(n*p),n,byrow=TRUE)
    for(j in 2:p) x[,j] <- rho*x[,j-1]+sqrt(1-rho^2)*x[,j]
    x <- sweep(x,2,mu,"+")
    ij <- which(abs(x)>ct[1],arr.ind=TRUE)
    counts <- tabulate(ij[,1],n)
    d <- data.frame(rep=ij[,1],mu=mu[ij[,2]],y=x[ij])
    level <- .05*(counts[d$rep]/p)
    obs <- d$y
  } else {
    mu <- q$Mus[1]
    pair <- replicate(n,c(quantile_tn_outer(runif(1),mu,ct[2]),rnorm(1,mu)))
    d <- data.frame(rep=1:n,mu=mu,y=pair[1,])
    obs <- pair[2,]
    counts <- rep(1,n)
    level <- .05
  }
  errors <- vapply(1:6,function(j) {
    ci <- if(j<=3) interval_batch(d$y,.05,types[j],ct[1+(i>168)]) else
      interval_batch(obs,level,types[j])
    m <- summarise_draws(d,ci,counts)
    delta <- unlist(m)-unlist(q[j,names(m)])
    stopifnot(all(is.na(m)==is.na(q[j,names(m)])))
    c(indicators=max(abs(delta[-c(5,6,11,12)]),na.rm=TRUE),
      endpoints=max(abs(delta[c(5,6,11,12)]),na.rm=TRUE))
  },c(indicators=0,endpoints=0))
  apply(errors,1,max)
}
res <- parallel::mclapply(1:329,validate,mc.cores=4,mc.set.seed=FALSE,mc.preschedule=FALSE)
stopifnot(all(vapply(res,is.numeric,TRUE)))
err <- do.call(rbind,res)
print(apply(err,2,max))
write.csv(err,"direct_check.csv",row.names=FALSE)
stopifnot(max(err[,1])<1e-7,max(err[,2])<1e-7)
