library(DirectedCI)
source("../../Simulations and Figures/_shared/interval_metrics.R",local=TRUE)
thresholds <- c(qnorm(.975), 1.96)
breaks_for <- function(ct) {
  std <- DirectedCI:::shortest_conditional_ci_spec(ct,.05)
  mp <- DirectedCI:::mp_conditional_regime_spec(ct,1.3,.05)
  dp <- DirectedCI:::dp_conditional_regime_spec(ct,1.3,.05)
  stopifnot(dp$canonical)
  sort(c(ct,mp$xtilde1,std$z0,std$x1,mp$xtilde2,mp$peak$x,std$x2,6,8,10,14))
}
direct <- function(y,ct) {
  bounds <- function(method,t) {
    x <- interval_batch(t,.05,method,ct)
    cbind(x$lower,x$upper)
  }
  cbind(bounds("Standard",y),bounds("MP",y),bounds("DP+",y),bounds("DP+",-y))
}
make_grid <- function(ct) {
  b <- breaks_for(ct)
  points <- lapply(seq_len(length(b)-1L),function(i) {
    n <- max(10,ceiling((b[i+1]-b[i])/.002))
    seq(b[i]+1e-10,b[i+1]-1e-10,length.out=2*n+1)
  })
  y <- unlist(points)
  pieces <- split(y,ceiling(seq_along(y)/100))
  calc <- function(t) direct(t,ct)
  results <- parallel::mclapply(pieces, calc, mc.cores=workers(),mc.set.seed=FALSE)
  stopifnot(all(vapply(results,is.matrix,TRUE)))
  vals <- do.call(rbind,results)
  stopifnot(nrow(vals)==length(y),all(is.finite(vals)))
  cbind(y,vals,segment=rep(seq_along(points),lengths(points)))
}
for(i in 1:2) {
  name <- paste0("knots",i,".rds")
  saveRDS(make_grid(thresholds[i]),name)
  print(dim(readRDS(name)))
}
