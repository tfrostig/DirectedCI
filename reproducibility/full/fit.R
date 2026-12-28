source("grid.R",local=TRUE)
fit <- function(x) {
  coefs <- function(k) {
    z <- environment(splinefun(x[,1],x[,k]))$z
    cbind(z$y,z$b,z$c,z$d)
  }
  cbind(x[,1],do.call(cbind,lapply(2:9,coefs)))
}
check <- function(knots,test,ct) {
  mat <- fit(knots)
  h <- test[,1]-head(knots[,1],-1)
  pred <- sapply(seq(2,30,4),function(j) {
    v <- mat[-nrow(mat),]
    v[,j]+h*(v[,j+1]+h*(v[,j+2]+h*v[,j+3]))
  })
  err <- apply(abs(pred-test[,2:9]),1,max)
  bad <- which(err>2e-9)
  if (!length(bad)) return(list(mat=mat,err=max(err)))
  split <- sort(unique(pmin(length(err),pmax(1,as.vector(outer(bad,-2:2,"+"))))))
  next_grid <- rbind(knots,test[split,,drop=FALSE])
  next_grid <- next_grid[order(next_grid[,1]),]
  y <- (head(next_grid[,1],-1)+tail(next_grid[,1],-1))/2
  right <- split+seq_along(split)
  more <- y[sort(c(right-1,right))]
  extra <- cbind(more,direct(more,ct))
  next_test <- rbind(test[-split,,drop=FALSE],extra)
  next_test <- next_test[order(next_test[,1]),]
  stopifnot(max(abs(y-next_test[,1]))<1e-12)
  check(next_grid,next_test,ct)
}
for(i in 1:2) {
  x <- readRDS(paste0("knots",i,".rds"))
  one <- function(k) {
    a <- x[x[,10]==k,1:9]
    check(a[seq(1,nrow(a),2),],a[seq(2,nrow(a)-1,2),],thresholds[i])
  }
  fits <- parallel::mclapply(1:10,one,mc.cores=workers(),mc.set.seed=FALSE)
  errors <- vapply(fits,function(z) z$err,1.0)
  stopifnot(max(errors)<2e-9)
  print(errors)
  saveRDS(do.call(rbind,lapply(fits,"[[","mat")),paste0("table",i,".rds"))
}
