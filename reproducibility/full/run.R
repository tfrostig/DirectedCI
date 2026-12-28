source("design.R",local=TRUE)
run_cell <- function(i) {
  result <- run_one(i)
  message("Completed ",i)
  result
}
d <- parallel::mclapply(1:(nrow(params)+length(mus)),run_cell,mc.cores=workers(),mc.set.seed=FALSE)
stopifnot(all(vapply(d,is.data.frame,TRUE)))
x <- do.call(rbind,d[seq_len(nrow(params))])
y <- do.call(rbind,d[-seq_len(nrow(params))])
stopifnot(all(x$runs==N),all(y$runs==N))
write.csv(x,"selection.csv",row.names=FALSE)
write.csv(y,"methods.csv",row.names=FALSE)
