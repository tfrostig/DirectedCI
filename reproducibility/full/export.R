base <- "../../Simulations and Figures"
x <- read.csv("selection.csv")
y <- read.csv("methods.csv")
stopifnot(nrow(x)==1008,nrow(y)==966,all(x$runs==2000000),all(y$runs==2000000))
measure <- c(WSD="Probability of Sign Determination",SSD="Strict Sign Determination",
             Length="Length",min_effect="Minimal Effect Estimate")
summarise <- function(k) {
  z <- data.frame(y[c("Mus","type","setting")],metric_label=measure[[k]],
                  mean_v=y[[k]],se_v=y[[paste0(k,"_se")]])
  z[is.finite(z$mean_v),]
}
summary_df <- do.call(rbind,lapply(names(measure),summarise))
saveRDS(list(results=y,summary=summary_df),
        file.path(base,"Method_Comparison_Over_Theta","method_summary_results.rds"))
write.csv(x,file.path(base,"FCR_Conditional_Comparision","simulation_result.csv"),row.names=FALSE)
