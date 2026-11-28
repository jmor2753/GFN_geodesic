source("geodesic_functions_corrected.R")
generate_batch <- function(n,seed,lo,hi) {
  set.seed(seed)
  rows <- replicate(n,c(runif(5,-.3,.3),runif(4,lo,hi)))
  out <- as.data.frame(t(rows))
  names(out) <- c("a","b","c","d","e","x0","y0","x1","y1")
  out
}
L <- rbind(generate_batch(15,42,c(1,7,7,1),c(3,9,9,3)),
           generate_batch(5,43,c(1,1,6,6),c(4,4,9,9)),
           generate_batch(5,44,c(1,1,5,5),c(6,6,9,9)),
           read.csv("paper_inputs/batch4.csv"))
smoke <- smoke_mode()
if(smoke) L <- head(L,3)
hull <- data.frame(x=c(0,10,10,0),y=c(0,0,10,10))
dest <- file.path("results",if(smoke) "smoke" else "full","simulated")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
rows <- paths <- list()
for(j in seq_len(nrow(L))) {
  q <- c(list(i=0),as.list(L[j,c("a","b","c","d","e")]))
  ans <- compare_paths(q,unlist(L[j,c("x0","y0")]),unlist(L[j,c("x1","y1")]),
                       surface_range(q,hull),hull=hull,return_path=TRUE)
  rows[[j]] <- data.frame(panel=j,L[j,c("a","b","c","d","e")],ans$row)
  paths[[j]] <- data.frame(panel=j,ans$path)
}
res <- do.call(rbind,rows)
check_paths(res)
write.csv(res,file.path(dest,"simulated_landscapes_corrected.csv"),row.names=FALSE)
saveRDS(do.call(rbind,paths),file.path(dest,"paths.rds"))
measures <- c("chord","path_length_geo","path_length_straight","area_between_geo",
              "area_between_geo_planar","area_between_straight_planar","area_between_straight")
summary <- do.call(rbind,lapply(measures,function(k)
  data.frame(measure=k,mean=mean(res[[k]]),sd=sd(res[[k]]),se=sd(res[[k]])/sqrt(nrow(res)))))
write.csv(summary,file.path(dest,"summary.csv"),row.names=FALSE)
print(summary,row.names=FALSE)
comparisons <- list(c("path_length_geo","chord"),c("area_between_geo","area_between_straight_planar"),
                    c("area_between_geo","area_between_geo_planar"),c("area_between_geo","area_between_straight"))
tests <- do.call(rbind,lapply(comparisons,function(k) {
  t <- wilcox.test(res[[k[1]]],res[[k[2]]],paired=TRUE,exact=FALSE)
  data.frame(measure=k[1],comparator=k[2],n=nrow(res),V=unname(t$statistic),p_asymptotic=t$p.value)
}))
write.csv(tests,file.path(dest,"paired_tests.csv"),row.names=FALSE)
