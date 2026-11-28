source("geodesic_functions_corrected.R")
set.seed(321908)
smoke <- smoke_mode()
v <- c(-.20,-.05,0,.05,.20)
grid <- expand.grid(A=v,B=v)
if (smoke) grid <- grid[c(1,3,13,25),]
dest <- file.path("results",if(smoke) "smoke" else "full","sensitivity")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
rows <- paths <- list()
for(i in seq_len(nrow(grid))) for(scenario in c("Close points","Far points")) {
  A <- grid$A[i]; B <- grid$B[i]
  q <- list(i=25*(A+B),a=A,b=B,c=-10*A,d=-10*B,e=0)
  topology <- if(A*B<0) "Saddle" else if(A==0 && B==0) "Flat" else if(A*B==0) "One-dimensional" else if(A>0) "Bowl" else "Dome"
  start <- rep(if(scenario=="Close points") 4.5 else 2,2)
  finish <- 10-start
  chord <- sqrt(sum((finish-start)^2))
  straight <- path_length(straight_path(start,finish),q)
  for(j in seq_len(if(smoke) 2L else 10L)) {
    bows <- c(0,-.4,.4)+rnorm(3,sd=.05)
    g <- geodesic(q,start,finish,bows=bows)
    k <- length(rows)+1
    rows[[k]] <- data.frame(A=A,B=B,topology=topology,scenario=scenario,repeat_id=j,
      chord=chord,length_geo=g$length,length_straight=straight,ratio_geo_chord=g$length/chord,
      ratio_geo_straight=g$length/straight,converged=g$converged,refinement_error=g$refinement_error)
    if(j==1L) paths[[length(paths)+1L]] <- data.frame(A=A,B=B,scenario=scenario,g$path)
  }
}
res <- do.call(rbind,rows)
write.csv(res,file.path(dest,"sensitivity_corrected_results.csv"),row.names=FALSE)
saveRDS(do.call(rbind,paths),file.path(dest,"paths.rds"))
ans <- aggregate(ratio_geo_chord~A+B+scenario+topology,res,
                 function(x)c(mean=mean(x),min=min(x),max=max(x)))
write.csv(do.call(data.frame,ans),file.path(dest,"sensitivity_corrected_summary.csv"),row.names=FALSE)
