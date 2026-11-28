source("geodesic_functions_corrected.R")
lee <- read.csv("lee2008_drosophila.csv",na.strings=c(".","NA"))
z <- list(Lifespan=lee$lifespan,RR=lee$dailyeggs,Lifetime=lee$lifetimeegg)
paper_run("Lee",as.numeric(scale(lee$P_fixed)),as.numeric(scale(lee$C_fixed)),z,FALSE)
