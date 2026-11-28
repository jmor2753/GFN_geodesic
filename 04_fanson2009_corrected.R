source("geodesic_functions_corrected.R")
fr <- read.csv("Fansonetal2008AgeingCell-NoChoiceData.csv",stringsAsFactors=FALSE)
ratios <- c("0:01"=1,"1:00"=0,"1:01"=1/2,"1:02"=2/3,"1:04"=4/5,"1:08"=8/9,"1:16"=16/17)
stopifnot(all(fr$Ratio %in% names(ratios)))
total <- fr$totaleaten*as.numeric(sub(" .*","",fr$Food))/1000
fr$Ceaten <- total*ratios[fr$Ratio]; fr$Peaten <- total-fr$Ceaten
fr <- subset(fr,Ceaten>=0 & Peaten>=0)
key <- interaction(fr$trial,fr$DietID,fr$replicate,fr$flyID,fr$Ratio,fr$Food,drop=TRUE)
fd <- do.call(rbind,lapply(split(fr,key),function(s)
  data.frame(lifespan=max(s$lifespan),eggs=sum(s$eggs),P=sum(s$Peaten),C=sum(s$Ceaten))))
z <- list(Lifespan=fd$lifespan,RR=fd$eggs/fd$lifespan,Lifetime=fd$eggs)
paper_run("Fanson",as.numeric(scale(fd$P)),as.numeric(scale(fd$C)),z,TRUE)
