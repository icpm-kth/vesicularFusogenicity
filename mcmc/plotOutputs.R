#!/usr/bin/env Rscript
library(uqsa)
library(SBtabVFGEN)
modelName <- "vesicularFusogenicity"
comment(modelName) <- "./vesicularFusogenicity.so"
sz <- 1e4
cat(sprintf("Loading sample of size: %i, this can take a few seconds.\n",sz))
s<-loadSubSample_mpi(dir(pattern="Sample.*RData$"),size=sz,selection=c(1))
b<-attr(s,"beta")
cat("Selected temperatures: ",b,"\n")
sb <- sbtab_from_ods(sprintf("../%s.ods",modelName))
ex <- sbtab.data(sb)
source(sprintf("../R/%s.R",modelName))
simulate <- simcf(ex,modelName,parMap=uqsa::log10ParMap)
cat(sprintf("Simulating %i x %i trajectories, this will take a while.\n",))
T0 <- Sys.time()
y <- simulate(t(s[,,1]))
y0 <- model$init(t0,s[1,,1])
print(difftime(Sys.time(),T0))
for (i in seq_along(y)){
	d <- dim(y[[i]]$func)
	y[[i]]$linState <- y[[i]]$state
	y[[i]]$state <- log10(y[[i]]$linState)
	y[[i]]$raw <- y[[i]]$func
	y[[i]]$func <- array(apply(y[[i]]$raw,MARGIN=3,FUN=function(a){a/a[,1]}),dim=d)
	rownames(y[[i]]$state) <- names(y0)
}

png(file="sample-simulations.png",width=length(ex)*1080,height=12*1080)
ggplotTimeSeriesStates(y,ex)
dev.off()
#print(p1)
