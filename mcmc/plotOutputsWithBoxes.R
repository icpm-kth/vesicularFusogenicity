#!/usr/bin/env Rscript
library(uqsa)
library(SBtabVFGEN)
library(ggplot2)
modelName <- "vesicularFusogenicity"
comment(modelName) <- "./vesicularFusogenicity.so"
sz <- 1e2
cat(sprintf("Loading sample of size: %i, this can take a few seconds.\n",sz))
x<-loadSubSample_mpi(dir(pattern="Sample.*RData$"),size=sz,selection=c(1))
b<-attr(x,"beta")
cat("Selected temperatures: ",b,"\n")
sb <- sbtab_from_ods(sprintf("../%s.ods",modelName))
ex <- sbtab.data(sb)

## ---- R functions for this model:
source(sprintf("../R/%s.R",modelName))
t0 <- -1
p0 <- vesicularFusogenicity_default(t0)
y0 <- vesicularFusogenicity_init(t0,p0)
C <- NCOL(x)
dimnames(x) <- list(NULL,names(p0[seq(C)]),sprintf("beta = %g",b))

## ---- Simulations:
simulate <- simulator.c(ex,modelName,parMap=uqsa::log10ParMap)
cat(sprintf("Simulating %i x %i trajectories, this will take a while.\n",length(ex),sz))
T0 <- Sys.time()
y <- simulate(t(x[,,1]))
print(difftime(Sys.time(),T0))

normalization <- function(a){
	a[c(1,2),] <- a[c(1,2),]/(1e-3 + abs(a[c(1,2),1]));
	return(a)
}

## ---- Normalize the output function values, log10-transform the state variables:
for (i in seq_along(y)){
	d <- dim(y[[i]]$func)
	y[[i]]$state <- log10(y[[i]]$state)
	y[[i]]$func <- array(apply(y[[i]]$func,MARGIN=3,FUN=normalization),dim=d)
	rownames(y[[i]]$state) <- names(y0)
}

## ---- plot the function values and log10-state-variables:
png(file="sample-simulations-boxes.png",width=length(ex)*1080,height=12*1080)
print(ggplotTimeSeriesStates(y,ex,type="boxes",ttf=seq_along))
dev.off()
