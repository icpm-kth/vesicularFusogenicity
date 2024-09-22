#!/usr/bin/env Rscript
library(uqsa)
library(SBtabVFGEN)
library(ggplot2)

PREFIX <- "uqsa"
SET <- "--full--"

a <- commandArgs(trailingOnly=TRUE)
if (length(a) > 1){
	PREFIX <- a[1]
	SET <- a[2]
}

modelName <- "vesicularFusogenicity"
comment(modelName) <- "./vesicularFusogenicity.so"
sz <- 1e3
cat(sprintf("Loading sample of size: %i, this can take a few seconds.\n",sz))

files <-dir(pattern=sprintf("%s-.*-%s-.*Sample.*RDS$",PREFIX,SET))
x<-loadSubSample_mpi(files,size=sz,selection=c(1))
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

## ---- override time-points for plotting
for (i in seq_along(ex)){
	t_ <- ex[[i]]$outputTimes
	ex[[i]]$measurementTimes <- t_
	mx_ <- max(t_)
	mn_ <- min(t_)
	r <- abs(mx_ - mn_)
	L <- round(500.0 + 1000.0*r*r/(100.0**2+r*r))
	cat(sprintf("Experiment %i gets %i time points for plotting.\n",i,L))
	ex[[i]]$outputTimes <- sort(unique(c(t_,seq(mn_,mx_,length.out=L))))
}

## ---- Simulations:
simulate <- simulator.c(ex,modelName,parMap=uqsa::log10ParMap)
cat(sprintf("Simulating %i x %i trajectories, this will take a while.\n",length(ex),sz))
T0 <- Sys.time()
y <- simulate(t(x[,,1]))
print(difftime(Sys.time(),T0))

normalization <- function(a,out=1){
	a[out,] <- a[out,]/(1e-6 + abs(a[out,1]));
	return(a)
}

## ---- Normalize the output function values:
for (i in seq_along(y)){
	d <- dim(y[[i]]$func)
	y[[i]]$func <- array(apply(y[[i]]$func,MARGIN=3,FUN=normalization),dim=d)
	rownames(y[[i]]$state) <- names(y0)
}
y$DataSucrose$func <- array(apply(y$DataSucrose$func,MARGIN=3,FUN=normalization,out=2),dim=dim(y$DataSucrose$func))

## ---- plot the function values and log10-state-variables:
png(file="sample-simulations-lines.png",width=length(ex)*1920,height=(NROW(y[[1]]$state)+NROW(y[[1]]$func))*1080,res=100)
print(ggplotTimeSeriesStates(y,ex,type="lines"))
dev.off()
