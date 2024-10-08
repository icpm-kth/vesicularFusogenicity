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
sz <- 1e2
cat(sprintf("Loading sample of size: %i, this can take a few seconds.\n",sz))

files <-dir(pattern=sprintf("%s-.*-%s-.*Sample.*RDS$",PREFIX,SET))
x <- loadSubSample_mpi(files,size=sz,selection=c(1))
b <- attr(x,"beta")
cat("Selected temperatures: ",b,"\n")
sb <- sbtab_from_tsv(dir("..",pattern="tsv$",full.names=TRUE))
ex <- sbtab.data(sb)

## ---- R functions for this model:
source(sprintf("../R/%s.R",modelName))
t0 <- -1
p0 <- vesicularFusogenicity_default(t0)
y0 <- vesicularFusogenicity_init(t0,p0)
print(names(y0))
C <- NCOL(x)
dimnames(x) <- list(NULL,names(p0[seq(C)]),sprintf("beta = %g",b))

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

## ---- plot limits ---- functions ---- y-axis:
yl.func <- list(EPSC=ggplot2::ylim(0.0,1.2),
		RRP = NA,
		PvR = ggplot2::ylim(0.0,0.1),
		Ntot_rec = NULL,
		k3f_lt_k4f = ggplot2::ylim(0.0,1.1),
		p3_lt_p4 = ggplot2::ylim(0.0,1.1),
		p3_and_p4_are_probabilities=ggplot2::ylim(0.0,1.1),
		cMutE_is_small=ggplot2::ylim(0.0,1.1))

## ---- plot the function values and log10-state-variables:
T <- "boxes"
png(file=sprintf("%s-%s-sample-simulations-%s.png",PREFIX,SET,T),width=length(ex)*1920,height=(NROW(y[[1]]$state)+NROW(y[[1]]$func))*1080,res=150)
print(ggplotTimeSeriesStates(y,ex,type=T,ttf=seq_along,yl.func=yl.func))
dev.off()

## ---- log10-transform the state variables:
for (i in seq_along(y)){
	y[[i]]$state <- log10(y[[i]]$state)
}

png(file=sprintf("%s-%s-sample-simulations-log10-%s.png",PREFIX,SET,T),width=length(ex)*1920,height=(NROW(y[[1]]$state)+NROW(y[[1]]$func))*1080,res=150)
print(ggplotTimeSeriesStates(y,ex,type=T,ttf=seq_along,yl.func=yl.func))
dev.off()

