#!/usr/bin/env Rscript
library(uqsa)
library(SBtabVFGEN)
library(ggplot2)

PREFIX <- "uqsa"
SET <- "--full--"
showBestHalf <- TRUE

a <- commandArgs(trailingOnly=TRUE)
if (!is.null(a) && length(a)>0 && length(a) %% 2 == 0){
	for (i in seq(1,length(a),by=2)){
		key = a[i]
		val = a[i+1]
		switch(key,
			"-b"={showBestHalf <- as.logical(val)},
			"--best"={showBestHalf <- as.logical(val)},
			"--set"={SET <- as.character(val)},
			"--prefix"={PREFIX <- as.character(val)},
			{warning(sprintf("unknown option %s %s",key,val))}
		)
	}
}

modelName <- "vesicularFusogenicity"
comment(modelName) <- "./vesicularFusogenicity.so"
sz <- 1e4
cat(sprintf("Loading sample of size: %i, this can take a few seconds.\n",sz))

files <-dir(pattern=sprintf("%s-.*-%s-.*Sample.*RDS$",PREFIX,SET),full.names=TRUE)
x <- gatherSample(files,beta=1.0,size=sz)
l <- attr(x,"logLikelihood")
I <- order(l,decreasing=TRUE)[seq(round(length(l)/2))]
MLE <- I[1]
if (showBestHalf) {
	x <- x[I,]
	l <- l[I]
	attr(x,"logLikelihood") <- l
	MLE <- 1
}
sb <- sbtab_from_tsv(dir("..",pattern="tsv$",full.names=TRUE))
ex <- sbtab.data(sb)

## ---- R functions for this model:
source(sprintf("../R/%s.R",modelName))
t0 <- -1
p0 <- vesicularFusogenicity_default(t0)
y0 <- vesicularFusogenicity_init(t0,p0)
print(names(y0))
C <- NCOL(x)
colnames(x) <- names(p0[seq(C)])

## ---- Simulations:
simulate <- simulator.c(ex,modelName,parMap=uqsa::log10ParMap)
cat(sprintf("Simulating %i x %i trajectories, this will take a while.\n",length(ex),sz))
T0 <- Sys.time()
y <- simulate(t(x))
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
yl.func <- list(EPSC=ggplot2::ylim(0.0,1.8),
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
print(ggplotTimeSeriesStates(y,ex,type=T,ttf=seq_along,yl.func=yl.func,MLE=MLE))
dev.off()

## ---- log10-transform the state variables:
for (i in seq_along(y)){
	y[[i]]$state <- log10(y[[i]]$state)
}

png(file=sprintf("%s-%s-sample-simulations-log10-%s.png",PREFIX,SET,T),width=length(ex)*1920,height=(NROW(y[[1]]$state)+NROW(y[[1]]$func))*1080,res=150)
print(ggplotTimeSeriesStates(y,ex,type=T,ttf=seq_along,yl.func=yl.func,MLE=MLE))
dev.off()

