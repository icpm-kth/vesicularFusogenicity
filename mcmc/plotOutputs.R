#!/usr/bin/env Rscript
library(uqsa)
library(SBtabVFGEN)
library(ggplot2)

PREFIX <- "uqsa"
SET <- "--ALL--"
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
sz <- 1e3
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
sb <- sbtab_from_tsv(dir("..",pattern="[.]tsv$",full.names=TRUE))
ex <- sbtab.data(sb)

## ---- R functions for this model:
source(sprintf("../R/%s.R",modelName))
t0 <- -1
p0 <- vesicularFusogenicity_default(t0)
y0 <- vesicularFusogenicity_init(t0,p0)
C <- NCOL(x)
colnames(x) <- names(p0[seq(C)])

## ---- override time-points for plotting
for (i in seq_along(ex)){
	t_ <- ex[[i]]$outputTimes
	ex[[i]]$measurementTimes <- t_
	mx_ <- max(t_)
	mn_ <- min(t_)
	if (abs(mx_ - mn_) < 1e-3) {
		mx_ <- mx_ + 1
		mn_ <- mn_ - 1
	}
	r <- abs(mx_ - mn_)
	L <- round(500.0 + 1000.0*r*r/(100.0**2+r*r))
	cat(sprintf("Experiment %i gets %i time points for plotting.\n",i,L))
	ex[[i]]$outputTimes <- sort(unique(c(t_,seq(mn_,mx_,length.out=L))))
}

## ---- Simulations:
simulate <- simulator.c(ex,modelName,parMap=uqsa::log10ParMap)
cat(sprintf("Simulating %i x %i trajectories, this will take a while.\n",length(ex),sz))
T0 <- Sys.time()
y <- simulate(t(x))
print(difftime(Sys.time(),T0))
rm(x)
yl.func <- list(EPSC=ggplot2::ylim(0.0,1.8),
	RRP = NA,
	PvR = ggplot2::ylim(0.0,0.1),
	Ntot_rec = NULL,
	k3f_lt_k4f = ggplot2::ylim(0.0,1.1),
	p3_lt_p4 = ggplot2::ylim(0.0,1.1),
	p3_and_p4_are_probabilities=ggplot2::ylim(0.0,1.1),
	cMutE_is_small=ggplot2::ylim(0.0,1.1))

normalization <- function(a,out=1){
	a[out,] <- a[out,]/(1e-3 + abs(a[out,1]));
	return(a)
}

## ---- Normalize the output function values:
for (i in seq_along(y)){
	d <- dim(y[[i]]$func)
	y[[i]]$func <- array(apply(y[[i]]$func,MARGIN=3,FUN=normalization,out=1),dim=d)
	rownames(y[[i]]$state) <- names(y0)
}
y$DataSucrose$func <- array(apply(y$DataSucrose$func,MARGIN=3,FUN=normalization,out=2),dim=dim(y$DataSucrose$func))

## ---- plot the function values and log10-state-variables:
pngFile <- sprintf("%s-%s-sample-simulations-lines.png",PREFIX,SET)
png(file=pngFile,width=length(ex)*1920,height=(NROW(y[[1]]$state)+NROW(y[[1]]$func))*1080,res=100)
print(ggplotTimeSeriesStates(y,ex,type="lines",yl.func=yl.func,MLE=MLE))
dev.off()
