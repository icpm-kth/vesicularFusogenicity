#!/usr/bin/env Rscript
library(SBtabVFGEN)
library(uqsa)
library(rgsl)

if ("files" %in% ls()){
	message("using existing files variable.")
} else {
	files <- commandArgs(trailingOnly=TRUE)
}

if (length(files)<1){
	message("trying fallback default file-names: ")
	files <- dir(pattern="logNormal-All-Sample-cycle-9-rank-.*256[.]RDS$")
}

if (length(files)>20){
	cat(head(files),sep="\n")
	cat("[...]\n")
	cat(tail(files),sep="\n")
} else {
	cat(files,sep="\n")
}

if (is.null(files)) stop() # everything has failed

prefix <- uqsa::determinePrefix(files)
modelName <- "vesicularFusogenicity"
comment(modelName) <- "./vesicularFusogenicity.so"

## ---- load the data
sb <- sbtab_from_tsv(dir("..",pattern="tsv$",full.names=TRUE))
ex <- sbtab.data(sb)

## ---- load the sample
sFile <- paste(prefix,"sample-at-log-beta-0.RDS",sep="-")
if (file.exists(sFile)){
	x <- readRDS(sFile)
} else {
	x <- gatherSample(files,beta=1.0)
	cat("dim(x): ",paste(dim(x),collapse=", ")," (sample size: ",NROW(x),")\n")
	l <- attr(x,"logLikelihood")
	## ---- skip rows because of auto-correlation
	i <- seq(1,NROW(x),by=10)
	x <- x[i,]
	l <- l[i]
	## ---- order the sample-rows along likelihood
	I <- order(l,decreasing=TRUE)
	x <- x[I,]
	l <- l[I]
	saveRDS(x,file=sFile)
}

## ---- R functions for this model:
source(sprintf("../R/%s.R",modelName))
t0 <- -1
p0 <- vesicularFusogenicity_default(t0)
y0 <- vesicularFusogenicity_init(t0,p0)
print(names(y0))

## ---- check whether simulations are already done:
simFile <- paste(prefix,"simulations.RDS",sep="-")
if (file.exists(simFile)){
	y <- readRDS(simFile)
} else {
	C <- NCOL(x)
	colnames(x) <- names(p0[seq(C)])
	## ---- Simulations:
	simulate <- simcf(ex,modelName,parMap=uqsa::log10ParMap)
	cat(sprintf("Simulating %i x %i trajectories, this will take a while.\n",length(ex),NROW(x)))
	T0 <- Sys.time()
	y <- simulate(t(x))
	print(difftime(Sys.time(),T0))
	for (i in seq_along(y)){
		dimnames(y[[i]]$state) <- list(names(y0),NULL,NULL)
		dimnames(y[[i]]$func) <- list(names(ex[[i]]$outputValues),NULL,NULL)
	}
	saveRDS(y,file=simFile)
}

