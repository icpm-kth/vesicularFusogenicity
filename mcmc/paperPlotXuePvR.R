#!/usr/bin/env Rscript
library(SBtabVFGEN)
library(uqsa)
library(rgsl)

if ("files" %in% ls()){
	message("using existing files variable.")
	cat(files,sep="\n")
} else {
	files <- commandArgs(trailingOnly=TRUE)
}

if (length(files)<1){
	message("trying fallback default file-names: ")
	files <- dir(pattern="^allInOneGo-All.*RDS$")
	cat(files,sep="\n")
}

if (is.null(files)) stop()

prefix <- uqsa::determinePrefix(files)
modelName <- "vesicularFusogenicity"
comment(modelName) <- "./vesicularFusogenicity.so"

x <- gatherSample(files,beta=1.0)
l <- attr(x,"logLikelihood")
I <- order(l,decreasing=TRUE)[seq(round(length(l)/2))]

cat("dim(x): ",paste(dim(x)),"\n")
l <- attr(x,"logLikelihood")

## ---- skip lots of rows because of auto-correlation
i <- seq(1,NROW(x),by=10)
x <- x[i,]
l <- l[i]

## ---- order the sample-rows along likelihood
I <- order(l,decreasing=TRUE)
x <- x[I,]
l <- l[I]

## ---- load the simulation experiments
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
cat(sprintf("Simulating %i x %i trajectories, this will take a while.\n",length(ex),NROW(x)))
simFile <- paste(prefix,"simulations.RDS",sep="-")

if (file.exists(simFile)){
	y <- readRDS(simFile)
} else {
	T0 <- Sys.time()
	y <- simulate(t(x))
	print(difftime(Sys.time(),T0))
	for (i in seq_along(y)){
		dimnames(y[[i]]$state) <- list(names(y0),NULL,NULL)
		dimnames(y[[i]]$func) <- list(names(ex[[i]]$outputValues),NULL,NULL)
	}
	saveRDS(y,file=simFile)
}

# conversion function, where the function's name is the unit of measurement and value is what plotting functions expect
cm <- \(l) {l/2.54} # so, this is read as cm(x) -> x in inches


## Xue
pdf(file="PVR-Xue.pdf",width=cm(9),height=cm(12))
height <- c(ex$XuePvRandRRPwt$outputValues$PvR,ex$XuePvRandRRPtko$outputValues$PvR)*100
boxes <- cbind(as.matrix(y$XuePvRandRRPwt$func['PvR',1,]),as.matrix(y$XuePvRandRRPtko$func['PvR',1,]))*100
names(boxes) <- c("Control","I/II/III-TKO")
names(height) <- c("Control","I/II/III-TKO")
barp <- barplot(height,ylab="Probability of Vesicle Release [%]",main="Xue, Fig 3.e")
par(bty="n")
boxp <- boxplot(boxes,at=barp,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col="blue")
dev.off()


## Dutta Roy
pdf(file="PVR-DuttaRoy.pdf",width=cm(9),height=cm(12))
height <- ex$DuttaRoyPvR$outputValues$PvR*100
boxes <- as.matrix(y$DuttaRoyPvR$func['PvR',1,])*100
names(boxes) <- c("Control")
names(height) <- c("Control")
barp <- barplot(height,ylab="Probability of Vesicle Release [%]",main="Dutta Roy")
par(bty="n")
boxp <- boxplot(boxes,at=barp,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col="blue")
dev.off()
