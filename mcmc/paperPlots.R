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
	files <- dir(pattern="^allInOneGo90K-All.*RDS$")
	cat(files,sep="\n")
}

if (is.null(files)) stop()

prefix <- uqsa::determinePrefix(files)
modelName <- "vesicularFusogenicity"
comment(modelName) <- "./vesicularFusogenicity.so"

x <- gatherSample(files,beta=1.0)
cat("dim(x): ",paste(dim(x)),"\n")
l <- attr(x,"logLikelihood")

## ---- skip lots of rows because of auto-correlation
i <- seq(1,NROW(x),by=40)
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
errBar <- c(ex$XuePvRandRRPwt$errorValues$PvR,ex$XuePvRandRRPtko$errorValues$PvR)*100

boxes <- cbind(as.matrix(y$XuePvRandRRPwt$func['PvR',1,]),as.matrix(y$XuePvRandRRPtko$func['PvR',1,]))*100
names(boxes) <- c("Control","I/II/III-TKO")
names(height) <- c("Control","I/II/III-TKO")
barp <- barplot(height,ylab="Probability of Vesicle Release [%]",main="Xue, Fig 3.e")
par(bty="n")
arrows(barp, height, barp, height+errBar, angle = 90)
arrows(barp, height, barp, height-errBar, angle = 90)

boxp <- boxplot(boxes,at=barp,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col="blue")
dev.off()
message("done with Xue PvR")

## Dutta Roy
pdf(file="PVR-DuttaRoy.pdf",width=cm(9),height=cm(12))
height <- ex$DuttaRoyPvR$outputValues$PvR*100
errBar <- ex$DuttaRoyPvR$errorValues$PvR*100
boxes <- as.matrix(y$DuttaRoyPvR$func['PvR',1,])*100
names(boxes) <- c("Control")
names(height) <- c("Control")
barp <- barplot(height,ylab="Probability of Vesicle Release [%]",main="Dutta Roy", ylim=c(0,9))
par(bty="n")
arrows(barp, height, barp, height+errBar, angle = 90)
arrows(barp, height, barp, height-errBar, angle = 90)
boxp <- boxplot(boxes,at=barp,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col="blue")
dev.off()
message("done with Dutta Roy PvR")


## EPSC Xue
# WT
pdf(file="EPSC-Xue.pdf",width=cm(20),height=cm(16))
t_ <- ex$DataXue10HzWT$outputTimes
EPSC <- ex$DataXue10HzWT$outputValues$EPSC
errBar <- ex$DataXue10HzWT$errorValue$EPSC
boxes <- t(y$DataXue10HzWT$func['EPSC',,])
plot(t_,EPSC,type="p",xlab="time",ylab="EPSC",ylim=c(0,2),col="blue",lwd=2,main="Xue et-al.")
par(bty="n")
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col="blue")
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col="blue")
par(bty="n")
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col="blue")
# TKO
t_ <- ex$DataXue10HzTKO$outputTimes
EPSC <- ex$DataXue10HzTKO$outputValues$EPSC
errBar <- ex$DataXue10HzTKO$errorValue$EPSC
boxes <- t(y$DataXue10HzTKO$func['EPSC',,])
points(t_, EPSC, lwd=2, col="red")
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col="red")
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col="red")
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col="red")
legend("topright",legend=c("wildtype","tripple knock out"),fill=c("blue","red"))
dev.off()



## EPSC Basu
# WT
pdf(file="EPSC-Basu.pdf",width=cm(20),height=cm(16))
t_ <- ex$DataBasuWT$outputTimes
EPSC <- ex$DataBasuWT$outputValues$EPSC
errBar <- ex$DataBasuWT$errorValue$EPSC
boxes <- t(y$DataBasuWT$func['EPSC',,])
plot(t_,EPSC,type="p",xlab="time",ylab="EPSC",ylim=c(0,1.2),col="blue",lwd=2,main="Basu et-al.")
par(bty="n")
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col="blue")
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col="blue")
par(bty="n")
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col="blue")
# KI
t_ <- ex$DataBasuKI$outputTimes
EPSC <- ex$DataBasuKI$outputValues$EPSC
errBar <- ex$DataBasuKI$errorValue$EPSC
boxes <- t(y$DataBasuKI$func['EPSC',,])
points(t_, EPSC, lwd=2, col="red")
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col="red")
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col="red")
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col="red")
legend("topright",legend=c("wildtype","knock in"),fill=c("blue","red"))
dev.off()

## RRP1 - Sucrose
pdf(file="RRP1-Sucrose.pdf",width=cm(20),height=cm(16))
t_ <- ex$DataSucrose$outputTimes
l <- length(t_)
i <- seq(2,l-1,by=2)
RRP1 <- ex$DataSucrose$outputValues$RRP1[i]
errBar <- ex$DataSucrose$errorValue$RRP1[i]
boxes <- t(y$DataSucrose$func['RRP1',i,])
plot(t_[i],RRP1,type="p",xlab="time",ylab="RRP/RRP0",ylim=c(0,1),lwd=2,main="Sucrose")
par(bty="n")
arrows(t_[i], RRP1, t_[i], RRP1+errBar, angle = 90, length=0.15, lwd = 2)
arrows(t_[i], RRP1, t_[i], RRP1-errBar, angle = 90, length=0.15, lwd = 2)
boxp <- boxplot(boxes,at=t_[i],axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=16)
legend("bottomright",legend=c("measured data","sample (fit)"),border=c(NA,"black"),fill=c(NA,"gray"),pch=c(1,NA),lty=c(1,NA))
dev.off()


