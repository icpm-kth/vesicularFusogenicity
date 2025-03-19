#!/usr/bin/env Rscript
library(SBtabVFGEN)
library(uqsa)
library(rgsl)

c.blue <- hcl(h=240,c=50,l=85)
c.red <-  hcl(h=0,c=50,l=70)
c.magenta <- "#ecc3de"
c.dmagenta <- "#4d0034"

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

barplotWithBoxes <- function(height,errBar,boxes, barBorder="black", barFill="lightgray", boxBorder="black", boxFill="lightgray", ...){
	M <- max(c(height+errBar,max(boxes)))
	barp <- barplot(height, ylim=c(0,M), col=c.magenta, border=c.dmagenta,...)
	d <- mean(diff(barp))*0.15
	arrows(barp-d, height, barp-d, height+errBar, angle = 90, length=0.1, col=barBorder, )
	arrows(barp-d, height, barp-d, height-errBar, angle = 90, length=0.1, col=barBorder)
	boxp <- boxplot(boxes,at=barp+d,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=c.blue,boxwex=0.2)
}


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

# conversion function, where the function's name is the unit of measurement and value is what plotting functions expect
cm <- \(l) {l/2.54} # so, this is read as cm(x) -> x in inches


## PvR - General
pdf(file="PVR.pdf",width=cm(12),height=cm(12))
par(bty="n")
height <- c(ex$XuePvRandRRPwt$outputValues$PvR,ex$XuePvRandRRPtko$outputValues$PvR,ex$DuttaRoyPvR$outputValues$PvR)*100
errBar <- c(ex$XuePvRandRRPwt$errorValues$PvR,ex$XuePvRandRRPtko$errorValues$PvR,ex$DuttaRoyPvR$errorValues$PvR)*100
boxes <- cbind(as.matrix(y$XuePvRandRRPwt$func['PvR',1,]),as.matrix(y$XuePvRandRRPtko$func['PvR',1,]),as.matrix(y$DuttaRoyPvR$func['PvR',1,]))*100
colnames(boxes) <- c("Control","I/II/III-TKO","DuttaRoy")
names(height) <- colnames(boxes)
barplotWithBoxes(height,errBar,boxes,barBorder=c.dmagenta,barFill=c.magenta,boxBorder=c.blue, ylab="Probability of Vesicle Release [%]",main="Model fit for Xue 2010, and DuttaRoy data")
dev.off()
message("done with combined PvR plot")

## RRP General
pdf(file="RRP.pdf",width=cm(12),height=cm(12))
par(bty="n")
height <- c(ex$XuePvRandRRPwt$outputValues$RRP,ex$XuePvRandRRPtko$outputValues$RRP,ex$DuttaRoyPvR$outputValues$RRP)
errBar <- c(ex$XuePvRandRRPwt$errorValues$RRP,ex$XuePvRandRRPtko$errorValues$RRP,ex$DuttaRoyPvR$errorValues$RRP)
boxes <- cbind(as.matrix(y$XuePvRandRRPwt$func['RRP',1,]),as.matrix(y$XuePvRandRRPtko$func['RRP',1,]),as.matrix(y$DuttaRoyPvR$func['RRP',1,]))
colnames(boxes) <- c("Control","I/II/III-TKO","DuttaRoy")
names(height) <- colnames(boxes)
barplotWithBoxes(height,errBar,boxes,barBorder=c.dmagenta,barFill=c.magenta,boxBorder=c.blue, ylab="Readily Releasable Pool",main="Model fit for Xue 2010, and DuttaRoy data")
dev.off()
message("done with combined RRP plot")


## EPSC Xue
# WT
pdf(file="EPSC-Xue.pdf",width=cm(20),height=cm(16))
par(bty="n")
t_ <- ex$DataXue10HzWT$outputTimes
EPSC <- ex$DataXue10HzWT$outputValues$EPSC
errBar <- ex$DataXue10HzWT$errorValue$EPSC
boxes <- t(y$DataXue10HzWT$func['EPSC',,])
plot(t_,EPSC,type="p",xlab="time",ylab="EPSC",ylim=c(0,2),col=c.blue,lwd=2,main="Xue et-al.")
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=c.blue)
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=c.blue)
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=c.blue)
# TKO
t_ <- ex$DataXue10HzTKO$outputTimes
EPSC <- ex$DataXue10HzTKO$outputValues$EPSC
errBar <- ex$DataXue10HzTKO$errorValue$EPSC
boxes <- t(y$DataXue10HzTKO$func['EPSC',,])
points(t_, EPSC, lwd=2, col=c.red)
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=c.red)
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=c.red)
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=c.red)
legend("topright",legend=c("wildtype","tripple knock out"),fill=c(c.blue,c.red))
dev.off()
message("done with Xue EPSC")

## EPSC Dutta Roy
# 1Hz
pdf(file="EPSC-DuttaRoy.pdf",width=cm(20),height=cm(16))
par(bty="n")
t_ <- seq_along(ex$DuttaRoy1Hz$outputTimes)
EPSC <- ex$DuttaRoy1Hz$outputValues$EPSC
errBar <- ex$DuttaRoy1Hz$errorValue$EPSC
boxes <- t(y$DuttaRoy1Hz$func['EPSC',,])
plot(t_,EPSC,type="p",xlab="Action Potential",ylab="EPSC",ylim=c(0,2),col=c.blue,lwd=2,main="Dutta Roy")
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=c.blue)
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=c.blue)
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=c.blue)
# 20Hz
t_ <- seq_along(ex$DuttaRoy20Hz$outputTimes)
EPSC <- ex$DuttaRoy20Hz$outputValues$EPSC
errBar <- ex$DuttaRoy20Hz$errorValue$EPSC
boxes <- t(y$DuttaRoy20Hz$func['EPSC',,])
points(t_, EPSC, lwd=2, col=c.red)
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=c.red)
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=c.red)
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=c.red)
legend("topright",legend=c("1 Hz","20 Hz"),fill=c(c.blue,c.red))
dev.off()
message("done with Dutta Roy EPSC")

## EPSC Basu
# WT
pdf(file="EPSC-Basu.pdf",width=cm(20),height=cm(16))
par(bty="n")
t_ <- ex$DataBasuWT$outputTimes
EPSC <- ex$DataBasuWT$outputValues$EPSC
errBar <- ex$DataBasuWT$errorValue$EPSC
boxes <- t(y$DataBasuWT$func['EPSC',,])
plot(t_,EPSC,type="p",xlab="time",ylab="EPSC",ylim=c(0,1.2),col=c.blue,lwd=2,main="Basu et-al.")
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=c.blue)
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=c.blue)
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=c.blue)
# KI
t_ <- ex$DataBasuKI$outputTimes
EPSC <- ex$DataBasuKI$outputValues$EPSC
errBar <- ex$DataBasuKI$errorValue$EPSC
boxes <- t(y$DataBasuKI$func['EPSC',,])
points(t_, EPSC, lwd=2, col=c.red)
arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=c.red)
arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=c.red)
boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=c.red)
legend("topright",legend=c("wildtype","knock in"),fill=c(c.blue,c.red))
dev.off()
message("done with Basu")

## RRP1 - Sucrose
pdf(file="RRP1-Sucrose.pdf",width=cm(20),height=cm(16))
par(bty="n")
t_ <- ex$DataSucrose$outputTimes
l <- length(t_)
i <- seq(2,l-1,by=2)
RRP1 <- ex$DataSucrose$outputValues$RRP1[i]
errBar <- ex$DataSucrose$errorValue$RRP1[i]
boxes <- t(y$DataSucrose$func['RRP1',i,])
plot(t_[i],RRP1,type="p",xlab="time",ylab="RRP/RRP0",ylim=c(0,1),lwd=2,main="Sucrose")
arrows(t_[i], RRP1, t_[i], RRP1+errBar, angle = 90, length=0.15, lwd = 2)
arrows(t_[i], RRP1, t_[i], RRP1-errBar, angle = 90, length=0.15, lwd = 2)
boxp <- boxplot(boxes,at=t_[i],axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=16)
legend("bottomright",legend=c("measured data","sample (fit)"),border=c(NA,"black"),fill=c(NA,"gray"),pch=c(1,NA),lty=c(1,NA))
dev.off()
message("done with Sucrose")


## ## Xue
## pdf(file="PVR-Xue.pdf",width=cm(9),height=cm(12))
## par(bty="n")
## height <- c(ex$XuePvRandRRPwt$outputValues$PvR,ex$XuePvRandRRPtko$outputValues$PvR)*100
## errBar <- c(ex$XuePvRandRRPwt$errorValues$PvR,ex$XuePvRandRRPtko$errorValues$PvR)*100
## boxes <- cbind(as.matrix(y$XuePvRandRRPwt$func['PvR',1,]),as.matrix(y$XuePvRandRRPtko$func['PvR',1,]))*100
## names(boxes) <- c("Control","I/II/III-TKO")
## names(height) <- c("Control","I/II/III-TKO")
## barp <- barplot(height,ylab="Probability of Vesicle Release [%]",main="Xue, Fig 3.e")
## arrows(barp, height, barp, height+errBar, angle = 90)
## arrows(barp, height, barp, height-errBar, angle = 90)
## boxp <- boxplot(boxes,at=barp,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=c.blue)
## dev.off()
## message("done with Xue PvR")

## ## Dutta Roy
## pdf(file="PVR-DuttaRoy.pdf",width=cm(9),height=cm(12))
## par(bty="n")
## height <- ex$DuttaRoyPvR$outputValues$PvR*100
## errBar <- ex$DuttaRoyPvR$errorValues$PvR*100
## boxes <- as.matrix(y$DuttaRoyPvR$func['PvR',1,])*100
## names(boxes) <- c("Control")
## names(height) <- c("Control")
## barp <- barplot(height,ylab="Probability of Vesicle Release [%]",main="Dutta Roy", ylim=c(0,9))
## arrows(barp, height, barp, height+errBar, angle = 90)
## arrows(barp, height, barp, height-errBar, angle = 90)
## boxp <- boxplot(boxes,at=barp,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=c.blue)
## dev.off()
## message("done with Dutta Roy PvR")
