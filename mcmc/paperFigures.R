require(SBtabVFGEN)

barplotWithBoxes <- function(height,errBar,boxes, barBorder="black", barFill="lightgray", boxBorder="black", boxFill="lightgray", ...){
	M <- max(c(height+errBar,max(boxes)))
	barp <- barplot(height, ylim=c(0,M), col=barFill, border=barBorder,...)
	d <- mean(diff(barp))*0.15
	arrows(barp-d, height, barp-d, height+errBar, angle = 90, length=0.1, col=barBorder)
	arrows(barp-d, height, barp-d, height-errBar, angle = 90, length=0.1, col=barBorder)
	boxp <- boxplot(boxes,at=barp+d,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=boxFill,boxwex=0.2)
}

## conversion function, where the function's name is the unit of measurement and value is what plotting functions expect
cm <- \(l) {l/2.54} # so, this is read as cm(x) -> x in inches

c.blue <- hcl(h=240,c=50,l=85)
c.red <-  hcl(h=0,c=50,l=70)
c.magenta <- "#ecc3de"
c.dmagenta <- "#4d0034"

h <- \(s) as.numeric(paste0("0x",substring(sapply(s,digest::digest),9,18)))
C <- \(o,xp,L) hcl(h(xp)%%360,30+h(o)%%40,L)

out <- c("PVR","RRP","EPSC","RRP1")
names(out) <- out
xp <- c("WT","I/II/III-TKO","DuttaRoy","1Hz","20Hz","KI","Sucrose")
names(xp) <- xp
fillColor <- outer(
	out,
	xp,
	FUN=C,L=85)
borderColor <- outer(
	out,
	xp,
	FUN=C,L=30)
boxColor <- outer(
	out,
	xp,
	FUN=C,L=60)

print(fillColor)
print(borderColor)


makeFigures <- function(prefix="logNormal-All-Sample-cycle-9-rank"){
	modelName <- "vesicularFusogenicity"
	comment(modelName) <- "./vesicularFusogenicity.so"
	sFile <- paste(prefix,"sample-at-log-beta-0.RDS",sep="-")
	simFile <- paste(prefix,"simulations.RDS",sep="-")
	y <- readRDS(simFile)
	x <- readRDS(sFile)

	## ---- load the data
	sb <- sbtab_from_tsv(dir("..",pattern="tsv$",full.names=TRUE))
	ex <- sbtab.data(sb)

	## PvR - General
	pdf(file="PVR.pdf",width=cm(12),height=cm(12))
	par(bty="n")
	height <- c(ex$XuePvRandRRPwt$outputValues$PvR,ex$XuePvRandRRPtko$outputValues$PvR,ex$DuttaRoyPvR$outputValues$PvR)*100
	errBar <- c(ex$XuePvRandRRPwt$errorValues$PvR,ex$XuePvRandRRPtko$errorValues$PvR,ex$DuttaRoyPvR$errorValues$PvR)*100
	boxes <- cbind(as.matrix(y$XuePvRandRRPwt$func['PvR',1,]),as.matrix(y$XuePvRandRRPtko$func['PvR',1,]),as.matrix(y$DuttaRoyPvR$func['PvR',1,]))*100
	colnames(boxes) <- c("Wildtype","I/II/III-TKO","DuttaRoy")
	names(height) <- colnames(boxes)
	barplotWithBoxes(height,errBar,boxes,barBorder=borderColor['PVR',],barFill=fillColor['PVR',],boxFill=boxColor['PVR',], ylab="Probability of Vesicle Release [%]",main="Model fit for Xue 2008, and DuttaRoy data")
	dev.off()
	message("done with combined PvR plot")

	## RRP General
	pdf(file="RRP.pdf",width=cm(12),height=cm(12))
	par(bty="n")
	height <- c(ex$XuePvRandRRPwt$outputValues$RRP,ex$XuePvRandRRPtko$outputValues$RRP,ex$DuttaRoyPvR$outputValues$RRP)
	errBar <- c(ex$XuePvRandRRPwt$errorValues$RRP,ex$XuePvRandRRPtko$errorValues$RRP,ex$DuttaRoyPvR$errorValues$RRP)
	boxes <- cbind(as.matrix(y$XuePvRandRRPwt$func['RRP',1,]),as.matrix(y$XuePvRandRRPtko$func['RRP',1,]),as.matrix(y$DuttaRoyPvR$func['RRP',1,]))
	colnames(boxes) <- c("Wildtype","I/II/III-TKO","DuttaRoy")
	names(height) <- colnames(boxes)
	barplotWithBoxes(height,errBar,boxes,barBorder=borderColor['RRP',],barFill=fillColor['RRP',],boxFill=boxColor['RRP',], ylab="Readily Releasable Pool",main="Model fit for Xue 2008, and DuttaRoy data")
	dev.off()
	message("done with combined RRP plot")


	## EPSC Xue
	## WT
	pdf(file="EPSC-Xue.pdf",width=cm(20),height=cm(16))
	par(bty="n")
	t_ <- ex$DataXue10HzWT$outputTimes
	EPSC <- ex$DataXue10HzWT$outputValues$EPSC
	errBar <- ex$DataXue10HzWT$errorValue$EPSC
	boxes <- t(y$DataXue10HzWT$func['EPSC',,])
	plot(t_,EPSC,type="p",xlab="time",ylab="EPSC",ylim=c(0,2),col=borderColor['EPSC','WT'],lwd=2,main="Xue et-al. 2008")
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','WT'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','WT'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=fillColor['EPSC','WT'])
	## TKO
	t_ <- ex$DataXue10HzTKO$outputTimes
	EPSC <- ex$DataXue10HzTKO$outputValues$EPSC
	errBar <- ex$DataXue10HzTKO$errorValue$EPSC
	boxes <- t(y$DataXue10HzTKO$func['EPSC',,])
	points(t_, EPSC, lwd=2, col=borderColor['EPSC','I/II/III-TKO'])
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','I/II/III-TKO'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','I/II/III-TKO'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=fillColor['EPSC','I/II/III-TKO'])
	legend("topright",legend=c("wildtype","I/II/III-TKO"),fill=fillColor['EPSC',1:2])
	dev.off()
	message("done with Xue EPSC")

	## EPSC Dutta Roy
	## 1Hz
	pdf(file="EPSC-DuttaRoy.pdf",width=cm(20),height=cm(16))
	par(bty="n")
	t_ <- seq_along(ex$DuttaRoy1Hz$outputTimes)
	EPSC <- ex$DuttaRoy1Hz$outputValues$EPSC
	errBar <- ex$DuttaRoy1Hz$errorValue$EPSC
	boxes <- t(y$DuttaRoy1Hz$func['EPSC',,])
	plot(t_,EPSC,type="p",xlab="Action Potential",ylab="EPSC",xlim=c(0,20),ylim=c(0,2),col=borderColor['EPSC','1Hz'],lwd=2,main="Dutta Roy")
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','1Hz'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','1Hz'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=fillColor['EPSC','1Hz'])
	## 20Hz
	t_ <- seq_along(ex$DuttaRoy20Hz$outputTimes)
	EPSC <- ex$DuttaRoy20Hz$outputValues$EPSC
	errBar <- ex$DuttaRoy20Hz$errorValue$EPSC
	boxes <- t(y$DuttaRoy20Hz$func['EPSC',,])
	points(t_, EPSC, lwd=2, col=borderColor['EPSC','20Hz'])
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','20Hz'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','20Hz'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=fillColor['EPSC','20Hz'])
	legend("topright",legend=c("1 Hz","20 Hz"),fill=fillColor['EPSC',c('1Hz','20Hz')])
	dev.off()
	message("done with Dutta Roy EPSC")

	## EPSC Basu
	## WT
	pdf(file="EPSC-Basu.pdf",width=cm(20),height=cm(16))
	par(bty="n")
	t_ <- ex$DataBasuWT$outputTimes
	EPSC <- ex$DataBasuWT$outputValues$EPSC
	errBar <- ex$DataBasuWT$errorValue$EPSC
	boxes <- t(y$DataBasuWT$func['EPSC',,])
	plot(t_,EPSC,type="p",xlab="time",ylab="EPSC",ylim=c(0,1.2),col=borderColor['EPSC','WT'],lwd=2,main="Basu et-al.")
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','WT'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','WT'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=boxColor['EPSC','WT'])
	## KI
	t_ <- ex$DataBasuKI$outputTimes
	EPSC <- ex$DataBasuKI$outputValues$EPSC
	errBar <- ex$DataBasuKI$errorValue$EPSC
	boxes <- t(y$DataBasuKI$func['EPSC',,])
	points(t_, EPSC, lwd=2, col=borderColor['EPSC','KI'])
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','KI'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','KI'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=boxColor['EPSC','KI'])
	legend("topright",legend=c("wildtype","knock in"),fill=fillColor['EPSC',c('WT','KI')])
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
	plot(t_[i],RRP1,type="p",xlab="time",ylab="RRP/RRP0",ylim=c(0,1),lwd=2,main="Sucrose",col=borderColor['RRP1','Sucrose'])
	arrows(t_[i], RRP1, t_[i], RRP1+errBar, angle = 90, length=0.15, lwd = 2,col=borderColor['RRP1','Sucrose'])
	arrows(t_[i], RRP1, t_[i], RRP1-errBar, angle = 90, length=0.15, lwd = 2,col=borderColor['RRP1','Sucrose'])
	boxp <- boxplot(boxes,at=t_[i],axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=16,col=fillColor['RRP1','Sucrose'])
	legend("bottomright",legend=c("measured data","sample (fit)"),border=c(NA,"black"),fill=c(NA,fillColor['RRP1','Sucrose']),pch=c(1,NA),lty=c(1,NA))
	dev.off()
	message("done with Sucrose")

}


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
