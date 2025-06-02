require(SBtabVFGEN)

errorBars <- function(x,o,e,...){
	arrows(x,o,x,o+e,angle=90,length=0.01,...)
	arrows(x,o,x,o-e,angle=90,length=0.01,...)
}

barplotWithBoxes <- function(height,errBar,boxes, barBorder="black", barFill="lightgray", boxBorder="black", boxFill="lightgray", ...){
	M <- max(c(height+errBar),quantile(x=boxes,probs=0.9))*1.1
	barp <- barplot(height, ylim=c(0,M), col=barFill, border=barBorder,...)
	d <- mean(diff(barp))*0.15
	arrows(barp-d, height, barp-d, height+errBar, angle = 90, length=0.1, col=barBorder)
	arrows(barp-d, height, barp-d, height-errBar, angle = 90, length=0.1, col=barBorder)
	boxp <- boxplot(boxes,at=barp+d,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=boxFill,boxwex=0.2)
	return(barp)
}

## conversion function, where the function's name is the unit of measurement and value is what plotting functions expect
cm <- \(l) {l/2.54} # so, this is read as cm(x) -> x in inches

h <- \(s) ((90*grepl("Dutta",s) + 210*grepl("Basu",s) + 60*grepl("Hz",s)) + (as.numeric(paste0("0x",substring(sapply(s,digest::digest),9,17)))%%80))
C <- \(o,xp,L) hcl(h(xp)%%360,20+h(o)%%80,L)

out <- c("PVR","RRP","EPSC","RRP1")
names(out) <- out
xp <- c("Xue WT","Xue TKO","DuttaRoy WT","Basu WT","Basu KI","1Hz","20Hz","Sucrose")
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


makeFigures <- function(ex,y,x,exFine=ex,yFine=y){
	## PvR - General
	l <- attr(x,"logLikelihood")
	i <- order(l,decreasing=TRUE)
	p <- as.numeric(x[i[1],])

	pdf(file="PVR.pdf",width=cm(12),height=cm(12))
	par(bty="n",las=2,mar=c(7, 4, 4, 2) + 0.1)
	height <- c(ex$XuePvRandRRPwt$outputValues$PvR,ex$XuePvRandRRPtko$outputValues$PvR,ex$DuttaRoyPvR$outputValues$PvR, ex$BasuPvRandRRPwt$outputValues$PvR, ex$BasuPvRandRRPki$outputValues$PvR)*100
	errBar <- c(ex$XuePvRandRRPwt$errorValues$PvR,ex$XuePvRandRRPtko$errorValues$PvR,ex$DuttaRoyPvR$errorValues$PvR, ex$BasuPvRandRRPwt$errorValues$PvR, ex$BasuPvRandRRPki$errorValues$PvR)*100
	boxes <- cbind(
		as.matrix(y$XuePvRandRRPwt$func['PvR',1,]),
		as.matrix(y$XuePvRandRRPtko$func['PvR',1,]),
		as.matrix(y$DuttaRoyPvR$func['PvR',1,]),
		as.matrix(y$BasuPvRandRRPwt$func['PvR',1,]),
		as.matrix(y$BasuPvRandRRPki$func['PvR',1,])
	)*100
	colnames(boxes) <- c("Xue WT","Xue TKO","DuttaRoy WT","Basu WT", "Basu KI")
	names(height) <- colnames(boxes)
	b<-barplotWithBoxes(height,errBar,boxes,barBorder=borderColor['PVR',colnames(boxes)],barFill=fillColor['PVR',colnames(boxes)],boxFill=boxColor['PVR',colnames(boxes)], ylab="Probability of Vesicle Release [%]",main="Model fit and data")
	points(b,100*c(y$XuePvRandRRPwt$func['PvR',1,i[1]],y$XuePvRandRRPtko$func['PvR',1,i[1]],y$DuttaRoyPvR$func['PvR',1,i[1]],y$BasuPvRandRRPwt$func['PvR',1,i[1]],y$BasuPvRandRRPki$func['PvR',1,i[1]]))
	dev.off()
	message("done with combined PvR plot")

	## RRP General
	pdf(file="RRP.pdf",width=cm(12),height=cm(12))
	par(bty="n", las=2, mar=c(7, 4, 4, 2) + 0.1)
	height <- c(ex$XuePvRandRRPwt$outputValues$RRP,ex$XuePvRandRRPtko$outputValues$RRP,ex$DuttaRoyPvR$outputValues$RRP, ex$BasuPvRandRRPwt$outputValues$RRP, ex$BasuPvRandRRPki$outputValues$RRP)/1000
	errBar <- c(ex$XuePvRandRRPwt$errorValues$RRP,ex$XuePvRandRRPtko$errorValues$RRP,ex$DuttaRoyPvR$errorValues$RRP, ex$BasuPvRandRRPwt$errorValues$RRP, ex$BasuPvRandRRPki$errorValues$RRP)/1000
	boxes <- cbind(as.matrix(y$XuePvRandRRPwt$func['RRP',1,]),as.matrix(y$XuePvRandRRPtko$func['RRP',1,]),as.matrix(y$DuttaRoyPvR$func['RRP',1,]),as.matrix(y$BasuPvRandRRPwt$func['RRP',1,]),as.matrix(y$BasuPvRandRRPki$func['RRP',1,]))/1000
	colnames(boxes) <- c("Xue WT","Xue TKO","DuttaRoy WT","Basu WT", "Basu KI")
	names(height) <- colnames(boxes)
	b<-barplotWithBoxes(height,errBar,boxes,barBorder=borderColor['RRP',colnames(boxes)],barFill=fillColor['RRP',colnames(boxes)],boxFill=boxColor['RRP',colnames(boxes)], ylab="Readily Releasable Pool [1000]",main="Model fit and data")
	points(b,1e-3*c(yFine$XuePvRandRRPwt$func['RRP',1,1],yFine$XuePvRandRRPtko$func['RRP',1,1],yFine$DuttaRoyPvR$func['RRP',1,1],yFine$BasuPvRandRRPwt$func['RRP',1,1],yFine$BasuPvRandRRPki$func['RRP',1,1]))
	dev.off()
	message("done with combined RRP plot")


	## EPSC Xue
	### WT
	pdf(file="EPSC-Xue.pdf",width=cm(20),height=cm(16))
	par(bty="n")
	t_ <- ex$DataXue10HzWT$outputTimes
	EPSC <- ex$DataXue10HzWT$outputValues$EPSC
	errBar <- ex$DataXue10HzWT$errorValue$EPSC
	boxes <- t(y$DataXue10HzWT$func['EPSC',,])
	plot(t_,EPSC,type="p",xlab="time",ylab="EPSC",ylim=c(0,2),col=borderColor['EPSC','Xue WT'],lwd=2,main="Xue et-al. 2008")
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','Xue WT'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','Xue WT'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=fillColor['EPSC','Xue WT'])
	lines(t_,y$DataXue10HzWT$func['EPSC',,i[1]],col=borderColor['EPSC','Xue WT'])
	## TKO
	t_ <- ex$DataXue10HzTKO$outputTimes
	EPSC <- ex$DataXue10HzTKO$outputValues$EPSC
	errBar <- ex$DataXue10HzTKO$errorValue$EPSC
	boxes <- t(y$DataXue10HzTKO$func['EPSC',,])
	points(t_, EPSC, lwd=2, col=borderColor['EPSC','Xue TKO'])
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','Xue TKO'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','Xue TKO'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=fillColor['EPSC','Xue TKO'])
	lines(t_,y$DataXue10HzTKO$func['EPSC',,i[1]],col=borderColor['EPSC','Xue TKO'])
	legend("topright",legend=c("wildtype","tripple knock out"),fill=fillColor['EPSC',c('Xue WT','Xue TKO')])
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
	plot(t_,EPSC,type="p",xlab="Action Potential",ylab="EPSC",xlim=c(0,20),ylim=c(0,2),col=borderColor['EPSC','1Hz'],lwd=2,main="Dutta Roy WT")
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','1Hz'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','1Hz'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=fillColor['EPSC','1Hz'])
	lines(t_,y$DuttaRoy1Hz$func['EPSC',,i[1]],col=borderColor['EPSC','1Hz'])
	## 20Hz
	t_ <- seq_along(ex$DuttaRoy20Hz$outputTimes)
	EPSC <- ex$DuttaRoy20Hz$outputValues$EPSC
	errBar <- ex$DuttaRoy20Hz$errorValue$EPSC
	boxes <- t(y$DuttaRoy20Hz$func['EPSC',,])
	points(t_, EPSC, lwd=2, col=borderColor['EPSC','20Hz'])
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','20Hz'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','20Hz'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=fillColor['EPSC','20Hz'])
	lines(t_,y$DuttaRoy20Hz$func['EPSC',,i[1]],col=borderColor['EPSC','20Hz'])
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
	plot(t_,EPSC,type="p",xlab="time",ylab="EPSC",ylim=c(0,1.2),col=borderColor['EPSC','Basu WT'],lwd=2,main="Basu et-al.")
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','Basu WT'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','Basu WT'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=boxColor['EPSC','Basu WT'])
	lines(t_,y$DataBasuWT$func['EPSC',,i[1]],col=borderColor['EPSC','Basu WT'])
	## KI
	t_ <- ex$DataBasuKI$outputTimes
	EPSC <- ex$DataBasuKI$outputValues$EPSC
	errBar <- ex$DataBasuKI$errorValue$EPSC
	boxes <- t(y$DataBasuKI$func['EPSC',,])
	points(t_, EPSC, lwd=2, col=borderColor['EPSC','Basu KI'])
	arrows(t_, EPSC, t_, EPSC+errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','Basu KI'])
	arrows(t_, EPSC, t_, EPSC-errBar, angle = 90, length=0.05, lwd = 2, col=borderColor['EPSC','Basu KI'])
	boxp <- boxplot(boxes,at=t_,axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=0.05,col=boxColor['EPSC','Basu KI'])
	lines(t_,y$DataBasuKI$func['EPSC',,i[1]],col=borderColor['EPSC','Basu KI'])
	legend("topright",legend=c("wildtype","knock in"),fill=fillColor['EPSC',c('Basu WT','Basu KI')])
	dev.off()
	message("done with Basu")

	## RRP1 - Sucrose
	pdf(file="RRP1-Sucrose.pdf",width=cm(20),height=cm(16))
	par(bty="n")
	t_ <- ex$DataSucrose$outputTimes
	l <- length(t_)
	j <- seq(2,l-1,by=2)
	RRP1 <- ex$DataSucrose$outputValues$RRP1[j]
	errBar <- ex$DataSucrose$errorValue$RRP1[j]
	boxes <- t(y$DataSucrose$func['RRP1',j,])
	plot(t_[j],RRP1,type="p",xlab="time",ylab="RRP/RRP0",ylim=c(0,1),lwd=2,main="Sucrose")
	arrows(t_[j], RRP1, t_[j], RRP1+errBar, angle = 90, length=0.15, lwd = 2)
	arrows(t_[j], RRP1, t_[j], RRP1-errBar, angle = 90, length=0.15, lwd = 2)
	boxp <- boxplot(boxes,at=t_[j],axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=16)
	lines(exFine$DataSucrose$outputTimes,yFine$DataSucrose$func['RRP1',,1])
	legend("bottomright",legend=c("measured data","sample (fit)"),border=c(NA,"black"),fill=c(NA,"gray"),pch=c(1,NA),lty=c(1,NA))
	dev.off()
	message("done with Sucrose")


	## State Variables
	pdf(file="StateVars.pdf",width=cm(40),height=cm(20))
	par(mfrow=c(3,6))

	boxplot(t(y$DuttaRoy1Hz$func['EPSC',,]),bty="n",outline=FALSE,main="1 Hz",xlab='AP number',ylab='EPSC',ylim=c(0.5,1.2))
	lines(seq_along(ex$DuttaRoy1Hz$outputTimes),y$DuttaRoy1Hz$func['EPSC',,i[1]],col="red4")
	n <- seq_along(ex$DuttaRoy1Hz$outputTimes)
	oEPSC <- ex$DuttaRoy1Hz$outputValues$EPSC
	eEPSC <- ex$DuttaRoy1Hz$errorValues$EPSC
	errorBars(n,oEPSC,eEPSC)
	points(n,ex$DuttaRoy1Hz$outputValues$EPSC)

	boxplot(t(y$DuttaRoy20Hz$func['EPSC',,]),bty="n",outline=FALSE,main="20 Hz",xlab='AP number',ylab='EPSC',ylim=c(0.5,1.2))
	lines(seq_along(ex$DuttaRoy20Hz$outputTimes),y$DuttaRoy20Hz$func['EPSC',,i[1]],col="red4")
	n <- seq_along(ex$DuttaRoy20Hz$outputTimes)
	oEPSC <- ex$DuttaRoy20Hz$outputValues$EPSC
	eEPSC <- ex$DuttaRoy20Hz$errorValues$EPSC
	errorBars(n,oEPSC,eEPSC)
	points(seq_along(ex$DuttaRoy20Hz$outputTimes),ex$DuttaRoy20Hz$outputValues$EPSC)

	for (j in seq(NROW(y$DuttaRoy1Hz$state))){
		yl <- quantile(c(as.numeric(y$DuttaRoy1Hz$state[j,,]),as.numeric(y$DuttaRoy20Hz$state[j,,])),probs=c(0.03,0.97))
		boxplot(t(y$DuttaRoy1Hz$state[j,,]),bty="n",outline=FALSE,main="1 Hz",xlab='AP number',ylab=rownames(y$DuttaRoy1Hz$state)[j],ylim=yl)
		lines(seq_along(ex$DuttaRoy1Hz$outputTimes),y$DuttaRoy1Hz$state[j,,i[1]],col="red4")
		boxplot(t(y$DuttaRoy20Hz$state[j,,]),bty="n",outline=FALSE, main="20 Hz",xlab='AP number',ylab=rownames(y$DuttaRoy20Hz$state)[j],ylim=yl)
		lines(seq_along(ex$DuttaRoy20Hz$outputTimes),y$DuttaRoy20Hz$state[j,,i[1]],col="red4")
	}
	dev.off()

	png(file="SampleParallelCoordinates.png",width=4000,height=1000,res=150)
	MC <- colorRampPalette(c("white","blue","black"),bias=0.01)
	pI <- seq(NCOL(x))
	par(las=2,xpd=TRUE,mar=c(7, 4, 4, 2) + 0.1)
	names(pI) <- colnames(x)
	matplot(pI,t(x[rev(i),]),type="l",lty=1,col=MC(NROW(x)),main="Sample in logarithmic space",ylab="log10(par)",axes = FALSE)
	axis(2)
	axis(1,at=pI,labels=colnames(x),xpd=TRUE)
	dev.off()
}
