library(SBtabVFGEN)
library(uqsa)

branch <- function(){
	if (require("gitr")){
		return(
			paste(
				gitr::gitr_current_br(),
				gitr::gitr_current_sha(),
				collapse="-",sep="-"
			)
		)
	} else {
		return(
			paste(
				system2("git",c("branch","--show-current"),stdout=TRUE),
				system2("git",c("rev-parse","HEAD"),stdout=TRUE),
				collapse="-",sep="-",
			)
		)
	}
}

`%NA%` <- function(x,val) ifelse(is.na(x),val,x)

errorBars <- function(x,o,e,...){
	points(x,o,...)
	arrows(x,o,x,o+e,angle=90,length=0.01,...)
	arrows(x,o,x,o-e,angle=90,length=0.01,...)
}

textDifference <- function(txt){
	l <- strsplit(txt, split="", fixed=TRUE)
	k <- l[[1]]!=l[[2]] #which(head(l[[1]],m)!=head(l[[2]],m));
	return(sapply(l,\(x) paste0(x[head(k,length(x))],collapse="")))
}

barplotWithBoxes <- function(height,errBar,boxes, barBorder="black", barFill="lightgray", boxBorder="black", boxFill="lightgray", ...){
	M <- max(c(height+errBar),quantile(x=boxes,probs=0.9,na.rm=TRUE))*1.1
	barp <- barplot(height, ylim=c(0,M), col=barFill, border=barBorder,...)
	d <- mean(diff(barp))*0.15
	arrows(barp-d, height, barp-d, height+errBar, angle = 90, length=0.1, col=barBorder)
	arrows(barp-d, height, barp-d, height-errBar, angle = 90, length=0.1, col=barBorder)
	boxp <- boxplot(boxes,at=barp+d,axes=FALSE,add=TRUE,bty="n",outline=FALSE,col=boxFill,boxwex=0.2)
	return(barp)
}

corOrder <- function(C,n=10){
	if (diff(dim(C))!=0) {
		C <- cor(C)
	}
	U <- abs(C*upper.tri(C,diag=FALSE))
	o <- order(U,decreasing=TRUE)
	i <- ((head(o)-1) %% NROW(C))+1
	j <- ((head(o)-1) %/% NROW(C))+1
	return(data.frame(i=i,j=j))
}

## conversion function, where the function's name is the unit of measurement and value is what plotting functions expect
cm <- \(l) {l/2.54} # so, this is read as cm(x) -> x in inches

h <- \(s) ((90*(grepl("Dutta",s) | endsWith(s,"Hz")) + 210*grepl("Basu",s)) + (as.numeric(paste0("0x",substring(sapply(s,digest::digest),9,17)))%%80) + (as.numeric(gsub("^[^0-9]*([0-9]+)[^0-9]*$","\\1",s)) %NA% 0)*4)
ch <- \(x) as.numeric(paste0("0x",substring(sapply(x,digest::digest),9,17)))%%80
C <- \(o,xp,L) hcl(h(xp)%%360,(20+ch(o))%%80, (round(L+ch(o)/2)))

out <- c("PVR","RRP","EPSC","RRP1")
names(out) <- out
xp <- c("Xue WT","Xue TKO","DuttaRoy WT","Basu WT","Basu KI","1Hz","20Hz","Pyott")
names(xp) <- xp
fillColor <- outer(
	out,
	xp,
	FUN=C,L=60)
borderColor <- outer(
	out,
	xp,
	FUN=C,L=20)
boxColor <- outer(
	out,
	xp,
	FUN=C,L=60)

print(fillColor)
print(borderColor)

PVR <- function(ex,y,...){
	height <- Reduce(
	\(a,b) return(c(a,ifelse(length(b$outputValues$PvR)==1,b$outputValues$PvR[1],NA))),
	ex,
	init=NULL)*100
	j <- !is.na(height)
	errBar <- Reduce(\(a,b) c(a,b$errorValues$PvR[1]),ex,init=NULL)*100
	names(errBar) <- names(ex)
	height <- height[j]
	errBar <- errBar[j]
	boxes <- Reduce(\(a,b) cbind(a,as.matrix(b$func['PvR',1,])),y[j],init=NULL)*100
	print(dim(boxes))
	boxes
	colnames(boxes) <- c("DuttaRoy WT","Xue WT","Xue TKO","Basu WT", "Basu KI")
	names(height) <- colnames(boxes)
	b<-barplotWithBoxes(height,errBar,boxes,barBorder=borderColor['PVR',colnames(boxes)],barFill=fillColor['PVR',colnames(boxes)],boxFill=boxColor['PVR',colnames(boxes)], ylab="Probability of Vesicle Release [%]",...)
	mlp <- sapply(y[j],\(a) a$func['PvR',1,1])
	points(b,100*mlp)
}

RRP <- function(ex,y,...){
	## RRP General
	height <- Reduce(
		\(a,b) return(c(a,ifelse(length(b$outputValues$RRP)==1,b$outputValues$RRP[1],NA))),
		ex,
		init=NULL)/1000
	names(height) <- names(ex)
	j <- !is.na(height)
	height <- height[j]
	print(height)
	errBar <- Reduce(\(a,b) c(a,b$errorValues$RRP[1]),ex,init=NULL)/1000
	names(errBar) <- names(ex)
	errBar <- errBar[j]

	boxes <- Reduce(\(a,b) cbind(a,as.matrix(b$func['RRP',1,])),y[j],init=NULL)/1000
	print(NCOL(boxes))
	print(names(y[j]))
	colnames(boxes) <- c("DuttaRoy WT","Xue WT","Xue TKO","Basu WT", "Basu KI")#c("Xue WT","Xue TKO","DuttaRoy WT","Basu WT", "Basu KI")
	print(colnames(boxes))
	print(names(y[j]))
	names(height) <- colnames(boxes)
	b<-barplotWithBoxes(height,errBar,boxes,barBorder=borderColor['RRP',colnames(boxes)],barFill=fillColor['RRP',colnames(boxes)],boxFill=boxColor['RRP',colnames(boxes)], ylab="Readily Releasable Pool [1000]",...)
	mlp <- sapply(y[j],\(a) a$func['RRP',1,1])
	points(b,1e-3*mlp)
}

RRP1 <- function(ex,y,exFine,yFine,v=NULL,...){
	t_ <- ex$DataPyott$outputTimes
	l <- length(t_)
	j <- seq(2,l-1,by=2)
	rrp1 <- ex$DataPyott$outputValues$RRP1[j]
	plot(t_[j],rrp1,xlab="time",ylab="RRP/RRP0",type="p",ylim=c(0,1.5),...)
	errBar <- ex$DataPyott$errorValue$RRP1[j]
	boxes <- t(y$DataPyott$func['RRP1',j,])
	errorBars(t_[j],rrp1,errBar,xlab="time",ylab="RRP/RRP0",lwd=1,main="Pyott")
	boxp <- boxplot(boxes,at=t_[j],axes=FALSE,add=TRUE,bty="n",outline=FALSE,boxwex=16)
	lines(exFine$DataPyott$outputTimes,yFine$DataPyott$func['RRP1',,1])
	if (!missing(v)){
		points(t_,y$DataPyott$func['RRP1',,tail(order(v['RRP1','DataPyott',]),1)],col="red3")
	}
}

EPSC <- function(ex,y,borderColor="red",fillColor="red3",add=FALSE,f=identity,v=NULL,...){
	for (j in seq_along(ex) ){
		t_ <- f(ex[[j]]$outputTimes)
		EPSC <- ex[[j]]$outputValues$EPSC
		errBar <- ex[[j]]$errorValue$EPSC
		boxes <- t(y[[j]]$func['EPSC',,])
		if(add) {
			PCH <- 2
			points(t_, EPSC, lwd=1, col=borderColor, pch=PCH)
		} else {
			PCH <- 1
			plot(t_,EPSC,type="p",...,pch = PCH)
		}
		errorBars(t_,EPSC,errBar,col=borderColor,pch=PCH)
		boxp <- boxplot(boxes,at=t_,axes=FALSE,
			add=TRUE,
			bty="n",
			outline=FALSE,
			boxwex=mean(diff(t_))/2,
			col=fillColor)
		lines(t_,y[[j]]$func['EPSC',,1],col=borderColor)
		if (!missing(v)){
			m <- tail(order(v),1)
			message(sprintf("EPSC, %s, max at k=%i",names(y)[j],m))
			lines(t_,y[[j]]$func['EPSC',,m],col=borderColor,lty=2,lwd=3)
		} else {
			warning("no vllf provided.")
		}
	}
}

StateVars <- function(ex,y,h='EPSC',f=identity,v=NULL,...){
	m <- textDifference(names(y))
	for (h in c("EPSC","PvR","RRP")){
		out <- Reduce(\(a,b) return(c(a,as.numeric(b$func[h,,]))),y,init=NULL)
		q <- quantile(out,probs=c(0.05,0.95),na.rm=TRUE)
		n <- lapply(ex, \(x) {f(x$outputTimes)})
			for (i in seq_along(ex)){
			o <- ex[[i]]$outputValues[,h]
			e <- ex[[i]]$errorValues[,h]
			yl <- c(min(q[1],o-e,na.rm=TRUE),max(q[2],o+e,na.rm=TRUE))
			bw <- mean(diff(n[[i]]))
			yh <- y[[i]]$func[h,,]
			boxplot(
				t(yh),
				at=n[[i]],
				bty="n",
				outline=FALSE,
				main=m[i],
				ylab=h,
				ylim=yl,
				boxwex=bw/2,
				names=n[[i]],...
			)
			lines(n[[i]],y[[i]]$func[h,,1],col="red4")
			if (any(is.finite(o))){
				errorBars(n[[i]],o,e)
				points(n[[i]],ex[[i]]$outputValues[,h])
			}
			if (!missing(v)){
				lines(n[[i]],y[[i]]$func[h,,tail(order(v[h,i,]),1)],col="blue3")
			}
		}
	}
	for (j in seq(NROW(y[[1]]$state))){
		for (i in seq_along(y)){
		yl <- quantile(c(as.numeric(y[[1]]$state[j,,]),as.numeric(y[[2]]$state[j,,])),probs=c(0.05,0.95),na.rm=TRUE)
		bw <- mean(diff(n[[i]]))

		boxplot(t(y[[i]]$state[j,,]),at=n[[i]],bty="n",outline=FALSE,main=m[i],ylab=rownames(y[[i]]$state)[j],ylim=yl,boxwex=bw/2,names=n[[i]],...)
		lines(n[[i]],y[[i]]$state[j,,1],col="red4")
		}
	}
}

pcpost <- function(x){
## Parall Coordinate plot
	pI <- seq(NCOL(x))
	m <- sb$Parameter[['!Median']]
	u <- m+sb$Parameter[['!Std']]
	l <- m-sb$Parameter[['!Std']]
	names(pI) <- colnames(x)
	a <- 0.5*exp(-0.25*log(NROW(x)))
	print(a)
	matplot(pI,t(x),type="l",lty=1,col=rgb(0.1,0.1,0.1,a),main="Sample in logarithmic space",xlab=NA,ylab="log10(par)",axes = FALSE,lw=3, ylim=c(-8,8))
	arrows(pI,m,pI,u,angle=90,col="black",lw=2)
	arrows(pI,m,pI,l,angle=90,col="black",lw=2)

	lines(pI,x[1,],col="red3",lw=2)
	arrows(pI,m,pI,u,angle=90,col="green")
	arrows(pI,m,pI,l,angle=90,col="green")
	axis(2)
	axis(1,at=pI,labels=colnames(x),xpd=TRUE)
	## add Dutta Roy best logLikelihood
	o <- order(colSums(v["EPSC",grep("DuttaRoy",names(ex)),]),decreasing=TRUE)
	lines(pI,x[head(o,1),],col=borderColor['EPSC','DuttaRoy WT'],lwd=3);

	o <- order(colSums(v["EPSC",grep("DataXue",names(ex)),]),decreasing=TRUE)
	lines(pI,x[head(o,1),],col=borderColor['EPSC','Xue WT'],lwd=3);

	o <- order(colSums(v["EPSC",grep("DataBasu",names(ex)),]),decreasing=TRUE)
	lines(pI,x[head(o,1),],col=borderColor['EPSC','Basu WT'],lwd=3);
	legend("topleft",legend=c("ML","best fit Dutta Roy","best fit Xue","best fit Basu"),lty=c(1,1,1,1),col=c("red3",borderColor['EPSC','DuttaRoy WT'],borderColor['EPSC','Xue WT'],borderColor['EPSC','Basu WT']))
}


#' Produces PDFs of all paper graphics done in R
#'
#' @param ex a list of experiments
#' @param y a sorted simulation, with output functions
#' @param x a sorted sample, with decreasing likelihood
makeFigures <- function(ex,sb,y,x,exFine=ex,yFine=y,sWidth=30){
	## PvR - General
	l <- attr(x,"logLikelihood")
	print(names(attributes(y)))
	v <- attr(y,"vllf") # vector likelihood function: NROW(Xo)×length(ex)
	currentBranch <- branch()

	pdf(file=sprintf("%s-PVR.pdf",currentBranch),width=cm(12),height=cm(12))
	par(bty="n",las=2,mar=c(7, 4, 4, 2) + 0.1)
	PVR(ex,y,main=sprintf("B)%*sPvr,i%*s",sWidth," ",sWidth," "))
	dev.off()
	message("done with combined PvR plot")

	pdf(file=sprintf("%s-RRP.pdf",currentBranch),width=cm(12),height=cm(12))
	par(bty="n", las=2, mar=c(7, 4, 4, 2) + 0.1)
	RRP(ex,y,main=sprintf("A)%*sRRP%*s",sWidth," ",sWidth," "))
	dev.off()
	message("done with combined RRP plot")

	pdf(file=sprintf("%s-EPSC-Xue.pdf",currentBranch),width=cm(20),height=cm(16))
	par(bty="n")
	EPSC(
		ex['DataXue10HzWT'], y['DataXue10HzWT'],v=v["EPSC","DataXue10HzWT",],
		main=sprintf("D)%*sXue et al., 2008%*s",sWidth," ",sWidth," "),
		borderColor=borderColor['EPSC','Xue WT'],
		fillColor=fillColor['EPSC','Xue WT'],
		add=FALSE,xlab="time",ylab="EPSC",ylim=c(0,2),col=borderColor,lwd=1)
	EPSC(
		ex['DataXue10HzTKO'], y['DataXue10HzTKO'],v=v["EPSC","DataXue10HzTKO",],
		main=sprintf("D)%*sXue et al., 2008%*s",sWidth," ",sWidth," "),
		borderColor=borderColor['EPSC','Xue TKO'],
		fillColor=fillColor['EPSC','Xue TKO'],
		add=TRUE)
	legend("topright",legend=c("wildtype","tripple knock out"),fill=fillColor['EPSC',c('Xue WT','Xue TKO')])
	dev.off()
	message("done with Xue EPSC")

	## EPSC Dutta Roy
	## 1Hz
	pdf(file=sprintf("%s-EPSC-DuttaRoy.pdf",currentBranch),width=cm(20),height=cm(16))
	par(bty="n")
	EPSC(
		ex['DuttaRoy1Hz'], y['DuttaRoy1Hz'],v=v["EPSC","DuttaRoy1Hz",],
		main=sprintf("C)%*sDutta Roy et al.%*s",sWidth," ",sWidth," "),
		borderColor=borderColor['EPSC','1Hz'],
		fillColor=fillColor['EPSC','1Hz'],
		f=seq_along,
		add=FALSE,xlab="Action Potential",ylab="EPSC",ylim=c(0,2),col=borderColor,lwd=1)
	EPSC(
		ex['DuttaRoy20Hz'], y['DuttaRoy20Hz'],v=v["EPSC","DuttaRoy20Hz",],
		main=sprintf("C)%*sDutta Roy et al.%*s",sWidth," ",sWidth," "),
		borderColor=borderColor['EPSC','20Hz'],
		fillColor=fillColor['EPSC','20Hz'],
		f=seq_along,
		add=TRUE)
	legend("topright",legend=c("1 Hz","20 Hz"),fill=fillColor['EPSC',c('1Hz','20Hz')],pch=c(1,2))
	dev.off()
	message("done with Dutta Roy EPSC")

	## EPSC Basu
	## WT
	pdf(file=sprintf("%s-EPSC-Basu.pdf",currentBranch),width=cm(20),height=cm(16))
	par(bty="n")
	EPSC(
		ex['DataBasuWT'], y['DataBasuWT'],v=v["EPSC","DataBasuWT",],
		main=sprintf("E)%*sBasu et al., 2008%*s",sWidth," ",sWidth," "),
		borderColor=borderColor['EPSC','Basu WT'],
		fillColor=fillColor['EPSC','Basu WT'],
		add=FALSE,ylim=c(0,2))
	EPSC(
		ex['DataBasuKI'], y['DataBasuKI'],v=v["EPSC","DataBasuKI",],
		main=sprintf("E)%*sBasu et al., 2008%*s",sWidth," ",sWidth," "),
		borderColor=borderColor['EPSC','Basu KI'],
		fillColor=fillColor['EPSC','Basu KI'],
		add=TRUE)
	legend("topright",legend=c("wildtype","knock in"),fill=fillColor['EPSC',c('Basu WT','Basu KI')])
	dev.off()
	message("done with Basu")

	## RRP1 - Pyott
	pdf(file=sprintf("%s-RRP1-Pyott.pdf",currentBranch),width=cm(20),height=cm(16))
	par(bty="n")
	RRP1(
		ex,
		y,
		exFine,
		yFine,
		main=sprintf("F)%*sPyott et al., 2002%*s",sWidth," ",sWidth," "),
		v=v
	)
	legend("topright",legend=c("measured data","sample (fit)"),border=c(NA,"black"),fill=c(NA,"gray"),pch=c(1,NA),lty=c(1,NA))
	dev.off()
	message("done with Pyott")


	## State Variables DR
	pdf(file=sprintf("%s-StateVarsDuttaRoy.pdf",currentBranch),width=cm(60),height=cm(30))
	par(mfrow=c(4,6))
	StateVars(
		ex[c("DuttaRoy1Hz","DuttaRoy20Hz")],
		y[c("DuttaRoy1Hz","DuttaRoy20Hz")],
		f=seq_along,
		h='EPSC',
		xlab='AP number',
		v=v[,c("DuttaRoy1Hz","DuttaRoy20Hz"),]
	)
	dev.off()

	## State Variables for Xue
	pdf(file=sprintf("%s-StateVarsXue.pdf",currentBranch),width=cm(60),height=cm(30))
	par(mfrow=c(4,6))
	StateVars(
		ex[c("DataXue10HzWT","DataXue10HzTKO")],
		y[c("DataXue10HzWT","DataXue10HzTKO")],
		h='EPSC',
		xlab='time',
		xlim=c(0.0,4.9),
		v=v[,c("DataXue10HzWT","DataXue10HzTKO"),]
	)
	dev.off()

	if (require("tikzDevice")){
		setTikzDefaults(overwrite = TRUE)
		defOpt <- getOption("tikzLatexPackages")
		options(
			tikzLatexPackages=c(
				defOpt,
				"\\usepackage[utf8]{inputenc}",
				"\\usepackage[T1]{fontenc}",
				"\\usepackage{amsmath,amssymb}",
				"\\usepackage[sfdefault,lining]{FiraSans}"
			)
		)
		tikzSize <- c(width=4.5,height=4)
		tikz(file=sprintf("%s-10Hz-WT-Vph-Vpl.tex",currentBranch),
			standAlone=TRUE,
			width=tikzSize['width'],
			height=tikzSize['height']
		)
		tm <- exfine$DataXue10HzWT$outputTimes
		j <- which(tm<3)
		Vpl <- yfine$DataXue10HzWT$state['Vpl',,1]
		Vph <- yfine$DataXue10HzWT$state['Vph',,1]
		plot(
			tm[j],
			Vpl[j],
			type="l",
			xlab="time",
			ylab="number of vesicles",
			main="Simulations for 10 Hz,
			 WT",
			col="orange4",
			ylim=c(0,8e3)
		)
		lines(tm[j],Vph[j],col="navy")
		legend(
			"right",
			legend=c("$[V^{\\text{prim}}_{\\text{low}}N^{\\text{occ}}]$"," ","$[V^{\\text{prim}}_{\\text{high}}N^{\\text{occ}}]$"),
			lty=c(1,NA,1),
			col=c("orange4","white","navy")
		)
		dev.off()

		tikz(file=sprintf("%s-10Hz-WT-Cal-Cag.tex",currentBranch),standAlone=TRUE,,width=tikzSize['width'],height=tikzSize['height'])
		tm <- exfine$DataXue10HzWT$outputTimes
		Cal <- yfine$DataXue10HzWT$state['Cal',,1]
		Cag <- yfine$DataXue10HzWT$state['Cag',,1]
		plot(
			tm,
			Cal,
			type="l",
			xlab="time",
			ylab="Calcium",
			main="Calcium, 10\\,Hz, wild type (WT)",
			col="magenta4",
			ylim=c(0,max(Cal,Cag))
		)
		lines(tm,Cag,col="cyan4")
		legend(
			"right",
			legend=c("$[\\text{Ca}_{\\text{g}}^{2+}]$","","$[\\text{Ca}_{\\ell}^{2+}]$"),
			lty=c(1,NA,1),
			col=c("cyan4","white","magenta4")
		)
		dev.off()

		tikz(file=sprintf("%s-1Hz-DR-Cal-Cag.tex",currentBranch),standAlone=TRUE,,width=tikzSize['width'],height=tikzSize['height'])
		tm <- exfine$DuttaRoy1Hz$outputTimes
		j <- which(tm<14)
		Cal <- yfine$DuttaRoy1Hz$state['Cal',,1]
		Cag <- yfine$DuttaRoy1Hz$state['Cag',,1]
		plot(
			tm[j],
			Cal[j],
			type="l",
			xlab="time",
			ylab="Calcium",
			main="[DuttaRoy] Calcium, 1\\,Hz, wild type (WT)",
			col="magenta4",
			ylim=c(0,max(Cag,Cal))
		)
		lines(tm[j],Cag[j],col="cyan4")
		legend(
			"topright",
			legend=c("$[\\text{Ca}_{\\text{g}}^{2+}]$","","$[\\text{Ca}_{\\ell}^{2+}]$"),
			lty=c(1,NA,1),
			col=c("cyan4","white","magenta4")
		)
		dev.off()

		tikz(
			file=sprintf("%s-10Hz-WT-EPSC-with-data.tex",currentBranch),
			standAlone=TRUE,
			width=tikzSize['width'],
			height=tikzSize['height']
		)
		plot(
			ex$DataXue10HzWT$outputTimes,
			y$DataXue10HzWT$func['EPSC',,1],
			type="l",
			xlab="time",
			ylab="\\texttt{EPSC}",
			main="Simulation for 10 Hz, WT",
			col="blue4"
		)
		errorBars(
			ex$DataXue10HzWT$outputTimes,
			ex$DataXue10HzWT$outputValues$EPSC,
			ex$DataXue10HzWT$errorValues$EPSC,
			col="red4"
		)
		legend(
			"topright",
			legend=c("Simulation","Data, Xue et al. (2008)"),
			lty=c(1,NA),
			pch=c(NA,1),
			col=c("blue4","red")
		)
		dev.off()

		tikz(
			file=sprintf("%s-10Hz-WT-EPSC.tex",currentBranch),
			standAlone=TRUE,
			width=tikzSize['width'],
			height=tikzSize['height']
		)
		tm <- exfine$DataXue10HzWT$outputTimes
		j <- which(tm<3)
		EPSC <- yfine$DataXue10HzWT$func['EPSC',,1]
		plot(
			tm[j],
			EPSC[j],
			type="p",
			xlab="time",
			ylab="\\texttt{EPSC}",
			main="Simulation for 10 Hz, WT",
			col="blue4"
		)
		dev.off()
	} else {
		png(file=sprintf("%s-10Hz-WT-Cal-Cag.png",currentBranch),width=1000,height=1000,res=150)
		plot(exfine$DataXue10HzWT$outputTimes,yfine$DataXue10HzWT$state['Cal',,1],type="l",xlab="time",ylab="Calcium",main="local and global Calcium",col="magenta4",ylim=c(0,1.2))
		lines(exfine$DataXue10HzWT$outputTimes,yfine$DataXue10HzWT$state['Cag',,1],col="cyan4")
		legend("topleft",legend=c("[Caˡ]","[Caᵍ]"),lty=1,col=c("magenta4","cyan4"))
		dev.off()

		png(file=sprintf("%s-10Hz-WT-Vph-Vpl.png",currentBranch),width=1000,height=1000,res=150)
		tm <- exfine$DataXue10HzWT$outputTimes
		Vpl <- yfine$DataXue10HzWT$state['Vpl',,1]
		Vph <- yfine$DataXue10HzWT$state['Vph',,1]
		plot(tm,Vpl,type="l",xlab="time",ylab="number of vesicles",main="Simulations for 10 Hz, WT",col="orange4",ylim=c(0,8e3))
		lines(tm,Vph,col="navy")
		legend("topright",legend=c("[VplNocc]","[VphNocc]"),lty=1,col=c("orange4","navy"))
		dev.off()

		png(file=sprintf("%s-10Hz-WT-EPSC.png",currentBranch),width=1000,height=1000,res=150)
		plot(exfine$DataXue10HzWT$outputTimes,yfine$DataXue10HzWT$func['EPSC',,1],type="l",xlab="time",ylab="EPSC",main="simulation for 10 Hz, WT",col="blue4")
		errorBars(ex$DataXue10HzWT$outputTimes,ex$DataXue10HzWT$outputValues$EPSC,ex$DataXue10HzWT$errorValues$EPSC,col="red4")
		legend("topright",legend=c("Simulation","Data, Xue et al. (2008)"),lty=c(1,NA),pch=c(NA,1),col=c("blue4","red"))
		dev.off()
	}
	png(file=sprintf("%s-StateVarsBasu.png",currentBranch),width=6000,height=4000,res=150)
	par(mfrow=c(4,6))
	StateVars(ex[c("DataBasuWT","DataBasuKI")],y[c("DataBasuWT","DataBasuKI")],h='EPSC',xlab='time',xlim=c(0.0,4.9),v=v[,c("DataBasuWT","DataBasuKI"),])
	dev.off()

	png(file=sprintf("%s-sample.png",currentBranch),width=4000,height=1000,res=150)
	par(las=2,xpd=TRUE,mar=c(7, 4, 4, 2) + 0.1)
	pcpost(x,v)
	dev.off()

	png(file=sprintf("%s-correlated-pairs.png",currentBranch), width=4000, height=4000,res=150)
	co <- corOrder(cor(x),10)
	j <- unique(unlist(co))
	showPosterior(x[,j],rprior(NROW(x))[,j])
	dev.off()
}
