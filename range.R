#!/usr/bin/env Rscript

files <- dir(pattern="tsv$")
sb <- SBtabVFGEN::sbtab_from_tsv(files)

linearPriorHistograms <- function(sb,N=1e5){
	m <- sb$Parameter[["!Median"]]
	s <- sb$Parameter[["!Std"]]
	names(m) <- rownames(sb$Parameter)
	names(s) <- rownames(sb$Parameter)

	rprior <- uqsa::rNormalPrior(m,s)

	p <- 10^rprior(N)
	colnames(p) <- sb$Parameter[["!Name"]]

	f <- pracma::factors(NROW(sb$Parameter))
	print(f)
	ab <- 10^as.matrix(sb$Parameter[,c("!Min","!Max")])
	d <- 10^sb$Parameter[["!DefaultValue"]]
	names(d) <- rownames(sb$Parameter)
#dev.new()
	par(mfrow=c(head(f,1),prod(tail(f,-1))))
	h<-list()
	for (i in seq_along(m)){
		h[[i]] <- hist(p[,i],main=colnames(p)[i],plot=TRUE,probability=TRUE,xlab="value in linear space",breaks=60) #xlim=ab[i,],
		lines(c(d[i],d[i]),c(0,max(h[[i]]$counts)),col="red4",lwd=3)
	}
	return(h)
}

linearPriorBoxes <- function(sb,N=1e5){
	m <- sb$Parameter[["!Median"]]
	s <- sb$Parameter[["!Std"]]
	names(m) <- rownames(sb$Parameter)
	names(s) <- rownames(sb$Parameter)

	rprior <- uqsa::rNormalPrior(m,s)

	p <- 10^rprior(N)
	colnames(p) <- sb$Parameter[["!Name"]]

	f <- pracma::factors(NROW(sb$Parameter))

	ab <- 10^as.matrix(sb$Parameter[,c("!Min","!Max")])
	d <- 10^sb$Parameter[["!DefaultValue"]]
	names(d) <- rownames(sb$Parameter)
#dev.new()
	par(mfrow=c(head(f,1),prod(tail(f,-1))),bty='n')
	b<-list()
	for (i in seq_along(d)){
		b[[i]]<- boxplot(x=p[,i],at=1,outline=FALSE,xlab=colnames(p)[i])
		arrows(1.5,mean(ab[i,]),1.5,max(ab[i,]),angle=90,length=0.1)
		arrows(1.5,mean(ab[i,]),1.5,min(ab[i,]),angle=90,length=0.1)
		lines(c(0.75,1.55),c(d[i],d[i]),col="red4",lwd=3)
	}
	return(b)
}

linearPriorDensities <- function(sb,N=1e5){
	m <- sb$Parameter[["!Median"]]
	s <- sb$Parameter[["!Std"]]
	names(m) <- rownames(sb$Parameter)
	names(s) <- rownames(sb$Parameter)

	f <- pracma::factors(NROW(sb$Parameter))

	ab <- 10^as.matrix(sb$Parameter[,c("!Min","!Max")])
	d <- 10^sb$Parameter[["!DefaultValue"]]
	names(d) <- rownames(sb$Parameter)
#dev.new()
	par(mfrow=c(head(f,1),prod(tail(f,-1))),bty='n')
	l<-list()
	for (i in seq_along(d)){
		x <- seq(0,max(ab[i,]),length.out=128)
		l[[i]] <- dlnorm(x,meanlog=m[i],sdlog=s[i])
		plot(x,l[[i]],main=sb$Parameter[i,"!Name"],xlab="value in linear space",ylab="density",type="l")
		arrows(mean(ab[i,]),max(l[[i]]),max(ab[i,]),max(l[[i]]),angle=90,length=0.1)
		arrows(mean(ab[i,]),max(l[[i]]),min(ab[i,]),max(l[[i]]),angle=90,length=0.1)
		lines(c(d[i],d[i]),c(0,max(l[[i]])),col="red4",lwd=3)
	}
	return(l)
}

png("prior-histograms.png",width=1920,height=2*1080,res=150) # inches
h <- linearPriorHistograms(sb)
dev.off()

png("prior-boxes.png",width=1920,height=2*1080,res=150) # inches
b <- linearPriorBoxes(sb)
dev.off()

png("prior-densities.png",width=1920.54,height=2*1080,res=150) # inches
l <- linearPriorDensities(sb)
dev.off()
