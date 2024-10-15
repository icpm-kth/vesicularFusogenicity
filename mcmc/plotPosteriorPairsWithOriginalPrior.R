#!/usr/bin/env Rscript
library(uqsa)
library(SBtabVFGEN)
library(ggplot2)

PREFIX <- "uqsa"
SET <- list(posterior="--ALL--",prior="PvR-RRP")

a <- commandArgs(trailingOnly=TRUE)
if (!is.null(a) && length(a)>0 && length(a) %% 2 == 0){
	for (i in seq(1,length(a),by=2)){
		key = a[i]
		val = a[i+1]
		switch(key,
			"--posterior"={SET$posterior <- as.character(val)},
			"--prior"={SET$prior <- as.character(val)},
			"--prefix"={PREFIX <- as.character(val)},
			{warning(sprintf("unknown option %s %s",key,val))}
		)
	}
}

files <- dir(pattern=sprintf("%s-.*-%s-.*Sample.*RDS$",PREFIX,SET$posterior))
print(files)
x <- loadSubSample_mpi(files,selection=c(1,length(files)),size=1e4)
b<-attr(x,"beta")
cat("Selected Temperatures: ",b,"\n")


files <- dir(pattern=sprintf("%s-.*-%s-.*Sample.*RDS$",PREFIX,SET$prior))
print(files)
prior <- loadSubSample_mpi(files,selection=c(1,length(files)),size=1e4)
b<-attr(x,"beta")

## ---- R functions for this model:
modelName <- "vesicularFusogenicity"
source(sprintf("../R/%s.R",modelName))
t0 <- -1
p0 <- vesicularFusogenicity_default(t0)
y0 <- vesicularFusogenicity_init(t0,p0)
C <- NCOL(x)
dimnames(x) <- list(NULL,names(p0[seq(C)]),sprintf("beta = %g",b))

n <- NROW(x)
m <- NCOL(x)

up <- function(x,y,num=10,subscripts,...){
	m <- mean(x)
	LIM <- c(range(x),range(y))
	dx <- diff(range(x))/2
	if (min(y) < min(x)){
		poly_X <- LIM[c(1,1,2,2)]
		poly_Y <- LIM[c(1,3,3,2)]
	} else {
		poly_X <- LIM[c(1,2,2)]
		poly_Y <- LIM[c(1,1,2)]
	}
	k1 <- MASS::kde2d(head(x,num),head(y,num),n=500,lims=LIM)
	k2 <- MASS::kde2d(tail(x,num),tail(y,num),n=500,lims=LIM)
	C <- contourLines(k2)
	colPatch <- c("#FFFFFF",colorspace::sequential_hcl(length(C),rev=TRUE,palette="Blues 3"))
	colContour <- c("#FFFFFF",colorspace::sequential_hcl(length(C),rev=TRUE,palette="Blues 3"))
	image(k1$x,k1$y,k1$z,add=TRUE,col=colPatch)
	for (i in seq_along(C)){
		lines(C[[i]],col=colContour[i])
	}
	polygon(poly_X,poly_Y,col=rgb(0.2,1,0.2,0.05))
}

lp <- function(x,y,num=10,...){
	rx <- range(x)
	ry <- range(y)
	C <- cor(head(x,num),head(y,num)) # in [-1,1]
	i <- 1+round((1+C)*50)            # 1+C in [0,2], (1+C)*50 in [0,100], 1+round((1+C)*50) in [1,101]
	col <- colorspace::diverging_hcl(101,rev=FALSE,palette="Blue Red") # maps to possible correlation values
	polygon(c(rx,rev(rx)),rep(ry,each=2),col=col[i])
	text(mean(rx),mean(ry),sprintf("%.3f",C),cex=2+round(C*2))
}

png(file=sprintf("%s-%s-and-%s-posterior-all-pairs-and-correlations.png",PREFIX,SET[[1]],SET[[2]]),width=m*360,height=m*360,res=150)
print(pairs(rbind(x[,,1],prior[,,2]),upper.panel=up,lower.panel=lp,num=NROW(x),main=modelName))
dev.off()

## ---- interesting pairs:

i <- seq(1,7)
png(file=sprintf("%s-%s-and-%s-posterior-subset-pairs-and-correlations.png",PREFIX,SET[[1]],SET[[2]]),width=m*360,height=m*360,res=300)
print(pairs(rbind(x[,i,1],prior[,i,2]),upper.panel=up,lower.panel=lp,num=NROW(x),main=modelName))
dev.off()

i <- seq(8,19)
png(file=sprintf("%s-%s-and-%s-posterior-mutation-effects.png",PREFIX,SET[[1]],SET[[2]]),width=m*480,height=m*480,res=600)
print(pairs(rbind(x[,i,1],prior[,i,2]),upper.panel=up,lower.panel=lp,num=NROW(x),main=modelName))
dev.off()
