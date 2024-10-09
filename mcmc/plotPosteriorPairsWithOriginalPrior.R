#!/usr/bin/env Rscript
library(uqsa)
library(SBtabVFGEN)
library(ggplot2)

PREFIX <- "uqsa"
SET <- list(posterior="--full--",prior="PvR-only")

a <- commandArgs(trailingOnly=TRUE)
if (length(a) >= 1) PREFIX <- a[1]
if (length(a) >= 2) SET$posterior <- a[2]
if (length(a) >= 3) SET$prior <- a[3]

files <- dir(pattern=sprintf("%s-.*-%s-.*Sample.*RDS$",PREFIX,SET$posterior))
print(files)
x <- loadSubSample_mpi(files,selection=c(1,16))
b<-attr(x,"beta")
cat("Selected Temperatures: ",b,"\n")


files <- dir(pattern=sprintf("%s-.*-%s-.*Sample.*RDS$",PREFIX,SET$prior))
print(files)
prior <- loadSubSample_mpi(files,selection=c(1,16))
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
## k<-MASS::kde2d(head(x[,1],n),head(x[,2],n),n=500)
## contourplot(k$x,k$y,k$z)
## up <- function(x,y,num=10,...){
## 	panel.hexbinplot(head(x,num),head(y,num))
## }
## dev.new()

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

i <- c(1,3,4,5,6,9,11,12,14,15)
png(file=sprintf("%s-%s-and-%s-posterior-subset-pairs-and-correlations.png",PREFIX,SET[[1]],SET[[2]]),width=m*360,height=m*360,res=300)
print(pairs(rbind(x[,i,1],prior[,i,2]),upper.panel=up,lower.panel=lp,num=NROW(x),main=modelName))
dev.off()

i <- c(5,6,14,15)
png(file=sprintf("%s-%s-and-%s-posterior-only-inequalities.png",PREFIX,SET[[1]],SET[[2]]),width=m*480,height=m*480,res=600)
print(pairs(rbind(x[,i,1],prior[,i,2]),upper.panel=up,lower.panel=lp,num=NROW(x),main=modelName))
dev.off()

i <- seq(13,18)
png(file=sprintf("%s-%s-and-%s-posterior-mutation-effects.png",PREFIX,SET[[1]],SET[[2]]),width=m*480,height=m*480,res=600)
print(pairs(rbind(x[,i,1],prior[,i,2]),upper.panel=up,lower.panel=lp,num=NROW(x),main=modelName))
dev.off()
