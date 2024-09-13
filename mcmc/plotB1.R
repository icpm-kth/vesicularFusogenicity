#!/usr/bin/env Rscript
require(hexbin)
x<-uqsa::loadSubSample_mpi(dir(pattern="Sample.*RData$"),selection=c(1,16))
b<-attr(x,"beta")
cat("Selected Temperatures: ",b,"\n")
## ---- R functions for this model:
modelName <- "vesicularFusogenicity"
source(sprintf("../R/%s.R",modelName))
t0 <- -1
p0 <- vesicularFusogenicity_default(t0)
y0 <- vesicularFusogenicity_init(t0,p0)
C <- NCOL(x)
dimnames(x) <- list(NULL,names(p0[seq(C)]),sprintf("beta = %g",b))

X <- rbind(x[,,1],x[,,2])

## ---- upper panel function
up <- function(x,y,num=100){
	#points(tail(x,num),tail(y,num),pch=".")
	k <- MASS::kde2d(tail(x,num),tail(y,num))
	cL <- contourLines(k$x, k$y, k$z)
	colors <- colorspace::sequential_hcl(length(cL),palette="Greens",rev=TRUE)
	for(i in seq_along(cL)){
		lines(cL[[i]]$x,cL[[i]]$y, col=colors[i])
	}
}

## ---- diagonal panel

dp <- function(x,num=100){
	h <- hist(x)
	barplot(h,add=TRUE)
}
## ---- lower panel function
lp <- function(x,y,num=100){
	#points(head(x,num),head(y,num),pch=".")
	k <- MASS::kde2d(head(x,num),head(y,num))
	cL <- contourLines(k$x, k$y, k$z)
	colors <- colorspace::sequential_hcl(length(cL),palette="Oranges",rev=TRUE)
	for(i in seq_along(cL)){
		lines(cL[[i]]$x,cL[[i]]$y, col=colors[i])
	}
}


png(file=sprintf("sample-%i-points-density.png",NROW(x)),width=C*360,height=C*360,pointsize=16)
print(pairs(X,lower.panel=lp,upper.panel=up,num=NROW(x)))
dev.off()



## ---- upper panel function
uph <- function(x,y,num=100){
	hexbin::panel.hexbinplot(head(x,num),head(y,num))
}

## ---- diagonal panel

## dph <- function(x,num=100){
##}
## ---- lower panel function
col <- function(n){
  colorspace::sequential_hcl(length(cL),palette="Oranges",rev=TRUE)
}

lph <- function(x,y,num=100){
	hexbin::panel.hexbinplot(tail(x,num),tail(y,num),colramp=BTY)
}


png(file=sprintf("sample-%i-points-hexbin.png",NROW(x)),width=C*360,height=C*360,pointsize=16)
print(hexbin::hexplom(X,upper.panel=uph,lower.panel=lph,num=NROW(x)))
dev.off()

