#!/usr/bin/env Rscript
library(SBtabVFGEN)
library(uqsa)
library(rgsl)

if ("files" %in% ls()){
	message("using existing files variable.")
} else {
	files <- commandArgs(trailingOnly=TRUE)
}

if (length(files)<1){
	message("trying fallback default file-names: ")
	files <- dir(pattern="logNormal-All-Sample-cycle-9-rank-.*256[.]RDS$")
}

message(sprintf("There are %i files.",length(files)))
if (length(files)>20){
	cat(head(files),sep="\n")
	cat("[...]\n")
	cat(tail(files),sep="\n")
} else {
	cat(files,sep="\n")
}

if (is.null(files)) stop() # everything has failed

prefix <- uqsa::determinePrefix(files)
modelName <- "vesicularFusogenicity"
comment(modelName) <- "./vesicularFusogenicity.so"

## ---- load the data
sb <- sbtab_from_tsv(dir("..",pattern="tsv$",full.names=TRUE))
ex <- sbtab.data(sb)

## ---- load the sample, and sample near prior
R <- parallel::detectCores()
x <- gatherSample(files,beta=1.0)
xPrior <- gatherSample(files,beta=1/R^2) # nearly-prior
colnames(x) <- rownames(sb$Parameter)

vllf <- function(ex,y){
	D <- dim(y[[1]]$func)
	l <- array(NA,dim=c(D[1],length(ex),D[3]),dimnames=list(rownames(y[[1]]$func),names(ex),NULL))
	for (i in seq_along(ex)){
		for (j in seq(D[1])){
			for (k in seq(D[3])){
				if (all(is.finite(y[[i]]$func[j,,k]))) {
					d <- as.numeric(ex[[i]]$outputValues[,j])-y[[i]]$func[j,,k]
					sd <- as.numeric(ex[[i]]$errorValues[,j])
					n <- sum(is.finite(ex[[i]]$outputValues[,j]))
					l[j,i,k] <- -0.5*sum((d/sd)^2,na.rm=TRUE)
					            -0.5*n*log(2*pi)
					            -sum(log(sd),na.rm=TRUE)
				} else {
					l[j,i,k] <- -Inf
				}
			}
		}
	}
	return(l)
}

l <- attr(x,"logLikelihood")
plot(l,type="l")
N <- length(l)
sub <- seq(ceiling(N*0.5),N,by=100)

dev.new()
par(mfrow=c(1,3))
res <- hadron::uwerr(data=l[sub],pl=TRUE)

tau <- ceiling(res$tauint)*100
cat("tau: ",res$tauint,"±",res$dtauint,"\n")

if (requireNamespace("errors")){
	tau <- errors::set_errors(tau,res$dtauint)
} else {
	attr(tau,"stdErr") <- ceiling(res$dtauint)
}

s <- simulator.c(ex,modelName,parMap=uqsa::log10ParMap)
X <- x[seq(1,N,by=ceiling(tau)),]
L <- l[seq(1,N,by=ceiling(tau))]
rm(x)
if (is.matrix(xPrior) && NROW(xPrior)==NROW(x)){
	Xp <- xPrior[i,]
}

o <- order(L,decreasing=TRUE)
Xo <- X[o,]
attr(Xo,"logLikelihood") <- L[o]

y <- s(t(Xo))
v <- vllf(ex,y)
attr(y,"vllf") <- v
for (i in seq_along(y)){
	rownames(y[[i]]$state) <- rownames(sb$Compound)
}

exfine <- ex
for (i in seq_along(exfine)){
	t_ <- exfine[[i]]$outputTimes
	exfine[[i]]$outputTimes <- sort(c(t_,seq(min(t_),max(t_),length.out=1321)))
}
sfine <- simcf(exfine,modelName,parMap=uqsa::log10ParMap)
yfine <- sfine(t(Xo[1:9,]))

if (is.matrix(xPrior) && NROW(xPrior)==NROW(x)){
i <- c(5,14,15,16,17,22,24)
uqsa::showPosterior(Xo[,i],Xp[,i])

png(file="posterior-selection-fus-het-and-mutations.png",res=150,width=1920,height=1920)
uqsa::showPosterior(Xo[,i],Xp[,i])
dev.off()

i <- which(startsWith(colnames(Xo),"k"))
png(file="posterior-selection-k_i-fb.png",res=150,width=1920,height=1920)
uqsa::showPosterior(Xo[,i],Xp[,i])
dev.off()
}

