#!/usr/bin/env Rscript
library(SBtabVFGEN)
library(uqsa)
library(rgsl)

if ("files" %in% ls()){
	message("using existing files variable.")
} else {
	files <- commandArgs(trailingOnly=TRUE)
}

if (is.null(files) || length(files)<1){
	message("trying fallback default file-names: ")
	files <- dir(pattern="[.]RDS$")
}

if (is.null(files)){ # still
	stop("files variable is null")
} else if (any(!file.exists(files))) {
	message(paste(files[!file.exists(files)],collapse=", "))
	stop("files do not exist") # everything has failed
} else if (any(!grepl("[.]RDS$",files))){
	message(paste(files[!grepl("[.](RDS|rds)$",files)],collapse=", "))
	stop("files must be in RDS format.")
} else {
	cat("files seem OK.\n")
}

## print some feedback on the file-names on screen, but not all if too long:
if (length(files)>20){
	cat(head(files),sep="\n")
	cat("[...]\n")
	cat(tail(files),sep="\n")
} else {
	cat(files,sep="\n")
}

if (length(files)==1){
	prefix <- sub("^([^-]+).*$","\\1",files)
} else {
	prefix <- uqsa::determinePrefix(files)
}

modelName <- "vesicularFusogenicity"
comment(modelName) <- "./vesicularFusogenicity.so"

## ---- load the data
sb <- sbtab_from_tsv(dir("..",pattern="tsv$",full.names=TRUE))
ex <- sbtab.data(sb)

if (length(files)==1){
	x <- readRDS(files)
} else {
	x <- gatherSample(files,beta=1.0)
}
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

o <- order(l,decreasing=TRUE)
Xo <- x[o,]
attr(Xo,"logLikelihood") <- l[o]

options(mc.cores = parallel::detectCores())
s <- simulator.c(ex,modelName,parMap=uqsa::log10ParMap)

if ("y" %in% ls()){
	message("using preexisting simulation results.")
} else {
	y <- s(t(Xo))
	v <- vllf(ex,y)
	attr(y,"vllf") <- v
	for (i in seq_along(y)){
		rownames(y[[i]]$state) <- rownames(sb$Compound)
	}
	saveRDS(y,file=sprintf("%s-simulations.RDS",prefix))
}

exfine <- ex
for (i in seq_along(exfine)){
	t_ <- exfine[[i]]$outputTimes
	exfine[[i]]$outputTimes <- sort(c(t_,seq(min(t_)-0.1,max(t_)+0.1,length.out=1321)))
}
sfine <- simcf(exfine,modelName,parMap=uqsa::log10ParMap)

if ("yfine" %in% ls()){
	message("using pre-existing simulation results.")
} else {
	yfine <- sfine(t(Xo[1:9,]))
	for (i in seq_along(yfine)){
		rownames(yfine[[i]]$state) <- rownames(sb$Compound)
	}
}

save(Xo,y,ex,sb,exfine,yfine,file=sprintf("%s.Rdata",prefix))

rprior <- uqsa::rNormalPrior(mean=sb$Parameter[["!Median"]],sd=sb$Parameter[["!Std"]])

C <- cor(x)
U <- abs(C * upper.tri(C,diag=FALSE))
o <- order(as.numeric(U),decreasing=TRUE)
i <- ((o-1) %% NROW(U))+1
j <- ((o-1) %/% NCOL(U))+1
k <- unique(c(head(i,10),head(j,10)))

P <- rprior(NROW(x))

png(file="posterior-selection-high-cor.png",res=150,width=1920,height=1920)
uqsa::showPosterior(Xo[,k],P[,k])
dev.off()

k <- which(startsWith(colnames(Xo),"k"))
png(file="posterior-selection-k_i-fb.png",res=150,width=1920,height=1920)
uqsa::showPosterior(Xo[,k],P[,k])
dev.off()


