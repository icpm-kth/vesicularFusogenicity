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

R <- parallel::detectCores()
x <- gatherSample(files,beta=1.0)
xPrior <- gatherSample(files,beta=1/R^2) # nearly-prior
colnames(x) <- rownames(sb$Parameter)

l <- attr(x,"logLikelihood")
plot(l,type="l")
N <- length(l)
sub <- seq(ceiling(N*0.75),N)
res <- hadron::uwerr(data=l[sub],pl=TRUE)
tau <- ceiling(res$tauint)
cat("tau: ",res$tauint,"±",res$dtauint,"\n")

attr(tau,"stdErr") <- ceiling(res$dtauint)

a <- mean(as.numeric(diff(sort(l))>1e-13))

s <- simcf(ex,modelName,parMap=uqsa::log10ParMap)
i <- seq(ceiling(N/4),N,by=ceiling(tau+1.0/a))
X <- x[i,]
L <- l[i]
Xp <- xPrior[i,]

o <- order(L,decreasing=TRUE)
Xo <- X[o,]

attr(Xo,"logLikelihood") <- L[o]

y <- s(t(Xo))
for (i in seq_along(y)){
	rownames(y[[i]]$state) <- rownames(sb$Compound)
}

## check for inequality violations (p3<p4, etc.)
message(sprintf("violated inequalities;\n%12s %40s %30s %12s %6s","inequality","output","experiment","parameter","value"))
for (i in seq_along(y)){
	d <- dim(y[[i]]$func)
	ineq <- which(!as.logical(y[[i]]$func))
	if (length(ineq)>0){
		O <- ineq %% d[1]
		T <- (ineq %/% 3) %% d[2]
		P <- ineq %/% (d[1]*d[2])
		for (j in seq_along(ineq)){
			## ineq is O + (T + P*nt)*no
			message(
				sprintf("%12i %40s %30s %12i %i",
					O[j],
					rownames(y[[i]]$func)[O[j]],
					names(y)[i],
					P[j],
					as.logical(y[[i]]$func[ineq[j]])
				)
			)
		}
	}
}

exfine <- ex
for (i in seq_along(exfine)){
	t_ <- exfine[[i]]$outputTimes
	exfine[[i]]$outputTimes <- sort(c(t_,seq(min(t_),max(t_),length.out=1321)))
}
sfine <- simcf(exfine,modelName,parMap=uqsa::log10ParMap)
yfine <- sfine(t(Xo[1:9,]))

i <- c(5,14,15,16,17,22,24)
uqsa::showPosterior(Xo[,i],Xp[,i])

png(file="posterior-selection-fus-het-and-mutations.png",res=150,width=1920,height=1920)
uqsa::showPosterior(Xo[,i],Xp[,i])
dev.off()

i <- which(startsWith(colnames(Xo),"k"))
png(file="posterior-selection-k_i-fb.png",res=150,width=1920,height=1920)
uqsa::showPosterior(Xo[,i],Xp[,i])
dev.off()


