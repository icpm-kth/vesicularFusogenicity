#!/usr/bin/env Rscript
## ----setup--------------------------------------------------------------------
library(uqsa)
library(parallel)
library(rgsl)
library(SBtabVFGEN)
library(pbdMPI)

## This is the serial version, no swapping

Branch <- system2("git",c("branch","--show-current"),stdout=TRUE)
start_time <- Sys.time()                         # measure sampling time
comm  <- 0
r <- pbdMPI::comm.rank(comm=comm)
cs <- pbdMPI::comm.size(comm=comm)
pbdMPI::init()
attr(comm,"rank") <- r
attr(comm,"size") <- cs

scale <- \(x) as.integer(round(log10(x))+1)

# random number seed:

set.seed(137*r + 1337*cs)
R <- cs

N <- 50000
h <- 1e-5
cycl <- 12
PREFIX <- "main"
## possibly adjust sampling-settings
a <- commandArgs(trailingOnly=TRUE)
if (!is.null(a) && length(a)>0 && length(a) %% 2 == 0){
	for (i in seq(1,length(a),by=2)){
		key = a[i]
		val = a[i+1]
		switch(key,
			"-N"={N <- as.integer(val)},
			"-h"={h <- as.double(val)},
			"-c"={cycl <- as.integer(val)},
			"-R"={R <- as.integer(val)},
			"--prefix"={PREFIX=as.character(val)},
			{warning(sprintf("unknown option %s %s",key,val))}
		)
	}
}
beta <- 1.0

## ----label="SBtab content"----------------------------------------------------
modelFiles <- dir("..",pattern="[.]tsv$",full.names=TRUE)
sb <- SBtabVFGEN::sbtab_from_tsv(modelFiles,verbose=FALSE)

suppressMessages(
	modelName <- checkModel(
		comment(sb),
		sprintf("./%s.so",comment(sb))
	)
)

experiments <- sbtab.data(sb)

for (i in seq_along(experiments)){
	t_ <- experiments[[i]]$outputTimes
	nt <- length(t_)
	D <- t(experiments[[i]]$outputValues)
	D[is.na(D)] <- 0.0
	SD <- t(experiments[[i]]$errorValues) ## or: D*0.05+apply(D,1,FUN=max,na.rm=TRUE)*0.05
	SD[is.na(SD)] <- Inf
	experiments[[i]]$time <- t_
	experiments[[i]]$data <- D
	experiments[[i]]$stdv <- SD
}

##use a subset
eNames<-names(experiments)
experiments <- experiments[c(startsWith(eNames,"DuttaRoy"),startsWith(eNames,"DataXue"),"DataSucrose")]

options(mc.cores = length(experiments))
## ----default------------------------------------------------------------------
n <- length(experiments[[1]]$input)

stopifnot(all(startsWith(trimws(sb$Parameter[["!Scale"]]),"log10")))
Median <- sb$Parameter[["!Median"]]
parMCMC <- sb$Parameter[["!DefaultValue"]]  # this already is in log10-space
names(parMCMC) <- rownames(sb$Parameter)
stdv <- sb$Parameter[["!Std"]]              # this as well
if (is.null(stdv) || any(!is.numeric(stdv)) || any(is.na(stdv))) {
	warning("no standard error («!Std» field) in 'SBtab$Parameter'")
	stdv <- parMCMC*0.5 + 0.5 + 0.5*max(parMCMC)
}
dprior <- dNormalPrior(mean=Median,sd=stdv)
rprior <- rNormalPrior(mean=Median,sd=stdv)
gprior <- gradLog_NormalPrior(mean=Median,sd=stdv)

#parMCMC <- as.numeric(rprior(1)) ## random start

## log-likelihood
llf <- function(parMCMC){
	return(sum(sapply(attr(parMCMC,"simulations"),\(y) y$logLikelihood)))
}

## gradient of the log-likelihood
gllf <- function(parMCMC){
	i <- seq_along(parMCMC)
	J <- log10ParMapJac(parMCMC)
	return(as.numeric(rowSums(sapply(attr(parMCMC,"simulations"),\(y) y$gradLogLikelihood))[i] %*% J))
}

## Fisher Information
fi <- function(parMCMC){
	i <- seq_along(parMCMC)
	J <- log10ParMapJac(parMCMC)
	fi <- rowSums(sapply(attr(parMCMC,"simulations"),\(y) y$FisherInformation[i,i,1],simplify="array"),dims=2) # sums over 3rd dimension
	return(t(J) %*% fi %*% J)
}

fiPrior <- solve(diag(stdv, length(parMCMC)))

## ----simulate-----------------------------------------------------------------
sim <- simfi(experiments,modelName,log10ParMap)

sampleSize <- round(exp(seq(log(1000),log(N),length.out=cycl)))

## ----sample-------------------------------------------------------------------
smmala <- mcmcUpdate(
	simulate=sim,
	experiments=experiments,
	logLikelihood=llf,
	dprior=dprior,
	gradLogLikelihood=gllf,
	gprior=gprior,
	fisherInformation=fi,
	fisherInformationPrior=fiPrior
)

serialSMMALA <- mcmc(smmala)

x <- mcmcInit(
	beta,
	parMCMC,
	simulate=sim,
	logLikelihood=llf,
	dprior,
	gllf,
	gprior,
	fi
)
names(x) <- names(parMCMC)

for (i in seq(cycl)){
	if (i < round(cycl/2)){
		for (k in seq(5)){
			s <- serialSMMALA(x,100,h)
			ar <- attr(s,"acceptanceRate")
			message(
				sprintf("[r%0*ic%0*ik%i] h=%6g, a=%.2f, beta=%g, ml=%g",
					scale(cs),as.integer(r),
					scale(cycl),as.integer(i),
					k,
					h,
					ar,
					beta,
					max(attr(s,"logLikelihood"))
				)
			)
			h <- h * (0.5 + ar^4/(0.5^4 + ar^4)) # 0.25 is the target acceptance value
			x <- attr(s,"lastPoint")
			names(x) <- names(parMCMC)
		}
	}
	## This is where the main amount of work is done:
	s <- serialSMMALA(x,sampleSize[i],h)
	x <- attr(s,"lastPoint")
	ml <- max(attr(s,"logLikelihood"))
	ar <- round(100*attr(s,"acceptanceRate"))
	##
	cat(
		sprintf("finished %*i iterations on cycle %*i with acceptance rate of %3i %% (step-size is %g, β=%g, ml=%g).\n",
			scale(tail(sampleSize,1)),sampleSize[i],
			scale(cycl),i,
			ar,
			h,
			beta,
			ml)
	)
	if (ar>0.1){
		sampleFile=sprintf("%s-%s-branch-Sample-cycle-%02i-rank-%02i-of-%02i.RDS",PREFIX,Branch,i,r,cs)
		saveRDS(s,file=sampleFile)
	} else {
		message("acceptance rate too low to save the file")
	}
	## free up memory for next sample
}
time_ <- difftime(Sys.time(),start_time,units="min")
print(time_)
finalize()
print(warnings())












