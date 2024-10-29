#!/usr/bin/env Rscript

# pt = parallel tempering
# mh = Metropolis Hastings algorithm
# vF = vesicularFusogenicity

## ----setup--------------------------------------------------------------------
library(uqsa)
library(parallel)
library(rgsl)
library(SBtabVFGEN)
library(pbdMPI)

start_time <- Sys.time()                         # measure sampling time
comm  <- 0
r <- pbdMPI::comm.rank(comm=comm)
cs <- pbdMPI::comm.size(comm=comm)
pbdMPI::init()
attr(comm,"rank") <- r
attr(comm,"size") <- cs

# random number seed:

set.seed(137*r + 1337*cs)

N <- 10000
h <- 2e-2
cycl <- 7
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
			"--prefix"={PREFIX=as.character(val)},
			{warning(sprintf("unknown option %s %s",key,val))}
		)
	}
}
beta <- (1.0 - (r/cs))^2
if (N %% 4 != 0) N <- round(N/4) * 4

message(sprintf("rank %i of %i will sample %i points.\n",r,cs,N))
## ----label="SBtab content"----------------------------------------------------
modelFiles <- dir("..",pattern="[.]tsv$",full.names=TRUE)
sb <- SBtabVFGEN::sbtab_from_tsv(modelFiles)

modelName <- checkModel(comment(sb),sprintf("./%s.so",comment(sb)))

experiments <- sbtab.data(sb)
options(mc.cores = length(experiments))
## ----default------------------------------------------------------------------
n <- length(experiments[[1]]$input)

stopifnot(all(startsWith(trimws(sb$Parameter[["!Scale"]]),"log10")))
parMCMC <- sb$Parameter[["!DefaultValue"]]  # this already is in log10-space
stdv <- sb$Parameter[["!Std"]]              # this as well
if (is.null(stdv) || !is.numeric(stdv) || any(is.na(stdv))) {
	warning("no standard error («!Std» field) in 'SBtab$Parameter'")
	stdv <- parMCMC*0.5 + 0.5 + 0.5*max(parMCMC)
}
dprior <- dNormalPrior(mean=parMCMC,sd=stdv)
rprior <- rNormalPrior(mean=parMCMC,sd=stdv)
## ----simulate-----------------------------------------------------------------
SUB <- list(
	PvR=c(1,2),
	WT=grep("wt",tolower(names(experiments))),
	All=seq_along(experiments))
if (r==0) print(SUB)
SET <- c("PvR","WT","All")

sim <- list(
	PvR=simulator.c(experiments[SUB$PvR],modelName,log10ParMap), # just PvR and inequalities
	WT=simulator.c(experiments[SUB$WT],modelName,log10ParMap), # just wild-type experiments
	All=simulator.c(experiments[SUB$All],modelName,log10ParMap)) # all other experiments

y <- sim$All(parMCMC) ## little test
stopifnot(is.list(y) && length(y)==length(experiments))
stopifnot(all(c("state","func") %in% names(y[[1]])))

## ----likelihood---------------------------------------------------------------
logLH <- function(y,h,stdv,name){
	n <- sum(is.finite(stdv))
	llf_const <- sum(log(stdv),na.rm=TRUE) + 0.5*log(2*pi)*n
	h[1,] <- h[1,]/h[1,1]
	h[3,] <- h[3,]/h[3,1]
	llf_sq <- 0.5*sum(((y - h)/stdv)^2,na.rm=TRUE)
	return(-llf_const-llf_sq)
}

llf <- list(
	PvR=logLikelihoodFunc(experiments[SUB$PvR],simpleUserLLF=logLH),
	WT=logLikelihoodFunc(experiments[SUB$WT],simpleUserLLF=logLH),
	All=logLikelihoodFunc(experiments[SUB$All],simpleUserLLF=logLH))

X <- NULL

sampleSize <- round(exp(seq(log(100),log(N),length.out=cycl)))

## ----sample-------------------------------------------------------------------
for (j in seq_along(SET)){
	if (r==0) print(as.numeric(parMCMC))
	metropolis <- mcmcUpdate(
		simulate=sim[[j]],
		experiments=experiments[SUB[[j]]],
		model=model,
		logLikelihood=llf[[j]],
		dprior=dprior
	)
	mhmcmc <- mcmc(metropolis) # no-swap version for step-size tuning
	ptMetropolis <- mcmc_mpi(
		metropolis,
		comm=comm,
		swapDelay=0,
		swapFunc=pbdMPI_bcast_reduce_temperatures
	)
	for (i in seq(cycl)){
		rm(X)
		sampleFile=sprintf("%s-%s-Sample-cycle-%i-rank-%02i-of-%02i.RDS",PREFIX,SET[j],i,r,cs)
		x <- mcmcInit(
			beta,
			parMCMC,
			simulate=sim[[j]],
			logLikelihood=llf[[j]],
			dprior
		)
		if (i < round(cycl/2)){
			for (k in seq(5)){
				s <- mhmcmc(x,300,h)
				ar <- attr(s,"acceptanceRate")
				h <- h * (0.5 + ar^4/(0.25^4 + ar^4))
				message(sprintf("[r%ic%i] h=%g, a=%g",as.integer(r),as.integer(i),h,ar))
			}
		}
		s <- ptMetropolis(x,sampleSize[i],h) # the main amount of work is done here
		cat(sprintf("rank %02i/%02i finished %i iterations for SET %i (%s) cycle %i with acceptance rate of %02i %% and swap rate of %02i %% (step-size is %g).\n",r,cs,sampleSize[i],j,SET[j],i,round(100*attr(s,"acceptanceRate")),round(100*attr(s,"swapRate")),h))
		saveRDS(s,file=sampleFile)
		rm(s)
		gc()
		pbdMPI::barrier()
		f <- dir(pattern=sprintf('^%s-%s-Sample-.*RDS$',PREFIX,SET[j],i))
		X <- uqsa::gatherSample(f,beta,size=min(sampleSize[i],40000))
		attr(X,"beta") <- beta
		parMCMC <- as.numeric(tail(X,1))
	}
	Copula <- fitCopula(X)
	dprior <- dCopulaPrior(Copula)
	rprior <- rCopulaPrior(Copula)
	saveRDS(Copula,file=sprintf("mcmc-%s-Copula-rank-%i-of-%i.RDS",SET[j],r,cs))
}
saveRDS(X,file="%s-final-sample-%i-%i-lb100-%i.RDS",PREFIX,r,cs,round(log(beta)*100))
time_ <- difftime(Sys.time(),start_time,units="min")
print(time_)
finalize()
print(warnings())
