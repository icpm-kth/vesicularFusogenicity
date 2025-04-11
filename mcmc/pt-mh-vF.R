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
R <- round(cs/2)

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
			"-R"={R <- as.integer(val)},
			"--prefix"={PREFIX=as.character(val)},
			{warning(sprintf("unknown option %s %s",key,val))}
		)
	}
}
beta <- (1.0 - ((r %% R)/R))^2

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
Median <- sb$Parameter[["!Median"]]
parMCMC <- sb$Parameter[["!DefaultValue"]]  # this already is in log10-space
stdv <- sb$Parameter[["!Std"]]              # this as well
if (is.null(stdv) || any(!is.numeric(stdv)) || any(is.na(stdv))) {
	warning("no standard error («!Std» field) in 'SBtab$Parameter'")
	stdv <- parMCMC*0.5 + 0.5 + 0.5*max(parMCMC)
}
dprior <- dNormalPrior(mean=Median,sd=stdv)
rprior <- rNormalPrior(mean=Median,sd=stdv)
## ----simulate-----------------------------------------------------------------
sim <- simcf(experiments,modelName,log10ParMap)

llf <- logLikelihoodFunc(experiments)

X <- NULL
sampleSize <- round(exp(seq(log(100),log(N),length.out=cycl)))

## ----sample-------------------------------------------------------------------
	metropolis <- mcmcUpdate(
		simulate=sim,
		experiments=experiments,
		model=model,
		logLikelihood=llf,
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
		x <- mcmcInit(
			beta,
			parMCMC,
			simulate=sim,
			logLikelihood=llf,
			dprior
		)
		if (i < round(cycl/3)){
			for (k in seq(5)){
				s <- mhmcmc(x,100,h)
				ar <- attr(s,"acceptanceRate")
				message(sprintf("[r%ic%i] h=%g, a=%g",as.integer(r),as.integer(i),h,ar))
				h <- h * (0.5 + ar^4/(0.25^4 + ar^4)) # 0.25 is the target acceptance value
			}
		}
		s <- ptMetropolis(x,sampleSize[i],h) # the main amount of work is done here
		cat(sprintf("rank %02i/%02i finished %i iterations on cycle %i with acceptance rate of %02i %% and swap rate of %02i %% (step-size is %g).\n",r,cs,sampleSize[i],i,round(100*attr(s,"acceptanceRate")),round(100*attr(s,"swapRate")),h))
		sampleFile=sprintf("%s-Sample-cycle-%i-rank-%02i-of-%02i.RDS",PREFIX,i,r,cs)
		saveRDS(s,file=sampleFile)
		rm(s)
		gc()
		pbdMPI::barrier()
		f <- dir(pattern=sprintf("^%s-Sample-cycle-%i-rank-.*-of-%02i[.]RDS$",PREFIX,i,cs))
		X <- uqsa::gatherSample(f,beta)
		attr(X,"beta") <- beta
		parMCMC <- as.numeric(tail(X,1))
	}
saveRDS(X,file=sprintf("%s-final-sample-%i-%i-lb100-%i.RDS",PREFIX,r,cs,round(log(beta)*100)))
time_ <- difftime(Sys.time(),start_time,units="min")
print(time_)
finalize()
print(warnings())
