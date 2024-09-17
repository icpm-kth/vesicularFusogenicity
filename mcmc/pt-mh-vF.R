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
N <- 10000
h <- 8e-2
## possibly adjust sampling-settings
a <- commandArgs(trailingOnly=TRUE)
if (!is.null(a) && length(a)>0 && length(a) %% 2 == 0){
	for (i in seq(1,length(a),by=2)){
		key = a[i]
		val = a[i+1]
		switch(key,
					 "-N"={N<-as.integer(val)},
					 "-h"={h<-as.double(val)},
					 {cat(sprintf("unknown option %s %s",key,val))})
	}
}
beta <- (1.0 - (r/cs))^2

cat(sprintf("rank %i of %i will sample %i points.\n",r,cs,N))
## ----label="SBtab content"----------------------------------------------------
modelFiles <- dir("..",pattern="[.]tsv$",full.names=TRUE)
sb <- SBtabVFGEN::sbtab_from_tsv(modelFiles)

modelName <- checkModel(comment(sb),sprintf("./%s.so",comment(sb)))

## ----ConservationLaws-none-present------deactivated---------------------------
## if (file.exists("../ConservationLaws.RData")){
## 	load(uqsa_example("AKAP79",pat="^ConservationLaws[.]RData$"))
## 	if (any(is.na(ConLaw))) ConLaw <- NULL
## } else {
## 	ConLaw <- NULL
## }
experiments <- sbtab.data(sb)

## ----default------------------------------------------------------------------
n <- length(experiments[[1]]$input)

## if (n>0){
## 	parMCMC <- log10(head(vesicularFusogenicity_default(),-n))
## } else {
## 	parMCMC <- log10(vesicularFusogenicity_default())
## }
## ----range--------------------------------------------------------------------
stopifnot(all(startsWith(trimws(sb$Parameter[["!Scale"]]),"log10")))
parMCMC <- sb$Parameter[["!DefaultValue"]]  # this already is in log10-space
stdv <- sb$Parameter[["!Std"]]              # this as well
dprior <- dNormalPrior(mean=parMCMC,sd=stdv)
rprior <- rNormalPrior(mean=parMCMC,sd=stdv)
## ----simulate-----------------------------------------------------------------
sim1 <- simcf(experiments[1],modelName,log10ParMap) # just PvR and inequalities
simAll <- simcf(experiments,modelName,log10ParMap)           # all other experiments

y <- simAll(parMCMC) ## little test
stopifnot(is.list(y) && length(y)==length(experiments))
stopifnot(all(c("state","func") %in% names(y[[1]])))

## ----likelihood---------------------------------------------------------------
logLH <- function(y,h,stdv,name){
	n <- sum(!is.na(stdv))
	llf_const <- sum(log(stdv),na.rm=TRUE) + 0.5*log(2*pi)*n
	h[1,] <- h[1,]/h[1,1]
	if (endsWith(name,"Sucrose")) {
		h[2,] <- h[2,]/h[2,1]
	}
	llf_sq <- 0.5*sum(((y - h)/stdv)^2,na.rm=TRUE)
	return(-llf_const-llf_sq)
}

llf <- logLikelihoodFunc(experiments[1],simpleUserLLF=logLH)

##
## Round 1: PvR
##

## ----update-------------------------------------------------------------------
metropolis <- mcmcUpdate(simulate=sim1,
		          experiments=experiments[1],
		          model=model,
		          logLikelihood=llf,
		          dprior=dprior)
## ----init---------------------------------------------------------------------
ptMetropolis <- mcmc_mpi(metropolis,comm=comm,swapDelay=0,swapFunc=pbdMPI_bcast_reduce_temperatures)# MPI aware function, passes messages on "comm"
## ----adjust-------------------------------------------------------------------
## ----sample-------------------------------------------------------------------
x <- mcmcInit(
       beta,
       parMCMC,
       sim1,
       logLikelihood=llf,
       dprior)

s <- ptMetropolis(x,N,h) # the main amount of work is done here
colnames(s) <- names(parMCMC)
saveRDS(s,file=sprintf("pbdMPI-PvR-only-Sample-rank-%i-of-%i.RDS",r,cs))
x <- attr(s,"lastPoint")
beta <- attr(x,"beta")
h <- attr(x,"stepSize")
cat(sprintf("rank %02i/%02i finished Round 1 with acceptance rate of %02i %% and swap rate of %02i %%.\n",r,cs,round(100*attr(s,"acceptanceRate")),round(100*attr(s,"swapRate"))))
pbdMPI::barrier()
##
## Round 2: all experiments
##
f <- dir(pattern='PvR-only-Sample.*RDS$')
stopifnot(length(f) == cs)                                          # MPI comm size
X <- uqsa::loadSubSample_mpi(f)
print(dim(X))
##dimnames(X) <- list(NULL,names(parMCMC),sprintf("beta = %g",beta))
Copula <- fitCopula(X[,,r+1])                                         # MPI rank
dprior <- dCopulaPrior(Copula)
rprior <- rCopulaPrior(Copula)
saveRDS(Copula,file=sprintf("PvR-only-Copula-rank-%i-of-%i.RDS",r,cs))
## ----update-------------------------------------------------------------------
llf <- logLikelihoodFunc(experiments,simpleUserLLF=logLH)
metropolis <- mcmcUpdate(simulate=simAll,
		          experiments=experiments,
		          model=model,
		          logLikelihood=llf,
		          dprior=dprior)
## ----init---------------------------------------------------------------------
ptMetropolis <- mcmc_mpi(metropolis,comm=comm,swapDelay=0,swapFunc=pbdMPI_bcast_reduce_temperatures)# MPI aware function, passes messages on "comm"
## ----adjust-------------------------------------------------------------------
## ----sample-------------------------------------------------------------------

x <- mcmcInit(
       beta,
       X[N,,r+1],
       simAll,
       logLikelihood=llf,
       dprior)

s <- ptMetropolis(x,N,h) # the main amount of work is done here
colnames(s) <- names(parMCMC)
saveRDS(s,file=sprintf("pbdMPI-full-Sample-rank-%i-of-%i.RData",r,cs))
x <- attr(s,"lastPoint")
beta <- attr(x,"beta")
h <- attr(x,"stepSize")

saveRDS(x,file=sprintf("pbdMPI-lastPoint-rank-%i-of-%i.RData",r,cs))
cat(sprintf("rank %02i/%02i finished Round 2 with acceptance rate of %02i %% and swap rate of %02i %%.\n",r,cs,round(100*attr(s,"acceptanceRate")),round(100*attr(s,"swapRate"))))
time_ <- difftime(Sys.time(),start_time,units="min")
print(time_)
#print(warnings())

finalize()

