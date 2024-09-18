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
PREFIX="uqsa"
## possibly adjust sampling-settings
a <- commandArgs(trailingOnly=TRUE)
if (!is.null(a) && length(a)>0 && length(a) %% 2 == 0){
	for (i in seq(1,length(a),by=2)){
		key = a[i]
		val = a[i+1]
		switch(key,
					 "-N"={N<-as.integer(val)},
					 "-h"={h<-as.double(val)},
					 "--prefix"={PREFIX=as.character(val)},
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
sim <- list(PvR=simcf(experiments[1],modelName,log10ParMap), # just PvR and inequalities
            All=simcf(experiments,modelName,log10ParMap))    # all other experiments

y <- sim$All(parMCMC) ## little test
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

llf <- list(PvR=logLikelihoodFunc(experiments[1],simpleUserLLF=logLH),
            All=logLikelihoodFunc(experiments,simpleUserLLF=logLH))

## ----update-------------------------------------------------------------------
metropolis <- list(PvR=mcmcUpdate(simulate=sim$PvR,
		          experiments=experiments[1],
		          model=model,
		          logLikelihood=llf$PvR,
		          dprior=dprior),
							All=mcmcUpdate(simulate=sim$All,
		          experiments=experiments,
		          model=model,
		          logLikelihood=llf$All,
		          dprior=dprior))
## ----init---------------------------------------------------------------------
ptMetropolis <- list(PvR=mcmc_mpi(metropolis$PvR,comm=comm,swapDelay=0,swapFunc=pbdMPI_bcast_reduce_temperatures),# MPI aware function, passes messages on "comm"
										 All=mcmc_mpi(metropolis$All,comm=comm,swapDelay=0,swapFunc=pbdMPI_bcast_reduce_temperatures))
## ----adjust-------------------------------------------------------------------
## ----sample-------------------------------------------------------------------
SET <- c("PvR-only","--full--")
sampleFile=sprintf("%s-pbdMPI-%s-Sample-rank-%02i-of-%02i.RDS",PREFIX,SET,r,cs)
if (r==0) print(sampleFile)

for (j in seq_along(sim)){
		x <- mcmcInit(
	         beta,
	         parMCMC,
	         simulate=sim[[j]],
	         logLikelihood=llf[[j]],
	         dprior)
		s <- ptMetropolis[[j]](x,N,h) # the main amount of work is done here
		cat(sprintf("rank %02i/%02i finished Round %i with acceptance rate of %02i %% and swap rate of %02i %%.\n",r,cs,j,round(100*attr(s,"acceptanceRate")),round(100*attr(s,"swapRate"))))
		saveRDS(s,file=sampleFile[j])
		rm(s)
		gc()
		# ---- when all are done, we load the sampled points from the files but only for the right temperature:
		pbdMPI::barrier()
		f <- dir(pattern=sprintf('%s-.*-%s-Sample.*RDS$',PREFIX,SET[j]))
		stopifnot(length(f) == cs)                                          # MPI comm size
		X <- uqsa::gatherSample(f,beta,size=N/2)
		Copula <- fitCopula(X)
		dprior <- dCopulaPrior(Copula)
		rprior <- rCopulaPrior(Copula)
		parMCMC <- as.numeric(tail(X,1))
		saveRDS(Copula,file=sprintf("mcmc-%s-Copula-rank-%i-of-%i.RDS",SET[j],r,cs))
}

time_ <- difftime(Sys.time(),start_time,units="min")
print(time_)
#print(warnings())

finalize()

