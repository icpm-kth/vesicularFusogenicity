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

N <- 7200000
h <- 5e-3
beta <- (1.0 - (r/cs))^2

cat(sprintf("rank %i of %i workers will sample %i points.\n",r,cs,N))
## ----label="SBtab content"----------------------------------------------------
modelFiles <- dir("..",pattern="[.]tsv$",full.names=TRUE)
sb <- SBtabVFGEN::sbtab_from_tsv(modelFiles)

## ----R-model------------------------------------------------------------------
r_model_file <- dir("../R",pattern="^vesi[a-z]*Fus[a-z]*[.]R$",full.names=TRUE)
source(r_model_file)
print(model$name)
modelName <- checkModel(model$name,sprintf("./%s.so",model$name))

## ----ConservationLaws---------------------------------------------------------
if (file.exists("../ConservationLaws.RData")){
	load(uqsa_example("AKAP79",pat="^ConservationLaws[.]RData$"))
	if (any(is.na(ConLaw))) ConLaw <- NULL
} else {
	ConLaw <- NULL
}
##print(ConLaw$Text)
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
simulate <- simcf(experiments,modelName,log10ParMap) # no sensitivities

y <- simulate(parMCMC) ## little test
stopifnot(is.list(y) && length(y)==length(experiments))
stopifnot(all(c("state","func") %in% names(y[[1]])))

## ----likelihood---------------------------------------------------------------

logLH <- function(y,h,stdv){
 n <- sum(!is.na(stdv))
 llf_const <- sum(log(stdv),na.rm=TRUE) + 0.5*log(2*pi)*n
 h1 <- as.numeric(h['EPSC',1])
 h['EPSC',] <- h['EPSC',]/h1 # matrix/vector should work out fine
 llf_sq <- 0.5*sum(((y - h)/stdv)^2,na.rm=TRUE)
 return(-llf_const-llf_sq)
}

llf <- logLikelihoodFunc(experiments,simpleUserLLF=logLH)

## ----update-------------------------------------------------------------------
metropolis <- mcmcUpdate(simulate=simulate,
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
       parMCMC,
       simulate,
       logLikelihood=llf,
       dprior)

s <- ptMetropolis(x,N,h) # the main amount of work is done here
colnames(s) <- names(parMCMC)
saveRDS(s,file=sprintf("pbdMPI-Sample-rank%i-of%i.RData",r,cs))
x <- attr(s,"lastPoint")
beta <- attr(x,"beta")
h <- attr(x,"stepSize")
saveRDS(x,file=sprintf("pbdMPI-lastPoint-rank%i-of%i.RData",r,cs))
cat(sprintf("rank %02i/%02i finished with acceptance rate of %02i %% and swap rate of %02i %%.\n",r,cs,round(100*attr(s,"acceptanceRate")),round(100*attr(s,"swapRate"))))
time_ <- difftime(Sys.time(),start_time,units="min")
print(time_)
#print(warnings())

finalize()

