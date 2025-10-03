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

Branch <- system2("git",c("branch","--show-current"),stdout=TRUE)
start_time <- Sys.time()                         # measure sampling time

comm  <- 0
r <- pbdMPI::comm.rank(comm=comm)
cs <- pbdMPI::comm.size(comm=comm)
pbdMPI::init()
rseed <- 137*r + 1337*cs
set.seed(rseed)

#set.seed(137 + 1337)
N <- 10000
h <- 2e-2
cycl <- 7
PREFIX <- "main"
do.subset <- FALSE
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
			"--seed"={rseed <- as.double(val)+137*cs+r*1337; set.seed(rseed)},
			"--prefix"={PREFIX=as.character(val)},
			"--subset"={do.subset<-as.logical(val)},
			{warning(sprintf("unknown option %s %s",key,val))}
		)
	}
}
beta <- 1.0

scale <- \(x) return(ceiling(log10(x+1e-4)))

Hash <- digest::sha1(x=c(N,cycl,beta))
shortHash <- substr(Hash,1,8)

## ----label="SBtab content"----------------------------------------------------
modelFiles <- dir("..",pattern="[.]tsv$",full.names=TRUE)
sb <- SBtabVFGEN::sbtab_from_tsv(modelFiles,verbose=FALSE)

suppressMessages(
	modelName <- checkModel(
		comment(sb),
		sprintf("./%s.so",comment(sb))
	)
)

subset <- function(ex){
	i <- c(
		grep("Xue",names(ex)),
		grep("Basu",names(ex)),
		grep("Pyott",names(ex))
	)
	cat(sprintf("subset: %s\n",paste(names(ex)[i],collapce=", ")))
	return(ex[i])
}

if (do.subset){
	experiments <- subset(sbtab.data(sb))
} else {
	experiments <- sbtab.data(sb)
}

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
## ----simulate-----------------------------------------------------------------
sim <- simcf(experiments,modelName,log10ParMap)

llf <- logLikelihoodFunc(experiments)

sampleSize <- round(exp(seq(log(100),log(N),length.out=cycl)))

## save the chosen settings for this run
save(
	dprior,rprior,Median,parMCMC,stdv,experiments,sim,llf,sb,sampleSize,Branch,a,
	file=sprintf("%s-%s-branch-%s-settings.Rdata",
		PREFIX,
		Branch,
		shortHash)
)

## ----sample-------------------------------------------------------------------
metropolis <- mcmcUpdate(
	simulate=sim,
	experiments=experiments,
	logLikelihood=llf,
	dprior=dprior,
	parAcceptable=function(parMCMC){
		p <- 10^parMCMC
		return(all(dunif(p[c('fus','het')])>0))
	}
)
mhmcmc <- mcmc(metropolis) # no-swap version for step-size tuning
x <- mcmcInit(
	beta,
	parMCMC,
	simulate=sim,
	logLikelihood=llf,
	dprior
)
names(x) <- names(parMCMC)

for (i in seq(cycl)){
	if (i < round(cycl/2)){
		for (k in seq(5)){
			s <- mhmcmc(x,300,h)
			ar <- attr(s,"acceptanceRate")
			ml <- max(attr(s,"logLikelihood"))
			message(
				sprintf("[serial-mh-c%0*ik%i] log(h)=%6g, a=%.2f, ml=%g",
					as.integer(round(log10(cycl)))+1,as.integer(i),
					k,
					log(h),
					ar,
					ml
				)
			)
			h <- h * (0.5 + ar^4/(0.25^4 + ar^4)) # 0.25 is the target acceptance value
			x <- attr(s,"lastPoint")
		}
	}
	## This is where the main amount of work is done:
	s <- mhmcmc(x,sampleSize[i],h)
	##
	commonName <- sprintf("%s-%s-branch-Sample",
		PREFIX,
		Branch
	)
	sampleFile=sprintf("%s-%s-cycle-%0*i-seed-%i-serial-rank-%0*i-of-%i.RDS",
		commonName,
		shortHash,
		scale(cycl),i,
		rseed,
		scale(cs),r,cs)
	saveRDS(s,file=sampleFile)
	## free up memory for next sample
	ar <- as.integer(round(100*attr(s,"acceptanceRate")))
	x <- attr(s,"lastPoint")
	rm(s)
	gc()
	cat(
		sprintf("finished %*i iterations on cycle %*i with acc. rate of %3i %% (log10(step-size) is %5.4g).\n",
			scale(tail(sampleSize,1)),sampleSize[i],
			scale(cycl),i,
			ar,
			log10(h)
		)
	)
}
time_ <- difftime(Sys.time(),start_time,units="min")
print(time_)
finalize()
