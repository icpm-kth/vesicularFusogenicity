#!/usr/bin/env Rscript

## This script will print information about the model on the screen

sb <- SBtabVFGEN::sbtab_from_tsv(dir(".",pattern="tsv$",full.names=TRUE))
ex <- SBtabVFGEN::sbtab.data(sb)

rprior <- uqsa::rNormalPrior(mean=sb$Parameter[["!Median"]],sd=sb$Parameter[["!Std"]])

## we will collect soime information about the prior distribution,
## based on a small sample of size N.  The prior is in log-space, but
## we will analyize the effects of the parameter-values in linear
## space.  The model contains algebraic expressions (of the parameters
## and input). We shall caluclate their values, derived from the
## prior.  we will make an Input matrix, with copies of the inputs
## (inputs are not in log-space)
d <- NROW(sb$Parameter)
i <- NROW(sb$Input)
N <- 10000
P <- array(dim=c(N,d+i,length(ex)),dimnames=list(NULL,c(rownames(sb$Parameter),rownames(sb$Input)),names(ex)))

## We create a big, 3d array, with independent samples from the prior
## coupled with repeated inputs for each simulation experiment (3rd
## index):
for (k in seq_along(ex)){
	P[,seq(d),k] <- 10^rprior(N)  # sample was in log-space
	P[,seq(d+1,d+i),k] <- matrix(ex[[k]]$input,N,NROW(sb$Input),byrow=TRUE)
}


## Next we evaluate the Expressions for this model:
message("Inter Quartile Ranges")
for (k in seq_along(ex)){
	message("IQR\t",names(ex)[k])
	for (j in seq(NROW(sb$Expression))){
		x <- eval(parse(text=sb$Expression[j,"!Formula"]), envir=as.data.frame(P[,,k]))
		Q <- quantile(x,probs=c(0.25,0.75))
		cat(sprintf("%s: \t%7f to %7f\n",rownames(sb$Expression)[j],Q[1],Q[2]))
	}
	cat("--------------------------------------------\n")
}
