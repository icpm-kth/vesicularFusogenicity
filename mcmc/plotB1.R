#!/usr/bin/env Rscript
require(hexbin)
x<-uqsa::loadSubSample_mpi(dir(pattern="Sample.*RData$"),selection=c(1))
b<-attr(x,"beta")
cat("Selected Temperatures: ",b,"\n")
## ---- R functions for this model:
modelName <- "vesicularFusogenicity"
source(sprintf("../R/%s.R",modelName))
t0 <- -1
p0 <- vesicularFusogenicity_default(t0)
y0 <- vesicularFusogenicity_init(t0,p0)
C <- NCOL(x)
dimnames(x) <- list(NULL,names(p0[seq(C)]),sprintf("beta = %g",b))

png(file=sprintf("sample-%i-points-hexbin.png",NROW(x)),width=C*360,height=C*360,pointsize=16)
print(hexbin::hexplom(x[,,1]))
dev.off()

