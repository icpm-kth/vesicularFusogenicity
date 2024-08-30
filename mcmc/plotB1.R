#!/usr/bin/env Rscript
s<-uqsa::loadSample_mpi(dir(pattern="Sample.*RData$"))
b<-s$betaSelection
cat("possible temperatures: \n")
print(unique(sort(s$beta)))
cat("plotting all sample points with beta == 1\n")
b1<-seq_along(b[[1]])[b[[1]]]
pdf(file="sample.pdf",width=40/2.54,height=40/2.54)
print(hexbin::hexplom(s$Sample[b1,]))
dev.off()
#print(p1)
