library(SBtabVFGEN)
library(rgsl)
library(uqsa)

modelName <- checkModel("vesicularFusogenicity","./C/vesicularFusogenicity_gvf.c")
sb<-sbtab_from_ods("./vesicularFusogenicity.ods")
experiments <- sbtab.data(sb)
p <- as.matrix(sb$Parameter[["!DefaultValue"]])
y <- r_gsl_odeiv2_outer(modelName,experiments,p)
