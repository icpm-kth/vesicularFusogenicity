## this file is a shortcut to load all necessary lists/object
## and prepares for a simulation

## ---- load SBtab contents:
modelFiles <- dir("..",pattern="[.]tsv$",full.names=TRUE)
sb <- SBtabVFGEN::sbtab_from_tsv(modelFiles)
ex <- SBtabVFGEN::sbtab.data(sb)

## ---- create a simulator
modelName <- checkModel(comment(sb),sprintf("./%s.so",comment(sb))) # the .so file only exists if you made it, e.g. using make
simulate <- simulator.c(ex,modelName,log10ParMap,method=1)
p <- sb$Parameter[["!DefaultValue"]]                                # this is in log10-scale

## ---- a simulation
y <- simulate(as.matrix(p))

## ---- simulation time
cpuSeconds <- unlist(lapply(y,\(y) y$cpuSeconds))
print(cpuSeconds)
