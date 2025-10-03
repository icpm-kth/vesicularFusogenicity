# require("deSolve")

# ode vector field: y'=f(t,y;p)
vesicularFusogenicity_vf <- function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f <- parameters[5]
	k2b <- parameters[6]
	k34Base <- parameters[7]
	k5f0 <- parameters[8]
	k5f <- parameters[9]
	taug <- parameters[10]
	taul <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	complexin_Kh <- parameters[15]
	c0 <- parameters[16]
	fus <- parameters[17]
	het <- parameters[18]
	complexinMutEffect <- parameters[19]
	Munc13Effect <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	a <- parameters[25]
	rrp_ss_dr <- parameters[26]
	complexinMutBoolean <- parameters[27]
	BasuB <- parameters[28]
	Munc13Boolean <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	relSize <- parameters[34]
	rrp_ss <- parameters[35]
	b <- parameters[36]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf <- fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh <- (KhDef+complexinMutBoolean*complexin_Kh)
	Cag0 <- Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0 <- Cal0Def*(1+BasuB*Munc13Cal0)
	dCag <- dCagDef*(1+BasuB*Munc13_dCag)
	dCal <- dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0 <- (Cag-Cag0)
	CagPhysRatio <- (2*Cag0/(CagPHYS+Cag0))
	k1f_Ca <- k1f0*CagPhysRatio + k1f*Cag_Cag0
	k2f_Ca <- k2f0*CagPhysRatio + k2f*Cag_Cag0
	k5f_Ca <- k5f0*CagPhysRatio + k5f*Cag_Cag0
	notKIB <- (1-Munc13Boolean)
	k3f <- kf*(1-het*notKIB)*0.5*k34Base
	k4f <- kf*(1+het*notKIB)*0.5*k34Base
	p3 <- kf*(1-het*notKIB)*0.5
	p4 <- kf*(1+het*notKIB)*0.5
	c1 <- (1+c0)
	CaStep <- Cal^c1/(Cal^c1+Kh^c1)
	pl <- p3*CaStep
	ph <- p4*CaStep
	ReactionFlux1 <- Cag0/taug-Cag/taug
	ReactionFlux2 <- Cal0/taul-Cal/taul
	ReactionFlux3 <- k1f_Ca*Np-k1b*Vdh
	ReactionFlux4 <- k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5 <- k4f*Vph
	ReactionFlux6 <- k5f_Ca*Nu
	ReactionFlux7 <- k1f_Ca*Np-k1b*Vdl
	ReactionFlux8 <- k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9 <- k3f*Vpl
	f_<-vector(mode='numeric',len=8)
	f_[1] <- +ReactionFlux1# Cag
	f_[2] <- +ReactionFlux2# Cal
	f_[3] <- +ReactionFlux3-ReactionFlux4# Vdh
	f_[4] <- +ReactionFlux7-ReactionFlux8# Vdl
	f_[5] <- +ReactionFlux4-ReactionFlux5# Vph
	f_[6] <- +ReactionFlux8-ReactionFlux9# Vpl
	f_[7] <- -ReactionFlux3+ReactionFlux6-ReactionFlux7# Np
	f_[8] <- +ReactionFlux5-ReactionFlux6+ReactionFlux9# Nu
	names(f_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
## for some weird reason deSolve wants this to be a list:
	return(list(f_))
}
# ode Jacobian df(t,y;p)/dy
vesicularFusogenicity_jac<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f <- parameters[5]
	k2b <- parameters[6]
	k34Base <- parameters[7]
	k5f0 <- parameters[8]
	k5f <- parameters[9]
	taug <- parameters[10]
	taul <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	complexin_Kh <- parameters[15]
	c0 <- parameters[16]
	fus <- parameters[17]
	het <- parameters[18]
	complexinMutEffect <- parameters[19]
	Munc13Effect <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	a <- parameters[25]
	rrp_ss_dr <- parameters[26]
	complexinMutBoolean <- parameters[27]
	BasuB <- parameters[28]
	Munc13Boolean <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	relSize <- parameters[34]
	rrp_ss <- parameters[35]
	b <- parameters[36]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf <- fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh <- (KhDef+complexinMutBoolean*complexin_Kh)
	Cag0 <- Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0 <- Cal0Def*(1+BasuB*Munc13Cal0)
	dCag <- dCagDef*(1+BasuB*Munc13_dCag)
	dCal <- dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0 <- (Cag-Cag0)
	CagPhysRatio <- (2*Cag0/(CagPHYS+Cag0))
	k1f_Ca <- k1f0*CagPhysRatio + k1f*Cag_Cag0
	k2f_Ca <- k2f0*CagPhysRatio + k2f*Cag_Cag0
	k5f_Ca <- k5f0*CagPhysRatio + k5f*Cag_Cag0
	notKIB <- (1-Munc13Boolean)
	k3f <- kf*(1-het*notKIB)*0.5*k34Base
	k4f <- kf*(1+het*notKIB)*0.5*k34Base
	p3 <- kf*(1-het*notKIB)*0.5
	p4 <- kf*(1+het*notKIB)*0.5
	c1 <- (1+c0)
	CaStep <- Cal^c1/(Cal^c1+Kh^c1)
	pl <- p3*CaStep
	ph <- p4*CaStep
	ReactionFlux1 <- Cag0/taug-Cag/taug
	ReactionFlux2 <- Cal0/taul-Cal/taul
	ReactionFlux3 <- k1f_Ca*Np-k1b*Vdh
	ReactionFlux4 <- k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5 <- k4f*Vph
	ReactionFlux6 <- k5f_Ca*Nu
	ReactionFlux7 <- k1f_Ca*Np-k1b*Vdl
	ReactionFlux8 <- k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9 <- k3f*Vpl
	jac_ <- matrix(0.0,8,8)
# column 1
	jac_[1,1] <- (0-(1/taug))
# column 2
	jac_[2,2] <- (0-(1/taul))
# column 3
	jac_[3,3] <- ((0-k1b)-k2f_Ca)
	jac_[5,3] <- k2f_Ca
	jac_[7,3] <- (-1*(0-k1b))
# column 4
	jac_[4,4] <- ((0-k1b)-k2f_Ca)
	jac_[6,4] <- k2f_Ca
	jac_[7,4] <- (0-(0-k1b))
# column 5
	jac_[3,5] <- (0-(0-k2b))
	jac_[5,5] <- ((0-k2b)-k4f)
	jac_[8,5] <- k4f
# column 6
	jac_[4,6] <- (0-(0-k2b))
	jac_[6,6] <- ((0-k2b)-k3f)
	jac_[8,6] <- k3f
# column 7
	jac_[3,7] <- k1f_Ca
	jac_[4,7] <- k1f_Ca
	jac_[7,7] <- (k1f_Ca*-2)
# column 8
	jac_[7,8] <- k5f_Ca
	jac_[8,8] <- (0-k5f_Ca)
	rownames(jac_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jac_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	return(jac_)
}
# ode parameter Jacobian df(t,y;p)/dp
vesicularFusogenicity_jacp<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f <- parameters[5]
	k2b <- parameters[6]
	k34Base <- parameters[7]
	k5f0 <- parameters[8]
	k5f <- parameters[9]
	taug <- parameters[10]
	taul <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	complexin_Kh <- parameters[15]
	c0 <- parameters[16]
	fus <- parameters[17]
	het <- parameters[18]
	complexinMutEffect <- parameters[19]
	Munc13Effect <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	a <- parameters[25]
	rrp_ss_dr <- parameters[26]
	complexinMutBoolean <- parameters[27]
	BasuB <- parameters[28]
	Munc13Boolean <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	relSize <- parameters[34]
	rrp_ss <- parameters[35]
	b <- parameters[36]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf<-fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh<-(KhDef+complexinMutBoolean*complexin_Kh)
	Cag0<-Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0<-Cal0Def*(1+BasuB*Munc13Cal0)
	dCag<-dCagDef*(1+BasuB*Munc13_dCag)
	dCal<-dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0<-(Cag-Cag0)
	CagPhysRatio<-(2*Cag0/(CagPHYS+Cag0))
	k1f_Ca<-k1f0*CagPhysRatio + k1f*Cag_Cag0
	k2f_Ca<-k2f0*CagPhysRatio + k2f*Cag_Cag0
	k5f_Ca<-k5f0*CagPhysRatio + k5f*Cag_Cag0
	notKIB<-(1-Munc13Boolean)
	k3f<-kf*(1-het*notKIB)*0.5*k34Base
	k4f<-kf*(1+het*notKIB)*0.5*k34Base
	p3<-kf*(1-het*notKIB)*0.5
	p4<-kf*(1+het*notKIB)*0.5
	c1<-(1+c0)
	CaStep<-Cal^c1/(Cal^c1+Kh^c1)
	pl<-p3*CaStep
	ph<-p4*CaStep
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	jacp_ <- matrix(0.0,8,36)
# column 1
# column 2
# column 3
	jacp_[3,3] <- (0-Vdh)
	jacp_[4,3] <- (0-Vdl)
	jacp_[7,3] <- ((-1*(0-Vdh))-(0-Vdl))
# column 4
# column 5
# column 6
	jacp_[3,6] <- (0-(0-Vph))
	jacp_[4,6] <- (0-(0-Vpl))
	jacp_[5,6] <- (0-Vph)
	jacp_[6,6] <- (0-Vpl)
# column 7
# column 8
# column 9
# column 10
	jacp_[1,10] <- (((0-Cag0)/(taug*taug))-((0-Cag)/(taug*taug)))
# column 11
	jacp_[2,11] <- (((0-Cal0)/(taul*taul))-((0-Cal)/(taul*taul)))
# column 12
# column 13
# column 14
# column 15
# column 16
# column 17
# column 18
# column 19
# column 20
# column 21
# column 22
# column 23
# column 24
# column 25
# column 26
# column 27
# column 28
# column 29
# column 30
# column 31
# column 32
# column 33
# column 34
# column 35
# column 36
	rownames(jacp_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jacp_) <- c("k1f0", "k1f", "k1b", "k2f0", "k2f", "k2b", "k34Base", "k5f0", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "complexin_Kh", "c0", "fus", "het", "complexinMutEffect", "Munc13Effect", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "a", "rrp_ss_dr", "complexinMutBoolean", "BasuB", "Munc13Boolean", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(jacp_)
}
# ode Functions F(t,y;p)
vesicularFusogenicity_func<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f <- parameters[5]
	k2b <- parameters[6]
	k34Base <- parameters[7]
	k5f0 <- parameters[8]
	k5f <- parameters[9]
	taug <- parameters[10]
	taul <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	complexin_Kh <- parameters[15]
	c0 <- parameters[16]
	fus <- parameters[17]
	het <- parameters[18]
	complexinMutEffect <- parameters[19]
	Munc13Effect <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	a <- parameters[25]
	rrp_ss_dr <- parameters[26]
	complexinMutBoolean <- parameters[27]
	BasuB <- parameters[28]
	Munc13Boolean <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	relSize <- parameters[34]
	rrp_ss <- parameters[35]
	b <- parameters[36]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf <- fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh <- (KhDef+complexinMutBoolean*complexin_Kh)
	Cag0 <- Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0 <- Cal0Def*(1+BasuB*Munc13Cal0)
	dCag <- dCagDef*(1+BasuB*Munc13_dCag)
	dCal <- dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0 <- (Cag-Cag0)
	CagPhysRatio <- (2*Cag0/(CagPHYS+Cag0))
	k1f_Ca <- k1f0*CagPhysRatio + k1f*Cag_Cag0
	k2f_Ca <- k2f0*CagPhysRatio + k2f*Cag_Cag0
	k5f_Ca <- k5f0*CagPhysRatio + k5f*Cag_Cag0
	notKIB <- (1-Munc13Boolean)
	k3f <- kf*(1-het*notKIB)*0.5*k34Base
	k4f <- kf*(1+het*notKIB)*0.5*k34Base
	p3 <- kf*(1-het*notKIB)*0.5
	p4 <- kf*(1+het*notKIB)*0.5
	c1 <- (1+c0)
	CaStep <- Cal^c1/(Cal^c1+Kh^c1)
	pl <- p3*CaStep
	ph <- p4*CaStep
	ReactionFlux1 <- Cag0/taug-Cag/taug
	ReactionFlux2 <- Cal0/taul-Cal/taul
	ReactionFlux3 <- k1f_Ca*Np-k1b*Vdh
	ReactionFlux4 <- k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5 <- k4f*Vph
	ReactionFlux6 <- k5f_Ca*Nu
	ReactionFlux7 <- k1f_Ca*Np-k1b*Vdl
	ReactionFlux8 <- k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9 <- k3f*Vpl
	func_ <- vector(mode='numeric',len=6)
	func_[1] <- (ph*Vph+pl*Vpl)/EPSC0 # EPSC
	func_[2] <- Vph+Vpl # RRP
	func_[3] <- (Vph+Vpl)/RRP0 # RRP1
	func_[4] <- (ph*Vph+pl*Vpl)/(Vph+Vpl) # PvR
	func_[5] <- Vph+Vpl+Vdh+Vdl+Nu+Np # Ntot_rec
	func_[6] <- complexinMutEffect<0.9 # cMutE_is_small
	names(func_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "cMutE_is_small")
	return(func_)
}
# output function Jacobian dF(t,y;p)/dp
vesicularFusogenicity_funcJac<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f <- parameters[5]
	k2b <- parameters[6]
	k34Base <- parameters[7]
	k5f0 <- parameters[8]
	k5f <- parameters[9]
	taug <- parameters[10]
	taul <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	complexin_Kh <- parameters[15]
	c0 <- parameters[16]
	fus <- parameters[17]
	het <- parameters[18]
	complexinMutEffect <- parameters[19]
	Munc13Effect <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	a <- parameters[25]
	rrp_ss_dr <- parameters[26]
	complexinMutBoolean <- parameters[27]
	BasuB <- parameters[28]
	Munc13Boolean <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	relSize <- parameters[34]
	rrp_ss <- parameters[35]
	b <- parameters[36]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf<-fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh<-(KhDef+complexinMutBoolean*complexin_Kh)
	Cag0<-Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0<-Cal0Def*(1+BasuB*Munc13Cal0)
	dCag<-dCagDef*(1+BasuB*Munc13_dCag)
	dCal<-dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0<-(Cag-Cag0)
	CagPhysRatio<-(2*Cag0/(CagPHYS+Cag0))
	k1f_Ca<-k1f0*CagPhysRatio + k1f*Cag_Cag0
	k2f_Ca<-k2f0*CagPhysRatio + k2f*Cag_Cag0
	k5f_Ca<-k5f0*CagPhysRatio + k5f*Cag_Cag0
	notKIB<-(1-Munc13Boolean)
	k3f<-kf*(1-het*notKIB)*0.5*k34Base
	k4f<-kf*(1+het*notKIB)*0.5*k34Base
	p3<-kf*(1-het*notKIB)*0.5
	p4<-kf*(1+het*notKIB)*0.5
	c1<-(1+c0)
	CaStep<-Cal^c1/(Cal^c1+Kh^c1)
	pl<-p3*CaStep
	ph<-p4*CaStep
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	fjac_ <- matrix(0.0,6,8)
# column 1
# column 2
# column 3
	fjac_[5,3] <- 1
# column 4
	fjac_[5,4] <- 1
# column 5
	fjac_[1,5] <- ((p4*CaStep)/EPSC0)
	fjac_[2,5] <- 1
	fjac_[3,5] <- (1/RRP0)
	fjac_[4,5] <- ((CaStep*((p4*(Vph+Vpl))-((p4*Vph)+(p3*Vpl))))/((Vph+Vpl)*(Vph+Vpl)))
	fjac_[5,5] <- 1
# column 6
	fjac_[1,6] <- ((p3*CaStep)/EPSC0)
	fjac_[2,6] <- 1
	fjac_[3,6] <- (1/RRP0)
	fjac_[4,6] <- ((CaStep*((p3*(Vph+Vpl))-((p4*Vph)+(p3*Vpl))))/((Vph+Vpl)*(Vph+Vpl)))
	fjac_[5,6] <- 1
# column 7
	fjac_[5,7] <- 1
# column 8
	fjac_[5,8] <- 1
	rownames(fjac_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "cMutE_is_small")
	colnames(fjac_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	return(fjac_)
}
# output function parameter Jacobian dF(t,y;p)/dp
vesicularFusogenicity_funcJacp<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f <- parameters[5]
	k2b <- parameters[6]
	k34Base <- parameters[7]
	k5f0 <- parameters[8]
	k5f <- parameters[9]
	taug <- parameters[10]
	taul <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	complexin_Kh <- parameters[15]
	c0 <- parameters[16]
	fus <- parameters[17]
	het <- parameters[18]
	complexinMutEffect <- parameters[19]
	Munc13Effect <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	a <- parameters[25]
	rrp_ss_dr <- parameters[26]
	complexinMutBoolean <- parameters[27]
	BasuB <- parameters[28]
	Munc13Boolean <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	relSize <- parameters[34]
	rrp_ss <- parameters[35]
	b <- parameters[36]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf<-fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh<-(KhDef+complexinMutBoolean*complexin_Kh)
	Cag0<-Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0<-Cal0Def*(1+BasuB*Munc13Cal0)
	dCag<-dCagDef*(1+BasuB*Munc13_dCag)
	dCal<-dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0<-(Cag-Cag0)
	CagPhysRatio<-(2*Cag0/(CagPHYS+Cag0))
	k1f_Ca<-k1f0*CagPhysRatio + k1f*Cag_Cag0
	k2f_Ca<-k2f0*CagPhysRatio + k2f*Cag_Cag0
	k5f_Ca<-k5f0*CagPhysRatio + k5f*Cag_Cag0
	notKIB<-(1-Munc13Boolean)
	k3f<-kf*(1-het*notKIB)*0.5*k34Base
	k4f<-kf*(1+het*notKIB)*0.5*k34Base
	p3<-kf*(1-het*notKIB)*0.5
	p4<-kf*(1+het*notKIB)*0.5
	c1<-(1+c0)
	CaStep<-Cal^c1/(Cal^c1+Kh^c1)
	pl<-p3*CaStep
	ph<-p4*CaStep
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	fjacp_ <- matrix(0.0,6,36)
# column 1
# column 2
# column 3
# column 4
# column 5
# column 6
# column 7
# column 8
# column 9
# column 10
# column 11
# column 12
# column 13
# column 14
# column 15
# column 16
# column 17
# column 18
# column 19
# column 20
# column 21
# column 22
# column 23
# column 24
# column 25
# column 26
# column 27
# column 28
# column 29
# column 30
# column 31
# column 32
	fjacp_[3,32] <- ((0-(Vph+Vpl))/(RRP0*RRP0))
# column 33
	fjacp_[1,33] <- ((0-(CaStep*((p4*Vph)+(p3*Vpl))))/(EPSC0*EPSC0))
# column 34
# column 35
# column 36
	rownames(fjacp_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "cMutE_is_small")
	colnames(fjacp_) <- c("k1f0", "k1f", "k1b", "k2f0", "k2f", "k2b", "k34Base", "k5f0", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "complexin_Kh", "c0", "fus", "het", "complexinMutEffect", "Munc13Effect", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "a", "rrp_ss_dr", "complexinMutBoolean", "BasuB", "Munc13Boolean", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(fjacp_)
}
# ode default parameters; can depend on constants, and time  of initialization
vesicularFusogenicity_default<-function(t=0.0)
{
	CagPHYS <- 0.1
	parameters <- vector(mode='numeric',len=36)
	parameters[1] <- 0.137117766673741
	parameters[2] <- 0.343874156417561
	parameters[3] <- 0.0876443157926796
	parameters[4] <- 8.57173187917055
	parameters[5] <- 46.4374890823293
	parameters[6] <- 0.000252759593942629
	parameters[7] <- 0.0135364414149727
	parameters[8] <- 112.880622825931
	parameters[9] <- 79.0702787794919
	parameters[10] <- 0.107287691076378
	parameters[11] <- 0.415388988798349
	parameters[12] <- 0.410707306462924
	parameters[13] <- 82.936650909012
	parameters[14] <- 2.69113734499366
	parameters[15] <- 76.5071533155861
	parameters[16] <- 3.56608708844422
	parameters[17] <- 0.151651497793939
	parameters[18] <- 0.339111666405439
	parameters[19] <- 0.346547207002114
	parameters[20] <- 2.89588364390607
	parameters[21] <- 1.0141104337269
	parameters[22] <- 0.222859845447022
	parameters[23] <- 0.105071739447601
	parameters[24] <- 0.31750739586998
	parameters[25] <- 0.0229156010089687
	parameters[26] <- 21.4831494660222
	parameters[27] <- 0
	parameters[28] <- 0
	parameters[29] <- 0
	parameters[30] <- 0.1
	parameters[31] <- 0.1
	parameters[32] <- 100
	parameters[33] <- 100
	parameters[34] <- 1
	parameters[35] <- 10000
	parameters[36] <- 0
	names(parameters) <- c("k1f0", "k1f", "k1b", "k2f0", "k2f", "k2b", "k34Base", "k5f0", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "complexin_Kh", "c0", "fus", "het", "complexinMutEffect", "Munc13Effect", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "a", "rrp_ss_dr", "complexinMutBoolean", "BasuB", "Munc13Boolean", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(parameters);
}
# ode initial values
vesicularFusogenicity_init<-function(t=0.0, parameters=NA)
{
	CagPHYS<-0.1
	k1f0 <- parameters[1]
	k1f <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f <- parameters[5]
	k2b <- parameters[6]
	k34Base <- parameters[7]
	k5f0 <- parameters[8]
	k5f <- parameters[9]
	taug <- parameters[10]
	taul <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	complexin_Kh <- parameters[15]
	c0 <- parameters[16]
	fus <- parameters[17]
	het <- parameters[18]
	complexinMutEffect <- parameters[19]
	Munc13Effect <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	a <- parameters[25]
	rrp_ss_dr <- parameters[26]
	complexinMutBoolean <- parameters[27]
	BasuB <- parameters[28]
	Munc13Boolean <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	relSize <- parameters[34]
	rrp_ss <- parameters[35]
	b <- parameters[36]
	# the initial value may depend on the parameters. 
	state<-vector(mode='numeric',len=8)
	state[1] <- 0.1
	state[2] <- 0.1
	state[3] <- 0
	state[4] <- 0
	state[5] <- 0
	state[6] <- 0
	state[7] <- 0
	state[8] <- (1+a)*rrp_ss+b*rrp_ss_dr
	names(state) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	return(state)
}
model<-list(vf=vesicularFusogenicity_vf, jac=vesicularFusogenicity_jac, jacp=vesicularFusogenicity_jacp, func=vesicularFusogenicity_func, funcJac=vesicularFusogenicity_funcJac, funcJacp=vesicularFusogenicity_funcJacp, init=vesicularFusogenicity_init, par=vesicularFusogenicity_default, name="vesicularFusogenicity")
