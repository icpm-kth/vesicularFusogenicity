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
	c_ <- parameters[16]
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
	s <- parameters[27]
	complexinMutBoolean <- parameters[28]
	BasuB <- parameters[29]
	Munc13Boolean <- parameters[30]
	Cag0Def <- parameters[31]
	Cal0Def <- parameters[32]
	RRP0 <- parameters[33]
	EPSC0 <- parameters[34]
	relSize <- parameters[35]
	rrp_ss <- parameters[36]
	b <- parameters[37]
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
	pl <- p3*Cal^c_/(Cal^c_+Kh^c_)
	ph <- p4*Cal^c_/(Cal^c_+Kh^c_)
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
	c_ <- parameters[16]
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
	s <- parameters[27]
	complexinMutBoolean <- parameters[28]
	BasuB <- parameters[29]
	Munc13Boolean <- parameters[30]
	Cag0Def <- parameters[31]
	Cal0Def <- parameters[32]
	RRP0 <- parameters[33]
	EPSC0 <- parameters[34]
	relSize <- parameters[35]
	rrp_ss <- parameters[36]
	b <- parameters[37]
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
	pl <- p3*Cal^c_/(Cal^c_+Kh^c_)
	ph <- p4*Cal^c_/(Cal^c_+Kh^c_)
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
	jac_[1,1] <- -1/taug
# column 2
	jac_[2,2] <- -1/taul
# column 3
	jac_[3,3] <- (-k2f_Ca)-k1b
	jac_[5,3] <- k2f_Ca
	jac_[7,3] <- k1b
# column 4
	jac_[4,4] <- (-k2f_Ca)-k1b
	jac_[6,4] <- k2f_Ca
	jac_[7,4] <- k1b
# column 5
	jac_[3,5] <- k2b
	jac_[5,5] <- (-k4f)-k2b
	jac_[8,5] <- k4f
# column 6
	jac_[4,6] <- k2b
	jac_[6,6] <- (-k3f)-k2b
	jac_[8,6] <- k3f
# column 7
	jac_[3,7] <- k1f_Ca
	jac_[4,7] <- k1f_Ca
	jac_[7,7] <- -2*k1f_Ca
# column 8
	jac_[7,8] <- k5f_Ca
	jac_[8,8] <- -k5f_Ca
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
	c_ <- parameters[16]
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
	s <- parameters[27]
	complexinMutBoolean <- parameters[28]
	BasuB <- parameters[29]
	Munc13Boolean <- parameters[30]
	Cag0Def <- parameters[31]
	Cal0Def <- parameters[32]
	RRP0 <- parameters[33]
	EPSC0 <- parameters[34]
	relSize <- parameters[35]
	rrp_ss <- parameters[36]
	b <- parameters[37]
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
	pl<-p3*Cal^c_/(Cal^c_+Kh^c_)
	ph<-p4*Cal^c_/(Cal^c_+Kh^c_)
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	jacp_ <- matrix(0.0,8,37)
# column 1
# column 2
# column 3
	jacp_[3,3] <- -Vdh
	jacp_[4,3] <- -Vdl
	jacp_[7,3] <- Vdl+Vdh
# column 4
# column 5
# column 6
	jacp_[3,6] <- Vph
	jacp_[4,6] <- Vpl
	jacp_[5,6] <- -Vph
	jacp_[6,6] <- -Vpl
# column 7
# column 8
# column 9
# column 10
	jacp_[1,10] <- Cag/taug^2-Cag0/taug^2
# column 11
	jacp_[2,11] <- Cal/taul^2-Cal0/taul^2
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
# column 37
	rownames(jacp_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jacp_) <- c("k1f0", "k1f", "k1b", "k2f0", "k2f", "k2b", "k34Base", "k5f0", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "complexin_Kh", "c_", "fus", "het", "complexinMutEffect", "Munc13Effect", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "a", "rrp_ss_dr", "s", "complexinMutBoolean", "BasuB", "Munc13Boolean", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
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
	c_ <- parameters[16]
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
	s <- parameters[27]
	complexinMutBoolean <- parameters[28]
	BasuB <- parameters[29]
	Munc13Boolean <- parameters[30]
	Cag0Def <- parameters[31]
	Cal0Def <- parameters[32]
	RRP0 <- parameters[33]
	EPSC0 <- parameters[34]
	relSize <- parameters[35]
	rrp_ss <- parameters[36]
	b <- parameters[37]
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
	pl <- p3*Cal^c_/(Cal^c_+Kh^c_)
	ph <- p4*Cal^c_/(Cal^c_+Kh^c_)
	ReactionFlux1 <- Cag0/taug-Cag/taug
	ReactionFlux2 <- Cal0/taul-Cal/taul
	ReactionFlux3 <- k1f_Ca*Np-k1b*Vdh
	ReactionFlux4 <- k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5 <- k4f*Vph
	ReactionFlux6 <- k5f_Ca*Nu
	ReactionFlux7 <- k1f_Ca*Np-k1b*Vdl
	ReactionFlux8 <- k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9 <- k3f*Vpl
	func_ <- vector(mode='numeric',len=8)
	func_[1] <- (ph*Vph+pl*Vpl)/EPSC0 # EPSC
	func_[2] <- Vph+Vpl # RRP
	func_[3] <- (Vph+Vpl)/RRP0 # RRP1
	func_[4] <- (ph*Vph+pl*Vpl)/(Vph+Vpl) # PvR
	func_[5] <- Vph+Vpl+Vdh+Vdl+Nu+Np # Ntot_rec
	func_[6] <- (p3<=1.0)*(p4<=1.0)*(p3>=0.0)*(p4>=0.0) # p3_and_p4_are_probabilities
	func_[7] <- (pl<=1.0)*(ph<=1.0)*(pl>=0.0)*(ph>=0.0) # pl_and_ph_are_probabilities
	func_[8] <- complexinMutEffect<0.9 # cMutE_is_small
	names(func_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "p3_and_p4_are_probabilities", "pl_and_ph_are_probabilities", "cMutE_is_small")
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
	c_ <- parameters[16]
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
	s <- parameters[27]
	complexinMutBoolean <- parameters[28]
	BasuB <- parameters[29]
	Munc13Boolean <- parameters[30]
	Cag0Def <- parameters[31]
	Cal0Def <- parameters[32]
	RRP0 <- parameters[33]
	EPSC0 <- parameters[34]
	relSize <- parameters[35]
	rrp_ss <- parameters[36]
	b <- parameters[37]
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
	pl<-p3*Cal^c_/(Cal^c_+Kh^c_)
	ph<-p4*Cal^c_/(Cal^c_+Kh^c_)
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	fjac_ <- matrix(0.0,8,8)
# column 1
# column 2
	fjac_[1,2] <- ((Cal^(c_-1)*Vph*c_*p4)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vph*c_*p4)/(Kh^c_+Cal^c_)^2+(Cal^(c_-1)*Vpl*c_*p3)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vpl*c_*p3)/(Kh^c_+Cal^c_)^2)/EPSC0
	fjac_[4,2] <- ((Cal^(c_-1)*Vph*c_*p4)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vph*c_*p4)/(Kh^c_+Cal^c_)^2+(Cal^(c_-1)*Vpl*c_*p3)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vpl*c_*p3)/(Kh^c_+Cal^c_)^2)/(Vpl+Vph)
# column 3
	fjac_[5,3] <- 1
# column 4
	fjac_[5,4] <- 1
# column 5
	fjac_[1,5] <- (Cal^c_*p4)/(EPSC0*(Kh^c_+Cal^c_))
	fjac_[2,5] <- 1
	fjac_[3,5] <- 1/RRP0
	fjac_[4,5] <- (Cal^c_*p4)/((Kh^c_+Cal^c_)*(Vpl+Vph))-((Cal^c_*Vph*p4)/(Kh^c_+Cal^c_)+(Cal^c_*Vpl*p3)/(Kh^c_+Cal^c_))/(Vpl+Vph)^2
	fjac_[5,5] <- 1
# column 6
	fjac_[1,6] <- (Cal^c_*p3)/(EPSC0*(Kh^c_+Cal^c_))
	fjac_[2,6] <- 1
	fjac_[3,6] <- 1/RRP0
	fjac_[4,6] <- (Cal^c_*p3)/((Kh^c_+Cal^c_)*(Vpl+Vph))-((Cal^c_*Vph*p4)/(Kh^c_+Cal^c_)+(Cal^c_*Vpl*p3)/(Kh^c_+Cal^c_))/(Vpl+Vph)^2
	fjac_[5,6] <- 1
# column 7
	fjac_[5,7] <- 1
# column 8
	fjac_[5,8] <- 1
	rownames(fjac_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "p3_and_p4_are_probabilities", "pl_and_ph_are_probabilities", "cMutE_is_small")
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
	c_ <- parameters[16]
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
	s <- parameters[27]
	complexinMutBoolean <- parameters[28]
	BasuB <- parameters[29]
	Munc13Boolean <- parameters[30]
	Cag0Def <- parameters[31]
	Cal0Def <- parameters[32]
	RRP0 <- parameters[33]
	EPSC0 <- parameters[34]
	relSize <- parameters[35]
	rrp_ss <- parameters[36]
	b <- parameters[37]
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
	pl<-p3*Cal^c_/(Cal^c_+Kh^c_)
	ph<-p4*Cal^c_/(Cal^c_+Kh^c_)
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	fjacp_ <- matrix(0.0,8,37)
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
	fjacp_[1,16] <- ((Cal^c_*log(Cal)*Vph*p4)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vph*p4)/(Kh^c_+Cal^c_)^2+(Cal^c_*log(Cal)*Vpl*p3)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vpl*p3)/(Kh^c_+Cal^c_)^2)/EPSC0
	fjacp_[4,16] <- ((Cal^c_*log(Cal)*Vph*p4)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vph*p4)/(Kh^c_+Cal^c_)^2+(Cal^c_*log(Cal)*Vpl*p3)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vpl*p3)/(Kh^c_+Cal^c_)^2)/(Vpl+Vph)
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
	fjacp_[3,33] <- -(Vpl+Vph)/RRP0^2
# column 34
	fjacp_[1,34] <- -((Cal^c_*Vph*p4)/(Kh^c_+Cal^c_)+(Cal^c_*Vpl*p3)/(Kh^c_+Cal^c_))/EPSC0^2
# column 35
# column 36
# column 37
	rownames(fjacp_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "p3_and_p4_are_probabilities", "pl_and_ph_are_probabilities", "cMutE_is_small")
	colnames(fjacp_) <- c("k1f0", "k1f", "k1b", "k2f0", "k2f", "k2b", "k34Base", "k5f0", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "complexin_Kh", "c_", "fus", "het", "complexinMutEffect", "Munc13Effect", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "a", "rrp_ss_dr", "s", "complexinMutBoolean", "BasuB", "Munc13Boolean", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(fjacp_)
}
# ode default parameters; can depend on constants, and time  of initialization
vesicularFusogenicity_default<-function(t=0.0)
{
	CagPHYS <- 0.1
	parameters <- vector(mode='numeric',len=37)
	parameters[1] <- 2.66639324242845
	parameters[2] <- 10
	parameters[3] <- 0.0228024441141283
	parameters[4] <- 1.76189896320201
	parameters[5] <- 10
	parameters[6] <- 0.0235433684871793
	parameters[7] <- 0.00115306184101007
	parameters[8] <- 0.275676914936715
	parameters[9] <- 10
	parameters[10] <- 0.026076632109932
	parameters[11] <- 0.184987762730133
	parameters[12] <- 0.411478738768377
	parameters[13] <- 0.262767167737283
	parameters[14] <- 1
	parameters[15] <- 0.283163779240949
	parameters[16] <- 3.2209271338053
	parameters[17] <- 0.089593189981798
	parameters[18] <- 0.163331067297283
	parameters[19] <- 0.135511795618326
	parameters[20] <- 4.24585736089191
	parameters[21] <- 2.56726027074958
	parameters[22] <- 1.42707303472271
	parameters[23] <- 0.370013355453805
	parameters[24] <- 3.4265557328453
	parameters[25] <- 0.00311926448137607
	parameters[26] <- 2879.41193204352
	parameters[27] <- 1.32895446307771
	parameters[28] <- 0
	parameters[29] <- 0
	parameters[30] <- 0
	parameters[31] <- 0.1
	parameters[32] <- 0.1
	parameters[33] <- 100
	parameters[34] <- 100
	parameters[35] <- 1
	parameters[36] <- 10000
	parameters[37] <- 0
	names(parameters) <- c("k1f0", "k1f", "k1b", "k2f0", "k2f", "k2b", "k34Base", "k5f0", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "complexin_Kh", "c_", "fus", "het", "complexinMutEffect", "Munc13Effect", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "a", "rrp_ss_dr", "s", "complexinMutBoolean", "BasuB", "Munc13Boolean", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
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
	c_ <- parameters[16]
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
	s <- parameters[27]
	complexinMutBoolean <- parameters[28]
	BasuB <- parameters[29]
	Munc13Boolean <- parameters[30]
	Cag0Def <- parameters[31]
	Cal0Def <- parameters[32]
	RRP0 <- parameters[33]
	EPSC0 <- parameters[34]
	relSize <- parameters[35]
	rrp_ss <- parameters[36]
	b <- parameters[37]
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
