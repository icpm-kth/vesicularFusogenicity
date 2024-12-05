# require("deSolve")

# ode vector field: y'=f(t,y;p)
vesicularFusogenicity_vf <- function(t, state, parameters)
{
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k3f <- parameters[5]
	k4f <- parameters[6]
	k5f <- parameters[7]
	taug <- parameters[8]
	taul <- parameters[9]
	dCagDef <- parameters[10]
	dCalDef <- parameters[11]
	KhDef <- parameters[12]
	cMutE_Kh <- parameters[13]
	c_ <- parameters[14]
	p3Def <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuEffectCag0 <- parameters[18]
	BasuEffectCal0 <- parameters[19]
	BasuEffectdCag <- parameters[20]
	BasuEffectdCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	cMutB <- parameters[24]
	BasuB <- parameters[25]
	BasuKIB <- parameters[26]
	Cag0Def <- parameters[27]
	Cal0Def <- parameters[28]
	RRP0 <- parameters[29]
	EPSC0 <- parameters[30]
	relSize <- parameters[31]
	rrp_ss <- parameters[32]
	b <- parameters[33]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf <- (1-cMutB*cMutE)
	Kh <- (KhDef+cMutB*cMutE_Kh)
	Cag0 <- Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0 <- Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag <- dCagDef*(1+BasuB*BasuEffectdCag)
	dCal <- dCalDef*(1+BasuB*BasuEffectdCal)
	p3 <- p3Def*(1-BasuKIB) + p4*BasuKIB
	k1f_Ca <- k1f*(Cag/Cag0)
	k2f_Ca <- k2f*(Cag/Cag0)
	k5f_Ca <- k5f*(Cag/Cag0)
	pl <- kf*p3*Cal^c_/(Cal^c_+Kh^c_)
	ph <- kf*p4*Cal^c_/(Cal^c_+Kh^c_)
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
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k3f <- parameters[5]
	k4f <- parameters[6]
	k5f <- parameters[7]
	taug <- parameters[8]
	taul <- parameters[9]
	dCagDef <- parameters[10]
	dCalDef <- parameters[11]
	KhDef <- parameters[12]
	cMutE_Kh <- parameters[13]
	c_ <- parameters[14]
	p3Def <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuEffectCag0 <- parameters[18]
	BasuEffectCal0 <- parameters[19]
	BasuEffectdCag <- parameters[20]
	BasuEffectdCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	cMutB <- parameters[24]
	BasuB <- parameters[25]
	BasuKIB <- parameters[26]
	Cag0Def <- parameters[27]
	Cal0Def <- parameters[28]
	RRP0 <- parameters[29]
	EPSC0 <- parameters[30]
	relSize <- parameters[31]
	rrp_ss <- parameters[32]
	b <- parameters[33]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf <- (1-cMutB*cMutE)
	Kh <- (KhDef+cMutB*cMutE_Kh)
	Cag0 <- Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0 <- Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag <- dCagDef*(1+BasuB*BasuEffectdCag)
	dCal <- dCalDef*(1+BasuB*BasuEffectdCal)
	p3 <- p3Def*(1-BasuKIB) + p4*BasuKIB
	k1f_Ca <- k1f*(Cag/Cag0)
	k2f_Ca <- k2f*(Cag/Cag0)
	k5f_Ca <- k5f*(Cag/Cag0)
	pl <- kf*p3*Cal^c_/(Cal^c_+Kh^c_)
	ph <- kf*p4*Cal^c_/(Cal^c_+Kh^c_)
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
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k3f <- parameters[5]
	k4f <- parameters[6]
	k5f <- parameters[7]
	taug <- parameters[8]
	taul <- parameters[9]
	dCagDef <- parameters[10]
	dCalDef <- parameters[11]
	KhDef <- parameters[12]
	cMutE_Kh <- parameters[13]
	c_ <- parameters[14]
	p3Def <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuEffectCag0 <- parameters[18]
	BasuEffectCal0 <- parameters[19]
	BasuEffectdCag <- parameters[20]
	BasuEffectdCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	cMutB <- parameters[24]
	BasuB <- parameters[25]
	BasuKIB <- parameters[26]
	Cag0Def <- parameters[27]
	Cal0Def <- parameters[28]
	RRP0 <- parameters[29]
	EPSC0 <- parameters[30]
	relSize <- parameters[31]
	rrp_ss <- parameters[32]
	b <- parameters[33]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf<-(1-cMutB*cMutE)
	Kh<-(KhDef+cMutB*cMutE_Kh)
	Cag0<-Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0<-Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag<-dCagDef*(1+BasuB*BasuEffectdCag)
	dCal<-dCalDef*(1+BasuB*BasuEffectdCal)
	p3<-p3Def*(1-BasuKIB) + p4*BasuKIB
	k1f_Ca<-k1f*(Cag/Cag0)
	k2f_Ca<-k2f*(Cag/Cag0)
	k5f_Ca<-k5f*(Cag/Cag0)
	pl<-kf*p3*Cal^c_/(Cal^c_+Kh^c_)
	ph<-kf*p4*Cal^c_/(Cal^c_+Kh^c_)
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	jacp_ <- matrix(0.0,8,33)
# column 1
# column 2
	jacp_[3,2] <- -Vdh
	jacp_[4,2] <- -Vdl
	jacp_[7,2] <- Vdl+Vdh
# column 3
# column 4
	jacp_[3,4] <- Vph
	jacp_[4,4] <- Vpl
	jacp_[5,4] <- -Vph
	jacp_[6,4] <- -Vpl
# column 5
	jacp_[6,5] <- -Vpl
	jacp_[8,5] <- Vpl
# column 6
	jacp_[5,6] <- -Vph
	jacp_[8,6] <- Vph
# column 7
# column 8
	jacp_[1,8] <- Cag/taug^2-Cag0/taug^2
# column 9
	jacp_[2,9] <- Cal/taul^2-Cal0/taul^2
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
# column 33
	rownames(jacp_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jacp_) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "cMutE_Kh", "c_", "p3Def", "p4", "cMutE", "BasuEffectCag0", "BasuEffectCal0", "BasuEffectdCag", "BasuEffectdCal", "a", "rrp_ss_dr", "cMutB", "BasuB", "BasuKIB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(jacp_)
}
# ode Functions F(t,y;p)
vesicularFusogenicity_func<-function(t, state, parameters)
{
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k3f <- parameters[5]
	k4f <- parameters[6]
	k5f <- parameters[7]
	taug <- parameters[8]
	taul <- parameters[9]
	dCagDef <- parameters[10]
	dCalDef <- parameters[11]
	KhDef <- parameters[12]
	cMutE_Kh <- parameters[13]
	c_ <- parameters[14]
	p3Def <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuEffectCag0 <- parameters[18]
	BasuEffectCal0 <- parameters[19]
	BasuEffectdCag <- parameters[20]
	BasuEffectdCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	cMutB <- parameters[24]
	BasuB <- parameters[25]
	BasuKIB <- parameters[26]
	Cag0Def <- parameters[27]
	Cal0Def <- parameters[28]
	RRP0 <- parameters[29]
	EPSC0 <- parameters[30]
	relSize <- parameters[31]
	rrp_ss <- parameters[32]
	b <- parameters[33]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf <- (1-cMutB*cMutE)
	Kh <- (KhDef+cMutB*cMutE_Kh)
	Cag0 <- Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0 <- Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag <- dCagDef*(1+BasuB*BasuEffectdCag)
	dCal <- dCalDef*(1+BasuB*BasuEffectdCal)
	p3 <- p3Def*(1-BasuKIB) + p4*BasuKIB
	k1f_Ca <- k1f*(Cag/Cag0)
	k2f_Ca <- k2f*(Cag/Cag0)
	k5f_Ca <- k5f*(Cag/Cag0)
	pl <- kf*p3*Cal^c_/(Cal^c_+Kh^c_)
	ph <- kf*p4*Cal^c_/(Cal^c_+Kh^c_)
	ReactionFlux1 <- Cag0/taug-Cag/taug
	ReactionFlux2 <- Cal0/taul-Cal/taul
	ReactionFlux3 <- k1f_Ca*Np-k1b*Vdh
	ReactionFlux4 <- k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5 <- k4f*Vph
	ReactionFlux6 <- k5f_Ca*Nu
	ReactionFlux7 <- k1f_Ca*Np-k1b*Vdl
	ReactionFlux8 <- k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9 <- k3f*Vpl
	func_ <- vector(mode='numeric',len=9)
	func_[1] <- (ph*Vph+pl*Vpl)/EPSC0 # EPSC
	func_[2] <- Vph+Vpl # RRP
	func_[3] <- (Vph+Vpl)/RRP0 # RRP1
	func_[4] <- (ph*Vph+pl*Vpl)/(Vph+Vpl) # PvR
	func_[5] <- Vph+Vpl+Vdh+Vdl+Nu+Np # Ntot_rec
	func_[6] <- k3f<k4f # k3f_lt_k4f
	func_[7] <- p3<=p4 # p3_lt_p4
	func_[8] <- (p3<=1.0)*(p4<=1.0)*(p3>=0.0)*(p4>=0.0) # p3_and_p4_are_probabilities
	func_[9] <- cMutE<0.9 # cMutE_is_small
	names(func_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "k3f_lt_k4f", "p3_lt_p4", "p3_and_p4_are_probabilities", "cMutE_is_small")
	return(func_)
}
# output function Jacobian dF(t,y;p)/dp
vesicularFusogenicity_funcJac<-function(t, state, parameters)
{
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k3f <- parameters[5]
	k4f <- parameters[6]
	k5f <- parameters[7]
	taug <- parameters[8]
	taul <- parameters[9]
	dCagDef <- parameters[10]
	dCalDef <- parameters[11]
	KhDef <- parameters[12]
	cMutE_Kh <- parameters[13]
	c_ <- parameters[14]
	p3Def <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuEffectCag0 <- parameters[18]
	BasuEffectCal0 <- parameters[19]
	BasuEffectdCag <- parameters[20]
	BasuEffectdCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	cMutB <- parameters[24]
	BasuB <- parameters[25]
	BasuKIB <- parameters[26]
	Cag0Def <- parameters[27]
	Cal0Def <- parameters[28]
	RRP0 <- parameters[29]
	EPSC0 <- parameters[30]
	relSize <- parameters[31]
	rrp_ss <- parameters[32]
	b <- parameters[33]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf<-(1-cMutB*cMutE)
	Kh<-(KhDef+cMutB*cMutE_Kh)
	Cag0<-Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0<-Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag<-dCagDef*(1+BasuB*BasuEffectdCag)
	dCal<-dCalDef*(1+BasuB*BasuEffectdCal)
	p3<-p3Def*(1-BasuKIB) + p4*BasuKIB
	k1f_Ca<-k1f*(Cag/Cag0)
	k2f_Ca<-k2f*(Cag/Cag0)
	k5f_Ca<-k5f*(Cag/Cag0)
	pl<-kf*p3*Cal^c_/(Cal^c_+Kh^c_)
	ph<-kf*p4*Cal^c_/(Cal^c_+Kh^c_)
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	fjac_ <- matrix(0.0,9,8)
# column 1
# column 2
	fjac_[1,2] <- ((Cal^(c_-1)*Vph*c_*kf*p4)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vph*c_*kf*p4)/(Kh^c_+Cal^c_)^2+(Cal^(c_-1)*Vpl*c_*kf*p3)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vpl*c_*kf*p3)/(Kh^c_+Cal^c_)^2)/EPSC0
	fjac_[4,2] <- ((Cal^(c_-1)*Vph*c_*kf*p4)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vph*c_*kf*p4)/(Kh^c_+Cal^c_)^2+(Cal^(c_-1)*Vpl*c_*kf*p3)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vpl*c_*kf*p3)/(Kh^c_+Cal^c_)^2)/(Vpl+Vph)
# column 3
	fjac_[5,3] <- 1
# column 4
	fjac_[5,4] <- 1
# column 5
	fjac_[1,5] <- (Cal^c_*kf*p4)/(EPSC0*(Kh^c_+Cal^c_))
	fjac_[2,5] <- 1
	fjac_[3,5] <- 1/RRP0
	fjac_[4,5] <- (Cal^c_*kf*p4)/((Kh^c_+Cal^c_)*(Vpl+Vph))-((Cal^c_*Vph*kf*p4)/(Kh^c_+Cal^c_)+(Cal^c_*Vpl*kf*p3)/(Kh^c_+Cal^c_))/(Vpl+Vph)^2
	fjac_[5,5] <- 1
# column 6
	fjac_[1,6] <- (Cal^c_*kf*p3)/(EPSC0*(Kh^c_+Cal^c_))
	fjac_[2,6] <- 1
	fjac_[3,6] <- 1/RRP0
	fjac_[4,6] <- (Cal^c_*kf*p3)/((Kh^c_+Cal^c_)*(Vpl+Vph))-((Cal^c_*Vph*kf*p4)/(Kh^c_+Cal^c_)+(Cal^c_*Vpl*kf*p3)/(Kh^c_+Cal^c_))/(Vpl+Vph)^2
	fjac_[5,6] <- 1
# column 7
	fjac_[5,7] <- 1
# column 8
	fjac_[5,8] <- 1
	rownames(fjac_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "k3f_lt_k4f", "p3_lt_p4", "p3_and_p4_are_probabilities", "cMutE_is_small")
	colnames(fjac_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	return(fjac_)
}
# output function parameter Jacobian dF(t,y;p)/dp
vesicularFusogenicity_funcJacp<-function(t, state, parameters)
{
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k3f <- parameters[5]
	k4f <- parameters[6]
	k5f <- parameters[7]
	taug <- parameters[8]
	taul <- parameters[9]
	dCagDef <- parameters[10]
	dCalDef <- parameters[11]
	KhDef <- parameters[12]
	cMutE_Kh <- parameters[13]
	c_ <- parameters[14]
	p3Def <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuEffectCag0 <- parameters[18]
	BasuEffectCal0 <- parameters[19]
	BasuEffectdCag <- parameters[20]
	BasuEffectdCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	cMutB <- parameters[24]
	BasuB <- parameters[25]
	BasuKIB <- parameters[26]
	Cag0Def <- parameters[27]
	Cal0Def <- parameters[28]
	RRP0 <- parameters[29]
	EPSC0 <- parameters[30]
	relSize <- parameters[31]
	rrp_ss <- parameters[32]
	b <- parameters[33]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf<-(1-cMutB*cMutE)
	Kh<-(KhDef+cMutB*cMutE_Kh)
	Cag0<-Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0<-Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag<-dCagDef*(1+BasuB*BasuEffectdCag)
	dCal<-dCalDef*(1+BasuB*BasuEffectdCal)
	p3<-p3Def*(1-BasuKIB) + p4*BasuKIB
	k1f_Ca<-k1f*(Cag/Cag0)
	k2f_Ca<-k2f*(Cag/Cag0)
	k5f_Ca<-k5f*(Cag/Cag0)
	pl<-kf*p3*Cal^c_/(Cal^c_+Kh^c_)
	ph<-kf*p4*Cal^c_/(Cal^c_+Kh^c_)
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	fjacp_ <- matrix(0.0,9,33)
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
	fjacp_[1,14] <- ((Cal^c_*log(Cal)*Vph*kf*p4)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vph*kf*p4)/(Kh^c_+Cal^c_)^2+(Cal^c_*log(Cal)*Vpl*kf*p3)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vpl*kf*p3)/(Kh^c_+Cal^c_)^2)/EPSC0
	fjacp_[4,14] <- ((Cal^c_*log(Cal)*Vph*kf*p4)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vph*kf*p4)/(Kh^c_+Cal^c_)^2+(Cal^c_*log(Cal)*Vpl*kf*p3)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vpl*kf*p3)/(Kh^c_+Cal^c_)^2)/(Vpl+Vph)
# column 15
# column 16
	fjacp_[1,16] <- (Cal^c_*Vph*kf)/(EPSC0*(Kh^c_+Cal^c_))
	fjacp_[4,16] <- (Cal^c_*Vph*kf)/((Kh^c_+Cal^c_)*(Vpl+Vph))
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
	fjacp_[3,29] <- -(Vpl+Vph)/RRP0^2
# column 30
	fjacp_[1,30] <- -((Cal^c_*Vph*kf*p4)/(Kh^c_+Cal^c_)+(Cal^c_*Vpl*kf*p3)/(Kh^c_+Cal^c_))/EPSC0^2
# column 31
# column 32
# column 33
	rownames(fjacp_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "k3f_lt_k4f", "p3_lt_p4", "p3_and_p4_are_probabilities", "cMutE_is_small")
	colnames(fjacp_) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "cMutE_Kh", "c_", "p3Def", "p4", "cMutE", "BasuEffectCag0", "BasuEffectCal0", "BasuEffectdCag", "BasuEffectdCal", "a", "rrp_ss_dr", "cMutB", "BasuB", "BasuKIB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(fjacp_)
}
# ode default parameters; can depend on constants, and time  of initialization
vesicularFusogenicity_default<-function(t=0.0)
{
	parameters <- vector(mode='numeric',len=33)
	parameters[1] <- 18.0011396041801
	parameters[2] <- 0.0359997927043357
	parameters[3] <- 12.0005182020427
	parameters[4] <- 0.0510035023959447
	parameters[5] <- 0.00270022528688824
	parameters[6] <- 0.00280027059501064
	parameters[7] <- 0.12998702373886
	parameters[8] <- 0.380014352941586
	parameters[9] <- 0.219988510904925
	parameters[10] <- 0.290001336905407
	parameters[11] <- 53.0029448835796
	parameters[12] <- 16.998085132035
	parameters[13] <- 29.9985318119079
	parameters[14] <- 3.6999853117286
	parameters[15] <- 0.0219988510904925
	parameters[16] <- 0.0359997927043357
	parameters[17] <- 0.500034534976978
	parameters[18] <- 1
	parameters[19] <- 1
	parameters[20] <- 1
	parameters[21] <- 1
	parameters[22] <- 0.1
	parameters[23] <- 100.995029412032
	parameters[24] <- 0
	parameters[25] <- 0
	parameters[26] <- 0
	parameters[27] <- 0.1
	parameters[28] <- 0.1
	parameters[29] <- 100
	parameters[30] <- 100
	parameters[31] <- 1
	parameters[32] <- 10000
	parameters[33] <- 0
	names(parameters) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "cMutE_Kh", "c_", "p3Def", "p4", "cMutE", "BasuEffectCag0", "BasuEffectCal0", "BasuEffectdCag", "BasuEffectdCal", "a", "rrp_ss_dr", "cMutB", "BasuB", "BasuKIB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(parameters);
}
# ode initial values
vesicularFusogenicity_init<-function(t=0.0, parameters=NA)
{
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k3f <- parameters[5]
	k4f <- parameters[6]
	k5f <- parameters[7]
	taug <- parameters[8]
	taul <- parameters[9]
	dCagDef <- parameters[10]
	dCalDef <- parameters[11]
	KhDef <- parameters[12]
	cMutE_Kh <- parameters[13]
	c_ <- parameters[14]
	p3Def <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuEffectCag0 <- parameters[18]
	BasuEffectCal0 <- parameters[19]
	BasuEffectdCag <- parameters[20]
	BasuEffectdCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	cMutB <- parameters[24]
	BasuB <- parameters[25]
	BasuKIB <- parameters[26]
	Cag0Def <- parameters[27]
	Cal0Def <- parameters[28]
	RRP0 <- parameters[29]
	EPSC0 <- parameters[30]
	relSize <- parameters[31]
	rrp_ss <- parameters[32]
	b <- parameters[33]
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
