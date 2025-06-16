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
	p3 <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuKIE <- parameters[18]
	BasuEffectCag0 <- parameters[19]
	BasuEffectCal0 <- parameters[20]
	BasuEffectdCag <- parameters[21]
	BasuEffectdCal <- parameters[22]
	a <- parameters[23]
	rrp_ss_dr <- parameters[24]
	cMutB <- parameters[25]
	BasuB <- parameters[26]
	BasuKIB <- parameters[27]
	Cag0Def <- parameters[28]
	Cal0Def <- parameters[29]
	RRP0 <- parameters[30]
	EPSC0 <- parameters[31]
	relSize <- parameters[32]
	rrp_ss <- parameters[33]
	b <- parameters[34]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf <- (1 - cMutB*cMutE + BasuKIB*BasuKIE)
	Kh <- (KhDef+cMutB*cMutE_Kh)
	Cag0 <- Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0 <- Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag <- dCagDef*(1+BasuB*BasuEffectdCag)
	dCal <- dCalDef*(1+BasuB*BasuEffectdCal)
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
	p3 <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuKIE <- parameters[18]
	BasuEffectCag0 <- parameters[19]
	BasuEffectCal0 <- parameters[20]
	BasuEffectdCag <- parameters[21]
	BasuEffectdCal <- parameters[22]
	a <- parameters[23]
	rrp_ss_dr <- parameters[24]
	cMutB <- parameters[25]
	BasuB <- parameters[26]
	BasuKIB <- parameters[27]
	Cag0Def <- parameters[28]
	Cal0Def <- parameters[29]
	RRP0 <- parameters[30]
	EPSC0 <- parameters[31]
	relSize <- parameters[32]
	rrp_ss <- parameters[33]
	b <- parameters[34]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf <- (1 - cMutB*cMutE + BasuKIB*BasuKIE)
	Kh <- (KhDef+cMutB*cMutE_Kh)
	Cag0 <- Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0 <- Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag <- dCagDef*(1+BasuB*BasuEffectdCag)
	dCal <- dCalDef*(1+BasuB*BasuEffectdCal)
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
	jac_[3,1] <- (Np*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def)-(Vdh*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jac_[4,1] <- (Np*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def)-(Vdl*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jac_[5,1] <- (Vdh*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jac_[6,1] <- (Vdl*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jac_[7,1] <- (Nu*k5f)/((BasuB*BasuEffectCag0+1)*Cag0Def)-(2*Np*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jac_[8,1] <- -(Nu*k5f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
# column 2
	jac_[2,2] <- -1/taul
# column 3
	jac_[3,3] <- (-(Cag*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def))-k1b
	jac_[5,3] <- (Cag*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jac_[7,3] <- k1b
# column 4
	jac_[4,4] <- (-(Cag*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def))-k1b
	jac_[6,4] <- (Cag*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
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
	jac_[3,7] <- (Cag*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jac_[4,7] <- (Cag*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jac_[7,7] <- -(2*Cag*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
# column 8
	jac_[7,8] <- (Cag*k5f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jac_[8,8] <- -(Cag*k5f)/((BasuB*BasuEffectCag0+1)*Cag0Def)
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
	p3 <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuKIE <- parameters[18]
	BasuEffectCag0 <- parameters[19]
	BasuEffectCal0 <- parameters[20]
	BasuEffectdCag <- parameters[21]
	BasuEffectdCal <- parameters[22]
	a <- parameters[23]
	rrp_ss_dr <- parameters[24]
	cMutB <- parameters[25]
	BasuB <- parameters[26]
	BasuKIB <- parameters[27]
	Cag0Def <- parameters[28]
	Cal0Def <- parameters[29]
	RRP0 <- parameters[30]
	EPSC0 <- parameters[31]
	relSize <- parameters[32]
	rrp_ss <- parameters[33]
	b <- parameters[34]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf<-(1 - cMutB*cMutE + BasuKIB*BasuKIE)
	Kh<-(KhDef+cMutB*cMutE_Kh)
	Cag0<-Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0<-Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag<-dCagDef*(1+BasuB*BasuEffectdCag)
	dCal<-dCalDef*(1+BasuB*BasuEffectdCal)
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
	jacp_ <- matrix(0.0,8,34)
# column 1
	jacp_[3,1] <- (Cag*Np)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[4,1] <- (Cag*Np)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[7,1] <- -(2*Cag*Np)/((BasuB*BasuEffectCag0+1)*Cag0Def)
# column 2
	jacp_[3,2] <- -Vdh
	jacp_[4,2] <- -Vdl
	jacp_[7,2] <- Vdl+Vdh
# column 3
	jacp_[3,3] <- -(Cag*Vdh)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[4,3] <- -(Cag*Vdl)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[5,3] <- (Cag*Vdh)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[6,3] <- (Cag*Vdl)/((BasuB*BasuEffectCag0+1)*Cag0Def)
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
	jacp_[7,7] <- (Cag*Nu)/((BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[8,7] <- -(Cag*Nu)/((BasuB*BasuEffectCag0+1)*Cag0Def)
# column 8
	jacp_[1,8] <- Cag/gsl_pow_2(taug)-((BasuB*BasuEffectCag0+1)*Cag0Def)/gsl_pow_2(taug)
# column 9
	jacp_[2,9] <- Cal/gsl_pow_2(taul)-((BasuB*BasuEffectCal0+1)*Cal0Def)/gsl_pow_2(taul)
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
	jacp_[1,19] <- (BasuB*Cag0Def)/taug
	jacp_[3,19] <- (BasuB*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuB*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[4,19] <- (BasuB*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuB*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[5,19] <- -(BasuB*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[6,19] <- -(BasuB*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[7,19] <- (2*BasuB*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuB*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[8,19] <- (BasuB*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
# column 20
	jacp_[2,20] <- (BasuB*Cal0Def)/taul
# column 21
# column 22
# column 23
# column 24
# column 25
# column 26
	jacp_[1,26] <- (BasuEffectCag0*Cag0Def)/taug
	jacp_[2,26] <- (BasuEffectCal0*Cal0Def)/taul
	jacp_[3,26] <- (BasuEffectCag0*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuEffectCag0*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[4,26] <- (BasuEffectCag0*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuEffectCag0*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[5,26] <- -(BasuEffectCag0*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[6,26] <- -(BasuEffectCag0*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[7,26] <- (2*BasuEffectCag0*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuEffectCag0*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
	jacp_[8,26] <- (BasuEffectCag0*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)
# column 27
# column 28
	jacp_[1,28] <- (BasuB*BasuEffectCag0+1)/taug
	jacp_[3,28] <- (Cag*Vdh*k2f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))-(Cag*Np*k1f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))
	jacp_[4,28] <- (Cag*Vdl*k2f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))-(Cag*Np*k1f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))
	jacp_[5,28] <- -(Cag*Vdh*k2f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))
	jacp_[6,28] <- -(Cag*Vdl*k2f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))
	jacp_[7,28] <- (2*Cag*Np*k1f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))-(Cag*Nu*k5f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))
	jacp_[8,28] <- (Cag*Nu*k5f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))
# column 29
	jacp_[2,29] <- (BasuB*BasuEffectCal0+1)/taul
# column 30
# column 31
# column 32
# column 33
# column 34
	rownames(jacp_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jacp_) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "cMutE_Kh", "c_", "p3", "p4", "cMutE", "BasuKIE", "BasuEffectCag0", "BasuEffectCal0", "BasuEffectdCag", "BasuEffectdCal", "a", "rrp_ss_dr", "cMutB", "BasuB", "BasuKIB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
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
	p3 <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuKIE <- parameters[18]
	BasuEffectCag0 <- parameters[19]
	BasuEffectCal0 <- parameters[20]
	BasuEffectdCag <- parameters[21]
	BasuEffectdCal <- parameters[22]
	a <- parameters[23]
	rrp_ss_dr <- parameters[24]
	cMutB <- parameters[25]
	BasuB <- parameters[26]
	BasuKIB <- parameters[27]
	Cag0Def <- parameters[28]
	Cal0Def <- parameters[29]
	RRP0 <- parameters[30]
	EPSC0 <- parameters[31]
	relSize <- parameters[32]
	rrp_ss <- parameters[33]
	b <- parameters[34]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf <- (1 - cMutB*cMutE + BasuKIB*BasuKIE)
	Kh <- (KhDef+cMutB*cMutE_Kh)
	Cag0 <- Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0 <- Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag <- dCagDef*(1+BasuB*BasuEffectdCag)
	dCal <- dCalDef*(1+BasuB*BasuEffectdCal)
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
	func_ <- vector(mode='numeric',len=8)
	func_[1] <- (ph*Vph+pl*Vpl)/EPSC0 # EPSC
	func_[2] <- Vph+Vpl # RRP
	func_[3] <- (Vph+Vpl)/RRP0 # RRP1
	func_[4] <- (ph*Vph+pl*Vpl)/(Vph+Vpl) # PvR
	func_[5] <- Vph+Vpl+Vdh+Vdl+Nu+Np # Ntot_rec
	func_[6] <- (p3<=1.0)*(p4<=1.0)*(p3>=0.0)*(p4>=0.0) # p3_and_p4_are_probabilities
	func_[7] <- (pl<=1.0)*(ph<=1.0)*(pl>=0.0)*(ph>=0.0) # pl_and_ph_are_probabilities
	func_[8] <- cMutE<0.9 # cMutE_is_small
	names(func_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "p3_and_p4_are_probabilities", "pl_and_ph_are_probabilities", "cMutE_is_small")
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
	p3 <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuKIE <- parameters[18]
	BasuEffectCag0 <- parameters[19]
	BasuEffectCal0 <- parameters[20]
	BasuEffectdCag <- parameters[21]
	BasuEffectdCal <- parameters[22]
	a <- parameters[23]
	rrp_ss_dr <- parameters[24]
	cMutB <- parameters[25]
	BasuB <- parameters[26]
	BasuKIB <- parameters[27]
	Cag0Def <- parameters[28]
	Cal0Def <- parameters[29]
	RRP0 <- parameters[30]
	EPSC0 <- parameters[31]
	relSize <- parameters[32]
	rrp_ss <- parameters[33]
	b <- parameters[34]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf<-(1 - cMutB*cMutE + BasuKIB*BasuKIE)
	Kh<-(KhDef+cMutB*cMutE_Kh)
	Cag0<-Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0<-Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag<-dCagDef*(1+BasuB*BasuEffectdCag)
	dCal<-dCalDef*(1+BasuB*BasuEffectdCal)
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
	fjac_ <- matrix(0.0,8,8)
# column 1
# column 2
	fjac_[1,2] <- ((pow(Cal, c_-1)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, 2*c_-1)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_-1)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, 2*c_-1)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjac_[4,2] <- ((pow(Cal, c_-1)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, 2*c_-1)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_-1)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, 2*c_-1)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 3
	fjac_[5,3] <- 1
# column 4
	fjac_[5,4] <- 1
# column 5
	fjac_[1,5] <- (pow(Cal, c_)*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(EPSC0*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))
	fjac_[2,5] <- 1
	fjac_[3,5] <- 1/RRP0
	fjac_[4,5] <- (pow(Cal, c_)*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/((Vpl+Vph)*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-((pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/gsl_pow_2(Vpl+Vph)
	fjac_[5,5] <- 1
# column 6
	fjac_[1,6] <- (pow(Cal, c_)*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(EPSC0*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))
	fjac_[2,6] <- 1
	fjac_[3,6] <- 1/RRP0
	fjac_[4,6] <- (pow(Cal, c_)*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/((Vpl+Vph)*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-((pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/gsl_pow_2(Vpl+Vph)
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
	p3 <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuKIE <- parameters[18]
	BasuEffectCag0 <- parameters[19]
	BasuEffectCal0 <- parameters[20]
	BasuEffectdCag <- parameters[21]
	BasuEffectdCal <- parameters[22]
	a <- parameters[23]
	rrp_ss_dr <- parameters[24]
	cMutB <- parameters[25]
	BasuB <- parameters[26]
	BasuKIB <- parameters[27]
	Cag0Def <- parameters[28]
	Cal0Def <- parameters[29]
	RRP0 <- parameters[30]
	EPSC0 <- parameters[31]
	relSize <- parameters[32]
	rrp_ss <- parameters[33]
	b <- parameters[34]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kf<-(1 - cMutB*cMutE + BasuKIB*BasuKIE)
	Kh<-(KhDef+cMutB*cMutE_Kh)
	Cag0<-Cag0Def*(1+BasuB*BasuEffectCag0)
	Cal0<-Cal0Def*(1+BasuB*BasuEffectCal0)
	dCag<-dCagDef*(1+BasuB*BasuEffectdCag)
	dCal<-dCalDef*(1+BasuB*BasuEffectdCal)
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
	fjacp_ <- matrix(0.0,8,34)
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
	fjacp_[1,12] <- ((-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,12] <- ((-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 13
	fjacp_[1,13] <- ((-(pow(Cal, c_)*Vph*cMutB*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*cMutB*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,13] <- ((-(pow(Cal, c_)*Vph*cMutB*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*cMutB*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 14
	fjacp_[1,14] <- ((pow(Cal, c_)*log(Cal)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*(pow(cMutB*cMutE_Kh+KhDef, c_)*log(cMutB*cMutE_Kh+KhDef)+pow(Cal, c_)*log(Cal))*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*log(Cal)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*(pow(cMutB*cMutE_Kh+KhDef, c_)*log(cMutB*cMutE_Kh+KhDef)+pow(Cal, c_)*log(Cal))*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,14] <- ((pow(Cal, c_)*log(Cal)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*(pow(cMutB*cMutE_Kh+KhDef, c_)*log(cMutB*cMutE_Kh+KhDef)+pow(Cal, c_)*log(Cal))*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*log(Cal)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*(pow(cMutB*cMutE_Kh+KhDef, c_)*log(cMutB*cMutE_Kh+KhDef)+pow(Cal, c_)*log(Cal))*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 15
	fjacp_[1,15] <- (pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1))/(EPSC0*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))
	fjacp_[4,15] <- (pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1))/((Vpl+Vph)*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))
# column 16
	fjacp_[1,16] <- (pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1))/(EPSC0*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))
	fjacp_[4,16] <- (pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1))/((Vpl+Vph)*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))
# column 17
	fjacp_[1,17] <- ((-(pow(Cal, c_)*Vph*cMutB*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*cMutB*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,17] <- ((-(pow(Cal, c_)*Vph*cMutB*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*cMutB*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 18
	fjacp_[1,18] <- ((BasuKIB*pow(Cal, c_)*Vph*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(BasuKIB*pow(Cal, c_)*Vpl*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,18] <- ((BasuKIB*pow(Cal, c_)*Vph*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(BasuKIB*pow(Cal, c_)*Vpl*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 19
# column 20
# column 21
# column 22
# column 23
# column 24
# column 25
	fjacp_[1,25] <- ((-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*cMutE_Kh*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vph*cMutE*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*cMutE_Kh*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*cMutE*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,25] <- ((-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*cMutE_Kh*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vph*cMutE*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*cMutE_Kh*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*cMutE*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 26
# column 27
	fjacp_[1,27] <- ((BasuKIE*pow(Cal, c_)*Vph*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(BasuKIE*pow(Cal, c_)*Vpl*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,27] <- ((BasuKIE*pow(Cal, c_)*Vph*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(BasuKIE*pow(Cal, c_)*Vpl*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 28
# column 29
# column 30
	fjacp_[3,30] <- -(Vpl+Vph)/gsl_pow_2(RRP0)
# column 31
	fjacp_[1,31] <- -((pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/gsl_pow_2(EPSC0)
# column 32
# column 33
# column 34
	rownames(fjacp_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "p3_and_p4_are_probabilities", "pl_and_ph_are_probabilities", "cMutE_is_small")
	colnames(fjacp_) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "cMutE_Kh", "c_", "p3", "p4", "cMutE", "BasuKIE", "BasuEffectCag0", "BasuEffectCal0", "BasuEffectdCag", "BasuEffectdCal", "a", "rrp_ss_dr", "cMutB", "BasuB", "BasuKIB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(fjacp_)
}
# ode default parameters; can depend on constants, and time  of initialization
vesicularFusogenicity_default<-function(t=0.0)
{
	parameters <- vector(mode='numeric',len=34)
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
	parameters[22] <- 1
	parameters[23] <- 0.1
	parameters[24] <- 1009.95029412032
	parameters[25] <- 0
	parameters[26] <- 0
	parameters[27] <- 0
	parameters[28] <- 0.1
	parameters[29] <- 0.1
	parameters[30] <- 100
	parameters[31] <- 100
	parameters[32] <- 1
	parameters[33] <- 10000
	parameters[34] <- 0
	names(parameters) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "cMutE_Kh", "c_", "p3", "p4", "cMutE", "BasuKIE", "BasuEffectCag0", "BasuEffectCal0", "BasuEffectdCag", "BasuEffectdCal", "a", "rrp_ss_dr", "cMutB", "BasuB", "BasuKIB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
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
	p3 <- parameters[15]
	p4 <- parameters[16]
	cMutE <- parameters[17]
	BasuKIE <- parameters[18]
	BasuEffectCag0 <- parameters[19]
	BasuEffectCal0 <- parameters[20]
	BasuEffectdCag <- parameters[21]
	BasuEffectdCal <- parameters[22]
	a <- parameters[23]
	rrp_ss_dr <- parameters[24]
	cMutB <- parameters[25]
	BasuB <- parameters[26]
	BasuKIB <- parameters[27]
	Cag0Def <- parameters[28]
	Cal0Def <- parameters[29]
	RRP0 <- parameters[30]
	EPSC0 <- parameters[31]
	relSize <- parameters[32]
	rrp_ss <- parameters[33]
	b <- parameters[34]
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
