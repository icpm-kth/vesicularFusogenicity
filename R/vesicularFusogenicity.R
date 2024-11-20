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
	f_[1] <- Cag	+ReactionFlux1
	f_[2] <- Cal	+ReactionFlux2
	f_[3] <- Vdh	+ReactionFlux3-ReactionFlux4
	f_[4] <- Vdl	+ReactionFlux7-ReactionFlux8
	f_[5] <- Vph	+ReactionFlux4-ReactionFlux5
	f_[6] <- Vpl	+ReactionFlux8-ReactionFlux9
	f_[7] <- Np	-ReactionFlux3+ReactionFlux6-ReactionFlux7
	f_[8] <- Nu	+ReactionFlux5-ReactionFlux6+ReactionFlux9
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
	jac_ <- matrix(NA,8,8)
# column 1
	jac_[1,1] <- -1/taug
	jac_[2,1] <- 0
	jac_[3,1] <- 0
	jac_[4,1] <- 0
	jac_[5,1] <- 0
	jac_[6,1] <- 0
	jac_[7,1] <- 0
	jac_[8,1] <- 0
# column 2
	jac_[1,2] <- 0
	jac_[2,2] <- -1/taul
	jac_[3,2] <- 0
	jac_[4,2] <- 0
	jac_[5,2] <- 0
	jac_[6,2] <- 0
	jac_[7,2] <- 0
	jac_[8,2] <- 0
# column 3
	jac_[1,3] <- 0
	jac_[2,3] <- 0
	jac_[3,3] <- (-k2f_Ca)-k1b
	jac_[4,3] <- 0
	jac_[5,3] <- k2f_Ca
	jac_[6,3] <- 0
	jac_[7,3] <- k1b
	jac_[8,3] <- 0
# column 4
	jac_[1,4] <- 0
	jac_[2,4] <- 0
	jac_[3,4] <- 0
	jac_[4,4] <- (-k2f_Ca)-k1b
	jac_[5,4] <- 0
	jac_[6,4] <- k2f_Ca
	jac_[7,4] <- k1b
	jac_[8,4] <- 0
# column 5
	jac_[1,5] <- 0
	jac_[2,5] <- 0
	jac_[3,5] <- k2b
	jac_[4,5] <- 0
	jac_[5,5] <- (-k4f)-k2b
	jac_[6,5] <- 0
	jac_[7,5] <- 0
	jac_[8,5] <- k4f
# column 6
	jac_[1,6] <- 0
	jac_[2,6] <- 0
	jac_[3,6] <- 0
	jac_[4,6] <- k2b
	jac_[5,6] <- 0
	jac_[6,6] <- (-k3f)-k2b
	jac_[7,6] <- 0
	jac_[8,6] <- k3f
# column 7
	jac_[1,7] <- 0
	jac_[2,7] <- 0
	jac_[3,7] <- k1f_Ca
	jac_[4,7] <- k1f_Ca
	jac_[5,7] <- 0
	jac_[6,7] <- 0
	jac_[7,7] <- -2*k1f_Ca
	jac_[8,7] <- 0
# column 8
	jac_[1,8] <- 0
	jac_[2,8] <- 0
	jac_[3,8] <- 0
	jac_[4,8] <- 0
	jac_[5,8] <- 0
	jac_[6,8] <- 0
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
	jacp_ <- matrix(NA,8,33)
# column 1
	jacp_[1,1] <- 0
	jacp_[2,1] <- 0
	jacp_[3,1] <- 0
	jacp_[4,1] <- 0
	jacp_[5,1] <- 0
	jacp_[6,1] <- 0
	jacp_[7,1] <- 0
	jacp_[8,1] <- 0
# column 2
	jacp_[1,2] <- 0
	jacp_[2,2] <- 0
	jacp_[3,2] <- -Vdh
	jacp_[4,2] <- -Vdl
	jacp_[5,2] <- 0
	jacp_[6,2] <- 0
	jacp_[7,2] <- Vdl+Vdh
	jacp_[8,2] <- 0
# column 3
	jacp_[1,3] <- 0
	jacp_[2,3] <- 0
	jacp_[3,3] <- 0
	jacp_[4,3] <- 0
	jacp_[5,3] <- 0
	jacp_[6,3] <- 0
	jacp_[7,3] <- 0
	jacp_[8,3] <- 0
# column 4
	jacp_[1,4] <- 0
	jacp_[2,4] <- 0
	jacp_[3,4] <- Vph
	jacp_[4,4] <- Vpl
	jacp_[5,4] <- -Vph
	jacp_[6,4] <- -Vpl
	jacp_[7,4] <- 0
	jacp_[8,4] <- 0
# column 5
	jacp_[1,5] <- 0
	jacp_[2,5] <- 0
	jacp_[3,5] <- 0
	jacp_[4,5] <- 0
	jacp_[5,5] <- 0
	jacp_[6,5] <- -Vpl
	jacp_[7,5] <- 0
	jacp_[8,5] <- Vpl
# column 6
	jacp_[1,6] <- 0
	jacp_[2,6] <- 0
	jacp_[3,6] <- 0
	jacp_[4,6] <- 0
	jacp_[5,6] <- -Vph
	jacp_[6,6] <- 0
	jacp_[7,6] <- 0
	jacp_[8,6] <- Vph
# column 7
	jacp_[1,7] <- 0
	jacp_[2,7] <- 0
	jacp_[3,7] <- 0
	jacp_[4,7] <- 0
	jacp_[5,7] <- 0
	jacp_[6,7] <- 0
	jacp_[7,7] <- 0
	jacp_[8,7] <- 0
# column 8
	jacp_[1,8] <- Cag/taug^2-Cag0/taug^2
	jacp_[2,8] <- 0
	jacp_[3,8] <- 0
	jacp_[4,8] <- 0
	jacp_[5,8] <- 0
	jacp_[6,8] <- 0
	jacp_[7,8] <- 0
	jacp_[8,8] <- 0
# column 9
	jacp_[1,9] <- 0
	jacp_[2,9] <- Cal/taul^2-Cal0/taul^2
	jacp_[3,9] <- 0
	jacp_[4,9] <- 0
	jacp_[5,9] <- 0
	jacp_[6,9] <- 0
	jacp_[7,9] <- 0
	jacp_[8,9] <- 0
# column 10
	jacp_[1,10] <- 0
	jacp_[2,10] <- 0
	jacp_[3,10] <- 0
	jacp_[4,10] <- 0
	jacp_[5,10] <- 0
	jacp_[6,10] <- 0
	jacp_[7,10] <- 0
	jacp_[8,10] <- 0
# column 11
	jacp_[1,11] <- 0
	jacp_[2,11] <- 0
	jacp_[3,11] <- 0
	jacp_[4,11] <- 0
	jacp_[5,11] <- 0
	jacp_[6,11] <- 0
	jacp_[7,11] <- 0
	jacp_[8,11] <- 0
# column 12
	jacp_[1,12] <- 0
	jacp_[2,12] <- 0
	jacp_[3,12] <- 0
	jacp_[4,12] <- 0
	jacp_[5,12] <- 0
	jacp_[6,12] <- 0
	jacp_[7,12] <- 0
	jacp_[8,12] <- 0
# column 13
	jacp_[1,13] <- 0
	jacp_[2,13] <- 0
	jacp_[3,13] <- 0
	jacp_[4,13] <- 0
	jacp_[5,13] <- 0
	jacp_[6,13] <- 0
	jacp_[7,13] <- 0
	jacp_[8,13] <- 0
# column 14
	jacp_[1,14] <- 0
	jacp_[2,14] <- 0
	jacp_[3,14] <- 0
	jacp_[4,14] <- 0
	jacp_[5,14] <- 0
	jacp_[6,14] <- 0
	jacp_[7,14] <- 0
	jacp_[8,14] <- 0
# column 15
	jacp_[1,15] <- 0
	jacp_[2,15] <- 0
	jacp_[3,15] <- 0
	jacp_[4,15] <- 0
	jacp_[5,15] <- 0
	jacp_[6,15] <- 0
	jacp_[7,15] <- 0
	jacp_[8,15] <- 0
# column 16
	jacp_[1,16] <- 0
	jacp_[2,16] <- 0
	jacp_[3,16] <- 0
	jacp_[4,16] <- 0
	jacp_[5,16] <- 0
	jacp_[6,16] <- 0
	jacp_[7,16] <- 0
	jacp_[8,16] <- 0
# column 17
	jacp_[1,17] <- 0
	jacp_[2,17] <- 0
	jacp_[3,17] <- 0
	jacp_[4,17] <- 0
	jacp_[5,17] <- 0
	jacp_[6,17] <- 0
	jacp_[7,17] <- 0
	jacp_[8,17] <- 0
# column 18
	jacp_[1,18] <- 0
	jacp_[2,18] <- 0
	jacp_[3,18] <- 0
	jacp_[4,18] <- 0
	jacp_[5,18] <- 0
	jacp_[6,18] <- 0
	jacp_[7,18] <- 0
	jacp_[8,18] <- 0
# column 19
	jacp_[1,19] <- 0
	jacp_[2,19] <- 0
	jacp_[3,19] <- 0
	jacp_[4,19] <- 0
	jacp_[5,19] <- 0
	jacp_[6,19] <- 0
	jacp_[7,19] <- 0
	jacp_[8,19] <- 0
# column 20
	jacp_[1,20] <- 0
	jacp_[2,20] <- 0
	jacp_[3,20] <- 0
	jacp_[4,20] <- 0
	jacp_[5,20] <- 0
	jacp_[6,20] <- 0
	jacp_[7,20] <- 0
	jacp_[8,20] <- 0
# column 21
	jacp_[1,21] <- 0
	jacp_[2,21] <- 0
	jacp_[3,21] <- 0
	jacp_[4,21] <- 0
	jacp_[5,21] <- 0
	jacp_[6,21] <- 0
	jacp_[7,21] <- 0
	jacp_[8,21] <- 0
# column 22
	jacp_[1,22] <- 0
	jacp_[2,22] <- 0
	jacp_[3,22] <- 0
	jacp_[4,22] <- 0
	jacp_[5,22] <- 0
	jacp_[6,22] <- 0
	jacp_[7,22] <- 0
	jacp_[8,22] <- 0
# column 23
	jacp_[1,23] <- 0
	jacp_[2,23] <- 0
	jacp_[3,23] <- 0
	jacp_[4,23] <- 0
	jacp_[5,23] <- 0
	jacp_[6,23] <- 0
	jacp_[7,23] <- 0
	jacp_[8,23] <- 0
# column 24
	jacp_[1,24] <- 0
	jacp_[2,24] <- 0
	jacp_[3,24] <- 0
	jacp_[4,24] <- 0
	jacp_[5,24] <- 0
	jacp_[6,24] <- 0
	jacp_[7,24] <- 0
	jacp_[8,24] <- 0
# column 25
	jacp_[1,25] <- 0
	jacp_[2,25] <- 0
	jacp_[3,25] <- 0
	jacp_[4,25] <- 0
	jacp_[5,25] <- 0
	jacp_[6,25] <- 0
	jacp_[7,25] <- 0
	jacp_[8,25] <- 0
# column 26
	jacp_[1,26] <- 0
	jacp_[2,26] <- 0
	jacp_[3,26] <- 0
	jacp_[4,26] <- 0
	jacp_[5,26] <- 0
	jacp_[6,26] <- 0
	jacp_[7,26] <- 0
	jacp_[8,26] <- 0
# column 27
	jacp_[1,27] <- 0
	jacp_[2,27] <- 0
	jacp_[3,27] <- 0
	jacp_[4,27] <- 0
	jacp_[5,27] <- 0
	jacp_[6,27] <- 0
	jacp_[7,27] <- 0
	jacp_[8,27] <- 0
# column 28
	jacp_[1,28] <- 0
	jacp_[2,28] <- 0
	jacp_[3,28] <- 0
	jacp_[4,28] <- 0
	jacp_[5,28] <- 0
	jacp_[6,28] <- 0
	jacp_[7,28] <- 0
	jacp_[8,28] <- 0
# column 29
	jacp_[1,29] <- 0
	jacp_[2,29] <- 0
	jacp_[3,29] <- 0
	jacp_[4,29] <- 0
	jacp_[5,29] <- 0
	jacp_[6,29] <- 0
	jacp_[7,29] <- 0
	jacp_[8,29] <- 0
# column 30
	jacp_[1,30] <- 0
	jacp_[2,30] <- 0
	jacp_[3,30] <- 0
	jacp_[4,30] <- 0
	jacp_[5,30] <- 0
	jacp_[6,30] <- 0
	jacp_[7,30] <- 0
	jacp_[8,30] <- 0
# column 31
	jacp_[1,31] <- 0
	jacp_[2,31] <- 0
	jacp_[3,31] <- 0
	jacp_[4,31] <- 0
	jacp_[5,31] <- 0
	jacp_[6,31] <- 0
	jacp_[7,31] <- 0
	jacp_[8,31] <- 0
# column 32
	jacp_[1,32] <- 0
	jacp_[2,32] <- 0
	jacp_[3,32] <- 0
	jacp_[4,32] <- 0
	jacp_[5,32] <- 0
	jacp_[6,32] <- 0
	jacp_[7,32] <- 0
	jacp_[8,32] <- 0
# column 33
	jacp_[1,33] <- 0
	jacp_[2,33] <- 0
	jacp_[3,33] <- 0
	jacp_[4,33] <- 0
	jacp_[5,33] <- 0
	jacp_[6,33] <- 0
	jacp_[7,33] <- 0
	jacp_[8,33] <- 0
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
	fjac_ <- matrix(NA,9,8)
# column 1
	fjac_[1,1] <- 0
	fjac_[2,1] <- 0
	fjac_[3,1] <- 0
	fjac_[4,1] <- 0
	fjac_[5,1] <- 0
	fjac_[6,1] <- 0
	fjac_[7,1] <- 0
	fjac_[8,1] <- 0
	fjac_[9,1] <- 0
# column 2
	fjac_[1,2] <- ((Cal^(c_-1)*Vph*c_*kf*p4)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vph*c_*kf*p4)/(Kh^c_+Cal^c_)^2+(Cal^(c_-1)*Vpl*c_*kf*p3)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vpl*c_*kf*p3)/(Kh^c_+Cal^c_)^2)/EPSC0
	fjac_[2,2] <- 0
	fjac_[3,2] <- 0
	fjac_[4,2] <- ((Cal^(c_-1)*Vph*c_*kf*p4)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vph*c_*kf*p4)/(Kh^c_+Cal^c_)^2+(Cal^(c_-1)*Vpl*c_*kf*p3)/(Kh^c_+Cal^c_)-(Cal^(2*c_-1)*Vpl*c_*kf*p3)/(Kh^c_+Cal^c_)^2)/(Vpl+Vph)
	fjac_[5,2] <- 0
	fjac_[6,2] <- 0
	fjac_[7,2] <- 0
	fjac_[8,2] <- 0
	fjac_[9,2] <- 0
# column 3
	fjac_[1,3] <- 0
	fjac_[2,3] <- 0
	fjac_[3,3] <- 0
	fjac_[4,3] <- 0
	fjac_[5,3] <- 1
	fjac_[6,3] <- 0
	fjac_[7,3] <- 0
	fjac_[8,3] <- 0
	fjac_[9,3] <- 0
# column 4
	fjac_[1,4] <- 0
	fjac_[2,4] <- 0
	fjac_[3,4] <- 0
	fjac_[4,4] <- 0
	fjac_[5,4] <- 1
	fjac_[6,4] <- 0
	fjac_[7,4] <- 0
	fjac_[8,4] <- 0
	fjac_[9,4] <- 0
# column 5
	fjac_[1,5] <- (Cal^c_*kf*p4)/(EPSC0*(Kh^c_+Cal^c_))
	fjac_[2,5] <- 1
	fjac_[3,5] <- 1/RRP0
	fjac_[4,5] <- (Cal^c_*kf*p4)/((Kh^c_+Cal^c_)*(Vpl+Vph))-((Cal^c_*Vph*kf*p4)/(Kh^c_+Cal^c_)+(Cal^c_*Vpl*kf*p3)/(Kh^c_+Cal^c_))/(Vpl+Vph)^2
	fjac_[5,5] <- 1
	fjac_[6,5] <- 0
	fjac_[7,5] <- 0
	fjac_[8,5] <- 0
	fjac_[9,5] <- 0
# column 6
	fjac_[1,6] <- (Cal^c_*kf*p3)/(EPSC0*(Kh^c_+Cal^c_))
	fjac_[2,6] <- 1
	fjac_[3,6] <- 1/RRP0
	fjac_[4,6] <- (Cal^c_*kf*p3)/((Kh^c_+Cal^c_)*(Vpl+Vph))-((Cal^c_*Vph*kf*p4)/(Kh^c_+Cal^c_)+(Cal^c_*Vpl*kf*p3)/(Kh^c_+Cal^c_))/(Vpl+Vph)^2
	fjac_[5,6] <- 1
	fjac_[6,6] <- 0
	fjac_[7,6] <- 0
	fjac_[8,6] <- 0
	fjac_[9,6] <- 0
# column 7
	fjac_[1,7] <- 0
	fjac_[2,7] <- 0
	fjac_[3,7] <- 0
	fjac_[4,7] <- 0
	fjac_[5,7] <- 1
	fjac_[6,7] <- 0
	fjac_[7,7] <- 0
	fjac_[8,7] <- 0
	fjac_[9,7] <- 0
# column 8
	fjac_[1,8] <- 0
	fjac_[2,8] <- 0
	fjac_[3,8] <- 0
	fjac_[4,8] <- 0
	fjac_[5,8] <- 1
	fjac_[6,8] <- 0
	fjac_[7,8] <- 0
	fjac_[8,8] <- 0
	fjac_[9,8] <- 0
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
	fjacp_ <- matrix(NA,9,33)
# column 1
	fjacp_[1,1] <- 0
	fjacp_[2,1] <- 0
	fjacp_[3,1] <- 0
	fjacp_[4,1] <- 0
	fjacp_[5,1] <- 0
	fjacp_[6,1] <- 0
	fjacp_[7,1] <- 0
	fjacp_[8,1] <- 0
	fjacp_[9,1] <- 0
# column 2
	fjacp_[1,2] <- 0
	fjacp_[2,2] <- 0
	fjacp_[3,2] <- 0
	fjacp_[4,2] <- 0
	fjacp_[5,2] <- 0
	fjacp_[6,2] <- 0
	fjacp_[7,2] <- 0
	fjacp_[8,2] <- 0
	fjacp_[9,2] <- 0
# column 3
	fjacp_[1,3] <- 0
	fjacp_[2,3] <- 0
	fjacp_[3,3] <- 0
	fjacp_[4,3] <- 0
	fjacp_[5,3] <- 0
	fjacp_[6,3] <- 0
	fjacp_[7,3] <- 0
	fjacp_[8,3] <- 0
	fjacp_[9,3] <- 0
# column 4
	fjacp_[1,4] <- 0
	fjacp_[2,4] <- 0
	fjacp_[3,4] <- 0
	fjacp_[4,4] <- 0
	fjacp_[5,4] <- 0
	fjacp_[6,4] <- 0
	fjacp_[7,4] <- 0
	fjacp_[8,4] <- 0
	fjacp_[9,4] <- 0
# column 5
	fjacp_[1,5] <- 0
	fjacp_[2,5] <- 0
	fjacp_[3,5] <- 0
	fjacp_[4,5] <- 0
	fjacp_[5,5] <- 0
	fjacp_[6,5] <- 0
	fjacp_[7,5] <- 0
	fjacp_[8,5] <- 0
	fjacp_[9,5] <- 0
# column 6
	fjacp_[1,6] <- 0
	fjacp_[2,6] <- 0
	fjacp_[3,6] <- 0
	fjacp_[4,6] <- 0
	fjacp_[5,6] <- 0
	fjacp_[6,6] <- 0
	fjacp_[7,6] <- 0
	fjacp_[8,6] <- 0
	fjacp_[9,6] <- 0
# column 7
	fjacp_[1,7] <- 0
	fjacp_[2,7] <- 0
	fjacp_[3,7] <- 0
	fjacp_[4,7] <- 0
	fjacp_[5,7] <- 0
	fjacp_[6,7] <- 0
	fjacp_[7,7] <- 0
	fjacp_[8,7] <- 0
	fjacp_[9,7] <- 0
# column 8
	fjacp_[1,8] <- 0
	fjacp_[2,8] <- 0
	fjacp_[3,8] <- 0
	fjacp_[4,8] <- 0
	fjacp_[5,8] <- 0
	fjacp_[6,8] <- 0
	fjacp_[7,8] <- 0
	fjacp_[8,8] <- 0
	fjacp_[9,8] <- 0
# column 9
	fjacp_[1,9] <- 0
	fjacp_[2,9] <- 0
	fjacp_[3,9] <- 0
	fjacp_[4,9] <- 0
	fjacp_[5,9] <- 0
	fjacp_[6,9] <- 0
	fjacp_[7,9] <- 0
	fjacp_[8,9] <- 0
	fjacp_[9,9] <- 0
# column 10
	fjacp_[1,10] <- 0
	fjacp_[2,10] <- 0
	fjacp_[3,10] <- 0
	fjacp_[4,10] <- 0
	fjacp_[5,10] <- 0
	fjacp_[6,10] <- 0
	fjacp_[7,10] <- 0
	fjacp_[8,10] <- 0
	fjacp_[9,10] <- 0
# column 11
	fjacp_[1,11] <- 0
	fjacp_[2,11] <- 0
	fjacp_[3,11] <- 0
	fjacp_[4,11] <- 0
	fjacp_[5,11] <- 0
	fjacp_[6,11] <- 0
	fjacp_[7,11] <- 0
	fjacp_[8,11] <- 0
	fjacp_[9,11] <- 0
# column 12
	fjacp_[1,12] <- 0
	fjacp_[2,12] <- 0
	fjacp_[3,12] <- 0
	fjacp_[4,12] <- 0
	fjacp_[5,12] <- 0
	fjacp_[6,12] <- 0
	fjacp_[7,12] <- 0
	fjacp_[8,12] <- 0
	fjacp_[9,12] <- 0
# column 13
	fjacp_[1,13] <- 0
	fjacp_[2,13] <- 0
	fjacp_[3,13] <- 0
	fjacp_[4,13] <- 0
	fjacp_[5,13] <- 0
	fjacp_[6,13] <- 0
	fjacp_[7,13] <- 0
	fjacp_[8,13] <- 0
	fjacp_[9,13] <- 0
# column 14
	fjacp_[1,14] <- ((Cal^c_*log(Cal)*Vph*kf*p4)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vph*kf*p4)/(Kh^c_+Cal^c_)^2+(Cal^c_*log(Cal)*Vpl*kf*p3)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vpl*kf*p3)/(Kh^c_+Cal^c_)^2)/EPSC0
	fjacp_[2,14] <- 0
	fjacp_[3,14] <- 0
	fjacp_[4,14] <- ((Cal^c_*log(Cal)*Vph*kf*p4)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vph*kf*p4)/(Kh^c_+Cal^c_)^2+(Cal^c_*log(Cal)*Vpl*kf*p3)/(Kh^c_+Cal^c_)-(Cal^c_*(Kh^c_*log(Kh)+Cal^c_*log(Cal))*Vpl*kf*p3)/(Kh^c_+Cal^c_)^2)/(Vpl+Vph)
	fjacp_[5,14] <- 0
	fjacp_[6,14] <- 0
	fjacp_[7,14] <- 0
	fjacp_[8,14] <- 0
	fjacp_[9,14] <- 0
# column 15
	fjacp_[1,15] <- 0
	fjacp_[2,15] <- 0
	fjacp_[3,15] <- 0
	fjacp_[4,15] <- 0
	fjacp_[5,15] <- 0
	fjacp_[6,15] <- 0
	fjacp_[7,15] <- 0
	fjacp_[8,15] <- 0
	fjacp_[9,15] <- 0
# column 16
	fjacp_[1,16] <- (Cal^c_*Vph*kf)/(EPSC0*(Kh^c_+Cal^c_))
	fjacp_[2,16] <- 0
	fjacp_[3,16] <- 0
	fjacp_[4,16] <- (Cal^c_*Vph*kf)/((Kh^c_+Cal^c_)*(Vpl+Vph))
	fjacp_[5,16] <- 0
	fjacp_[6,16] <- 0
	fjacp_[7,16] <- 0
	fjacp_[8,16] <- 0
	fjacp_[9,16] <- 0
# column 17
	fjacp_[1,17] <- 0
	fjacp_[2,17] <- 0
	fjacp_[3,17] <- 0
	fjacp_[4,17] <- 0
	fjacp_[5,17] <- 0
	fjacp_[6,17] <- 0
	fjacp_[7,17] <- 0
	fjacp_[8,17] <- 0
	fjacp_[9,17] <- 0
# column 18
	fjacp_[1,18] <- 0
	fjacp_[2,18] <- 0
	fjacp_[3,18] <- 0
	fjacp_[4,18] <- 0
	fjacp_[5,18] <- 0
	fjacp_[6,18] <- 0
	fjacp_[7,18] <- 0
	fjacp_[8,18] <- 0
	fjacp_[9,18] <- 0
# column 19
	fjacp_[1,19] <- 0
	fjacp_[2,19] <- 0
	fjacp_[3,19] <- 0
	fjacp_[4,19] <- 0
	fjacp_[5,19] <- 0
	fjacp_[6,19] <- 0
	fjacp_[7,19] <- 0
	fjacp_[8,19] <- 0
	fjacp_[9,19] <- 0
# column 20
	fjacp_[1,20] <- 0
	fjacp_[2,20] <- 0
	fjacp_[3,20] <- 0
	fjacp_[4,20] <- 0
	fjacp_[5,20] <- 0
	fjacp_[6,20] <- 0
	fjacp_[7,20] <- 0
	fjacp_[8,20] <- 0
	fjacp_[9,20] <- 0
# column 21
	fjacp_[1,21] <- 0
	fjacp_[2,21] <- 0
	fjacp_[3,21] <- 0
	fjacp_[4,21] <- 0
	fjacp_[5,21] <- 0
	fjacp_[6,21] <- 0
	fjacp_[7,21] <- 0
	fjacp_[8,21] <- 0
	fjacp_[9,21] <- 0
# column 22
	fjacp_[1,22] <- 0
	fjacp_[2,22] <- 0
	fjacp_[3,22] <- 0
	fjacp_[4,22] <- 0
	fjacp_[5,22] <- 0
	fjacp_[6,22] <- 0
	fjacp_[7,22] <- 0
	fjacp_[8,22] <- 0
	fjacp_[9,22] <- 0
# column 23
	fjacp_[1,23] <- 0
	fjacp_[2,23] <- 0
	fjacp_[3,23] <- 0
	fjacp_[4,23] <- 0
	fjacp_[5,23] <- 0
	fjacp_[6,23] <- 0
	fjacp_[7,23] <- 0
	fjacp_[8,23] <- 0
	fjacp_[9,23] <- 0
# column 24
	fjacp_[1,24] <- 0
	fjacp_[2,24] <- 0
	fjacp_[3,24] <- 0
	fjacp_[4,24] <- 0
	fjacp_[5,24] <- 0
	fjacp_[6,24] <- 0
	fjacp_[7,24] <- 0
	fjacp_[8,24] <- 0
	fjacp_[9,24] <- 0
# column 25
	fjacp_[1,25] <- 0
	fjacp_[2,25] <- 0
	fjacp_[3,25] <- 0
	fjacp_[4,25] <- 0
	fjacp_[5,25] <- 0
	fjacp_[6,25] <- 0
	fjacp_[7,25] <- 0
	fjacp_[8,25] <- 0
	fjacp_[9,25] <- 0
# column 26
	fjacp_[1,26] <- 0
	fjacp_[2,26] <- 0
	fjacp_[3,26] <- 0
	fjacp_[4,26] <- 0
	fjacp_[5,26] <- 0
	fjacp_[6,26] <- 0
	fjacp_[7,26] <- 0
	fjacp_[8,26] <- 0
	fjacp_[9,26] <- 0
# column 27
	fjacp_[1,27] <- 0
	fjacp_[2,27] <- 0
	fjacp_[3,27] <- 0
	fjacp_[4,27] <- 0
	fjacp_[5,27] <- 0
	fjacp_[6,27] <- 0
	fjacp_[7,27] <- 0
	fjacp_[8,27] <- 0
	fjacp_[9,27] <- 0
# column 28
	fjacp_[1,28] <- 0
	fjacp_[2,28] <- 0
	fjacp_[3,28] <- 0
	fjacp_[4,28] <- 0
	fjacp_[5,28] <- 0
	fjacp_[6,28] <- 0
	fjacp_[7,28] <- 0
	fjacp_[8,28] <- 0
	fjacp_[9,28] <- 0
# column 29
	fjacp_[1,29] <- 0
	fjacp_[2,29] <- 0
	fjacp_[3,29] <- -(Vpl+Vph)/RRP0^2
	fjacp_[4,29] <- 0
	fjacp_[5,29] <- 0
	fjacp_[6,29] <- 0
	fjacp_[7,29] <- 0
	fjacp_[8,29] <- 0
	fjacp_[9,29] <- 0
# column 30
	fjacp_[1,30] <- -((Cal^c_*Vph*kf*p4)/(Kh^c_+Cal^c_)+(Cal^c_*Vpl*kf*p3)/(Kh^c_+Cal^c_))/EPSC0^2
	fjacp_[2,30] <- 0
	fjacp_[3,30] <- 0
	fjacp_[4,30] <- 0
	fjacp_[5,30] <- 0
	fjacp_[6,30] <- 0
	fjacp_[7,30] <- 0
	fjacp_[8,30] <- 0
	fjacp_[9,30] <- 0
# column 31
	fjacp_[1,31] <- 0
	fjacp_[2,31] <- 0
	fjacp_[3,31] <- 0
	fjacp_[4,31] <- 0
	fjacp_[5,31] <- 0
	fjacp_[6,31] <- 0
	fjacp_[7,31] <- 0
	fjacp_[8,31] <- 0
	fjacp_[9,31] <- 0
# column 32
	fjacp_[1,32] <- 0
	fjacp_[2,32] <- 0
	fjacp_[3,32] <- 0
	fjacp_[4,32] <- 0
	fjacp_[5,32] <- 0
	fjacp_[6,32] <- 0
	fjacp_[7,32] <- 0
	fjacp_[8,32] <- 0
	fjacp_[9,32] <- 0
# column 33
	fjacp_[1,33] <- 0
	fjacp_[2,33] <- 0
	fjacp_[3,33] <- 0
	fjacp_[4,33] <- 0
	fjacp_[5,33] <- 0
	fjacp_[6,33] <- 0
	fjacp_[7,33] <- 0
	fjacp_[8,33] <- 0
	fjacp_[9,33] <- 0
	rownames(fjacp_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "k3f_lt_k4f", "p3_lt_p4", "p3_and_p4_are_probabilities", "cMutE_is_small")
	colnames(fjacp_) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "cMutE_Kh", "c_", "p3Def", "p4", "cMutE", "BasuEffectCag0", "BasuEffectCal0", "BasuEffectdCag", "BasuEffectdCal", "a", "rrp_ss_dr", "cMutB", "BasuB", "BasuKIB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(fjacp_)
}
# ode default parameters; can depend on constants, and time  of initialization
vesicularFusogenicity_default<-function(t=0.0)
{
	parameters <- vector(mode='numeric',len=33)
	parameters[1] <- 0.774596669241483
	parameters[2] <- 0.0144913767461894
	parameters[3] <- 0.774596669241483
	parameters[4] <- 0.0144913767461894
	parameters[5] <- 0.00178885438199983
	parameters[6] <- 0.00178885438199983
	parameters[7] <- 0.774596669241483
	parameters[8] <- 0.158113883008419
	parameters[9] <- 0.0547722557505166
	parameters[10] <- 0.438634243989226
	parameters[11] <- 7.07106781186547
	parameters[12] <- 0.0316227766016838
	parameters[13] <- 0.0316227766016838
	parameters[14] <- 3.87298334620742
	parameters[15] <- 0.00316227766016838
	parameters[16] <- 0.00316227766016838
	parameters[17] <- 0.433012701892219
	parameters[18] <- 0.00447213595499958
	parameters[19] <- 0.00447213595499958
	parameters[20] <- 0.00447213595499958
	parameters[21] <- 0.00447213595499958
	parameters[22] <- 0.1
	parameters[23] <- 1000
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
