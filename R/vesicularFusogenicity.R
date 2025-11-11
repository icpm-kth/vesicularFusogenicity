# require("deSolve")

# ode vector field: y'=f(t,y;p)
vesicularFusogenicity_vf <- function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f1 <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f1 <- parameters[5]
	k2b <- parameters[6]
	k3 <- parameters[7]
	k4f0 <- parameters[8]
	k4f1 <- parameters[9]
	tau_g <- parameters[10]
	tau_l <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	cplxKh <- parameters[15]
	c0 <- parameters[16]
	kfusDef <- parameters[17]
	khet <- parameters[18]
	cplxMutEff <- parameters[19]
	Munc13Eff <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	NtotRel <- parameters[25]
	srrp_dr <- parameters[26]
	cplxMutB <- parameters[27]
	BasuCaB <- parameters[28]
	Munc13MutB <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	srrp <- parameters[34]
	NtotAbs <- parameters[35]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kfus <- kfusDef*(1 - cplxMutB*cplxMutEff + Munc13MutB*Munc13Eff)
	Kh <- (KhDef+cplxMutB*cplxKh)
	Cag0 <- Cag0Def*(1+BasuCaB*Munc13Cag0)
	Cal0 <- Cal0Def*(1+BasuCaB*Munc13Cal0)
	dCag <- dCagDef*(1+BasuCaB*Munc13_dCag)
	dCal <- dCalDef*(1+BasuCaB*Munc13_dCal)
	Cag_Cag0 <- (Cag-Cag0)
	CagPhysRatio <- (2*Cag0/(CagPHYS+Cag0))
	k1f_Ca <- k1f0*CagPhysRatio + k1f1*Cag_Cag0
	k2f_Ca <- k2f0*CagPhysRatio + k2f1*Cag_Cag0
	k4_Ca <- k4f0*CagPhysRatio + k4f1*Cag_Cag0
	notKIB <- (1-Munc13MutB)
	q_minus <- kfus*(1-khet*notKIB)*0.5
	q_plus <- kfus*(1+khet*notKIB)*0.5
	k3minus <- q_minus*k3
	k3plus <- q_plus*k3
	c1 <- (1+c0)
	CaStep <- Cal^c1/(Cal^c1+Kh^c1)
	p3_minus_Ca <- q_minus*CaStep
	p3_plus_Ca <- q_plus*CaStep
	ReactionFlux1 <- Cag0/tau_g-Cag/tau_g
	ReactionFlux2 <- Cal0/tau_l-Cal/tau_l
	ReactionFlux3 <- k1f_Ca*Np-k1b*Vdh
	ReactionFlux4 <- k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5 <- k3plus*Vph
	ReactionFlux6 <- k4_Ca*Nu
	ReactionFlux7 <- k1f_Ca*Np-k1b*Vdl
	ReactionFlux8 <- k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9 <- k3minus*Vpl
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
	k1f1 <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f1 <- parameters[5]
	k2b <- parameters[6]
	k3 <- parameters[7]
	k4f0 <- parameters[8]
	k4f1 <- parameters[9]
	tau_g <- parameters[10]
	tau_l <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	cplxKh <- parameters[15]
	c0 <- parameters[16]
	kfusDef <- parameters[17]
	khet <- parameters[18]
	cplxMutEff <- parameters[19]
	Munc13Eff <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	NtotRel <- parameters[25]
	srrp_dr <- parameters[26]
	cplxMutB <- parameters[27]
	BasuCaB <- parameters[28]
	Munc13MutB <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	srrp <- parameters[34]
	NtotAbs <- parameters[35]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kfus <- kfusDef*(1 - cplxMutB*cplxMutEff + Munc13MutB*Munc13Eff)
	Kh <- (KhDef+cplxMutB*cplxKh)
	Cag0 <- Cag0Def*(1+BasuCaB*Munc13Cag0)
	Cal0 <- Cal0Def*(1+BasuCaB*Munc13Cal0)
	dCag <- dCagDef*(1+BasuCaB*Munc13_dCag)
	dCal <- dCalDef*(1+BasuCaB*Munc13_dCal)
	Cag_Cag0 <- (Cag-Cag0)
	CagPhysRatio <- (2*Cag0/(CagPHYS+Cag0))
	k1f_Ca <- k1f0*CagPhysRatio + k1f1*Cag_Cag0
	k2f_Ca <- k2f0*CagPhysRatio + k2f1*Cag_Cag0
	k4_Ca <- k4f0*CagPhysRatio + k4f1*Cag_Cag0
	notKIB <- (1-Munc13MutB)
	q_minus <- kfus*(1-khet*notKIB)*0.5
	q_plus <- kfus*(1+khet*notKIB)*0.5
	k3minus <- q_minus*k3
	k3plus <- q_plus*k3
	c1 <- (1+c0)
	CaStep <- Cal^c1/(Cal^c1+Kh^c1)
	p3_minus_Ca <- q_minus*CaStep
	p3_plus_Ca <- q_plus*CaStep
	ReactionFlux1 <- Cag0/tau_g-Cag/tau_g
	ReactionFlux2 <- Cal0/tau_l-Cal/tau_l
	ReactionFlux3 <- k1f_Ca*Np-k1b*Vdh
	ReactionFlux4 <- k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5 <- k3plus*Vph
	ReactionFlux6 <- k4_Ca*Nu
	ReactionFlux7 <- k1f_Ca*Np-k1b*Vdl
	ReactionFlux8 <- k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9 <- k3minus*Vpl
	jac_ <- matrix(0.0,8,8)
# column 1
	jac_[1,1] <- (tau_g*(0-(1/(tau_g*tau_g))))
	jac_[3,1] <- ((k1f1*Np)-(k2f1*Vdh))
	jac_[4,1] <- ((k1f1*Np)-(k2f1*Vdl))
	jac_[5,1] <- (k2f1*Vdh)
	jac_[6,1] <- (k2f1*Vdl)
	jac_[7,1] <- (((-1*(k1f1*Np))+(k4f1*Nu))-(k1f1*Np))
	jac_[8,1] <- (0-(k4f1*Nu))
# column 2
	jac_[2,2] <- (tau_l*(0-(1/(tau_l*tau_l))))
# column 3
	jac_[3,3] <- ((0-k1b)-((k2f0*((2*(Cag0Def*(1+(BasuCaB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))+(k2f1*(Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))
	jac_[5,3] <- ((k2f0*((2*(Cag0Def*(1+(BasuCaB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))+(k2f1*(Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))
	jac_[7,3] <- (-1*(0-k1b))
# column 4
	jac_[4,4] <- ((0-k1b)-((k2f0*((2*(Cag0Def*(1+(BasuCaB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))+(k2f1*(Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))
	jac_[6,4] <- ((k2f0*((2*(Cag0Def*(1+(BasuCaB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))+(k2f1*(Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))
	jac_[7,4] <- (0-(0-k1b))
# column 5
	jac_[3,5] <- (0-(0-k2b))
	jac_[5,5] <- ((0-k2b)-(0.5*(kfusDef*(k3*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1+(khet*(1-Munc13MutB))))))))
	jac_[8,5] <- (0.5*(kfusDef*(k3*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1+(khet*(1-Munc13MutB)))))))
# column 6
	jac_[4,6] <- (0-(0-k2b))
	jac_[6,6] <- ((0-k2b)-(0.5*(kfusDef*(k3*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1-(khet*(1-Munc13MutB))))))))
	jac_[8,6] <- (0.5*(kfusDef*(k3*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1-(khet*(1-Munc13MutB)))))))
# column 7
	jac_[3,7] <- ((k1f0*((2*(Cag0Def*(1+(BasuCaB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))+(k1f1*(Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))
	jac_[4,7] <- ((k1f0*((2*(Cag0Def*(1+(BasuCaB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))+(k1f1*(Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))
	jac_[7,7] <- (((k1f0*((2*(Cag0Def*(1+(BasuCaB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))+(k1f1*(Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*-2)
# column 8
	jac_[7,8] <- ((k4f0*((2*(Cag0Def*(1+(BasuCaB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))+(k4f1*(Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))
	jac_[8,8] <- (0-((k4f0*((2*(Cag0Def*(1+(BasuCaB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))+(k4f1*(Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))
	rownames(jac_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jac_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	return(jac_)
}
# ode parameter Jacobian df(t,y;p)/dp
vesicularFusogenicity_jacp<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f1 <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f1 <- parameters[5]
	k2b <- parameters[6]
	k3 <- parameters[7]
	k4f0 <- parameters[8]
	k4f1 <- parameters[9]
	tau_g <- parameters[10]
	tau_l <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	cplxKh <- parameters[15]
	c0 <- parameters[16]
	kfusDef <- parameters[17]
	khet <- parameters[18]
	cplxMutEff <- parameters[19]
	Munc13Eff <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	NtotRel <- parameters[25]
	srrp_dr <- parameters[26]
	cplxMutB <- parameters[27]
	BasuCaB <- parameters[28]
	Munc13MutB <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	srrp <- parameters[34]
	NtotAbs <- parameters[35]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kfus<-kfusDef*(1 - cplxMutB*cplxMutEff + Munc13MutB*Munc13Eff)
	Kh<-(KhDef+cplxMutB*cplxKh)
	Cag0<-Cag0Def*(1+BasuCaB*Munc13Cag0)
	Cal0<-Cal0Def*(1+BasuCaB*Munc13Cal0)
	dCag<-dCagDef*(1+BasuCaB*Munc13_dCag)
	dCal<-dCalDef*(1+BasuCaB*Munc13_dCal)
	Cag_Cag0<-(Cag-Cag0)
	CagPhysRatio<-(2*Cag0/(CagPHYS+Cag0))
	k1f_Ca<-k1f0*CagPhysRatio + k1f1*Cag_Cag0
	k2f_Ca<-k2f0*CagPhysRatio + k2f1*Cag_Cag0
	k4_Ca<-k4f0*CagPhysRatio + k4f1*Cag_Cag0
	notKIB<-(1-Munc13MutB)
	q_minus<-kfus*(1-khet*notKIB)*0.5
	q_plus<-kfus*(1+khet*notKIB)*0.5
	k3minus<-q_minus*k3
	k3plus<-q_plus*k3
	c1<-(1+c0)
	CaStep<-Cal^c1/(Cal^c1+Kh^c1)
	p3_minus_Ca<-q_minus*CaStep
	p3_plus_Ca<-q_plus*CaStep
	ReactionFlux1<-Cag0/tau_g-Cag/tau_g
	ReactionFlux2<-Cal0/tau_l-Cal/tau_l
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k3plus*Vph
	ReactionFlux6<-k4_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3minus*Vpl
	jacp_ <- matrix(0.0,8,35)
# column 1
	jacp_[3,1] <- ((2*((Cag0Def*(1+(BasuCaB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*Np)
	jacp_[4,1] <- ((2*((Cag0Def*(1+(BasuCaB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*Np)
	jacp_[7,1] <- (((2*((Cag0Def*(1+(BasuCaB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*Np)*-2)
# column 2
	jacp_[3,2] <- ((Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*Np)
	jacp_[4,2] <- ((Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*Np)
	jacp_[7,2] <- (((Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*Np)*-2)
# column 3
	jacp_[3,3] <- (0-Vdh)
	jacp_[4,3] <- (0-Vdl)
	jacp_[7,3] <- ((-1*(0-Vdh))-(0-Vdl))
# column 4
	jacp_[3,4] <- (0-((2*((Cag0Def*(1+(BasuCaB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*Vdh))
	jacp_[4,4] <- (0-((2*((Cag0Def*(1+(BasuCaB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*Vdl))
	jacp_[5,4] <- ((2*((Cag0Def*(1+(BasuCaB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*Vdh)
	jacp_[6,4] <- ((2*((Cag0Def*(1+(BasuCaB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*Vdl)
# column 5
	jacp_[3,5] <- (0-((Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*Vdh))
	jacp_[4,5] <- (0-((Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*Vdl))
	jacp_[5,5] <- ((Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*Vdh)
	jacp_[6,5] <- ((Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*Vdl)
# column 6
	jacp_[3,6] <- (0-(0-Vph))
	jacp_[4,6] <- (0-(0-Vpl))
	jacp_[5,6] <- (0-Vph)
	jacp_[6,6] <- (0-Vpl)
# column 7
	jacp_[5,7] <- (0-((0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1+(khet*(1-Munc13MutB))))))*Vph))
	jacp_[6,7] <- (0-((0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1-(khet*(1-Munc13MutB))))))*Vpl))
	jacp_[8,7] <- (0.5*(kfusDef*(((((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1+(khet*(1-Munc13MutB))))*Vph)+((((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1-(khet*(1-Munc13MutB))))*Vpl))))
# column 8
	jacp_[7,8] <- ((2*((Cag0Def*(1+(BasuCaB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*Nu)
	jacp_[8,8] <- (0-((2*((Cag0Def*(1+(BasuCaB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))*Nu))
# column 9
	jacp_[7,9] <- ((Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*Nu)
	jacp_[8,9] <- (0-((Cag-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*Nu))
# column 10
	jacp_[1,10] <- (((Cag0Def*(0-(1+(BasuCaB*Munc13Cag0))))/(tau_g*tau_g))-((0-Cag)/(tau_g*tau_g)))
# column 11
	jacp_[2,11] <- (((Cal0Def*(0-(1+(BasuCaB*Munc13Cal0))))/(tau_l*tau_l))-((0-Cal)/(tau_l*tau_l)))
# column 12
# column 13
# column 14
# column 15
# column 16
# column 17
	jacp_[5,17] <- (0-((((((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1+(khet*(1-Munc13MutB))))*0.5)*k3)*Vph))
	jacp_[6,17] <- (0-((((((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1-(khet*(1-Munc13MutB))))*0.5)*k3)*Vpl))
	jacp_[8,17] <- (((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(0.5*((((1+(khet*(1-Munc13MutB)))*k3)*Vph)+(((1-(khet*(1-Munc13MutB)))*k3)*Vpl))))
# column 18
	jacp_[5,18] <- (0-((((kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1-Munc13MutB)))*0.5)*k3)*Vph))
	jacp_[6,18] <- (0-((((kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(0-(1-Munc13MutB))))*0.5)*k3)*Vpl))
	jacp_[8,18] <- (kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(((((1-Munc13MutB)*0.5)*k3)*Vph)+((((0-(1-Munc13MutB))*0.5)*k3)*Vpl))))
# column 19
	jacp_[5,19] <- (0-((((kfusDef*((0-cplxMutB)*(1+(khet*(1-Munc13MutB)))))*0.5)*k3)*Vph))
	jacp_[6,19] <- (0-((((kfusDef*((0-cplxMutB)*(1-(khet*(1-Munc13MutB)))))*0.5)*k3)*Vpl))
	jacp_[8,19] <- (kfusDef*((0-cplxMutB)*(((((1+(khet*(1-Munc13MutB)))*0.5)*k3)*Vph)+((((1-(khet*(1-Munc13MutB)))*0.5)*k3)*Vpl))))
# column 20
	jacp_[5,20] <- (0-((((kfusDef*(Munc13MutB*(1+(khet*(1-Munc13MutB)))))*0.5)*k3)*Vph))
	jacp_[6,20] <- (0-((((kfusDef*(Munc13MutB*(1-(khet*(1-Munc13MutB)))))*0.5)*k3)*Vpl))
	jacp_[8,20] <- (kfusDef*(Munc13MutB*(((((1+(khet*(1-Munc13MutB)))*0.5)*k3)*Vph)+((((1-(khet*(1-Munc13MutB)))*0.5)*k3)*Vpl))))
# column 21
	jacp_[1,21] <- ((Cag0Def*BasuCaB)/tau_g)
	jacp_[3,21] <- ((((k1f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(Cag0Def*BasuCaB))))*Np)-(((k2f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(Cag0Def*BasuCaB))))*Vdh))
	jacp_[4,21] <- ((((k1f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(Cag0Def*BasuCaB))))*Np)-(((k2f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(Cag0Def*BasuCaB))))*Vdl))
	jacp_[5,21] <- (((k2f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(Cag0Def*BasuCaB))))*Vdh)
	jacp_[6,21] <- (((k2f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(Cag0Def*BasuCaB))))*Vdl)
	jacp_[7,21] <- (((-1*(((k1f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(Cag0Def*BasuCaB))))*Np))+(((k4f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k4f1*(0-(Cag0Def*BasuCaB))))*Nu))-(((k1f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(Cag0Def*BasuCaB))))*Np))
	jacp_[8,21] <- (0-(((k4f0*((2*(Cag0Def*(BasuCaB*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k4f1*(0-(Cag0Def*BasuCaB))))*Nu))
# column 22
	jacp_[2,22] <- ((Cal0Def*BasuCaB)/tau_l)
# column 23
# column 24
# column 25
# column 26
# column 27
	jacp_[5,27] <- (0-((((kfusDef*((0-cplxMutEff)*(1+(khet*(1-Munc13MutB)))))*0.5)*k3)*Vph))
	jacp_[6,27] <- (0-((((kfusDef*((0-cplxMutEff)*(1-(khet*(1-Munc13MutB)))))*0.5)*k3)*Vpl))
	jacp_[8,27] <- (kfusDef*((0-cplxMutEff)*(((((1+(khet*(1-Munc13MutB)))*0.5)*k3)*Vph)+((((1-(khet*(1-Munc13MutB)))*0.5)*k3)*Vpl))))
# column 28
	jacp_[1,28] <- ((Cag0Def*Munc13Cag0)/tau_g)
	jacp_[2,28] <- ((Cal0Def*Munc13Cal0)/tau_l)
	jacp_[3,28] <- ((((k1f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(Cag0Def*Munc13Cag0))))*Np)-(((k2f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(Cag0Def*Munc13Cag0))))*Vdh))
	jacp_[4,28] <- ((((k1f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(Cag0Def*Munc13Cag0))))*Np)-(((k2f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(Cag0Def*Munc13Cag0))))*Vdl))
	jacp_[5,28] <- (((k2f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(Cag0Def*Munc13Cag0))))*Vdh)
	jacp_[6,28] <- (((k2f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(Cag0Def*Munc13Cag0))))*Vdl)
	jacp_[7,28] <- (((-1*(((k1f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(Cag0Def*Munc13Cag0))))*Np))+(((k4f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k4f1*(0-(Cag0Def*Munc13Cag0))))*Nu))-(((k1f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(Cag0Def*Munc13Cag0))))*Np))
	jacp_[8,28] <- (0-(((k4f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-((1+(BasuCaB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k4f1*(0-(Cag0Def*Munc13Cag0))))*Nu))
# column 29
	jacp_[5,29] <- (0-((((kfusDef*((Munc13Eff*(1+(khet*(1-Munc13MutB))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(khet*-1))))*0.5)*k3)*Vph))
	jacp_[6,29] <- (0-((((kfusDef*((Munc13Eff*(1-(khet*(1-Munc13MutB))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(0-(khet*-1)))))*0.5)*k3)*Vpl))
	jacp_[8,29] <- (kfusDef*(0.5*(((((Munc13Eff*(1+(khet*(1-Munc13MutB))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(khet*-1)))*k3)*Vph)+((((Munc13Eff*(1-(khet*(1-Munc13MutB))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(0-(khet*-1))))*k3)*Vpl))))
# column 30
	jacp_[1,30] <- ((1+(BasuCaB*Munc13Cag0))/tau_g)
	jacp_[3,30] <- ((((k1f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Np)-(((k2f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Vdh))
	jacp_[4,30] <- ((((k1f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Np)-(((k2f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Vdl))
	jacp_[5,30] <- (((k2f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Vdh)
	jacp_[6,30] <- (((k2f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k2f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Vdl)
	jacp_[7,30] <- (((-1*(((k1f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Np))+(((k4f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k4f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Nu))-(((k1f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k1f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Np))
	jacp_[8,30] <- (0-(((k4f0*((2*((1+(BasuCaB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))-(Cag0Def*(1+(BasuCaB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuCaB*Munc13Cag0)))))))+(k4f1*(0-(1+(BasuCaB*Munc13Cag0)))))*Nu))
# column 31
	jacp_[2,31] <- ((1+(BasuCaB*Munc13Cal0))/tau_l)
# column 32
# column 33
# column 34
# column 35
	rownames(jacp_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jacp_) <- c("k1f0", "k1f1", "k1b", "k2f0", "k2f1", "k2b", "k3", "k4f0", "k4f1", "tau_g", "tau_l", "dCagDef", "dCalDef", "KhDef", "cplxKh", "c0", "kfusDef", "khet", "cplxMutEff", "Munc13Eff", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "NtotRel", "srrp_dr", "cplxMutB", "BasuCaB", "Munc13MutB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "srrp", "NtotAbs")
	return(jacp_)
}
# ode Functions F(t,y;p)
vesicularFusogenicity_func<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f1 <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f1 <- parameters[5]
	k2b <- parameters[6]
	k3 <- parameters[7]
	k4f0 <- parameters[8]
	k4f1 <- parameters[9]
	tau_g <- parameters[10]
	tau_l <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	cplxKh <- parameters[15]
	c0 <- parameters[16]
	kfusDef <- parameters[17]
	khet <- parameters[18]
	cplxMutEff <- parameters[19]
	Munc13Eff <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	NtotRel <- parameters[25]
	srrp_dr <- parameters[26]
	cplxMutB <- parameters[27]
	BasuCaB <- parameters[28]
	Munc13MutB <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	srrp <- parameters[34]
	NtotAbs <- parameters[35]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kfus <- kfusDef*(1 - cplxMutB*cplxMutEff + Munc13MutB*Munc13Eff)
	Kh <- (KhDef+cplxMutB*cplxKh)
	Cag0 <- Cag0Def*(1+BasuCaB*Munc13Cag0)
	Cal0 <- Cal0Def*(1+BasuCaB*Munc13Cal0)
	dCag <- dCagDef*(1+BasuCaB*Munc13_dCag)
	dCal <- dCalDef*(1+BasuCaB*Munc13_dCal)
	Cag_Cag0 <- (Cag-Cag0)
	CagPhysRatio <- (2*Cag0/(CagPHYS+Cag0))
	k1f_Ca <- k1f0*CagPhysRatio + k1f1*Cag_Cag0
	k2f_Ca <- k2f0*CagPhysRatio + k2f1*Cag_Cag0
	k4_Ca <- k4f0*CagPhysRatio + k4f1*Cag_Cag0
	notKIB <- (1-Munc13MutB)
	q_minus <- kfus*(1-khet*notKIB)*0.5
	q_plus <- kfus*(1+khet*notKIB)*0.5
	k3minus <- q_minus*k3
	k3plus <- q_plus*k3
	c1 <- (1+c0)
	CaStep <- Cal^c1/(Cal^c1+Kh^c1)
	p3_minus_Ca <- q_minus*CaStep
	p3_plus_Ca <- q_plus*CaStep
	ReactionFlux1 <- Cag0/tau_g-Cag/tau_g
	ReactionFlux2 <- Cal0/tau_l-Cal/tau_l
	ReactionFlux3 <- k1f_Ca*Np-k1b*Vdh
	ReactionFlux4 <- k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5 <- k3plus*Vph
	ReactionFlux6 <- k4_Ca*Nu
	ReactionFlux7 <- k1f_Ca*Np-k1b*Vdl
	ReactionFlux8 <- k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9 <- k3minus*Vpl
	func_ <- vector(mode='numeric',len=6)
	func_[1] <- (p3_plus_Ca*Vph+p3_minus_Ca*Vpl)/EPSC0 # EPSC
	func_[2] <- Vph+Vpl # RRP
	func_[3] <- (Vph+Vpl)/RRP0 # RRP1
	func_[4] <- (p3_plus_Ca*Vph+p3_minus_Ca*Vpl)/(Vph+Vpl) # PvR
	func_[5] <- Vph+Vpl+Vdh+Vdl+Nu+Np # Ntot_rec
	func_[6] <- cplxMutEff<0.9 # cMutE_is_small
	names(func_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "cMutE_is_small")
	return(func_)
}
# output function Jacobian dF(t,y;p)/dp
vesicularFusogenicity_funcJac<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f0 <- parameters[1]
	k1f1 <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f1 <- parameters[5]
	k2b <- parameters[6]
	k3 <- parameters[7]
	k4f0 <- parameters[8]
	k4f1 <- parameters[9]
	tau_g <- parameters[10]
	tau_l <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	cplxKh <- parameters[15]
	c0 <- parameters[16]
	kfusDef <- parameters[17]
	khet <- parameters[18]
	cplxMutEff <- parameters[19]
	Munc13Eff <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	NtotRel <- parameters[25]
	srrp_dr <- parameters[26]
	cplxMutB <- parameters[27]
	BasuCaB <- parameters[28]
	Munc13MutB <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	srrp <- parameters[34]
	NtotAbs <- parameters[35]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kfus<-kfusDef*(1 - cplxMutB*cplxMutEff + Munc13MutB*Munc13Eff)
	Kh<-(KhDef+cplxMutB*cplxKh)
	Cag0<-Cag0Def*(1+BasuCaB*Munc13Cag0)
	Cal0<-Cal0Def*(1+BasuCaB*Munc13Cal0)
	dCag<-dCagDef*(1+BasuCaB*Munc13_dCag)
	dCal<-dCalDef*(1+BasuCaB*Munc13_dCal)
	Cag_Cag0<-(Cag-Cag0)
	CagPhysRatio<-(2*Cag0/(CagPHYS+Cag0))
	k1f_Ca<-k1f0*CagPhysRatio + k1f1*Cag_Cag0
	k2f_Ca<-k2f0*CagPhysRatio + k2f1*Cag_Cag0
	k4_Ca<-k4f0*CagPhysRatio + k4f1*Cag_Cag0
	notKIB<-(1-Munc13MutB)
	q_minus<-kfus*(1-khet*notKIB)*0.5
	q_plus<-kfus*(1+khet*notKIB)*0.5
	k3minus<-q_minus*k3
	k3plus<-q_plus*k3
	c1<-(1+c0)
	CaStep<-Cal^c1/(Cal^c1+Kh^c1)
	p3_minus_Ca<-q_minus*CaStep
	p3_plus_Ca<-q_plus*CaStep
	ReactionFlux1<-Cag0/tau_g-Cag/tau_g
	ReactionFlux2<-Cal0/tau_l-Cal/tau_l
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k3plus*Vph
	ReactionFlux6<-k4_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3minus*Vpl
	fjac_ <- matrix(0.0,6,8)
# column 1
	fjac_[1,1] <- (0/EPSC0)
	fjac_[4,1] <- (0/(Vph+Vpl))
# column 2
	fjac_[1,2] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((1+c0)*(1*((((1+(khet*(1-Munc13MutB)))*((1*(((1/Cal)*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))-(pow(Cal,(1+c0))*(1/Cal))))/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vph)+(((1-(khet*(1-Munc13MutB)))*((1*(((1/Cal)*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))-(pow(Cal,(1+c0))*(1/Cal))))/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vpl))))))))/EPSC0)
	fjac_[4,2] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((1+c0)*(1*((((1+(khet*(1-Munc13MutB)))*((1*(((1/Cal)*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))-(pow(Cal,(1+c0))*(1/Cal))))/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vph)+(((1-(khet*(1-Munc13MutB)))*((1*(((1/Cal)*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))-(pow(Cal,(1+c0))*(1/Cal))))/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vpl))))))))/(Vph+Vpl))
# column 3
	fjac_[1,3] <- (0/EPSC0)
	fjac_[4,3] <- (0/(Vph+Vpl))
	fjac_[5,3] <- 1
# column 4
	fjac_[1,4] <- (0/EPSC0)
	fjac_[4,4] <- (0/(Vph+Vpl))
	fjac_[5,4] <- 1
# column 5
	fjac_[1,5] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*((((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1+(khet*(1-Munc13MutB))))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))))/EPSC0)
	fjac_[2,5] <- 1
	fjac_[3,5] <- (1/RRP0)
	fjac_[4,5] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1*((((1+(khet*(1-Munc13MutB)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*(Vph+Vpl))-(1*((((1+(khet*(1-Munc13MutB)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vph)+(((1-(khet*(1-Munc13MutB)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vpl)))))))))/((Vph+Vpl)*(Vph+Vpl)))
	fjac_[5,5] <- 1
# column 6
	fjac_[1,6] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*((((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1-(khet*(1-Munc13MutB))))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))))/EPSC0)
	fjac_[2,6] <- 1
	fjac_[3,6] <- (1/RRP0)
	fjac_[4,6] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1*((((1-(khet*(1-Munc13MutB)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*(Vph+Vpl))-(1*((((1+(khet*(1-Munc13MutB)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vph)+(((1-(khet*(1-Munc13MutB)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vpl)))))))))/((Vph+Vpl)*(Vph+Vpl)))
	fjac_[5,6] <- 1
# column 7
	fjac_[1,7] <- (0/EPSC0)
	fjac_[4,7] <- (0/(Vph+Vpl))
	fjac_[5,7] <- 1
# column 8
	fjac_[1,8] <- (0/EPSC0)
	fjac_[4,8] <- (0/(Vph+Vpl))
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
	k1f1 <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f1 <- parameters[5]
	k2b <- parameters[6]
	k3 <- parameters[7]
	k4f0 <- parameters[8]
	k4f1 <- parameters[9]
	tau_g <- parameters[10]
	tau_l <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	cplxKh <- parameters[15]
	c0 <- parameters[16]
	kfusDef <- parameters[17]
	khet <- parameters[18]
	cplxMutEff <- parameters[19]
	Munc13Eff <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	NtotRel <- parameters[25]
	srrp_dr <- parameters[26]
	cplxMutB <- parameters[27]
	BasuCaB <- parameters[28]
	Munc13MutB <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	srrp <- parameters[34]
	NtotAbs <- parameters[35]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	kfus<-kfusDef*(1 - cplxMutB*cplxMutEff + Munc13MutB*Munc13Eff)
	Kh<-(KhDef+cplxMutB*cplxKh)
	Cag0<-Cag0Def*(1+BasuCaB*Munc13Cag0)
	Cal0<-Cal0Def*(1+BasuCaB*Munc13Cal0)
	dCag<-dCagDef*(1+BasuCaB*Munc13_dCag)
	dCal<-dCalDef*(1+BasuCaB*Munc13_dCal)
	Cag_Cag0<-(Cag-Cag0)
	CagPhysRatio<-(2*Cag0/(CagPHYS+Cag0))
	k1f_Ca<-k1f0*CagPhysRatio + k1f1*Cag_Cag0
	k2f_Ca<-k2f0*CagPhysRatio + k2f1*Cag_Cag0
	k4_Ca<-k4f0*CagPhysRatio + k4f1*Cag_Cag0
	notKIB<-(1-Munc13MutB)
	q_minus<-kfus*(1-khet*notKIB)*0.5
	q_plus<-kfus*(1+khet*notKIB)*0.5
	k3minus<-q_minus*k3
	k3plus<-q_plus*k3
	c1<-(1+c0)
	CaStep<-Cal^c1/(Cal^c1+Kh^c1)
	p3_minus_Ca<-q_minus*CaStep
	p3_plus_Ca<-q_plus*CaStep
	ReactionFlux1<-Cag0/tau_g-Cag/tau_g
	ReactionFlux2<-Cal0/tau_l-Cal/tau_l
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k3plus*Vph
	ReactionFlux6<-k4_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3minus*Vpl
	fjacp_ <- matrix(0.0,6,35)
# column 1
	fjacp_[1,1] <- (0/EPSC0)
	fjacp_[4,1] <- (0/(Vph+Vpl))
# column 2
	fjacp_[1,2] <- (0/EPSC0)
	fjacp_[4,2] <- (0/(Vph+Vpl))
# column 3
	fjacp_[1,3] <- (0/EPSC0)
	fjacp_[4,3] <- (0/(Vph+Vpl))
# column 4
	fjacp_[1,4] <- (0/EPSC0)
	fjacp_[4,4] <- (0/(Vph+Vpl))
# column 5
	fjacp_[1,5] <- (0/EPSC0)
	fjacp_[4,5] <- (0/(Vph+Vpl))
# column 6
	fjacp_[1,6] <- (0/EPSC0)
	fjacp_[4,6] <- (0/(Vph+Vpl))
# column 7
	fjacp_[1,7] <- (0/EPSC0)
	fjacp_[4,7] <- (0/(Vph+Vpl))
# column 8
	fjacp_[1,8] <- (0/EPSC0)
	fjacp_[4,8] <- (0/(Vph+Vpl))
# column 9
	fjacp_[1,9] <- (0/EPSC0)
	fjacp_[4,9] <- (0/(Vph+Vpl))
# column 10
	fjacp_[1,10] <- (0/EPSC0)
	fjacp_[4,10] <- (0/(Vph+Vpl))
# column 11
	fjacp_[1,11] <- (0/EPSC0)
	fjacp_[4,11] <- (0/(Vph+Vpl))
# column 12
	fjacp_[1,12] <- (0/EPSC0)
	fjacp_[4,12] <- (0/(Vph+Vpl))
# column 13
	fjacp_[1,13] <- (0/EPSC0)
	fjacp_[4,13] <- (0/(Vph+Vpl))
# column 14
	fjacp_[1,14] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((0-(pow((KhDef+(cplxMutB*cplxKh)),(1+c0))*((1+c0)/(KhDef+(cplxMutB*cplxKh)))))*(1*((((1+(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vph)+(((1-(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vpl))))))))/EPSC0)
	fjacp_[4,14] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((0-(pow((KhDef+(cplxMutB*cplxKh)),(1+c0))*((1+c0)/(KhDef+(cplxMutB*cplxKh)))))*(1*((((1+(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vph)+(((1-(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vpl))))))))/(Vph+Vpl))
# column 15
	fjacp_[1,15] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((0-(pow((KhDef+(cplxMutB*cplxKh)),(1+c0))*(((1+c0)/(KhDef+(cplxMutB*cplxKh)))*cplxMutB)))*(1*((((1+(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vph)+(((1-(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vpl))))))))/EPSC0)
	fjacp_[4,15] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((0-(pow((KhDef+(cplxMutB*cplxKh)),(1+c0))*(((1+c0)/(KhDef+(cplxMutB*cplxKh)))*cplxMutB)))*(1*((((1+(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vph)+(((1-(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vpl))))))))/(Vph+Vpl))
# column 16
	fjacp_[1,16] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(((Cal*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))-((pow(Cal,(1+c0))*Cal)+(pow((KhDef+(cplxMutB*cplxKh)),(1+c0))*(KhDef+(cplxMutB*cplxKh)))))*(1*((((1+(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vph)+(((1-(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vpl))))))))/EPSC0)
	fjacp_[4,16] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(((Cal*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))-((pow(Cal,(1+c0))*Cal)+(pow((KhDef+(cplxMutB*cplxKh)),(1+c0))*(KhDef+(cplxMutB*cplxKh)))))*(1*((((1+(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vph)+(((1-(khet*(1-Munc13MutB)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))))*Vpl))))))))/(Vph+Vpl))
# column 17
	fjacp_[1,17] <- ((pow(Cal,(1+c0))*(0.5*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))*(((1+(khet*(1-Munc13MutB)))*Vph)+((1-(khet*(1-Munc13MutB)))*Vpl))))))/EPSC0)
	fjacp_[4,17] <- ((pow(Cal,(1+c0))*(0.5*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0))))*(((1+(khet*(1-Munc13MutB)))*Vph)+((1-(khet*(1-Munc13MutB)))*Vpl))))))/(Vph+Vpl))
# column 18
	fjacp_[1,18] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1*((((1-Munc13MutB)*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vph)+(((0-(1-Munc13MutB))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vpl)))))))/EPSC0)
	fjacp_[4,18] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1*((((1-Munc13MutB)*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vph)+(((0-(1-Munc13MutB))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vpl)))))))/(Vph+Vpl))
# column 19
	fjacp_[1,19] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((0-cplxMutB)*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*(((1+(khet*(1-Munc13MutB)))*Vph)+((1-(khet*(1-Munc13MutB)))*Vpl))))))/EPSC0)
	fjacp_[4,19] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(((0-cplxMutB)*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*(((1+(khet*(1-Munc13MutB)))*Vph)+((1-(khet*(1-Munc13MutB)))*Vpl))))))/(Vph+Vpl))
# column 20
	fjacp_[1,20] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*((Munc13MutB*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*(((1+(khet*(1-Munc13MutB)))*Vph)+((1-(khet*(1-Munc13MutB)))*Vpl))))))/EPSC0)
	fjacp_[4,20] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*((Munc13MutB*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*(((1+(khet*(1-Munc13MutB)))*Vph)+((1-(khet*(1-Munc13MutB)))*Vpl))))))/(Vph+Vpl))
# column 21
	fjacp_[1,21] <- (0/EPSC0)
	fjacp_[4,21] <- (0/(Vph+Vpl))
# column 22
	fjacp_[1,22] <- (0/EPSC0)
	fjacp_[4,22] <- (0/(Vph+Vpl))
# column 23
	fjacp_[1,23] <- (0/EPSC0)
	fjacp_[4,23] <- (0/(Vph+Vpl))
# column 24
	fjacp_[1,24] <- (0/EPSC0)
	fjacp_[4,24] <- (0/(Vph+Vpl))
# column 25
	fjacp_[1,25] <- (0/EPSC0)
	fjacp_[4,25] <- (0/(Vph+Vpl))
# column 26
	fjacp_[1,26] <- (0/EPSC0)
	fjacp_[4,26] <- (0/(Vph+Vpl))
# column 27
	fjacp_[1,27] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*((((0-cplxMutEff)*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((0-(pow((KhDef+(cplxMutB*cplxKh)),(1+c0))*(((1+c0)/(KhDef+(cplxMutB*cplxKh)))*cplxKh)))/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))))*(((1+(khet*(1-Munc13MutB)))*Vph)+((1-(khet*(1-Munc13MutB)))*Vpl))))))/EPSC0)
	fjacp_[4,27] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*((((0-cplxMutEff)*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*((0-(pow((KhDef+(cplxMutB*cplxKh)),(1+c0))*(((1+c0)/(KhDef+(cplxMutB*cplxKh)))*cplxKh)))/((pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))))*(((1+(khet*(1-Munc13MutB)))*Vph)+((1-(khet*(1-Munc13MutB)))*Vpl))))))/(Vph+Vpl))
# column 28
	fjacp_[1,28] <- (0/EPSC0)
	fjacp_[4,28] <- (0/(Vph+Vpl))
# column 29
	fjacp_[1,29] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(1*(((((Munc13Eff*(1+(khet*(1-Munc13MutB))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(khet*-1)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vph)+((((Munc13Eff*(1-(khet*(1-Munc13MutB))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(0-(khet*-1))))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vpl))))))/EPSC0)
	fjacp_[4,29] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(1*(((((Munc13Eff*(1+(khet*(1-Munc13MutB))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(khet*-1)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vph)+((((Munc13Eff*(1-(khet*(1-Munc13MutB))))+(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(0-(khet*-1))))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vpl))))))/(Vph+Vpl))
# column 30
	fjacp_[1,30] <- (0/EPSC0)
	fjacp_[4,30] <- (0/(Vph+Vpl))
# column 31
	fjacp_[1,31] <- (0/EPSC0)
	fjacp_[4,31] <- (0/(Vph+Vpl))
# column 32
	fjacp_[1,32] <- (0/EPSC0)
	fjacp_[3,32] <- ((0-(Vph+Vpl))/(RRP0*RRP0))
	fjacp_[4,32] <- (0/(Vph+Vpl))
# column 33
	fjacp_[1,33] <- ((pow(Cal,(1+c0))*(0.5*(kfusDef*(0-(((1-(cplxMutB*cplxMutEff))+(Munc13MutB*Munc13Eff))*(1*((((1+(khet*(1-Munc13MutB)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vph)+(((1-(khet*(1-Munc13MutB)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(cplxMutB*cplxKh)),(1+c0)))))*Vpl))))))))/(EPSC0*EPSC0))
	fjacp_[4,33] <- (0/(Vph+Vpl))
# column 34
	fjacp_[1,34] <- (0/EPSC0)
	fjacp_[4,34] <- (0/(Vph+Vpl))
# column 35
	fjacp_[1,35] <- (0/EPSC0)
	fjacp_[4,35] <- (0/(Vph+Vpl))
	rownames(fjacp_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "cMutE_is_small")
	colnames(fjacp_) <- c("k1f0", "k1f1", "k1b", "k2f0", "k2f1", "k2b", "k3", "k4f0", "k4f1", "tau_g", "tau_l", "dCagDef", "dCalDef", "KhDef", "cplxKh", "c0", "kfusDef", "khet", "cplxMutEff", "Munc13Eff", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "NtotRel", "srrp_dr", "cplxMutB", "BasuCaB", "Munc13MutB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "srrp", "NtotAbs")
	return(fjacp_)
}
# ode default parameters; can depend on constants, and time  of initialization
vesicularFusogenicity_default<-function(t=0.0)
{
	CagPHYS <- 0.1
	parameters <- vector(mode='numeric',len=35)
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
	parameters[34] <- 10000
	parameters[35] <- 0
	names(parameters) <- c("k1f0", "k1f1", "k1b", "k2f0", "k2f1", "k2b", "k3", "k4f0", "k4f1", "tau_g", "tau_l", "dCagDef", "dCalDef", "KhDef", "cplxKh", "c0", "kfusDef", "khet", "cplxMutEff", "Munc13Eff", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "NtotRel", "srrp_dr", "cplxMutB", "BasuCaB", "Munc13MutB", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "srrp", "NtotAbs")
	return(parameters);
}
# ode initial values
vesicularFusogenicity_init<-function(t=0.0, parameters=NA)
{
	CagPHYS<-0.1
	k1f0 <- parameters[1]
	k1f1 <- parameters[2]
	k1b <- parameters[3]
	k2f0 <- parameters[4]
	k2f1 <- parameters[5]
	k2b <- parameters[6]
	k3 <- parameters[7]
	k4f0 <- parameters[8]
	k4f1 <- parameters[9]
	tau_g <- parameters[10]
	tau_l <- parameters[11]
	dCagDef <- parameters[12]
	dCalDef <- parameters[13]
	KhDef <- parameters[14]
	cplxKh <- parameters[15]
	c0 <- parameters[16]
	kfusDef <- parameters[17]
	khet <- parameters[18]
	cplxMutEff <- parameters[19]
	Munc13Eff <- parameters[20]
	Munc13Cag0 <- parameters[21]
	Munc13Cal0 <- parameters[22]
	Munc13_dCag <- parameters[23]
	Munc13_dCal <- parameters[24]
	NtotRel <- parameters[25]
	srrp_dr <- parameters[26]
	cplxMutB <- parameters[27]
	BasuCaB <- parameters[28]
	Munc13MutB <- parameters[29]
	Cag0Def <- parameters[30]
	Cal0Def <- parameters[31]
	RRP0 <- parameters[32]
	EPSC0 <- parameters[33]
	srrp <- parameters[34]
	NtotAbs <- parameters[35]
	# the initial value may depend on the parameters. 
	state<-vector(mode='numeric',len=8)
	state[1] <- 0.1
	state[2] <- 0.1
	state[3] <- 0
	state[4] <- 0
	state[5] <- 0
	state[6] <- 0
	state[7] <- 0
	state[8] <- (1+NtotRel)*srrp+NtotAbs*srrp_dr
	names(state) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	return(state)
}
model<-list(vf=vesicularFusogenicity_vf, jac=vesicularFusogenicity_jac, jacp=vesicularFusogenicity_jacp, func=vesicularFusogenicity_func, funcJac=vesicularFusogenicity_funcJac, funcJacp=vesicularFusogenicity_funcJacp, init=vesicularFusogenicity_init, par=vesicularFusogenicity_default, name="vesicularFusogenicity")
