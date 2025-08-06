# require("deSolve")

# ode vector field: y'=f(t,y;p)
vesicularFusogenicity_vf <- function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k34Base <- parameters[5]
	k5f <- parameters[6]
	taug <- parameters[7]
	taul <- parameters[8]
	dCagDef <- parameters[9]
	dCalDef <- parameters[10]
	KhDef <- parameters[11]
	complexin_Kh <- parameters[12]
	c_ <- parameters[13]
	fus <- parameters[14]
	het <- parameters[15]
	complexinMutEffect <- parameters[16]
	Munc13Effect <- parameters[17]
	Munc13Cag0 <- parameters[18]
	Munc13Cal0 <- parameters[19]
	Munc13_dCag <- parameters[20]
	Munc13_dCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	s <- parameters[24]
	complexinMutBoolean <- parameters[25]
	BasuB <- parameters[26]
	Munc13Boolean <- parameters[27]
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
	kf <- fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh <- (KhDef+complexinMutBoolean*complexin_Kh)
	Cag0 <- Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0 <- Cal0Def*(1+BasuB*Munc13Cal0)
	dCag <- dCagDef*(1+BasuB*Munc13_dCag)
	dCal <- dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0 <- (Cag-Cag0)
	k1f_Ca <- k1f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k2f_Ca <- k2f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k5f_Ca <- k5f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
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
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k34Base <- parameters[5]
	k5f <- parameters[6]
	taug <- parameters[7]
	taul <- parameters[8]
	dCagDef <- parameters[9]
	dCalDef <- parameters[10]
	KhDef <- parameters[11]
	complexin_Kh <- parameters[12]
	c_ <- parameters[13]
	fus <- parameters[14]
	het <- parameters[15]
	complexinMutEffect <- parameters[16]
	Munc13Effect <- parameters[17]
	Munc13Cag0 <- parameters[18]
	Munc13Cal0 <- parameters[19]
	Munc13_dCag <- parameters[20]
	Munc13_dCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	s <- parameters[24]
	complexinMutBoolean <- parameters[25]
	BasuB <- parameters[26]
	Munc13Boolean <- parameters[27]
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
	kf <- fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh <- (KhDef+complexinMutBoolean*complexin_Kh)
	Cag0 <- Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0 <- Cal0Def*(1+BasuB*Munc13Cal0)
	dCag <- dCagDef*(1+BasuB*Munc13_dCag)
	dCal <- dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0 <- (Cag-Cag0)
	k1f_Ca <- k1f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k2f_Ca <- k2f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k5f_Ca <- k5f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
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
	jac_[3,1] <- Np*s-Vdh*s
	jac_[4,1] <- Np*s-Vdl*s
	jac_[5,1] <- Vdh*s
	jac_[6,1] <- Vdl*s
	jac_[7,1] <- Nu*s-2*Np*s
	jac_[8,1] <- -Nu*s
# column 2
	jac_[2,2] <- -1/taul
# column 3
	jac_[3,3] <- (-(Cag-Cag0Def*(BasuB*Munc13Cag0+1))*s)-(2*Cag0Def*(BasuB*Munc13Cag0+1)*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-k1b
	jac_[5,3] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*s+(2*Cag0Def*(BasuB*Munc13Cag0+1)*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jac_[7,3] <- k1b
# column 4
	jac_[4,4] <- (-(Cag-Cag0Def*(BasuB*Munc13Cag0+1))*s)-(2*Cag0Def*(BasuB*Munc13Cag0+1)*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-k1b
	jac_[6,4] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*s+(2*Cag0Def*(BasuB*Munc13Cag0+1)*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jac_[7,4] <- k1b
# column 5
	jac_[3,5] <- k2b
	jac_[5,5] <- (-0.5*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1)*k34Base)-k2b
	jac_[8,5] <- 0.5*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1)*k34Base
# column 6
	jac_[4,6] <- k2b
	jac_[6,6] <- (-0.5*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het)*k34Base)-k2b
	jac_[8,6] <- 0.5*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het)*k34Base
# column 7
	jac_[3,7] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*s+(2*Cag0Def*(BasuB*Munc13Cag0+1)*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jac_[4,7] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*s+(2*Cag0Def*(BasuB*Munc13Cag0+1)*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jac_[7,7] <- -2*((Cag-Cag0Def*(BasuB*Munc13Cag0+1))*s+(2*Cag0Def*(BasuB*Munc13Cag0+1)*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
# column 8
	jac_[7,8] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*s+(2*Cag0Def*(BasuB*Munc13Cag0+1)*k5f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jac_[8,8] <- (-(Cag-Cag0Def*(BasuB*Munc13Cag0+1))*s)-(2*Cag0Def*(BasuB*Munc13Cag0+1)*k5f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	rownames(jac_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jac_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	return(jac_)
}
# ode parameter Jacobian df(t,y;p)/dp
vesicularFusogenicity_jacp<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k34Base <- parameters[5]
	k5f <- parameters[6]
	taug <- parameters[7]
	taul <- parameters[8]
	dCagDef <- parameters[9]
	dCalDef <- parameters[10]
	KhDef <- parameters[11]
	complexin_Kh <- parameters[12]
	c_ <- parameters[13]
	fus <- parameters[14]
	het <- parameters[15]
	complexinMutEffect <- parameters[16]
	Munc13Effect <- parameters[17]
	Munc13Cag0 <- parameters[18]
	Munc13Cal0 <- parameters[19]
	Munc13_dCag <- parameters[20]
	Munc13_dCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	s <- parameters[24]
	complexinMutBoolean <- parameters[25]
	BasuB <- parameters[26]
	Munc13Boolean <- parameters[27]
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
	kf<-fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh<-(KhDef+complexinMutBoolean*complexin_Kh)
	Cag0<-Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0<-Cal0Def*(1+BasuB*Munc13Cal0)
	dCag<-dCagDef*(1+BasuB*Munc13_dCag)
	dCal<-dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0<-(Cag-Cag0)
	k1f_Ca<-k1f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k2f_Ca<-k2f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k5f_Ca<-k5f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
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
	jacp_ <- matrix(0.0,8,34)
# column 1
	jacp_[3,1] <- (2*Cag0Def*(BasuB*Munc13Cag0+1)*Np)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jacp_[4,1] <- (2*Cag0Def*(BasuB*Munc13Cag0+1)*Np)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jacp_[7,1] <- -(4*Cag0Def*(BasuB*Munc13Cag0+1)*Np)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
# column 2
	jacp_[3,2] <- -Vdh
	jacp_[4,2] <- -Vdl
	jacp_[7,2] <- Vdl+Vdh
# column 3
	jacp_[3,3] <- -(2*Cag0Def*(BasuB*Munc13Cag0+1)*Vdh)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jacp_[4,3] <- -(2*Cag0Def*(BasuB*Munc13Cag0+1)*Vdl)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jacp_[5,3] <- (2*Cag0Def*(BasuB*Munc13Cag0+1)*Vdh)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jacp_[6,3] <- (2*Cag0Def*(BasuB*Munc13Cag0+1)*Vdl)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
# column 4
	jacp_[3,4] <- Vph
	jacp_[4,4] <- Vpl
	jacp_[5,4] <- -Vph
	jacp_[6,4] <- -Vpl
# column 5
	jacp_[5,5] <- -0.5*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1)
	jacp_[6,5] <- -0.5*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het)
	jacp_[8,5] <- 0.5*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1)+0.5*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het)
# column 6
	jacp_[7,6] <- (2*Cag0Def*(BasuB*Munc13Cag0+1)*Nu)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
	jacp_[8,6] <- -(2*Cag0Def*(BasuB*Munc13Cag0+1)*Nu)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)
# column 7
	jacp_[1,7] <- Cag/gsl_pow_2(taug)-(Cag0Def*(BasuB*Munc13Cag0+1))/gsl_pow_2(taug)
# column 8
	jacp_[2,8] <- Cal/gsl_pow_2(taul)-(Cal0Def*(BasuB*Munc13Cal0+1))/gsl_pow_2(taul)
# column 9
# column 10
# column 11
# column 12
# column 13
# column 14
	jacp_[5,14] <- -0.5*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*((1-Munc13Boolean)*het+1)*k34Base
	jacp_[6,14] <- -0.5*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*(1-(1-Munc13Boolean)*het)*k34Base
	jacp_[8,14] <- 0.5*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*((1-Munc13Boolean)*het+1)*k34Base+0.5*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*(1-(1-Munc13Boolean)*het)*k34Base
# column 15
	jacp_[5,15] <- -0.5*(1-Munc13Boolean)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*k34Base
	jacp_[6,15] <- -0.5*(Munc13Boolean-1)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*k34Base
	jacp_[8,15] <- 0.5*(Munc13Boolean-1)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*k34Base+0.5*(1-Munc13Boolean)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*k34Base
# column 16
	jacp_[5,16] <- 0.5*Vph*complexinMutBoolean*fus*((1-Munc13Boolean)*het+1)*k34Base
	jacp_[6,16] <- 0.5*Vpl*complexinMutBoolean*fus*(1-(1-Munc13Boolean)*het)*k34Base
	jacp_[8,16] <- (-0.5*Vph*complexinMutBoolean*fus*((1-Munc13Boolean)*het+1)*k34Base)-0.5*Vpl*complexinMutBoolean*fus*(1-(1-Munc13Boolean)*het)*k34Base
# column 17
	jacp_[5,17] <- -0.5*Munc13Boolean*Vph*fus*((1-Munc13Boolean)*het+1)*k34Base
	jacp_[6,17] <- -0.5*Munc13Boolean*Vpl*fus*(1-(1-Munc13Boolean)*het)*k34Base
	jacp_[8,17] <- 0.5*Munc13Boolean*Vph*fus*((1-Munc13Boolean)*het+1)*k34Base+0.5*Munc13Boolean*Vpl*fus*(1-(1-Munc13Boolean)*het)*k34Base
# column 18
	jacp_[1,18] <- (BasuB*Cag0Def)/taug
	jacp_[3,18] <- Np*((-BasuB*Cag0Def*s)+(2*BasuB*Cag0Def*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*BasuB*gsl_pow_2(Cag0Def)*(BasuB*Munc13Cag0+1)*k1f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))-Vdh*((-BasuB*Cag0Def*s)+(2*BasuB*Cag0Def*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*BasuB*gsl_pow_2(Cag0Def)*(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[4,18] <- Np*((-BasuB*Cag0Def*s)+(2*BasuB*Cag0Def*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*BasuB*gsl_pow_2(Cag0Def)*(BasuB*Munc13Cag0+1)*k1f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))-Vdl*((-BasuB*Cag0Def*s)+(2*BasuB*Cag0Def*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*BasuB*gsl_pow_2(Cag0Def)*(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[5,18] <- Vdh*((-BasuB*Cag0Def*s)+(2*BasuB*Cag0Def*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*BasuB*gsl_pow_2(Cag0Def)*(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[6,18] <- Vdl*((-BasuB*Cag0Def*s)+(2*BasuB*Cag0Def*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*BasuB*gsl_pow_2(Cag0Def)*(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[7,18] <- Nu*((-BasuB*Cag0Def*s)+(2*BasuB*Cag0Def*k5f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*BasuB*gsl_pow_2(Cag0Def)*(BasuB*Munc13Cag0+1)*k5f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))-2*Np*((-BasuB*Cag0Def*s)+(2*BasuB*Cag0Def*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*BasuB*gsl_pow_2(Cag0Def)*(BasuB*Munc13Cag0+1)*k1f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[8,18] <- -Nu*((-BasuB*Cag0Def*s)+(2*BasuB*Cag0Def*k5f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*BasuB*gsl_pow_2(Cag0Def)*(BasuB*Munc13Cag0+1)*k5f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
# column 19
	jacp_[2,19] <- (BasuB*Cal0Def)/taul
# column 20
# column 21
# column 22
# column 23
# column 24
	jacp_[3,24] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*Np-(Cag-Cag0Def*(BasuB*Munc13Cag0+1))*Vdh
	jacp_[4,24] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*Np-(Cag-Cag0Def*(BasuB*Munc13Cag0+1))*Vdl
	jacp_[5,24] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*Vdh
	jacp_[6,24] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*Vdl
	jacp_[7,24] <- (Cag-Cag0Def*(BasuB*Munc13Cag0+1))*Nu-2*(Cag-Cag0Def*(BasuB*Munc13Cag0+1))*Np
	jacp_[8,24] <- -(Cag-Cag0Def*(BasuB*Munc13Cag0+1))*Nu
# column 25
	jacp_[5,25] <- 0.5*Vph*complexinMutEffect*fus*((1-Munc13Boolean)*het+1)*k34Base
	jacp_[6,25] <- 0.5*Vpl*complexinMutEffect*fus*(1-(1-Munc13Boolean)*het)*k34Base
	jacp_[8,25] <- (-0.5*Vph*complexinMutEffect*fus*((1-Munc13Boolean)*het+1)*k34Base)-0.5*Vpl*complexinMutEffect*fus*(1-(1-Munc13Boolean)*het)*k34Base
# column 26
	jacp_[1,26] <- (Cag0Def*Munc13Cag0)/taug
	jacp_[2,26] <- (Cal0Def*Munc13Cal0)/taul
	jacp_[3,26] <- Np*((-Cag0Def*Munc13Cag0*s)+(2*Cag0Def*Munc13Cag0*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*gsl_pow_2(Cag0Def)*Munc13Cag0*(BasuB*Munc13Cag0+1)*k1f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))-Vdh*((-Cag0Def*Munc13Cag0*s)+(2*Cag0Def*Munc13Cag0*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*gsl_pow_2(Cag0Def)*Munc13Cag0*(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[4,26] <- Np*((-Cag0Def*Munc13Cag0*s)+(2*Cag0Def*Munc13Cag0*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*gsl_pow_2(Cag0Def)*Munc13Cag0*(BasuB*Munc13Cag0+1)*k1f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))-Vdl*((-Cag0Def*Munc13Cag0*s)+(2*Cag0Def*Munc13Cag0*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*gsl_pow_2(Cag0Def)*Munc13Cag0*(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[5,26] <- Vdh*((-Cag0Def*Munc13Cag0*s)+(2*Cag0Def*Munc13Cag0*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*gsl_pow_2(Cag0Def)*Munc13Cag0*(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[6,26] <- Vdl*((-Cag0Def*Munc13Cag0*s)+(2*Cag0Def*Munc13Cag0*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*gsl_pow_2(Cag0Def)*Munc13Cag0*(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[7,26] <- Nu*((-Cag0Def*Munc13Cag0*s)+(2*Cag0Def*Munc13Cag0*k5f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*gsl_pow_2(Cag0Def)*Munc13Cag0*(BasuB*Munc13Cag0+1)*k5f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))-2*Np*((-Cag0Def*Munc13Cag0*s)+(2*Cag0Def*Munc13Cag0*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*gsl_pow_2(Cag0Def)*Munc13Cag0*(BasuB*Munc13Cag0+1)*k1f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[8,26] <- -Nu*((-Cag0Def*Munc13Cag0*s)+(2*Cag0Def*Munc13Cag0*k5f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*gsl_pow_2(Cag0Def)*Munc13Cag0*(BasuB*Munc13Cag0+1)*k5f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
# column 27
	jacp_[5,27] <- 0.5*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*het*k34Base-0.5*Munc13Effect*Vph*fus*((1-Munc13Boolean)*het+1)*k34Base
	jacp_[6,27] <- (-0.5*Munc13Effect*Vpl*fus*(1-(1-Munc13Boolean)*het)*k34Base)-0.5*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*het*k34Base
	jacp_[8,27] <- 0.5*Munc13Effect*Vph*fus*((1-Munc13Boolean)*het+1)*k34Base+0.5*Munc13Effect*Vpl*fus*(1-(1-Munc13Boolean)*het)*k34Base+0.5*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*het*k34Base-0.5*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*het*k34Base
# column 28
	jacp_[1,28] <- (BasuB*Munc13Cag0+1)/taug
	jacp_[3,28] <- Np*(((-BasuB*Munc13Cag0)-1)*s+(2*(BasuB*Munc13Cag0+1)*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*Cag0Def*gsl_pow_2(BasuB*Munc13Cag0+1)*k1f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))-Vdh*(((-BasuB*Munc13Cag0)-1)*s+(2*(BasuB*Munc13Cag0+1)*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*Cag0Def*gsl_pow_2(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[4,28] <- Np*(((-BasuB*Munc13Cag0)-1)*s+(2*(BasuB*Munc13Cag0+1)*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*Cag0Def*gsl_pow_2(BasuB*Munc13Cag0+1)*k1f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))-Vdl*(((-BasuB*Munc13Cag0)-1)*s+(2*(BasuB*Munc13Cag0+1)*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*Cag0Def*gsl_pow_2(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[5,28] <- Vdh*(((-BasuB*Munc13Cag0)-1)*s+(2*(BasuB*Munc13Cag0+1)*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*Cag0Def*gsl_pow_2(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[6,28] <- Vdl*(((-BasuB*Munc13Cag0)-1)*s+(2*(BasuB*Munc13Cag0+1)*k2f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*Cag0Def*gsl_pow_2(BasuB*Munc13Cag0+1)*k2f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[7,28] <- Nu*(((-BasuB*Munc13Cag0)-1)*s+(2*(BasuB*Munc13Cag0+1)*k5f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*Cag0Def*gsl_pow_2(BasuB*Munc13Cag0+1)*k5f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))-2*Np*(((-BasuB*Munc13Cag0)-1)*s+(2*(BasuB*Munc13Cag0+1)*k1f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*Cag0Def*gsl_pow_2(BasuB*Munc13Cag0+1)*k1f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
	jacp_[8,28] <- -Nu*(((-BasuB*Munc13Cag0)-1)*s+(2*(BasuB*Munc13Cag0+1)*k5f)/(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS)-(2*Cag0Def*gsl_pow_2(BasuB*Munc13Cag0+1)*k5f)/gsl_pow_2(Cag0Def*(BasuB*Munc13Cag0+1)+CagPHYS))
# column 29
	jacp_[2,29] <- (BasuB*Munc13Cal0+1)/taul
# column 30
# column 31
# column 32
# column 33
# column 34
	rownames(jacp_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jacp_) <- c("k1f", "k1b", "k2f", "k2b", "k34Base", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "complexin_Kh", "c_", "fus", "het", "complexinMutEffect", "Munc13Effect", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "a", "rrp_ss_dr", "s", "complexinMutBoolean", "BasuB", "Munc13Boolean", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(jacp_)
}
# ode Functions F(t,y;p)
vesicularFusogenicity_func<-function(t, state, parameters)
{
	CagPHYS <- 0.1
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k34Base <- parameters[5]
	k5f <- parameters[6]
	taug <- parameters[7]
	taul <- parameters[8]
	dCagDef <- parameters[9]
	dCalDef <- parameters[10]
	KhDef <- parameters[11]
	complexin_Kh <- parameters[12]
	c_ <- parameters[13]
	fus <- parameters[14]
	het <- parameters[15]
	complexinMutEffect <- parameters[16]
	Munc13Effect <- parameters[17]
	Munc13Cag0 <- parameters[18]
	Munc13Cal0 <- parameters[19]
	Munc13_dCag <- parameters[20]
	Munc13_dCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	s <- parameters[24]
	complexinMutBoolean <- parameters[25]
	BasuB <- parameters[26]
	Munc13Boolean <- parameters[27]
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
	kf <- fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh <- (KhDef+complexinMutBoolean*complexin_Kh)
	Cag0 <- Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0 <- Cal0Def*(1+BasuB*Munc13Cal0)
	dCag <- dCagDef*(1+BasuB*Munc13_dCag)
	dCal <- dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0 <- (Cag-Cag0)
	k1f_Ca <- k1f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k2f_Ca <- k2f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k5f_Ca <- k5f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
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
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k34Base <- parameters[5]
	k5f <- parameters[6]
	taug <- parameters[7]
	taul <- parameters[8]
	dCagDef <- parameters[9]
	dCalDef <- parameters[10]
	KhDef <- parameters[11]
	complexin_Kh <- parameters[12]
	c_ <- parameters[13]
	fus <- parameters[14]
	het <- parameters[15]
	complexinMutEffect <- parameters[16]
	Munc13Effect <- parameters[17]
	Munc13Cag0 <- parameters[18]
	Munc13Cal0 <- parameters[19]
	Munc13_dCag <- parameters[20]
	Munc13_dCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	s <- parameters[24]
	complexinMutBoolean <- parameters[25]
	BasuB <- parameters[26]
	Munc13Boolean <- parameters[27]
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
	kf<-fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh<-(KhDef+complexinMutBoolean*complexin_Kh)
	Cag0<-Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0<-Cal0Def*(1+BasuB*Munc13Cal0)
	dCag<-dCagDef*(1+BasuB*Munc13_dCag)
	dCal<-dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0<-(Cag-Cag0)
	k1f_Ca<-k1f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k2f_Ca<-k2f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k5f_Ca<-k5f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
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
	fjac_[1,2] <- ((0.5*pow(Cal, c_-1)*Vph*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, 2*c_-1)*Vph*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_-1)*Vpl*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, 2*c_-1)*Vpl*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjac_[4,2] <- ((0.5*pow(Cal, c_-1)*Vph*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, 2*c_-1)*Vph*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_-1)*Vpl*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, 2*c_-1)*Vpl*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 3
	fjac_[5,3] <- 1
# column 4
	fjac_[5,4] <- 1
# column 5
	fjac_[1,5] <- (0.5*pow(Cal, c_)*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/(EPSC0*(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))
	fjac_[2,5] <- 1
	fjac_[3,5] <- 1/RRP0
	fjac_[4,5] <- (0.5*pow(Cal, c_)*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/((Vpl+Vph)*(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-((0.5*pow(Cal, c_)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/gsl_pow_2(Vpl+Vph)
	fjac_[5,5] <- 1
# column 6
	fjac_[1,6] <- (0.5*pow(Cal, c_)*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/(EPSC0*(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))
	fjac_[2,6] <- 1
	fjac_[3,6] <- 1/RRP0
	fjac_[4,6] <- (0.5*pow(Cal, c_)*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/((Vpl+Vph)*(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-((0.5*pow(Cal, c_)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/gsl_pow_2(Vpl+Vph)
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
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k34Base <- parameters[5]
	k5f <- parameters[6]
	taug <- parameters[7]
	taul <- parameters[8]
	dCagDef <- parameters[9]
	dCalDef <- parameters[10]
	KhDef <- parameters[11]
	complexin_Kh <- parameters[12]
	c_ <- parameters[13]
	fus <- parameters[14]
	het <- parameters[15]
	complexinMutEffect <- parameters[16]
	Munc13Effect <- parameters[17]
	Munc13Cag0 <- parameters[18]
	Munc13Cal0 <- parameters[19]
	Munc13_dCag <- parameters[20]
	Munc13_dCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	s <- parameters[24]
	complexinMutBoolean <- parameters[25]
	BasuB <- parameters[26]
	Munc13Boolean <- parameters[27]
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
	kf<-fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect)
	Kh<-(KhDef+complexinMutBoolean*complexin_Kh)
	Cag0<-Cag0Def*(1+BasuB*Munc13Cag0)
	Cal0<-Cal0Def*(1+BasuB*Munc13Cal0)
	dCag<-dCagDef*(1+BasuB*Munc13_dCag)
	dCal<-dCalDef*(1+BasuB*Munc13_dCal)
	Cag_Cag0<-(Cag-Cag0)
	k1f_Ca<-k1f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k2f_Ca<-k2f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
	k5f_Ca<-k5f*(2*Cag0/(CagPHYS+Cag0)) + s*Cag_Cag0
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
	fjacp_[1,11] <- ((-(0.5*pow(Cal, c_)*Vph*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-(0.5*pow(Cal, c_)*Vpl*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,11] <- ((-(0.5*pow(Cal, c_)*Vph*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-(0.5*pow(Cal, c_)*Vpl*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 12
	fjacp_[1,12] <- ((-(0.5*pow(Cal, c_)*Vph*c_*complexinMutBoolean*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-(0.5*pow(Cal, c_)*Vpl*c_*complexinMutBoolean*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,12] <- ((-(0.5*pow(Cal, c_)*Vph*c_*complexinMutBoolean*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-(0.5*pow(Cal, c_)*Vpl*c_*complexinMutBoolean*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 13
	fjacp_[1,13] <- ((-(0.5*pow(Cal, c_)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)*log(complexinMutBoolean*complexin_Kh+KhDef)+pow(Cal, c_)*log(Cal))*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))+(0.5*pow(Cal, c_)*log(Cal)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, c_)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)*log(complexinMutBoolean*complexin_Kh+KhDef)+pow(Cal, c_)*log(Cal))*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*log(Cal)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,13] <- ((-(0.5*pow(Cal, c_)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)*log(complexinMutBoolean*complexin_Kh+KhDef)+pow(Cal, c_)*log(Cal))*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))+(0.5*pow(Cal, c_)*log(Cal)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, c_)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)*log(complexinMutBoolean*complexin_Kh+KhDef)+pow(Cal, c_)*log(Cal))*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*log(Cal)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 14
	fjacp_[1,14] <- ((0.5*pow(Cal, c_)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,14] <- ((0.5*pow(Cal, c_)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 15
	fjacp_[1,15] <- ((0.5*pow(Cal, c_)*(Munc13Boolean-1)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus)/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*(1-Munc13Boolean)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus)/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,15] <- ((0.5*pow(Cal, c_)*(Munc13Boolean-1)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus)/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*(1-Munc13Boolean)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus)/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 16
	fjacp_[1,16] <- ((-(0.5*pow(Cal, c_)*Vph*complexinMutBoolean*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-(0.5*pow(Cal, c_)*Vpl*complexinMutBoolean*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,16] <- ((-(0.5*pow(Cal, c_)*Vph*complexinMutBoolean*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-(0.5*pow(Cal, c_)*Vpl*complexinMutBoolean*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 17
	fjacp_[1,17] <- ((0.5*pow(Cal, c_)*Munc13Boolean*Vph*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Munc13Boolean*Vpl*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,17] <- ((0.5*pow(Cal, c_)*Munc13Boolean*Vph*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Munc13Boolean*Vpl*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 18
# column 19
# column 20
# column 21
# column 22
# column 23
# column 24
# column 25
	fjacp_[1,25] <- ((-(0.5*pow(Cal, c_)*Vph*complexinMutEffect*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-(0.5*pow(Cal, c_)*Vph*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*complexin_Kh*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, c_)*Vpl*complexinMutEffect*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, c_)*Vpl*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*complexin_Kh*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,25] <- ((-(0.5*pow(Cal, c_)*Vph*complexinMutEffect*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))-(0.5*pow(Cal, c_)*Vph*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*complexin_Kh*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*((1-Munc13Boolean)*het+1))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, c_)*Vpl*complexinMutEffect*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, c_)*Vpl*c_*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*complexin_Kh*pow(complexinMutBoolean*complexin_Kh+KhDef, c_-1)*fus*(1-(1-Munc13Boolean)*het))/gsl_pow_2(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 26
# column 27
	fjacp_[1,27] <- ((0.5*pow(Cal, c_)*Munc13Effect*Vph*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Munc13Effect*Vpl*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*het)/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, c_)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*het)/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0
	fjacp_[4,27] <- ((0.5*pow(Cal, c_)*Munc13Effect*Vph*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Munc13Effect*Vpl*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*het)/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))-(0.5*pow(Cal, c_)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*het)/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph)
# column 28
# column 29
# column 30
	fjacp_[3,30] <- -(Vpl+Vph)/gsl_pow_2(RRP0)
# column 31
	fjacp_[1,31] <- -((0.5*pow(Cal, c_)*Vph*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*((1-Munc13Boolean)*het+1))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_))+(0.5*pow(Cal, c_)*Vpl*((-complexinMutBoolean*complexinMutEffect)+Munc13Boolean*Munc13Effect+1)*fus*(1-(1-Munc13Boolean)*het))/(pow(complexinMutBoolean*complexin_Kh+KhDef, c_)+pow(Cal, c_)))/gsl_pow_2(EPSC0)
# column 32
# column 33
# column 34
	rownames(fjacp_) <- c("EPSC", "RRP", "RRP1", "PvR", "Ntot_rec", "p3_and_p4_are_probabilities", "pl_and_ph_are_probabilities", "cMutE_is_small")
	colnames(fjacp_) <- c("k1f", "k1b", "k2f", "k2b", "k34Base", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "complexin_Kh", "c_", "fus", "het", "complexinMutEffect", "Munc13Effect", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "a", "rrp_ss_dr", "s", "complexinMutBoolean", "BasuB", "Munc13Boolean", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(fjacp_)
}
# ode default parameters; can depend on constants, and time  of initialization
vesicularFusogenicity_default<-function(t=0.0)
{
	CagPHYS <- 0.1
	parameters <- vector(mode='numeric',len=34)
	parameters[1] <- 2.66639324242845
	parameters[2] <- 0.0228024441141283
	parameters[3] <- 1.76189896320201
	parameters[4] <- 0.0235433684871793
	parameters[5] <- 0.00115306184101007
	parameters[6] <- 0.275676914936715
	parameters[7] <- 0.026076632109932
	parameters[8] <- 0.184987762730133
	parameters[9] <- 0.411478738768377
	parameters[10] <- 0.262767167737283
	parameters[11] <- 0.0579410418396036
	parameters[12] <- 0.283163779240949
	parameters[13] <- 3.2209271338053
	parameters[14] <- 0.089593189981798
	parameters[15] <- 0.163331067297283
	parameters[16] <- 0.135511795618326
	parameters[17] <- 4.24585736089191
	parameters[18] <- 2.56726027074958
	parameters[19] <- 1.42707303472271
	parameters[20] <- 0.370013355453805
	parameters[21] <- 3.4265557328453
	parameters[22] <- 0.00311926448137607
	parameters[23] <- 2879.41193204352
	parameters[24] <- 1.32895446307771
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
	names(parameters) <- c("k1f", "k1b", "k2f", "k2b", "k34Base", "k5f", "taug", "taul", "dCagDef", "dCalDef", "KhDef", "complexin_Kh", "c_", "fus", "het", "complexinMutEffect", "Munc13Effect", "Munc13Cag0", "Munc13Cal0", "Munc13_dCag", "Munc13_dCal", "a", "rrp_ss_dr", "s", "complexinMutBoolean", "BasuB", "Munc13Boolean", "Cag0Def", "Cal0Def", "RRP0", "EPSC0", "relSize", "rrp_ss", "b")
	return(parameters);
}
# ode initial values
vesicularFusogenicity_init<-function(t=0.0, parameters=NA)
{
	CagPHYS<-0.1
	k1f <- parameters[1]
	k1b <- parameters[2]
	k2f <- parameters[3]
	k2b <- parameters[4]
	k34Base <- parameters[5]
	k5f <- parameters[6]
	taug <- parameters[7]
	taul <- parameters[8]
	dCagDef <- parameters[9]
	dCalDef <- parameters[10]
	KhDef <- parameters[11]
	complexin_Kh <- parameters[12]
	c_ <- parameters[13]
	fus <- parameters[14]
	het <- parameters[15]
	complexinMutEffect <- parameters[16]
	Munc13Effect <- parameters[17]
	Munc13Cag0 <- parameters[18]
	Munc13Cal0 <- parameters[19]
	Munc13_dCag <- parameters[20]
	Munc13_dCal <- parameters[21]
	a <- parameters[22]
	rrp_ss_dr <- parameters[23]
	s <- parameters[24]
	complexinMutBoolean <- parameters[25]
	BasuB <- parameters[26]
	Munc13Boolean <- parameters[27]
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
