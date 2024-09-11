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
	dCag <- parameters[10]
	dCal <- parameters[11]
	Kh <- parameters[12]
	c <- parameters[13]
	p3 <- parameters[14]
	p4 <- parameters[15]
	Ntot <- parameters[16]
	kf <- parameters[17]
	Cag0 <- parameters[18]
	Cal0 <- parameters[19]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	pl <- kf*p3*Cal^c/(Cal^c+Kh^c)
	ph <- kf*p4*Cal^c/(Cal^c+Kh^c)
	k1f_Ca <- k1f*(Cag/Cag0)
	k2f_Ca <- k2f*(Cag/Cag0)
	k5f_Ca <- k5f*(Cag/Cag0)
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
	f_[1] <- +ReactionFlux1
	f_[2] <- +ReactionFlux2
	f_[3] <- +ReactionFlux3-ReactionFlux4
	f_[4] <- +ReactionFlux7-ReactionFlux8
	f_[5] <- +ReactionFlux4-ReactionFlux5
	f_[6] <- +ReactionFlux8-ReactionFlux9
	f_[7] <- -ReactionFlux3+ReactionFlux6-ReactionFlux7
	f_[8] <- +ReactionFlux5-ReactionFlux6+ReactionFlux9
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
	dCag <- parameters[10]
	dCal <- parameters[11]
	Kh <- parameters[12]
	c <- parameters[13]
	p3 <- parameters[14]
	p4 <- parameters[15]
	Ntot <- parameters[16]
	kf <- parameters[17]
	Cag0 <- parameters[18]
	Cal0 <- parameters[19]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	pl <- kf*p3*Cal^c/(Cal^c+Kh^c)
	ph <- kf*p4*Cal^c/(Cal^c+Kh^c)
	k1f_Ca <- k1f*(Cag/Cag0)
	k2f_Ca <- k2f*(Cag/Cag0)
	k5f_Ca <- k5f*(Cag/Cag0)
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
	jac_[3,1] <- (Np*k1f)/Cag0-(Vdh*k2f)/Cag0
	jac_[4,1] <- (Np*k1f)/Cag0-(Vdl*k2f)/Cag0
	jac_[5,1] <- (Vdh*k2f)/Cag0
	jac_[6,1] <- (Vdl*k2f)/Cag0
	jac_[7,1] <- (Nu*k5f)/Cag0-(2*Np*k1f)/Cag0
	jac_[8,1] <- -(Nu*k5f)/Cag0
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
	jac_[3,3] <- (-(Cag*k2f)/Cag0)-k1b
	jac_[4,3] <- 0
	jac_[5,3] <- (Cag*k2f)/Cag0
	jac_[6,3] <- 0
	jac_[7,3] <- k1b
	jac_[8,3] <- 0
# column 4
	jac_[1,4] <- 0
	jac_[2,4] <- 0
	jac_[3,4] <- 0
	jac_[4,4] <- (-(Cag*k2f)/Cag0)-k1b
	jac_[5,4] <- 0
	jac_[6,4] <- (Cag*k2f)/Cag0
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
	jac_[3,7] <- (Cag*k1f)/Cag0
	jac_[4,7] <- (Cag*k1f)/Cag0
	jac_[5,7] <- 0
	jac_[6,7] <- 0
	jac_[7,7] <- -(2*Cag*k1f)/Cag0
	jac_[8,7] <- 0
# column 8
	jac_[1,8] <- 0
	jac_[2,8] <- 0
	jac_[3,8] <- 0
	jac_[4,8] <- 0
	jac_[5,8] <- 0
	jac_[6,8] <- 0
	jac_[7,8] <- (Cag*k5f)/Cag0
	jac_[8,8] <- -(Cag*k5f)/Cag0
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
	dCag <- parameters[10]
	dCal <- parameters[11]
	Kh <- parameters[12]
	c <- parameters[13]
	p3 <- parameters[14]
	p4 <- parameters[15]
	Ntot <- parameters[16]
	kf <- parameters[17]
	Cag0 <- parameters[18]
	Cal0 <- parameters[19]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	pl<-kf*p3*Cal^c/(Cal^c+Kh^c)
	ph<-kf*p4*Cal^c/(Cal^c+Kh^c)
	k1f_Ca<-k1f*(Cag/Cag0)
	k2f_Ca<-k2f*(Cag/Cag0)
	k5f_Ca<-k5f*(Cag/Cag0)
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	jacp_ <- matrix(NA,8,19)
# column 1
	jacp_[1,1] <- 0
	jacp_[2,1] <- 0
	jacp_[3,1] <- (Cag*Np)/Cag0
	jacp_[4,1] <- (Cag*Np)/Cag0
	jacp_[5,1] <- 0
	jacp_[6,1] <- 0
	jacp_[7,1] <- -(2*Cag*Np)/Cag0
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
	jacp_[3,3] <- -(Cag*Vdh)/Cag0
	jacp_[4,3] <- -(Cag*Vdl)/Cag0
	jacp_[5,3] <- (Cag*Vdh)/Cag0
	jacp_[6,3] <- (Cag*Vdl)/Cag0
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
	jacp_[7,7] <- (Cag*Nu)/Cag0
	jacp_[8,7] <- -(Cag*Nu)/Cag0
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
	jacp_[1,18] <- 1/taug
	jacp_[2,18] <- 0
	jacp_[3,18] <- (Cag*Vdh*k2f)/Cag0^2-(Cag*Np*k1f)/Cag0^2
	jacp_[4,18] <- (Cag*Vdl*k2f)/Cag0^2-(Cag*Np*k1f)/Cag0^2
	jacp_[5,18] <- -(Cag*Vdh*k2f)/Cag0^2
	jacp_[6,18] <- -(Cag*Vdl*k2f)/Cag0^2
	jacp_[7,18] <- (2*Cag*Np*k1f)/Cag0^2-(Cag*Nu*k5f)/Cag0^2
	jacp_[8,18] <- (Cag*Nu*k5f)/Cag0^2
# column 19
	jacp_[1,19] <- 0
	jacp_[2,19] <- 1/taul
	jacp_[3,19] <- 0
	jacp_[4,19] <- 0
	jacp_[5,19] <- 0
	jacp_[6,19] <- 0
	jacp_[7,19] <- 0
	jacp_[8,19] <- 0
	rownames(jacp_) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	colnames(jacp_) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCag", "dCal", "Kh", "c", "p3", "p4", "Ntot", "kf", "Cag0", "Cal0")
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
	dCag <- parameters[10]
	dCal <- parameters[11]
	Kh <- parameters[12]
	c <- parameters[13]
	p3 <- parameters[14]
	p4 <- parameters[15]
	Ntot <- parameters[16]
	kf <- parameters[17]
	Cag0 <- parameters[18]
	Cal0 <- parameters[19]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	pl <- kf*p3*Cal^c/(Cal^c+Kh^c)
	ph <- kf*p4*Cal^c/(Cal^c+Kh^c)
	k1f_Ca <- k1f*(Cag/Cag0)
	k2f_Ca <- k2f*(Cag/Cag0)
	k5f_Ca <- k5f*(Cag/Cag0)
	ReactionFlux1 <- Cag0/taug-Cag/taug
	ReactionFlux2 <- Cal0/taul-Cal/taul
	ReactionFlux3 <- k1f_Ca*Np-k1b*Vdh
	ReactionFlux4 <- k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5 <- k4f*Vph
	ReactionFlux6 <- k5f_Ca*Nu
	ReactionFlux7 <- k1f_Ca*Np-k1b*Vdl
	ReactionFlux8 <- k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9 <- k3f*Vpl
	func_ <- vector(mode='numeric',len=7)
	func_[1] <- ph*Vph+pl*Vpl # EPSC
	func_[2] <- Vph+Vpl # RRP
	func_[3] <- (ph*Vph+pl*Vpl)/(Vph+Vpl) # PvR
	func_[4] <- Vph+Vpl+Vdh+Vdl+Nu+Np # Ntot_rec
	func_[5] <- k3f<k4f # k3f_lt_k4f
	func_[6] <- p3<p4 # p3_lt_p4
	func_[7] <- (p3<=1.0)*(p4<=1.0)*(p3>=0.0)*(p4>=0.0) # p3_and_p4_are_probabilities
	names(func_) <- c("EPSC", "RRP", "PvR", "Ntot_rec", "k3f_lt_k4f", "p3_lt_p4", "p3_and_p4_are_probabilities")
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
	dCag <- parameters[10]
	dCal <- parameters[11]
	Kh <- parameters[12]
	c <- parameters[13]
	p3 <- parameters[14]
	p4 <- parameters[15]
	Ntot <- parameters[16]
	kf <- parameters[17]
	Cag0 <- parameters[18]
	Cal0 <- parameters[19]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	pl<-kf*p3*Cal^c/(Cal^c+Kh^c)
	ph<-kf*p4*Cal^c/(Cal^c+Kh^c)
	k1f_Ca<-k1f*(Cag/Cag0)
	k2f_Ca<-k2f*(Cag/Cag0)
	k5f_Ca<-k5f*(Cag/Cag0)
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	fjac_ <- matrix(NA,7,8)
# column 1
	fjac_[1,1] <- 0
	fjac_[2,1] <- 0
	fjac_[3,1] <- 0
	fjac_[4,1] <- 0
	fjac_[5,1] <- 0
	fjac_[6,1] <- 0
	fjac_[7,1] <- 0
# column 2
	fjac_[1,2] <- 0
	fjac_[2,2] <- 0
	fjac_[3,2] <- 0
	fjac_[4,2] <- 0
	fjac_[5,2] <- 0
	fjac_[6,2] <- 0
	fjac_[7,2] <- 0
# column 3
	fjac_[1,3] <- 0
	fjac_[2,3] <- 0
	fjac_[3,3] <- 0
	fjac_[4,3] <- 1
	fjac_[5,3] <- 0
	fjac_[6,3] <- 0
	fjac_[7,3] <- 0
# column 4
	fjac_[1,4] <- 0
	fjac_[2,4] <- 0
	fjac_[3,4] <- 0
	fjac_[4,4] <- 1
	fjac_[5,4] <- 0
	fjac_[6,4] <- 0
	fjac_[7,4] <- 0
# column 5
	fjac_[1,5] <- (kf*p4)/2
	fjac_[2,5] <- 1
	fjac_[3,5] <- (kf*p4)/(2*(Vpl+Vph))-((Vph*kf*p4)/2+(Vpl*kf*p3)/2)/(Vpl+Vph)^2
	fjac_[4,5] <- 1
	fjac_[5,5] <- 0
	fjac_[6,5] <- 0
	fjac_[7,5] <- 0
# column 6
	fjac_[1,6] <- (kf*p3)/2
	fjac_[2,6] <- 1
	fjac_[3,6] <- (kf*p3)/(2*(Vpl+Vph))-((Vph*kf*p4)/2+(Vpl*kf*p3)/2)/(Vpl+Vph)^2
	fjac_[4,6] <- 1
	fjac_[5,6] <- 0
	fjac_[6,6] <- 0
	fjac_[7,6] <- 0
# column 7
	fjac_[1,7] <- 0
	fjac_[2,7] <- 0
	fjac_[3,7] <- 0
	fjac_[4,7] <- 1
	fjac_[5,7] <- 0
	fjac_[6,7] <- 0
	fjac_[7,7] <- 0
# column 8
	fjac_[1,8] <- 0
	fjac_[2,8] <- 0
	fjac_[3,8] <- 0
	fjac_[4,8] <- 1
	fjac_[5,8] <- 0
	fjac_[6,8] <- 0
	fjac_[7,8] <- 0
	rownames(fjac_) <- c("EPSC", "RRP", "PvR", "Ntot_rec", "k3f_lt_k4f", "p3_lt_p4", "p3_and_p4_are_probabilities")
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
	dCag <- parameters[10]
	dCal <- parameters[11]
	Kh <- parameters[12]
	c <- parameters[13]
	p3 <- parameters[14]
	p4 <- parameters[15]
	Ntot <- parameters[16]
	kf <- parameters[17]
	Cag0 <- parameters[18]
	Cal0 <- parameters[19]
	Cag <- state[1]
	Cal <- state[2]
	Vdh <- state[3]
	Vdl <- state[4]
	Vph <- state[5]
	Vpl <- state[6]
	Np <- state[7]
	Nu <- state[8]
	pl<-kf*p3*Cal^c/(Cal^c+Kh^c)
	ph<-kf*p4*Cal^c/(Cal^c+Kh^c)
	k1f_Ca<-k1f*(Cag/Cag0)
	k2f_Ca<-k2f*(Cag/Cag0)
	k5f_Ca<-k5f*(Cag/Cag0)
	ReactionFlux1<-Cag0/taug-Cag/taug
	ReactionFlux2<-Cal0/taul-Cal/taul
	ReactionFlux3<-k1f_Ca*Np-k1b*Vdh
	ReactionFlux4<-k2f_Ca*Vdh-k2b*Vph
	ReactionFlux5<-k4f*Vph
	ReactionFlux6<-k5f_Ca*Nu
	ReactionFlux7<-k1f_Ca*Np-k1b*Vdl
	ReactionFlux8<-k2f_Ca*Vdl-k2b*Vpl
	ReactionFlux9<-k3f*Vpl
	fjacp_ <- matrix(NA,7,19)
# column 1
	fjacp_[1,1] <- 0
	fjacp_[2,1] <- 0
	fjacp_[3,1] <- 0
	fjacp_[4,1] <- 0
	fjacp_[5,1] <- 0
	fjacp_[6,1] <- 0
	fjacp_[7,1] <- 0
# column 2
	fjacp_[1,2] <- 0
	fjacp_[2,2] <- 0
	fjacp_[3,2] <- 0
	fjacp_[4,2] <- 0
	fjacp_[5,2] <- 0
	fjacp_[6,2] <- 0
	fjacp_[7,2] <- 0
# column 3
	fjacp_[1,3] <- 0
	fjacp_[2,3] <- 0
	fjacp_[3,3] <- 0
	fjacp_[4,3] <- 0
	fjacp_[5,3] <- 0
	fjacp_[6,3] <- 0
	fjacp_[7,3] <- 0
# column 4
	fjacp_[1,4] <- 0
	fjacp_[2,4] <- 0
	fjacp_[3,4] <- 0
	fjacp_[4,4] <- 0
	fjacp_[5,4] <- 0
	fjacp_[6,4] <- 0
	fjacp_[7,4] <- 0
# column 5
	fjacp_[1,5] <- 0
	fjacp_[2,5] <- 0
	fjacp_[3,5] <- 0
	fjacp_[4,5] <- 0
	fjacp_[5,5] <- 0
	fjacp_[6,5] <- 0
	fjacp_[7,5] <- 0
# column 6
	fjacp_[1,6] <- 0
	fjacp_[2,6] <- 0
	fjacp_[3,6] <- 0
	fjacp_[4,6] <- 0
	fjacp_[5,6] <- 0
	fjacp_[6,6] <- 0
	fjacp_[7,6] <- 0
# column 7
	fjacp_[1,7] <- 0
	fjacp_[2,7] <- 0
	fjacp_[3,7] <- 0
	fjacp_[4,7] <- 0
	fjacp_[5,7] <- 0
	fjacp_[6,7] <- 0
	fjacp_[7,7] <- 0
# column 8
	fjacp_[1,8] <- 0
	fjacp_[2,8] <- 0
	fjacp_[3,8] <- 0
	fjacp_[4,8] <- 0
	fjacp_[5,8] <- 0
	fjacp_[6,8] <- 0
	fjacp_[7,8] <- 0
# column 9
	fjacp_[1,9] <- 0
	fjacp_[2,9] <- 0
	fjacp_[3,9] <- 0
	fjacp_[4,9] <- 0
	fjacp_[5,9] <- 0
	fjacp_[6,9] <- 0
	fjacp_[7,9] <- 0
# column 10
	fjacp_[1,10] <- 0
	fjacp_[2,10] <- 0
	fjacp_[3,10] <- 0
	fjacp_[4,10] <- 0
	fjacp_[5,10] <- 0
	fjacp_[6,10] <- 0
	fjacp_[7,10] <- 0
# column 11
	fjacp_[1,11] <- 0
	fjacp_[2,11] <- 0
	fjacp_[3,11] <- 0
	fjacp_[4,11] <- 0
	fjacp_[5,11] <- 0
	fjacp_[6,11] <- 0
	fjacp_[7,11] <- 0
# column 12
	fjacp_[1,12] <- 0
	fjacp_[2,12] <- 0
	fjacp_[3,12] <- 0
	fjacp_[4,12] <- 0
	fjacp_[5,12] <- 0
	fjacp_[6,12] <- 0
	fjacp_[7,12] <- 0
# column 13
	fjacp_[1,13] <- 0
	fjacp_[2,13] <- 0
	fjacp_[3,13] <- 0
	fjacp_[4,13] <- 0
	fjacp_[5,13] <- 0
	fjacp_[6,13] <- 0
	fjacp_[7,13] <- 0
# column 14
	fjacp_[1,14] <- (Vpl*kf)/2
	fjacp_[2,14] <- 0
	fjacp_[3,14] <- (Vpl*kf)/(2*(Vpl+Vph))
	fjacp_[4,14] <- 0
	fjacp_[5,14] <- 0
	fjacp_[6,14] <- 0
	fjacp_[7,14] <- 0
# column 15
	fjacp_[1,15] <- (Vph*kf)/2
	fjacp_[2,15] <- 0
	fjacp_[3,15] <- (Vph*kf)/(2*(Vpl+Vph))
	fjacp_[4,15] <- 0
	fjacp_[5,15] <- 0
	fjacp_[6,15] <- 0
	fjacp_[7,15] <- 0
# column 16
	fjacp_[1,16] <- 0
	fjacp_[2,16] <- 0
	fjacp_[3,16] <- 0
	fjacp_[4,16] <- 0
	fjacp_[5,16] <- 0
	fjacp_[6,16] <- 0
	fjacp_[7,16] <- 0
# column 17
	fjacp_[1,17] <- (Vph*p4)/2+(Vpl*p3)/2
	fjacp_[2,17] <- 0
	fjacp_[3,17] <- ((Vph*p4)/2+(Vpl*p3)/2)/(Vpl+Vph)
	fjacp_[4,17] <- 0
	fjacp_[5,17] <- 0
	fjacp_[6,17] <- 0
	fjacp_[7,17] <- 0
# column 18
	fjacp_[1,18] <- 0
	fjacp_[2,18] <- 0
	fjacp_[3,18] <- 0
	fjacp_[4,18] <- 0
	fjacp_[5,18] <- 0
	fjacp_[6,18] <- 0
	fjacp_[7,18] <- 0
# column 19
	fjacp_[1,19] <- 0
	fjacp_[2,19] <- 0
	fjacp_[3,19] <- 0
	fjacp_[4,19] <- 0
	fjacp_[5,19] <- 0
	fjacp_[6,19] <- 0
	fjacp_[7,19] <- 0
	rownames(fjacp_) <- c("EPSC", "RRP", "PvR", "Ntot_rec", "k3f_lt_k4f", "p3_lt_p4", "p3_and_p4_are_probabilities")
	colnames(fjacp_) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCag", "dCal", "Kh", "c", "p3", "p4", "Ntot", "kf", "Cag0", "Cal0")
	return(fjacp_)
}
# ode default parameters; can depend on constants, and time  of initialization
vesicularFusogenicity_default<-function(t=0.0)
{
	parameters <- vector(mode='numeric',len=19)
	parameters[1] <- 0.774596669241483
	parameters[2] <- 0.0144913767461894
	parameters[3] <- 0.774596669241483
	parameters[4] <- 0.0144913767461894
	parameters[5] <- 0.00178885438199983
	parameters[6] <- 0.00179164728671689
	parameters[7] <- 0.774596669241483
	parameters[8] <- 0.158113883008419
	parameters[9] <- 0.0547722557505166
	parameters[10] <- 0.438634243989226
	parameters[11] <- 7.07106781186547
	parameters[12] <- 0.0316227766016838
	parameters[13] <- 3.87298334620742
	parameters[14] <- 0.00316227766016838
	parameters[15] <- 0.0033166247903554
	parameters[16] <- 5477.22557505166
	parameters[17] <- 1
	parameters[18] <- 0.1
	parameters[19] <- 0.1
	names(parameters) <- c("k1f", "k1b", "k2f", "k2b", "k3f", "k4f", "k5f", "taug", "taul", "dCag", "dCal", "Kh", "c", "p3", "p4", "Ntot", "kf", "Cag0", "Cal0")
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
	dCag <- parameters[10]
	dCal <- parameters[11]
	Kh <- parameters[12]
	c <- parameters[13]
	p3 <- parameters[14]
	p4 <- parameters[15]
	Ntot <- parameters[16]
	kf <- parameters[17]
	Cag0 <- parameters[18]
	Cal0 <- parameters[19]
	# the initial value may depend on the parameters. 
	state<-vector(mode='numeric',len=8)
	state[1] <- 0.1
	state[2] <- 0.1
	state[3] <- 0
	state[4] <- 0
	state[5] <- 0
	state[6] <- 0
	state[7] <- 0
	state[8] <- Ntot
	names(state) <- c("Cag", "Cal", "Vdh", "Vdl", "Vph", "Vpl", "Np", "Nu")
	return(state)
}
model<-list(vf=vesicularFusogenicity_vf, jac=vesicularFusogenicity_jac, jacp=vesicularFusogenicity_jacp, func=vesicularFusogenicity_func, funcJac=vesicularFusogenicity_funcJac, funcJacp=vesicularFusogenicity_funcJacp, init=vesicularFusogenicity_init, par=vesicularFusogenicity_default, name="vesicularFusogenicity")
