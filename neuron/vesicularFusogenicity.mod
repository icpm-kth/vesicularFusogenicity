TITLE vesicularFusogenicity
COMMENT
	automatically generated from an SBtab file
	date: Tue Nov 11 14:50:08 2025
ENDCOMMENT
NEURON {
	SUFFIX vesicularFusogenicity : OR perhaps POINT_PROCESS ?
	RANGE cplxMutB : input
	RANGE BasuCaB : input
	RANGE Munc13MutB : input
	RANGE Cag0Def : input
	RANGE Cal0Def : input
	RANGE RRP0 : input
	RANGE EPSC0 : input
	RANGE srrp : input
	RANGE NtotAbs : input
	RANGE EPSC, RRP, RRP1, PvR, Ntot_rec, cMutE_is_small : output
	RANGE kfus : assigned
	RANGE Kh : assigned
	RANGE Cag0 : assigned
	RANGE Cal0 : assigned
	RANGE dCag : assigned
	RANGE dCal : assigned
	RANGE Cag_Cag0 : assigned
	RANGE CagPhysRatio : assigned
	RANGE k1f_Ca : assigned
	RANGE k2f_Ca : assigned
	RANGE k4_Ca : assigned
	RANGE notKIB : assigned
	RANGE q_minus : assigned
	RANGE q_plus : assigned
	RANGE k3minus : assigned
	RANGE k3plus : assigned
	RANGE c1 : assigned
	RANGE CaStep : assigned
	RANGE p3_minus_Ca : assigned
	RANGE p3_plus_Ca : assigned
	RANGE Cag, Cal, Vdh, Vdl, Vph, Vpl, Np, Nu : compound
}
CONSTANT {
	CagPHYS = 0.1 (microM) : a constant
}
PARAMETER {
	k1f0 = 0.137118 (/s): does not appear in reactions.
	k1f1 = 0.343874 (/s): does not appear in reactions.
	k1b = 0.0876443 (/s): Np<=>Vdh, Np<=>Vdl
	k2f0 = 8.57173 (/s): does not appear in reactions.
	k2f1 = 46.4375 (/s): does not appear in reactions.
	k2b = 0.00025276 (1): Vdh<=>Vph, Vdl<=>Vpl
	k3 = 0.0135364 (/s): does not appear in reactions.
	k4f0 = 112.881 (/s): does not appear in reactions.
	k4f1 = 79.0703 (/s): does not appear in reactions.
	tau_g = 0.107288 (s): NULL <=>Cag
	tau_l = 0.415389 (s): NULL <=>Cal
	dCagDef = 0.410707 (microM): does not appear in reactions.
	dCalDef = 82.9367 (microM): does not appear in reactions.
	KhDef = 2.69114 (microM): does not appear in reactions.
	cplxKh = 76.5072 (microM): does not appear in reactions.
	c0 = 3.56609 (1): does not appear in reactions.
	kfusDef = 0.151651 (1): does not appear in reactions.
	khet = 0.339112 (1): does not appear in reactions.
	cplxMutEff = 0.346547 (/s): does not appear in reactions.
	Munc13Eff = 2.89588 (/s): does not appear in reactions.
	Munc13Cag0 = 1.01411 (1): does not appear in reactions.
	Munc13Cal0 = 0.22286 (1): does not appear in reactions.
	Munc13_dCag = 0.105072 (1): does not appear in reactions.
	Munc13_dCal = 0.317507 (1): does not appear in reactions.
	NtotRel = 0.0229156 (1): does not appear in reactions.
	srrp_dr = 21.4831 (1): does not appear in reactions.
	cplxMutB  = 0 (1) : an input
	BasuCaB  = 0 (1) : an input
	Munc13MutB  = 0 (1) : an input
	Cag0Def  = 0.1 (microM) : an input
	Cal0Def  = 0.1 (microM) : an input
	RRP0  = 100 (1) : an input
	EPSC0  = 100 (1) : an input
	srrp  = 10000 (1) : an input
	NtotAbs  = 0 (1) : an input
}
ASSIGNED {
	time (millisecond) : alias for t
	kfus : a pre-defined algebraic expression
	Kh : a pre-defined algebraic expression
	Cag0 : a pre-defined algebraic expression
	Cal0 : a pre-defined algebraic expression
	dCag : a pre-defined algebraic expression
	dCal : a pre-defined algebraic expression
	Cag_Cag0 : a pre-defined algebraic expression
	CagPhysRatio : a pre-defined algebraic expression
	k1f_Ca : a pre-defined algebraic expression
	k2f_Ca : a pre-defined algebraic expression
	k4_Ca : a pre-defined algebraic expression
	notKIB : a pre-defined algebraic expression
	q_minus : a pre-defined algebraic expression
	q_plus : a pre-defined algebraic expression
	k3minus : a pre-defined algebraic expression
	k3plus : a pre-defined algebraic expression
	c1 : a pre-defined algebraic expression
	CaStep : a pre-defined algebraic expression
	p3_minus_Ca : a pre-defined algebraic expression
	p3_plus_Ca : a pre-defined algebraic expression
	ReactionFlux1 : a flux, for use in DERIVATIVE mechanism
	ReactionFlux2 : a flux, for use in DERIVATIVE mechanism
	ReactionFlux3 : a flux, for use in DERIVATIVE mechanism
	ReactionFlux4 : a flux, for use in DERIVATIVE mechanism
	ReactionFlux5 : a flux, for use in DERIVATIVE mechanism
	ReactionFlux6 : a flux, for use in DERIVATIVE mechanism
	ReactionFlux7 : a flux, for use in DERIVATIVE mechanism
	ReactionFlux8 : a flux, for use in DERIVATIVE mechanism
	ReactionFlux9 : a flux, for use in DERIVATIVE mechanism
	EPSC : an observable
	RRP : an observable
	RRP1 : an observable
	PvR : an observable
	Ntot_rec : an observable
	cMutE_is_small : an observable
}
PROCEDURE assign_calculated_values() {
	time = t : an alias for the time variable, if needed.
	kfus = kfusDef*(1 - cplxMutB*cplxMutEff + Munc13MutB*Munc13Eff) : assignment for expression kfus
	Kh = (KhDef+cplxMutB*cplxKh) : assignment for expression Kh
	Cag0 = Cag0Def*(1+BasuCaB*Munc13Cag0) : assignment for expression Cag0
	Cal0 = Cal0Def*(1+BasuCaB*Munc13Cal0) : assignment for expression Cal0
	dCag = dCagDef*(1+BasuCaB*Munc13_dCag) : assignment for expression dCag
	dCal = dCalDef*(1+BasuCaB*Munc13_dCal) : assignment for expression dCal
	Cag_Cag0 = (Cag-Cag0) : assignment for expression Cag_Cag0
	CagPhysRatio = (2*Cag0/(CagPHYS+Cag0)) : assignment for expression CagPhysRatio
	k1f_Ca = k1f0*CagPhysRatio + k1f1*Cag_Cag0 : assignment for expression k1f_Ca
	k2f_Ca = k2f0*CagPhysRatio + k2f1*Cag_Cag0 : assignment for expression k2f_Ca
	k4_Ca = k4f0*CagPhysRatio + k4f1*Cag_Cag0 : assignment for expression k4_Ca
	notKIB = (1-Munc13MutB) : assignment for expression notKIB
	q_minus = kfus*(1-khet*notKIB)*0.5 : assignment for expression q_minus
	q_plus = kfus*(1+khet*notKIB)*0.5 : assignment for expression q_plus
	k3minus = q_minus*k3 : assignment for expression k3minus
	k3plus = q_plus*k3 : assignment for expression k3plus
	c1 = (1+c0) : assignment for expression c1
	CaStep = Cal^c1/(Cal^c1+Kh^c1) : assignment for expression CaStep
	p3_minus_Ca = q_minus*CaStep : assignment for expression p3_minus_Ca
	p3_plus_Ca = q_plus*CaStep : assignment for expression p3_plus_Ca
	ReactionFlux1 = Cag0/tau_g-Cag/tau_g : flux expression ReactionFlux1
	ReactionFlux2 = Cal0/tau_l-Cal/tau_l : flux expression ReactionFlux2
	ReactionFlux3 = k1f_Ca*Np-k1b*Vdh : flux expression ReactionFlux3
	ReactionFlux4 = k2f_Ca*Vdh-k2b*Vph : flux expression ReactionFlux4
	ReactionFlux5 = k3plus*Vph : flux expression ReactionFlux5
	ReactionFlux6 = k4_Ca*Nu : flux expression ReactionFlux6
	ReactionFlux7 = k1f_Ca*Np-k1b*Vdl : flux expression ReactionFlux7
	ReactionFlux8 = k2f_Ca*Vdl-k2b*Vpl : flux expression ReactionFlux8
	ReactionFlux9 = k3minus*Vpl : flux expression ReactionFlux9
}
STATE {
	Cag (microM) : a state variable
	Cal (microM) : a state variable
	Vdh (1) : a state variable
	Vdl (1) : a state variable
	Vph (1) : a state variable
	Vpl (1) : a state variable
	Np (1) : a state variable
	Nu (1) : a state variable
}
INITIAL {
	 Cag = 0.1 : initial condition
	 Cal = 0.1 : initial condition
	 Vdh = 0 : initial condition
	 Vdl = 0 : initial condition
	 Vph = 0 : initial condition
	 Vpl = 0 : initial condition
	 Np = 0 : initial condition
	 Nu = (1+NtotRel)*srrp+NtotAbs*srrp_dr : initial condition
}
BREAKPOINT {
	SOLVE ode METHOD cnexp
	assign_calculated_values() : procedure
}
DERIVATIVE ode {
	Cag' = ReactionFlux1 : affects compound Cag
	Cal' = ReactionFlux2 : affects compound Cal
	Vdh' = ReactionFlux3-ReactionFlux4 : affects compound Vdh
	Vdl' = ReactionFlux7-ReactionFlux8 : affects compound Vdl
	Vph' = ReactionFlux4-ReactionFlux5 : affects compound Vph
	Vpl' = ReactionFlux8-ReactionFlux9 : affects compound Vpl
	Np' = -ReactionFlux3+ReactionFlux6-ReactionFlux7 : affects compound Np
	Nu' = ReactionFlux5-ReactionFlux6+ReactionFlux9 : affects compound Nu
}
PROCEDURE observables_func() {
	EPSC = (p3_plus_Ca*Vph+p3_minus_Ca*Vpl)/EPSC0 : Output ID EPSC
	RRP = Vph+Vpl : Output ID RRP
	RRP1 = (Vph+Vpl)/RRP0 : Output ID RRP1
	PvR = (p3_plus_Ca*Vph+p3_minus_Ca*Vpl)/(Vph+Vpl) : Output ID PvR
	Ntot_rec = Vph+Vpl+Vdh+Vdl+Nu+Np : Output ID Ntot_rec
	cMutE_is_small = cplxMutEff<0.9 : Output ID cMutE_is_small
}
