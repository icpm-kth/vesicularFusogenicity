TITLE vesicularFusogenicity
COMMENT
	automatically generated from an SBtab file
	date: Tue Sep 23 13:32:18 2025
ENDCOMMENT
NEURON {
	SUFFIX vesicularFusogenicity : OR perhaps POINT_PROCESS ?
	RANGE complexinMutBoolean : input
	RANGE BasuB : input
	RANGE Munc13Boolean : input
	RANGE Cag0Def : input
	RANGE Cal0Def : input
	RANGE RRP0 : input
	RANGE EPSC0 : input
	RANGE relSize : input
	RANGE rrp_ss : input
	RANGE b : input
	RANGE EPSC, RRP, RRP1, PvR, Ntot_rec, cMutE_is_small : output
	RANGE kf : assigned
	RANGE Kh : assigned
	RANGE Cag0 : assigned
	RANGE Cal0 : assigned
	RANGE dCag : assigned
	RANGE dCal : assigned
	RANGE Cag_Cag0 : assigned
	RANGE CagPhysRatio : assigned
	RANGE k1f_Ca : assigned
	RANGE k2f_Ca : assigned
	RANGE k5f_Ca : assigned
	RANGE notKIB : assigned
	RANGE k3f : assigned
	RANGE k4f : assigned
	RANGE p3 : assigned
	RANGE p4 : assigned
	RANGE c1 : assigned
	RANGE CaStep : assigned
	RANGE pl : assigned
	RANGE ph : assigned
	RANGE Cag, Cal, Vdh, Vdl, Vph, Vpl, Np, Nu : compound
: USEION ca READ cai VALENCE 2 : sth. like this may be needed for ions you have in your model
}
CONSTANT {
	CagPHYS = 0.1 (microM) : a constant
}
PARAMETER {
	k1f0 = 0.0508449 (/s): does not appear in reactions.
	k1f = 0.91922 (/s): does not appear in reactions.
	k1b = 0.0295385 (/s): Np<=>Vdh, Np<=>Vdl
	k2f0 = 47.1165 (/s): does not appear in reactions.
	k2f = 0.0300183 (/s): does not appear in reactions.
	k2b = 0.0135347 (1): Vdh<=>Vph, Vdl<=>Vpl
	k34Base = 0.0287451 (/s): does not appear in reactions.
	k5f0 = 3.15498 (/s): does not appear in reactions.
	k5f = 5.66786 (/s): does not appear in reactions.
	taug = 0.132073 (s): NULL <=>Cag
	taul = 0.0788772 (s): NULL <=>Cal
	dCagDef = 0.333805 (microM): does not appear in reactions.
	dCalDef = 1.04805 (microM): does not appear in reactions.
	KhDef = 0.638176 (microM): does not appear in reactions.
	complexin_Kh = 0.506865 (microM): does not appear in reactions.
	c0 = 2.24869 (1): does not appear in reactions.
	fus = 0.253722 (1): does not appear in reactions.
	het = 0.298547 (1): does not appear in reactions.
	complexinMutEffect = 0.481304 (/s): does not appear in reactions.
	Munc13Effect = 2.057 (/s): does not appear in reactions.
	Munc13Cag0 = 0.884936 (1): does not appear in reactions.
	Munc13Cal0 = 0.0288834 (1): does not appear in reactions.
	Munc13_dCag = 0.22269 (1): does not appear in reactions.
	Munc13_dCal = 26.1513 (1): does not appear in reactions.
	a = 0.0570528 (1): does not appear in reactions.
	rrp_ss_dr = 558.868 (1): does not appear in reactions.
	complexinMutBoolean  = 0 (1) : an input
	BasuB  = 0 (1) : an input
	Munc13Boolean  = 0 (1) : an input
	Cag0Def  = 0.1 (microM) : an input
	Cal0Def  = 0.1 (microM) : an input
	RRP0  = 100 (1) : an input
	EPSC0  = 100 (1) : an input
	relSize  = 1 (1) : an input
	rrp_ss  = 10000 (1) : an input
	b  = 0 (1) : an input
}
ASSIGNED {
	time (millisecond) : alias for t
	kf : a pre-defined algebraic expression
	Kh : a pre-defined algebraic expression
	Cag0 : a pre-defined algebraic expression
	Cal0 : a pre-defined algebraic expression
	dCag : a pre-defined algebraic expression
	dCal : a pre-defined algebraic expression
	Cag_Cag0 : a pre-defined algebraic expression
	CagPhysRatio : a pre-defined algebraic expression
	k1f_Ca : a pre-defined algebraic expression
	k2f_Ca : a pre-defined algebraic expression
	k5f_Ca : a pre-defined algebraic expression
	notKIB : a pre-defined algebraic expression
	k3f : a pre-defined algebraic expression
	k4f : a pre-defined algebraic expression
	p3 : a pre-defined algebraic expression
	p4 : a pre-defined algebraic expression
	c1 : a pre-defined algebraic expression
	CaStep : a pre-defined algebraic expression
	pl : a pre-defined algebraic expression
	ph : a pre-defined algebraic expression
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
	kf = fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect) : assignment for expression kf
	Kh = (KhDef+complexinMutBoolean*complexin_Kh) : assignment for expression Kh
	Cag0 = Cag0Def*(1+BasuB*Munc13Cag0) : assignment for expression Cag0
	Cal0 = Cal0Def*(1+BasuB*Munc13Cal0) : assignment for expression Cal0
	dCag = dCagDef*(1+BasuB*Munc13_dCag) : assignment for expression dCag
	dCal = dCalDef*(1+BasuB*Munc13_dCal) : assignment for expression dCal
	Cag_Cag0 = (Cag-Cag0) : assignment for expression Cag_Cag0
	CagPhysRatio = (2*Cag0/(CagPHYS+Cag0)) : assignment for expression CagPhysRatio
	k1f_Ca = k1f0*CagPhysRatio + k1f*Cag_Cag0 : assignment for expression k1f_Ca
	k2f_Ca = k2f0*CagPhysRatio + k2f*Cag_Cag0 : assignment for expression k2f_Ca
	k5f_Ca = k5f0*CagPhysRatio + k5f*Cag_Cag0 : assignment for expression k5f_Ca
	notKIB = (1-Munc13Boolean) : assignment for expression notKIB
	k3f = kf*(1-het*notKIB)*0.5*k34Base : assignment for expression k3f
	k4f = kf*(1+het*notKIB)*0.5*k34Base : assignment for expression k4f
	p3 = kf*(1-het*notKIB)*0.5 : assignment for expression p3
	p4 = kf*(1+het*notKIB)*0.5 : assignment for expression p4
	c1 = (1+c0) : assignment for expression c1
	CaStep = Cal^c1/(Cal^c1+Kh^c1) : assignment for expression CaStep
	pl = p3*CaStep : assignment for expression pl
	ph = p4*CaStep : assignment for expression ph
	ReactionFlux1 = Cag0/taug-Cag/taug : flux expression ReactionFlux1
	ReactionFlux2 = Cal0/taul-Cal/taul : flux expression ReactionFlux2
	ReactionFlux3 = k1f_Ca*Np-k1b*Vdh : flux expression ReactionFlux3
	ReactionFlux4 = k2f_Ca*Vdh-k2b*Vph : flux expression ReactionFlux4
	ReactionFlux5 = k4f*Vph : flux expression ReactionFlux5
	ReactionFlux6 = k5f_Ca*Nu : flux expression ReactionFlux6
	ReactionFlux7 = k1f_Ca*Np-k1b*Vdl : flux expression ReactionFlux7
	ReactionFlux8 = k2f_Ca*Vdl-k2b*Vpl : flux expression ReactionFlux8
	ReactionFlux9 = k3f*Vpl : flux expression ReactionFlux9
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
	 Nu = (1+a)*rrp_ss+b*rrp_ss_dr : initial condition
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
	EPSC = (ph*Vph+pl*Vpl)/EPSC0 : Output ID EPSC
	RRP = Vph+Vpl : Output ID RRP
	RRP1 = (Vph+Vpl)/RRP0 : Output ID RRP1
	PvR = (ph*Vph+pl*Vpl)/(Vph+Vpl) : Output ID PvR
	Ntot_rec = Vph+Vpl+Vdh+Vdl+Nu+Np : Output ID Ntot_rec
	cMutE_is_small = complexinMutEffect<0.9 : Output ID cMutE_is_small
}
