#include <stdlib.h>
#include <math.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_math.h>

/* The error code indicates how to pre-allocate memory
 * for output values such as `f_`. The _vf function returns
 * the number of state variables, if any of the args are `NULL`.
 * evaluation errors can be indicated by negative return values.
 * GSL_SUCCESS (0) is returned when no error occurred.
 */

/* ode vector field: y'=f(t,y;p) */
int vesicularFusogenicity_vf(double t, const double y_[], double f_[], void *par)
{
	double *p_=par;
	if (!y_ || !f_) return 8;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double taug=p_[7];
	double taul=p_[8];
	double dCagDef=p_[9];
	double dCalDef=p_[10];
	double KhDef=p_[11];
	double cMutE_Kh=p_[12];
	double c_=p_[13];
	double p3Def=p_[14];
	double p4=p_[15];
	double Ntot=p_[16];
	double cMutE=p_[17];
	double BasuE=p_[18];
	double cMutB=p_[19];
	double BasuB=p_[20];
	double BasuKIB=p_[21];
	double Cag0Def=p_[22];
	double Cal0Def=p_[23];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1-cMutB*cMutE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuE);
	double Cal0=Cal0Def*(1+BasuB*BasuE);
	double dCag=dCagDef*(1+BasuB*BasuE);
	double dCal=dCalDef*(1+BasuB*BasuE);
	double p3=p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=kf*p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	f_[0] = +ReactionFlux1;
	f_[1] = +ReactionFlux2;
	f_[2] = +ReactionFlux3-ReactionFlux4;
	f_[3] = +ReactionFlux7-ReactionFlux8;
	f_[4] = +ReactionFlux4-ReactionFlux5;
	f_[5] = +ReactionFlux8-ReactionFlux9;
	f_[6] = -ReactionFlux3+ReactionFlux6-ReactionFlux7;
	f_[7] = +ReactionFlux5-ReactionFlux6+ReactionFlux9;
	return GSL_SUCCESS;
}
/* Scheduled Event function,
   EventLabel specifies which of the possible transformations to apply,
   dose can specify a scalar intensity for this transformation. */
int vesicularFusogenicity_event(double t, double y_[], void *par, int EventLabel, double dose)
{
	double *p_=par;
	if (!y_ || !par || EventLabel<0) return 3;
	enum eventLabel { APCa,APV,Tsucr, numEvents }; /* event name indexes */
	enum stateVariable { var_Cag,var_Cal,var_Vdh,var_Vdl,var_Vph,var_Vpl,var_Np,var_Nu, numStateVar }; /* state variable indexes  */
	enum param { par_k1f,par_k1b,par_k2f,par_k2b,par_k3f,par_k4f,par_k5f,par_taug,par_taul,par_dCagDef,par_dCalDef,par_KhDef,par_cMutE_Kh,par_c_,par_p3Def,par_p4,par_Ntot,par_cMutE,par_BasuE,par_cMutB,par_BasuB,par_BasuKIB,par_Cag0Def,par_Cal0Def, numParam }; /* parameter indexes  */
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double taug=p_[7];
	double taul=p_[8];
	double dCagDef=p_[9];
	double dCalDef=p_[10];
	double KhDef=p_[11];
	double cMutE_Kh=p_[12];
	double c_=p_[13];
	double p3Def=p_[14];
	double p4=p_[15];
	double Ntot=p_[16];
	double cMutE=p_[17];
	double BasuE=p_[18];
	double cMutB=p_[19];
	double BasuB=p_[20];
	double BasuKIB=p_[21];
	double Cag0Def=p_[22];
	double Cal0Def=p_[23];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1-cMutB*cMutE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuE);
	double Cal0=Cal0Def*(1+BasuB*BasuE);
	double dCag=dCagDef*(1+BasuB*BasuE);
	double dCal=dCalDef*(1+BasuB*BasuE);
	double p3=p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=kf*p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	switch(EventLabel){
	case APCa:
		y_[var_Cag] = Cag+dCag; /* state variable transformation */
		y_[var_Cal] = Cal+dCal; /* state variable transformation */
	break;
	case APV:
		y_[var_Vph] = Vph-ph*Vph; /* state variable transformation */
		y_[var_Vpl] = Vpl-pl*Vpl; /* state variable transformation */
		y_[var_Nu] = Nu+ph*Vph+pl*Vpl; /* state variable transformation */
	break;
	case Tsucr:
		y_[var_Vph] = 0; /* state variable transformation */
		y_[var_Vpl] = 0; /* state variable transformation */
		y_[var_Nu] = Nu+Vph+Vpl; /* state variable transformation */
	break;
	}
	return GSL_SUCCESS;
}

/* ode Jacobian df(t,y;p)/dy */
int vesicularFusogenicity_jac(double t, const double y_[], double *jac_, double *dfdt_, void *par)
{
	double *p_=par;
	if (!y_ || !jac_) return 8*8;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double taug=p_[7];
	double taul=p_[8];
	double dCagDef=p_[9];
	double dCalDef=p_[10];
	double KhDef=p_[11];
	double cMutE_Kh=p_[12];
	double c_=p_[13];
	double p3Def=p_[14];
	double p4=p_[15];
	double Ntot=p_[16];
	double cMutE=p_[17];
	double BasuE=p_[18];
	double cMutB=p_[19];
	double BasuB=p_[20];
	double BasuKIB=p_[21];
	double Cag0Def=p_[22];
	double Cal0Def=p_[23];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1-cMutB*cMutE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuE);
	double Cal0=Cal0Def*(1+BasuB*BasuE);
	double dCag=dCagDef*(1+BasuB*BasuE);
	double dCal=dCalDef*(1+BasuB*BasuE);
	double p3=p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=kf*p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
/* column 1 (df/dy_0) */
/* column 2 (df/dy_1) */
/* column 3 (df/dy_2) */
/* column 4 (df/dy_3) */
/* column 5 (df/dy_4) */
/* column 6 (df/dy_5) */
/* column 7 (df/dy_6) */
/* column 8 (df/dy_7) */
	return GSL_SUCCESS;
}
/* ode parameter Jacobian df(t,y;p)/dp */
int vesicularFusogenicity_jacp(double t, const double y_[], double *jacp_, double *dfdt_, void *par)
{
	double *p_=par;
	if (!y_ || !jacp_) return 8*24;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double taug=p_[7];
	double taul=p_[8];
	double dCagDef=p_[9];
	double dCalDef=p_[10];
	double KhDef=p_[11];
	double cMutE_Kh=p_[12];
	double c_=p_[13];
	double p3Def=p_[14];
	double p4=p_[15];
	double Ntot=p_[16];
	double cMutE=p_[17];
	double BasuE=p_[18];
	double cMutB=p_[19];
	double BasuB=p_[20];
	double BasuKIB=p_[21];
	double Cag0Def=p_[22];
	double Cal0Def=p_[23];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1-cMutB*cMutE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuE);
	double Cal0=Cal0Def*(1+BasuB*BasuE);
	double dCag=dCagDef*(1+BasuB*BasuE);
	double dCal=dCalDef*(1+BasuB*BasuE);
	double p3=p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=kf*p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
/* column 1 (df/dp_0) */
/* column 2 (df/dp_1) */
/* column 3 (df/dp_2) */
/* column 4 (df/dp_3) */
/* column 5 (df/dp_4) */
/* column 6 (df/dp_5) */
/* column 7 (df/dp_6) */
/* column 8 (df/dp_7) */
/* column 9 (df/dp_8) */
/* column 10 (df/dp_9) */
/* column 11 (df/dp_10) */
/* column 12 (df/dp_11) */
/* column 13 (df/dp_12) */
/* column 14 (df/dp_13) */
/* column 15 (df/dp_14) */
/* column 16 (df/dp_15) */
/* column 17 (df/dp_16) */
/* column 18 (df/dp_17) */
/* column 19 (df/dp_18) */
/* column 20 (df/dp_19) */
/* column 21 (df/dp_20) */
/* column 22 (df/dp_21) */
/* column 23 (df/dp_22) */
/* column 24 (df/dp_23) */
	return GSL_SUCCESS;
}
/* ode Functions F(t,y;p) */
int vesicularFusogenicity_func(double t, const double y_[], double *func_, void *par)
{
	double *p_=par;
	if (!y_ || !func_) return 8;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double taug=p_[7];
	double taul=p_[8];
	double dCagDef=p_[9];
	double dCalDef=p_[10];
	double KhDef=p_[11];
	double cMutE_Kh=p_[12];
	double c_=p_[13];
	double p3Def=p_[14];
	double p4=p_[15];
	double Ntot=p_[16];
	double cMutE=p_[17];
	double BasuE=p_[18];
	double cMutB=p_[19];
	double BasuB=p_[20];
	double BasuKIB=p_[21];
	double Cag0Def=p_[22];
	double Cal0Def=p_[23];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1-cMutB*cMutE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuE);
	double Cal0=Cal0Def*(1+BasuB*BasuE);
	double dCag=dCagDef*(1+BasuB*BasuE);
	double dCal=dCalDef*(1+BasuB*BasuE);
	double p3=p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=kf*p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	func_[0] = ph*Vph+pl*Vpl; /* EPSC */
	func_[1] = Vph+Vpl; /* RRP */
	func_[2] = (ph*Vph+pl*Vpl)/(Vph+Vpl); /* PvR */
	func_[3] = Vph+Vpl+Vdh+Vdl+Nu+Np; /* Ntot_rec */
	func_[4] = k3f<k4f; /* k3f_lt_k4f */
	func_[5] = p3<=p4; /* p3_lt_p4 */
	func_[6] = (p3<=1.0)*(p4<=1.0)*(p3>=0.0)*(p4>=0.0); /* p3_and_p4_are_probabilities */
	func_[7] = cMutE<0.9; /* cMutE_is_small */
	return GSL_SUCCESS;
}
/* Function Jacobian dF(t,y;p)/dy */
int vesicularFusogenicity_funcJac(double t, const double y_[], double *funcJac_, void *par)
{
	double *p_=par;
	if (!y_ || !funcJac_) return 64;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double taug=p_[7];
	double taul=p_[8];
	double dCagDef=p_[9];
	double dCalDef=p_[10];
	double KhDef=p_[11];
	double cMutE_Kh=p_[12];
	double c_=p_[13];
	double p3Def=p_[14];
	double p4=p_[15];
	double Ntot=p_[16];
	double cMutE=p_[17];
	double BasuE=p_[18];
	double cMutB=p_[19];
	double BasuB=p_[20];
	double BasuKIB=p_[21];
	double Cag0Def=p_[22];
	double Cal0Def=p_[23];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1-cMutB*cMutE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuE);
	double Cal0=Cal0Def*(1+BasuB*BasuE);
	double dCag=dCagDef*(1+BasuB*BasuE);
	double dCal=dCalDef*(1+BasuB*BasuE);
	double p3=p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=kf*p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
/* column 1 (dF/dy_0) */
/* column 2 (dF/dy_1) */
/* column 3 (dF/dy_2) */
/* column 4 (dF/dy_3) */
/* column 5 (dF/dy_4) */
/* column 6 (dF/dy_5) */
/* column 7 (dF/dy_6) */
/* column 8 (dF/dy_7) */
	return GSL_SUCCESS;
}
/* Function parameter Jacobian dF(t,y;p)/dp */
int vesicularFusogenicity_funcJacp(double t, const double y_[], double *funcJacp_, void *par)
{
	double *p_=par;
	if (!y_ || !funcJacp_) return 192;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double taug=p_[7];
	double taul=p_[8];
	double dCagDef=p_[9];
	double dCalDef=p_[10];
	double KhDef=p_[11];
	double cMutE_Kh=p_[12];
	double c_=p_[13];
	double p3Def=p_[14];
	double p4=p_[15];
	double Ntot=p_[16];
	double cMutE=p_[17];
	double BasuE=p_[18];
	double cMutB=p_[19];
	double BasuB=p_[20];
	double BasuKIB=p_[21];
	double Cag0Def=p_[22];
	double Cal0Def=p_[23];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1-cMutB*cMutE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuE);
	double Cal0=Cal0Def*(1+BasuB*BasuE);
	double dCag=dCagDef*(1+BasuB*BasuE);
	double dCal=dCalDef*(1+BasuB*BasuE);
	double p3=p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=kf*p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
/* column 1 (dF/dp_0) */
/* column 2 (dF/dp_1) */
/* column 3 (dF/dp_2) */
/* column 4 (dF/dp_3) */
/* column 5 (dF/dp_4) */
/* column 6 (dF/dp_5) */
/* column 7 (dF/dp_6) */
/* column 8 (dF/dp_7) */
	return GSL_SUCCESS;
}
/* ode default parameters */
int vesicularFusogenicity_default(double t, void *par)
{
	double *p_=par;
	if (!p_) return 24;
	p_[0] = 0.774596669241483;
	p_[1] = 0.0144913767461894;
	p_[2] = 0.774596669241483;
	p_[3] = 0.0144913767461894;
	p_[4] = 0.00178885438199983;
	p_[5] = 0.00178885438199983;
	p_[6] = 0.774596669241483;
	p_[7] = 0.158113883008419;
	p_[8] = 0.0547722557505166;
	p_[9] = 0.438634243989226;
	p_[10] = 7.07106781186547;
	p_[11] = 0.0316227766016838;
	p_[12] = 0.0316227766016838;
	p_[13] = 3.87298334620742;
	p_[14] = 0.00316227766016838;
	p_[15] = 0.00316227766016838;
	p_[16] = 5477.22557505166;
	p_[17] = 0.433012701892219;
	p_[18] = 0.00447213595499958;
	p_[19] = 0;
	p_[20] = 0;
	p_[21] = 0;
	p_[22] = 0.1;
	p_[23] = 0.1;
	return GSL_SUCCESS;
}
/* ode initial values */
int vesicularFusogenicity_init(double t, double *y_, void *par)
{
	double *p_=par;
	if (!y_) return 8;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double taug=p_[7];
	double taul=p_[8];
	double dCagDef=p_[9];
	double dCalDef=p_[10];
	double KhDef=p_[11];
	double cMutE_Kh=p_[12];
	double c_=p_[13];
	double p3Def=p_[14];
	double p4=p_[15];
	double Ntot=p_[16];
	double cMutE=p_[17];
	double BasuE=p_[18];
	double cMutB=p_[19];
	double BasuB=p_[20];
	double BasuKIB=p_[21];
	double Cag0Def=p_[22];
	double Cal0Def=p_[23];
	/* the initial value of y may depend on the parameters. */
	y_[0] = 0.1;
	y_[1] = 0.1;
	y_[2] = 0;
	y_[3] = 0;
	y_[4] = 0;
	y_[5] = 0;
	y_[6] = 0;
	y_[7] = Ntot;
	return GSL_SUCCESS;
}
