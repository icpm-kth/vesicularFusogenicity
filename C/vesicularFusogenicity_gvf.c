#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_math.h>

/* string.h for memset() */
enum stateVariable { _Cag,_Cal,_Vdh,_Vdl,_Vph,_Vpl,_Np,_Nu, numStateVar }; /* state variable indexes  */
enum param { _k1f,_k1b,_k2f,_k2b,_k3f,_k4f,_k5f,_taug,_taul,_dCagDef,_dCalDef,_KhDef,_cMutE_Kh,_c_,_p3,_p4,_cMutE,_BasuKIE,_BasuEffectCag0,_BasuEffectCal0,_BasuEffectdCag,_BasuEffectdCal,_a,_rrp_ss_dr,_cMutB,_BasuB,_BasuKIB,_Cag0Def,_Cal0Def,_RRP0,_EPSC0,_relSize,_rrp_ss,_b, numParam }; /* parameter indexes  */
enum eventLabel { APCa,APV,Tsucr,Remember, numEvents }; /* event name indexes */
enum func { _EPSC,_RRP,_RRP1,_PvR,_Ntot_rec,_p3_and_p4_are_probabilities,_pl_and_ph_are_probabilities,_cMutE_is_small, numFunc }; /* parameter indexes  */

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
	double p3=p_[14];
	double p4=p_[15];
	double cMutE=p_[16];
	double BasuKIE=p_[17];
	double BasuEffectCag0=p_[18];
	double BasuEffectCal0=p_[19];
	double BasuEffectdCag=p_[20];
	double BasuEffectdCal=p_[21];
	double a=p_[22];
	double rrp_ss_dr=p_[23];
	double cMutB=p_[24];
	double BasuB=p_[25];
	double BasuKIB=p_[26];
	double Cag0Def=p_[27];
	double Cal0Def=p_[28];
	double RRP0=p_[29];
	double EPSC0=p_[30];
	double relSize=p_[31];
	double rrp_ss=p_[32];
	double b=p_[33];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1 - cMutB*cMutE + BasuKIB*BasuKIE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0=Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag=dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal=dCalDef*(1+BasuB*BasuEffectdCal);
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph=kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	f_[_Cag] = +ReactionFlux1; /* Cag */
	f_[_Cal] = +ReactionFlux2; /* Cal */
	f_[_Vdh] = +ReactionFlux3-ReactionFlux4; /* Vdh */
	f_[_Vdl] = +ReactionFlux7-ReactionFlux8; /* Vdl */
	f_[_Vph] = +ReactionFlux4-ReactionFlux5; /* Vph */
	f_[_Vpl] = +ReactionFlux8-ReactionFlux9; /* Vpl */
	f_[_Np] = -ReactionFlux3+ReactionFlux6-ReactionFlux7; /* Np */
	f_[_Nu] = +ReactionFlux5-ReactionFlux6+ReactionFlux9; /* Nu */
	return GSL_SUCCESS;
}
/* Scheduled Event function,
   EventLabel specifies which of the possible transformations to apply,
   dose can specify a scalar intensity for this transformation. */
int vesicularFusogenicity_event(double t, double y_[], void *par, int EventLabel, double dose)
{
	double *p_=par;
	if (!y_ || !par || EventLabel<0) return 4;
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
	double p3=p_[14];
	double p4=p_[15];
	double cMutE=p_[16];
	double BasuKIE=p_[17];
	double BasuEffectCag0=p_[18];
	double BasuEffectCal0=p_[19];
	double BasuEffectdCag=p_[20];
	double BasuEffectdCal=p_[21];
	double a=p_[22];
	double rrp_ss_dr=p_[23];
	double cMutB=p_[24];
	double BasuB=p_[25];
	double BasuKIB=p_[26];
	double Cag0Def=p_[27];
	double Cal0Def=p_[28];
	double RRP0=p_[29];
	double EPSC0=p_[30];
	double relSize=p_[31];
	double rrp_ss=p_[32];
	double b=p_[33];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1 - cMutB*cMutE + BasuKIB*BasuKIE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0=Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag=dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal=dCalDef*(1+BasuB*BasuEffectdCal);
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph=kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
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
		y_[_Cag] = Cag+dCag; /* state variable transformation */
		y_[_Cal] = Cal+dCal; /* state variable transformation */
	break;
	case APV:
		y_[_Vph] = Vph-ph*Vph; /* state variable transformation */
		y_[_Vpl] = Vpl-pl*Vpl; /* state variable transformation */
		y_[_Nu] = Nu+ph*Vph+pl*Vpl; /* state variable transformation */
	break;
	case Tsucr:
		y_[_Vph] = 0; /* state variable transformation */
		y_[_Vpl] = 0; /* state variable transformation */
		y_[_Nu] = Nu+Vph+Vpl; /* state variable transformation */
	break;
	case Remember:
		p_[_RRP0] = Vph+Vpl; /* parameter transformation */
		p_[_EPSC0] = ph*Vph+pl*Vpl; /* parameter transformation */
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
	double p3=p_[14];
	double p4=p_[15];
	double cMutE=p_[16];
	double BasuKIE=p_[17];
	double BasuEffectCag0=p_[18];
	double BasuEffectCal0=p_[19];
	double BasuEffectdCag=p_[20];
	double BasuEffectdCal=p_[21];
	double a=p_[22];
	double rrp_ss_dr=p_[23];
	double cMutB=p_[24];
	double BasuB=p_[25];
	double BasuKIB=p_[26];
	double Cag0Def=p_[27];
	double Cal0Def=p_[28];
	double RRP0=p_[29];
	double EPSC0=p_[30];
	double relSize=p_[31];
	double rrp_ss=p_[32];
	double b=p_[33];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1 - cMutB*cMutE + BasuKIB*BasuKIE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0=Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag=dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal=dCalDef*(1+BasuB*BasuEffectdCal);
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph=kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	memset(jac_,0,sizeof(double)*numStateVar*numStateVar); /* 64 */
/* column 1 (df/dy_0) */
	jac_[0] = -1/taug; /* [0, 0] */
	jac_[16] = (Np*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def)-(Vdh*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [2, 0] */
	jac_[24] = (Np*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def)-(Vdl*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [3, 0] */
	jac_[32] = (Vdh*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [4, 0] */
	jac_[40] = (Vdl*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [5, 0] */
	jac_[48] = (Nu*k5f)/((BasuB*BasuEffectCag0+1)*Cag0Def)-(2*Np*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [6, 0] */
	jac_[56] = -(Nu*k5f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [7, 0] */
/* column 2 (df/dy_1) */
	jac_[9] = -1/taul; /* [1, 1] */
/* column 3 (df/dy_2) */
	jac_[18] = (-(Cag*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def))-k1b; /* [2, 2] */
	jac_[34] = (Cag*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [4, 2] */
	jac_[50] = k1b; /* [6, 2] */
/* column 4 (df/dy_3) */
	jac_[27] = (-(Cag*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def))-k1b; /* [3, 3] */
	jac_[43] = (Cag*k2f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [5, 3] */
	jac_[51] = k1b; /* [6, 3] */
/* column 5 (df/dy_4) */
	jac_[20] = k2b; /* [2, 4] */
	jac_[36] = (-k4f)-k2b; /* [4, 4] */
	jac_[60] = k4f; /* [7, 4] */
/* column 6 (df/dy_5) */
	jac_[29] = k2b; /* [3, 5] */
	jac_[45] = (-k3f)-k2b; /* [5, 5] */
	jac_[61] = k3f; /* [7, 5] */
/* column 7 (df/dy_6) */
	jac_[22] = (Cag*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [2, 6] */
	jac_[30] = (Cag*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [3, 6] */
	jac_[54] = -(2*Cag*k1f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [6, 6] */
/* column 8 (df/dy_7) */
	jac_[55] = (Cag*k5f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [6, 7] */
	jac_[63] = -(Cag*k5f)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [7, 7] */
	return GSL_SUCCESS;
}
/* ode parameter Jacobian df(t,y;p)/dp */
int vesicularFusogenicity_jacp(double t, const double y_[], double *jacp_, double *dfdt_, void *par)
{
	double *p_=par;
	if (!y_ || !jacp_) return 8*34;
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
	double p3=p_[14];
	double p4=p_[15];
	double cMutE=p_[16];
	double BasuKIE=p_[17];
	double BasuEffectCag0=p_[18];
	double BasuEffectCal0=p_[19];
	double BasuEffectdCag=p_[20];
	double BasuEffectdCal=p_[21];
	double a=p_[22];
	double rrp_ss_dr=p_[23];
	double cMutB=p_[24];
	double BasuB=p_[25];
	double BasuKIB=p_[26];
	double Cag0Def=p_[27];
	double Cal0Def=p_[28];
	double RRP0=p_[29];
	double EPSC0=p_[30];
	double relSize=p_[31];
	double rrp_ss=p_[32];
	double b=p_[33];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1 - cMutB*cMutE + BasuKIB*BasuKIE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0=Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag=dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal=dCalDef*(1+BasuB*BasuEffectdCal);
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph=kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	memset(jacp_,0,sizeof(double)*numStateVar*numParam); /* 272 */
/* column 1 (df/dp_0) */
	jacp_[68] = (Cag*Np)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [2, 0] */
	jacp_[102] = (Cag*Np)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [3, 0] */
	jacp_[204] = -(2*Cag*Np)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [6, 0] */
/* column 2 (df/dp_1) */
	jacp_[69] = -Vdh; /* [2, 1] */
	jacp_[103] = -Vdl; /* [3, 1] */
	jacp_[205] = Vdl+Vdh; /* [6, 1] */
/* column 3 (df/dp_2) */
	jacp_[70] = -(Cag*Vdh)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [2, 2] */
	jacp_[104] = -(Cag*Vdl)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [3, 2] */
	jacp_[138] = (Cag*Vdh)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [4, 2] */
	jacp_[172] = (Cag*Vdl)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [5, 2] */
/* column 4 (df/dp_3) */
	jacp_[71] = Vph; /* [2, 3] */
	jacp_[105] = Vpl; /* [3, 3] */
	jacp_[139] = -Vph; /* [4, 3] */
	jacp_[173] = -Vpl; /* [5, 3] */
/* column 5 (df/dp_4) */
	jacp_[174] = -Vpl; /* [5, 4] */
	jacp_[242] = Vpl; /* [7, 4] */
/* column 6 (df/dp_5) */
	jacp_[141] = -Vph; /* [4, 5] */
	jacp_[243] = Vph; /* [7, 5] */
/* column 7 (df/dp_6) */
	jacp_[210] = (Cag*Nu)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [6, 6] */
	jacp_[244] = -(Cag*Nu)/((BasuB*BasuEffectCag0+1)*Cag0Def); /* [7, 6] */
/* column 8 (df/dp_7) */
	jacp_[7] = Cag/gsl_pow_2(taug)-((BasuB*BasuEffectCag0+1)*Cag0Def)/gsl_pow_2(taug); /* [0, 7] */
/* column 9 (df/dp_8) */
	jacp_[42] = Cal/gsl_pow_2(taul)-((BasuB*BasuEffectCal0+1)*Cal0Def)/gsl_pow_2(taul); /* [1, 8] */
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
	jacp_[18] = (BasuB*Cag0Def)/taug; /* [0, 18] */
	jacp_[86] = (BasuB*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuB*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [2, 18] */
	jacp_[120] = (BasuB*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuB*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [3, 18] */
	jacp_[154] = -(BasuB*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [4, 18] */
	jacp_[188] = -(BasuB*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [5, 18] */
	jacp_[222] = (2*BasuB*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuB*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [6, 18] */
	jacp_[256] = (BasuB*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [7, 18] */
/* column 20 (df/dp_19) */
	jacp_[53] = (BasuB*Cal0Def)/taul; /* [1, 19] */
/* column 21 (df/dp_20) */
/* column 22 (df/dp_21) */
/* column 23 (df/dp_22) */
/* column 24 (df/dp_23) */
/* column 25 (df/dp_24) */
/* column 26 (df/dp_25) */
	jacp_[25] = (BasuEffectCag0*Cag0Def)/taug; /* [0, 25] */
	jacp_[59] = (BasuEffectCal0*Cal0Def)/taul; /* [1, 25] */
	jacp_[93] = (BasuEffectCag0*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuEffectCag0*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [2, 25] */
	jacp_[127] = (BasuEffectCag0*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuEffectCag0*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [3, 25] */
	jacp_[161] = -(BasuEffectCag0*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [4, 25] */
	jacp_[195] = -(BasuEffectCag0*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [5, 25] */
	jacp_[229] = (2*BasuEffectCag0*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def)-(BasuEffectCag0*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [6, 25] */
	jacp_[263] = (BasuEffectCag0*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuEffectCag0+1)*Cag0Def); /* [7, 25] */
/* column 27 (df/dp_26) */
/* column 28 (df/dp_27) */
	jacp_[27] = (BasuB*BasuEffectCag0+1)/taug; /* [0, 27] */
	jacp_[95] = (Cag*Vdh*k2f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))-(Cag*Np*k1f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def)); /* [2, 27] */
	jacp_[129] = (Cag*Vdl*k2f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))-(Cag*Np*k1f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def)); /* [3, 27] */
	jacp_[163] = -(Cag*Vdh*k2f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def)); /* [4, 27] */
	jacp_[197] = -(Cag*Vdl*k2f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def)); /* [5, 27] */
	jacp_[231] = (2*Cag*Np*k1f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def))-(Cag*Nu*k5f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def)); /* [6, 27] */
	jacp_[265] = (Cag*Nu*k5f)/((BasuB*BasuEffectCag0+1)*gsl_pow_2(Cag0Def)); /* [7, 27] */
/* column 29 (df/dp_28) */
	jacp_[62] = (BasuB*BasuEffectCal0+1)/taul; /* [1, 28] */
/* column 30 (df/dp_29) */
/* column 31 (df/dp_30) */
/* column 32 (df/dp_31) */
/* column 33 (df/dp_32) */
/* column 34 (df/dp_33) */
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
	double p3=p_[14];
	double p4=p_[15];
	double cMutE=p_[16];
	double BasuKIE=p_[17];
	double BasuEffectCag0=p_[18];
	double BasuEffectCal0=p_[19];
	double BasuEffectdCag=p_[20];
	double BasuEffectdCal=p_[21];
	double a=p_[22];
	double rrp_ss_dr=p_[23];
	double cMutB=p_[24];
	double BasuB=p_[25];
	double BasuKIB=p_[26];
	double Cag0Def=p_[27];
	double Cal0Def=p_[28];
	double RRP0=p_[29];
	double EPSC0=p_[30];
	double relSize=p_[31];
	double rrp_ss=p_[32];
	double b=p_[33];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1 - cMutB*cMutE + BasuKIB*BasuKIE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0=Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag=dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal=dCalDef*(1+BasuB*BasuEffectdCal);
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph=kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	func_[_EPSC] = (ph*Vph+pl*Vpl)/EPSC0; /* EPSC */
	func_[_RRP] = Vph+Vpl; /* RRP */
	func_[_RRP1] = (Vph+Vpl)/RRP0; /* RRP1 */
	func_[_PvR] = (ph*Vph+pl*Vpl)/(Vph+Vpl); /* PvR */
	func_[_Ntot_rec] = Vph+Vpl+Vdh+Vdl+Nu+Np; /* Ntot_rec */
	func_[_p3_and_p4_are_probabilities] = (p3<=1.0)*(p4<=1.0)*(p3>=0.0)*(p4>=0.0); /* p3_and_p4_are_probabilities */
	func_[_pl_and_ph_are_probabilities] = (pl<=1.0)*(ph<=1.0)*(pl>=0.0)*(ph>=0.0); /* pl_and_ph_are_probabilities */
	func_[_cMutE_is_small] = cMutE<0.9; /* cMutE_is_small */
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
	double p3=p_[14];
	double p4=p_[15];
	double cMutE=p_[16];
	double BasuKIE=p_[17];
	double BasuEffectCag0=p_[18];
	double BasuEffectCal0=p_[19];
	double BasuEffectdCag=p_[20];
	double BasuEffectdCal=p_[21];
	double a=p_[22];
	double rrp_ss_dr=p_[23];
	double cMutB=p_[24];
	double BasuB=p_[25];
	double BasuKIB=p_[26];
	double Cag0Def=p_[27];
	double Cal0Def=p_[28];
	double RRP0=p_[29];
	double EPSC0=p_[30];
	double relSize=p_[31];
	double rrp_ss=p_[32];
	double b=p_[33];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1 - cMutB*cMutE + BasuKIB*BasuKIE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0=Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag=dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal=dCalDef*(1+BasuB*BasuEffectdCal);
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph=kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	memset(funcJac_,0,sizeof(double)*numFunc*numStateVar); /* 64 */
/* column 1 (dF/dy_0) */
/* column 2 (dF/dy_1) */
	funcJac_[1] = ((pow(Cal, c_-1)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, 2*c_-1)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_-1)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, 2*c_-1)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0; /* [0, 1] */
	funcJac_[25] = ((pow(Cal, c_-1)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, 2*c_-1)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_-1)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, 2*c_-1)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph); /* [3, 1] */
/* column 3 (dF/dy_2) */
	funcJac_[34] = 1; /* [4, 2] */
/* column 4 (dF/dy_3) */
	funcJac_[35] = 1; /* [4, 3] */
/* column 5 (dF/dy_4) */
	funcJac_[4] = (pow(Cal, c_)*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(EPSC0*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))); /* [0, 4] */
	funcJac_[12] = 1; /* [1, 4] */
	funcJac_[20] = 1/RRP0; /* [2, 4] */
	funcJac_[28] = (pow(Cal, c_)*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/((Vpl+Vph)*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-((pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/gsl_pow_2(Vpl+Vph); /* [3, 4] */
	funcJac_[36] = 1; /* [4, 4] */
/* column 6 (dF/dy_5) */
	funcJac_[5] = (pow(Cal, c_)*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(EPSC0*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))); /* [0, 5] */
	funcJac_[13] = 1; /* [1, 5] */
	funcJac_[21] = 1/RRP0; /* [2, 5] */
	funcJac_[29] = (pow(Cal, c_)*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/((Vpl+Vph)*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-((pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/gsl_pow_2(Vpl+Vph); /* [3, 5] */
	funcJac_[37] = 1; /* [4, 5] */
/* column 7 (dF/dy_6) */
	funcJac_[38] = 1; /* [4, 6] */
/* column 8 (dF/dy_7) */
	funcJac_[39] = 1; /* [4, 7] */
	return GSL_SUCCESS;
}
/* Function parameter Jacobian dF(t,y;p)/dp */
int vesicularFusogenicity_funcJacp(double t, const double y_[], double *funcJacp_, void *par)
{
	double *p_=par;
	if (!y_ || !funcJacp_) return 272;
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
	double p3=p_[14];
	double p4=p_[15];
	double cMutE=p_[16];
	double BasuKIE=p_[17];
	double BasuEffectCag0=p_[18];
	double BasuEffectCal0=p_[19];
	double BasuEffectdCag=p_[20];
	double BasuEffectdCal=p_[21];
	double a=p_[22];
	double rrp_ss_dr=p_[23];
	double cMutB=p_[24];
	double BasuB=p_[25];
	double BasuKIB=p_[26];
	double Cag0Def=p_[27];
	double Cal0Def=p_[28];
	double RRP0=p_[29];
	double EPSC0=p_[30];
	double relSize=p_[31];
	double rrp_ss=p_[32];
	double b=p_[33];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=(1 - cMutB*cMutE + BasuKIB*BasuKIE);
	double Kh=(KhDef+cMutB*cMutE_Kh);
	double Cag0=Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0=Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag=dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal=dCalDef*(1+BasuB*BasuEffectdCal);
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double pl=kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph=kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	memset(funcJacp_,0,sizeof(double)*numFunc*numParam); /* 272 */
/* column 1 (dF/dp_0) */
/* column 2 (dF/dp_1) */
/* column 3 (dF/dp_2) */
/* column 4 (dF/dp_3) */
/* column 5 (dF/dp_4) */
/* column 6 (dF/dp_5) */
/* column 7 (dF/dp_6) */
/* column 8 (dF/dp_7) */
/* column 9 (dF/dp_8) */
/* column 10 (dF/dp_9) */
/* column 11 (dF/dp_10) */
/* column 12 (dF/dp_11) */
	funcJacp_[11] = ((-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0; /* [0, 11] */
	funcJacp_[113] = ((-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph); /* [3, 11] */
/* column 13 (dF/dp_12) */
	funcJacp_[12] = ((-(pow(Cal, c_)*Vph*cMutB*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*cMutB*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0; /* [0, 12] */
	funcJacp_[114] = ((-(pow(Cal, c_)*Vph*cMutB*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*cMutB*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph); /* [3, 12] */
/* column 14 (dF/dp_13) */
	funcJacp_[13] = ((pow(Cal, c_)*log(Cal)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*(pow(cMutB*cMutE_Kh+KhDef, c_)*log(cMutB*cMutE_Kh+KhDef)+pow(Cal, c_)*log(Cal))*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*log(Cal)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*(pow(cMutB*cMutE_Kh+KhDef, c_)*log(cMutB*cMutE_Kh+KhDef)+pow(Cal, c_)*log(Cal))*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0; /* [0, 13] */
	funcJacp_[115] = ((pow(Cal, c_)*log(Cal)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*(pow(cMutB*cMutE_Kh+KhDef, c_)*log(cMutB*cMutE_Kh+KhDef)+pow(Cal, c_)*log(Cal))*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*log(Cal)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*(pow(cMutB*cMutE_Kh+KhDef, c_)*log(cMutB*cMutE_Kh+KhDef)+pow(Cal, c_)*log(Cal))*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph); /* [3, 13] */
/* column 15 (dF/dp_14) */
	funcJacp_[14] = (pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1))/(EPSC0*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))); /* [0, 14] */
	funcJacp_[116] = (pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1))/((Vpl+Vph)*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))); /* [3, 14] */
/* column 16 (dF/dp_15) */
	funcJacp_[15] = (pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1))/(EPSC0*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))); /* [0, 15] */
	funcJacp_[117] = (pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1))/((Vpl+Vph)*(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))); /* [3, 15] */
/* column 17 (dF/dp_16) */
	funcJacp_[16] = ((-(pow(Cal, c_)*Vph*cMutB*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*cMutB*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0; /* [0, 16] */
	funcJacp_[118] = ((-(pow(Cal, c_)*Vph*cMutB*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vpl*cMutB*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph); /* [3, 16] */
/* column 18 (dF/dp_17) */
	funcJacp_[17] = ((BasuKIB*pow(Cal, c_)*Vph*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(BasuKIB*pow(Cal, c_)*Vpl*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0; /* [0, 17] */
	funcJacp_[119] = ((BasuKIB*pow(Cal, c_)*Vph*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(BasuKIB*pow(Cal, c_)*Vpl*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph); /* [3, 17] */
/* column 19 (dF/dp_18) */
/* column 20 (dF/dp_19) */
/* column 21 (dF/dp_20) */
/* column 22 (dF/dp_21) */
/* column 23 (dF/dp_22) */
/* column 24 (dF/dp_23) */
/* column 25 (dF/dp_24) */
	funcJacp_[24] = ((-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*cMutE_Kh*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vph*cMutE*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*cMutE_Kh*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*cMutE*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0; /* [0, 24] */
	funcJacp_[126] = ((-(pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*cMutE_Kh*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p4)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))-(pow(Cal, c_)*Vph*cMutE*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*cMutE_Kh*pow(cMutB*cMutE_Kh+KhDef, c_-1)*c_*p3)/gsl_pow_2(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))-(pow(Cal, c_)*Vpl*cMutE*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph); /* [3, 24] */
/* column 26 (dF/dp_25) */
/* column 27 (dF/dp_26) */
	funcJacp_[26] = ((BasuKIE*pow(Cal, c_)*Vph*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(BasuKIE*pow(Cal, c_)*Vpl*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/EPSC0; /* [0, 26] */
	funcJacp_[128] = ((BasuKIE*pow(Cal, c_)*Vph*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(BasuKIE*pow(Cal, c_)*Vpl*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/(Vpl+Vph); /* [3, 26] */
/* column 28 (dF/dp_27) */
/* column 29 (dF/dp_28) */
/* column 30 (dF/dp_29) */
	funcJacp_[97] = -(Vpl+Vph)/gsl_pow_2(RRP0); /* [2, 29] */
/* column 31 (dF/dp_30) */
	funcJacp_[30] = -((pow(Cal, c_)*Vph*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p4)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_))+(pow(Cal, c_)*Vpl*((-cMutB*cMutE)+BasuKIB*BasuKIE+1)*p3)/(pow(cMutB*cMutE_Kh+KhDef, c_)+pow(Cal, c_)))/gsl_pow_2(EPSC0); /* [0, 30] */
/* column 32 (dF/dp_31) */
/* column 33 (dF/dp_32) */
/* column 34 (dF/dp_33) */
	return GSL_SUCCESS;
}
/* ode default parameters */
int vesicularFusogenicity_default(double t, void *par)
{
	double *p_=par;
	if (!p_) return 34;
	memset(p_,0,sizeof(double)*numParam);
	p_[_k1f] = 18.0011396041801;
	p_[_k1b] = 0.0359997927043357;
	p_[_k2f] = 12.0005182020427;
	p_[_k2b] = 0.0510035023959447;
	p_[_k3f] = 0.00270022528688824;
	p_[_k4f] = 0.00280027059501064;
	p_[_k5f] = 0.12998702373886;
	p_[_taug] = 0.380014352941586;
	p_[_taul] = 0.219988510904925;
	p_[_dCagDef] = 0.290001336905407;
	p_[_dCalDef] = 53.0029448835796;
	p_[_KhDef] = 16.998085132035;
	p_[_cMutE_Kh] = 29.9985318119079;
	p_[_c_] = 3.6999853117286;
	p_[_p3] = 0.0219988510904925;
	p_[_p4] = 0.0359997927043357;
	p_[_cMutE] = 0.500034534976978;
	p_[_BasuKIE] = 1;
	p_[_BasuEffectCag0] = 1;
	p_[_BasuEffectCal0] = 1;
	p_[_BasuEffectdCag] = 1;
	p_[_BasuEffectdCal] = 1;
	p_[_a] = 0.1;
	p_[_rrp_ss_dr] = 100.995029412032;
	p_[_Cag0Def] = 0.1;
	p_[_Cal0Def] = 0.1;
	p_[_RRP0] = 100;
	p_[_EPSC0] = 100;
	p_[_relSize] = 1;
	p_[_rrp_ss] = 10000;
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
	double p3=p_[14];
	double p4=p_[15];
	double cMutE=p_[16];
	double BasuKIE=p_[17];
	double BasuEffectCag0=p_[18];
	double BasuEffectCal0=p_[19];
	double BasuEffectdCag=p_[20];
	double BasuEffectdCal=p_[21];
	double a=p_[22];
	double rrp_ss_dr=p_[23];
	double cMutB=p_[24];
	double BasuB=p_[25];
	double BasuKIB=p_[26];
	double Cag0Def=p_[27];
	double Cal0Def=p_[28];
	double RRP0=p_[29];
	double EPSC0=p_[30];
	double relSize=p_[31];
	double rrp_ss=p_[32];
	double b=p_[33];
	/* the initial value of y may depend on the parameters. */
	memset(y_,0,sizeof(double)*numStateVar);
	y_[_Cag] = 0.1;
	y_[_Cal] = 0.1;
	y_[_Nu] = (1+a)*rrp_ss+b*rrp_ss_dr;
	return GSL_SUCCESS;
}
