#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_math.h>

/* string.h for memset() */
enum stateVariable { _Cag,_Cal,_Vdh,_Vdl,_Vph,_Vpl,_Np,_Nu, numStateVar }; /* state variable indexes  */
enum param { _k1f0,_k1f,_k1b,_k2f0,_k2f,_k2b,_k34Base,_k5f0,_k5f,_taug,_taul,_dCagDef,_dCalDef,_KhDef,_complexin_Kh,_c_,_fus,_het,_complexinMutEffect,_Munc13Effect,_Munc13Cag0,_Munc13Cal0,_Munc13_dCag,_Munc13_dCal,_a,_rrp_ss_dr,_s,_complexinMutBoolean,_BasuB,_Munc13Boolean,_Cag0Def,_Cal0Def,_RRP0,_EPSC0,_relSize,_rrp_ss,_b, numParam }; /* parameter indexes  */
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
	double CagPHYS=0.1;
	double k1f0=p_[0];
	double k1f=p_[1];
	double k1b=p_[2];
	double k2f0=p_[3];
	double k2f=p_[4];
	double k2b=p_[5];
	double k34Base=p_[6];
	double k5f0=p_[7];
	double k5f=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCagDef=p_[11];
	double dCalDef=p_[12];
	double KhDef=p_[13];
	double complexin_Kh=p_[14];
	double c_=p_[15];
	double fus=p_[16];
	double het=p_[17];
	double complexinMutEffect=p_[18];
	double Munc13Effect=p_[19];
	double Munc13Cag0=p_[20];
	double Munc13Cal0=p_[21];
	double Munc13_dCag=p_[22];
	double Munc13_dCal=p_[23];
	double a=p_[24];
	double rrp_ss_dr=p_[25];
	double s=p_[26];
	double complexinMutBoolean=p_[27];
	double BasuB=p_[28];
	double Munc13Boolean=p_[29];
	double Cag0Def=p_[30];
	double Cal0Def=p_[31];
	double RRP0=p_[32];
	double EPSC0=p_[33];
	double relSize=p_[34];
	double rrp_ss=p_[35];
	double b=p_[36];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect);
	double Kh=(KhDef+complexinMutBoolean*complexin_Kh);
	double Cag0=Cag0Def*(1+BasuB*Munc13Cag0);
	double Cal0=Cal0Def*(1+BasuB*Munc13Cal0);
	double dCag=dCagDef*(1+BasuB*Munc13_dCag);
	double dCal=dCalDef*(1+BasuB*Munc13_dCal);
	double Cag_Cag0=(Cag-Cag0);
	double CagPhysRatio=(2*Cag0/(CagPHYS+Cag0));
	double k1f_Ca=k1f0*CagPhysRatio + k1f*Cag_Cag0;
	double k2f_Ca=k2f0*CagPhysRatio + k2f*Cag_Cag0;
	double k5f_Ca=k5f0*CagPhysRatio + k5f*Cag_Cag0;
	double notKIB=(1-Munc13Boolean);
	double k3f=kf*(1-het*notKIB)*0.5*k34Base;
	double k4f=kf*(1+het*notKIB)*0.5*k34Base;
	double p3=kf*(1-het*notKIB)*0.5;
	double p4=kf*(1+het*notKIB)*0.5;
	double pl=p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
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
	double CagPHYS=0.1;
	double k1f0=p_[0];
	double k1f=p_[1];
	double k1b=p_[2];
	double k2f0=p_[3];
	double k2f=p_[4];
	double k2b=p_[5];
	double k34Base=p_[6];
	double k5f0=p_[7];
	double k5f=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCagDef=p_[11];
	double dCalDef=p_[12];
	double KhDef=p_[13];
	double complexin_Kh=p_[14];
	double c_=p_[15];
	double fus=p_[16];
	double het=p_[17];
	double complexinMutEffect=p_[18];
	double Munc13Effect=p_[19];
	double Munc13Cag0=p_[20];
	double Munc13Cal0=p_[21];
	double Munc13_dCag=p_[22];
	double Munc13_dCal=p_[23];
	double a=p_[24];
	double rrp_ss_dr=p_[25];
	double s=p_[26];
	double complexinMutBoolean=p_[27];
	double BasuB=p_[28];
	double Munc13Boolean=p_[29];
	double Cag0Def=p_[30];
	double Cal0Def=p_[31];
	double RRP0=p_[32];
	double EPSC0=p_[33];
	double relSize=p_[34];
	double rrp_ss=p_[35];
	double b=p_[36];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect);
	double Kh=(KhDef+complexinMutBoolean*complexin_Kh);
	double Cag0=Cag0Def*(1+BasuB*Munc13Cag0);
	double Cal0=Cal0Def*(1+BasuB*Munc13Cal0);
	double dCag=dCagDef*(1+BasuB*Munc13_dCag);
	double dCal=dCalDef*(1+BasuB*Munc13_dCal);
	double Cag_Cag0=(Cag-Cag0);
	double CagPhysRatio=(2*Cag0/(CagPHYS+Cag0));
	double k1f_Ca=k1f0*CagPhysRatio + k1f*Cag_Cag0;
	double k2f_Ca=k2f0*CagPhysRatio + k2f*Cag_Cag0;
	double k5f_Ca=k5f0*CagPhysRatio + k5f*Cag_Cag0;
	double notKIB=(1-Munc13Boolean);
	double k3f=kf*(1-het*notKIB)*0.5*k34Base;
	double k4f=kf*(1+het*notKIB)*0.5*k34Base;
	double p3=kf*(1-het*notKIB)*0.5;
	double p4=kf*(1+het*notKIB)*0.5;
	double pl=p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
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
	double CagPHYS=0.1;
	double k1f0=p_[0];
	double k1f=p_[1];
	double k1b=p_[2];
	double k2f0=p_[3];
	double k2f=p_[4];
	double k2b=p_[5];
	double k34Base=p_[6];
	double k5f0=p_[7];
	double k5f=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCagDef=p_[11];
	double dCalDef=p_[12];
	double KhDef=p_[13];
	double complexin_Kh=p_[14];
	double c_=p_[15];
	double fus=p_[16];
	double het=p_[17];
	double complexinMutEffect=p_[18];
	double Munc13Effect=p_[19];
	double Munc13Cag0=p_[20];
	double Munc13Cal0=p_[21];
	double Munc13_dCag=p_[22];
	double Munc13_dCal=p_[23];
	double a=p_[24];
	double rrp_ss_dr=p_[25];
	double s=p_[26];
	double complexinMutBoolean=p_[27];
	double BasuB=p_[28];
	double Munc13Boolean=p_[29];
	double Cag0Def=p_[30];
	double Cal0Def=p_[31];
	double RRP0=p_[32];
	double EPSC0=p_[33];
	double relSize=p_[34];
	double rrp_ss=p_[35];
	double b=p_[36];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect);
	double Kh=(KhDef+complexinMutBoolean*complexin_Kh);
	double Cag0=Cag0Def*(1+BasuB*Munc13Cag0);
	double Cal0=Cal0Def*(1+BasuB*Munc13Cal0);
	double dCag=dCagDef*(1+BasuB*Munc13_dCag);
	double dCal=dCalDef*(1+BasuB*Munc13_dCal);
	double Cag_Cag0=(Cag-Cag0);
	double CagPhysRatio=(2*Cag0/(CagPHYS+Cag0));
	double k1f_Ca=k1f0*CagPhysRatio + k1f*Cag_Cag0;
	double k2f_Ca=k2f0*CagPhysRatio + k2f*Cag_Cag0;
	double k5f_Ca=k5f0*CagPhysRatio + k5f*Cag_Cag0;
	double notKIB=(1-Munc13Boolean);
	double k3f=kf*(1-het*notKIB)*0.5*k34Base;
	double k4f=kf*(1+het*notKIB)*0.5*k34Base;
	double p3=kf*(1-het*notKIB)*0.5;
	double p4=kf*(1+het*notKIB)*0.5;
	double pl=p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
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
/* column 2 (df/dy_1) */
	jac_[9] = -1/taul; /* [1, 1] */
/* column 3 (df/dy_2) */
	jac_[18] = (-k2f_Ca)-k1b; /* [2, 2] */
	jac_[34] = k2f_Ca; /* [4, 2] */
	jac_[50] = k1b; /* [6, 2] */
/* column 4 (df/dy_3) */
	jac_[27] = (-k2f_Ca)-k1b; /* [3, 3] */
	jac_[43] = k2f_Ca; /* [5, 3] */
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
	jac_[22] = k1f_Ca; /* [2, 6] */
	jac_[30] = k1f_Ca; /* [3, 6] */
	jac_[54] = -2*k1f_Ca; /* [6, 6] */
/* column 8 (df/dy_7) */
	jac_[55] = k5f_Ca; /* [6, 7] */
	jac_[63] = -k5f_Ca; /* [7, 7] */
	return GSL_SUCCESS;
}
/* ode parameter Jacobian df(t,y;p)/dp */
int vesicularFusogenicity_jacp(double t, const double y_[], double *jacp_, double *dfdt_, void *par)
{
	double *p_=par;
	if (!y_ || !jacp_) return 8*37;
	double CagPHYS=0.1;
	double k1f0=p_[0];
	double k1f=p_[1];
	double k1b=p_[2];
	double k2f0=p_[3];
	double k2f=p_[4];
	double k2b=p_[5];
	double k34Base=p_[6];
	double k5f0=p_[7];
	double k5f=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCagDef=p_[11];
	double dCalDef=p_[12];
	double KhDef=p_[13];
	double complexin_Kh=p_[14];
	double c_=p_[15];
	double fus=p_[16];
	double het=p_[17];
	double complexinMutEffect=p_[18];
	double Munc13Effect=p_[19];
	double Munc13Cag0=p_[20];
	double Munc13Cal0=p_[21];
	double Munc13_dCag=p_[22];
	double Munc13_dCal=p_[23];
	double a=p_[24];
	double rrp_ss_dr=p_[25];
	double s=p_[26];
	double complexinMutBoolean=p_[27];
	double BasuB=p_[28];
	double Munc13Boolean=p_[29];
	double Cag0Def=p_[30];
	double Cal0Def=p_[31];
	double RRP0=p_[32];
	double EPSC0=p_[33];
	double relSize=p_[34];
	double rrp_ss=p_[35];
	double b=p_[36];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect);
	double Kh=(KhDef+complexinMutBoolean*complexin_Kh);
	double Cag0=Cag0Def*(1+BasuB*Munc13Cag0);
	double Cal0=Cal0Def*(1+BasuB*Munc13Cal0);
	double dCag=dCagDef*(1+BasuB*Munc13_dCag);
	double dCal=dCalDef*(1+BasuB*Munc13_dCal);
	double Cag_Cag0=(Cag-Cag0);
	double CagPhysRatio=(2*Cag0/(CagPHYS+Cag0));
	double k1f_Ca=k1f0*CagPhysRatio + k1f*Cag_Cag0;
	double k2f_Ca=k2f0*CagPhysRatio + k2f*Cag_Cag0;
	double k5f_Ca=k5f0*CagPhysRatio + k5f*Cag_Cag0;
	double notKIB=(1-Munc13Boolean);
	double k3f=kf*(1-het*notKIB)*0.5*k34Base;
	double k4f=kf*(1+het*notKIB)*0.5*k34Base;
	double p3=kf*(1-het*notKIB)*0.5;
	double p4=kf*(1+het*notKIB)*0.5;
	double pl=p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	memset(jacp_,0,sizeof(double)*numStateVar*numParam); /* 296 */
/* column 1 (df/dp_0) */
/* column 2 (df/dp_1) */
/* column 3 (df/dp_2) */
	jacp_[76] = -Vdh; /* [2, 2] */
	jacp_[113] = -Vdl; /* [3, 2] */
	jacp_[224] = Vdl+Vdh; /* [6, 2] */
/* column 4 (df/dp_3) */
/* column 5 (df/dp_4) */
/* column 6 (df/dp_5) */
	jacp_[79] = Vph; /* [2, 5] */
	jacp_[116] = Vpl; /* [3, 5] */
	jacp_[153] = -Vph; /* [4, 5] */
	jacp_[190] = -Vpl; /* [5, 5] */
/* column 7 (df/dp_6) */
/* column 8 (df/dp_7) */
/* column 9 (df/dp_8) */
/* column 10 (df/dp_9) */
	jacp_[9] = Cag/gsl_pow_2(taug)-Cag0/gsl_pow_2(taug); /* [0, 9] */
/* column 11 (df/dp_10) */
	jacp_[47] = Cal/gsl_pow_2(taul)-Cal0/gsl_pow_2(taul); /* [1, 10] */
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
/* column 25 (df/dp_24) */
/* column 26 (df/dp_25) */
/* column 27 (df/dp_26) */
/* column 28 (df/dp_27) */
/* column 29 (df/dp_28) */
/* column 30 (df/dp_29) */
/* column 31 (df/dp_30) */
/* column 32 (df/dp_31) */
/* column 33 (df/dp_32) */
/* column 34 (df/dp_33) */
/* column 35 (df/dp_34) */
/* column 36 (df/dp_35) */
/* column 37 (df/dp_36) */
	return GSL_SUCCESS;
}
/* ode Functions F(t,y;p) */
int vesicularFusogenicity_func(double t, const double y_[], double *func_, void *par)
{
	double *p_=par;
	if (!y_ || !func_) return 8;
	double CagPHYS=0.1;
	double k1f0=p_[0];
	double k1f=p_[1];
	double k1b=p_[2];
	double k2f0=p_[3];
	double k2f=p_[4];
	double k2b=p_[5];
	double k34Base=p_[6];
	double k5f0=p_[7];
	double k5f=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCagDef=p_[11];
	double dCalDef=p_[12];
	double KhDef=p_[13];
	double complexin_Kh=p_[14];
	double c_=p_[15];
	double fus=p_[16];
	double het=p_[17];
	double complexinMutEffect=p_[18];
	double Munc13Effect=p_[19];
	double Munc13Cag0=p_[20];
	double Munc13Cal0=p_[21];
	double Munc13_dCag=p_[22];
	double Munc13_dCal=p_[23];
	double a=p_[24];
	double rrp_ss_dr=p_[25];
	double s=p_[26];
	double complexinMutBoolean=p_[27];
	double BasuB=p_[28];
	double Munc13Boolean=p_[29];
	double Cag0Def=p_[30];
	double Cal0Def=p_[31];
	double RRP0=p_[32];
	double EPSC0=p_[33];
	double relSize=p_[34];
	double rrp_ss=p_[35];
	double b=p_[36];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect);
	double Kh=(KhDef+complexinMutBoolean*complexin_Kh);
	double Cag0=Cag0Def*(1+BasuB*Munc13Cag0);
	double Cal0=Cal0Def*(1+BasuB*Munc13Cal0);
	double dCag=dCagDef*(1+BasuB*Munc13_dCag);
	double dCal=dCalDef*(1+BasuB*Munc13_dCal);
	double Cag_Cag0=(Cag-Cag0);
	double CagPhysRatio=(2*Cag0/(CagPHYS+Cag0));
	double k1f_Ca=k1f0*CagPhysRatio + k1f*Cag_Cag0;
	double k2f_Ca=k2f0*CagPhysRatio + k2f*Cag_Cag0;
	double k5f_Ca=k5f0*CagPhysRatio + k5f*Cag_Cag0;
	double notKIB=(1-Munc13Boolean);
	double k3f=kf*(1-het*notKIB)*0.5*k34Base;
	double k4f=kf*(1+het*notKIB)*0.5*k34Base;
	double p3=kf*(1-het*notKIB)*0.5;
	double p4=kf*(1+het*notKIB)*0.5;
	double pl=p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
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
	func_[_cMutE_is_small] = complexinMutEffect<0.9; /* cMutE_is_small */
	return GSL_SUCCESS;
}
/* Function Jacobian dF(t,y;p)/dy */
int vesicularFusogenicity_funcJac(double t, const double y_[], double *funcJac_, void *par)
{
	double *p_=par;
	if (!y_ || !funcJac_) return 64;
	double CagPHYS=0.1;
	double k1f0=p_[0];
	double k1f=p_[1];
	double k1b=p_[2];
	double k2f0=p_[3];
	double k2f=p_[4];
	double k2b=p_[5];
	double k34Base=p_[6];
	double k5f0=p_[7];
	double k5f=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCagDef=p_[11];
	double dCalDef=p_[12];
	double KhDef=p_[13];
	double complexin_Kh=p_[14];
	double c_=p_[15];
	double fus=p_[16];
	double het=p_[17];
	double complexinMutEffect=p_[18];
	double Munc13Effect=p_[19];
	double Munc13Cag0=p_[20];
	double Munc13Cal0=p_[21];
	double Munc13_dCag=p_[22];
	double Munc13_dCal=p_[23];
	double a=p_[24];
	double rrp_ss_dr=p_[25];
	double s=p_[26];
	double complexinMutBoolean=p_[27];
	double BasuB=p_[28];
	double Munc13Boolean=p_[29];
	double Cag0Def=p_[30];
	double Cal0Def=p_[31];
	double RRP0=p_[32];
	double EPSC0=p_[33];
	double relSize=p_[34];
	double rrp_ss=p_[35];
	double b=p_[36];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect);
	double Kh=(KhDef+complexinMutBoolean*complexin_Kh);
	double Cag0=Cag0Def*(1+BasuB*Munc13Cag0);
	double Cal0=Cal0Def*(1+BasuB*Munc13Cal0);
	double dCag=dCagDef*(1+BasuB*Munc13_dCag);
	double dCal=dCalDef*(1+BasuB*Munc13_dCal);
	double Cag_Cag0=(Cag-Cag0);
	double CagPhysRatio=(2*Cag0/(CagPHYS+Cag0));
	double k1f_Ca=k1f0*CagPhysRatio + k1f*Cag_Cag0;
	double k2f_Ca=k2f0*CagPhysRatio + k2f*Cag_Cag0;
	double k5f_Ca=k5f0*CagPhysRatio + k5f*Cag_Cag0;
	double notKIB=(1-Munc13Boolean);
	double k3f=kf*(1-het*notKIB)*0.5*k34Base;
	double k4f=kf*(1+het*notKIB)*0.5*k34Base;
	double p3=kf*(1-het*notKIB)*0.5;
	double p4=kf*(1+het*notKIB)*0.5;
	double pl=p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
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
	funcJac_[1] = ((pow(Cal,c_-1)*Vph*c_*p4)/(pow(Kh,c_)+pow(Cal,c_))-(pow(Cal,2*c_-1)*Vph*c_*p4)/gsl_pow_2(pow(Kh,c_)+pow(Cal,c_))+(pow(Cal,c_-1)*Vpl*c_*p3)/(pow(Kh,c_)+pow(Cal,c_))-(pow(Cal,2*c_-1)*Vpl*c_*p3)/gsl_pow_2(pow(Kh,c_)+pow(Cal,c_)))/EPSC0; /* [0, 1] */
	funcJac_[25] = ((pow(Cal,c_-1)*Vph*c_*p4)/(pow(Kh,c_)+pow(Cal,c_))-(pow(Cal,2*c_-1)*Vph*c_*p4)/gsl_pow_2(pow(Kh,c_)+pow(Cal,c_))+(pow(Cal,c_-1)*Vpl*c_*p3)/(pow(Kh,c_)+pow(Cal,c_))-(pow(Cal,2*c_-1)*Vpl*c_*p3)/gsl_pow_2(pow(Kh,c_)+pow(Cal,c_)))/(Vpl+Vph); /* [3, 1] */
/* column 3 (dF/dy_2) */
	funcJac_[34] = 1; /* [4, 2] */
/* column 4 (dF/dy_3) */
	funcJac_[35] = 1; /* [4, 3] */
/* column 5 (dF/dy_4) */
	funcJac_[4] = (pow(Cal,c_)*p4)/(EPSC0*(pow(Kh,c_)+pow(Cal,c_))); /* [0, 4] */
	funcJac_[12] = 1; /* [1, 4] */
	funcJac_[20] = 1/RRP0; /* [2, 4] */
	funcJac_[28] = (pow(Cal,c_)*p4)/((pow(Kh,c_)+pow(Cal,c_))*(Vpl+Vph))-((pow(Cal,c_)*Vph*p4)/(pow(Kh,c_)+pow(Cal,c_))+(pow(Cal,c_)*Vpl*p3)/(pow(Kh,c_)+pow(Cal,c_)))/gsl_pow_2(Vpl+Vph); /* [3, 4] */
	funcJac_[36] = 1; /* [4, 4] */
/* column 6 (dF/dy_5) */
	funcJac_[5] = (pow(Cal,c_)*p3)/(EPSC0*(pow(Kh,c_)+pow(Cal,c_))); /* [0, 5] */
	funcJac_[13] = 1; /* [1, 5] */
	funcJac_[21] = 1/RRP0; /* [2, 5] */
	funcJac_[29] = (pow(Cal,c_)*p3)/((pow(Kh,c_)+pow(Cal,c_))*(Vpl+Vph))-((pow(Cal,c_)*Vph*p4)/(pow(Kh,c_)+pow(Cal,c_))+(pow(Cal,c_)*Vpl*p3)/(pow(Kh,c_)+pow(Cal,c_)))/gsl_pow_2(Vpl+Vph); /* [3, 5] */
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
	if (!y_ || !funcJacp_) return 296;
	double CagPHYS=0.1;
	double k1f0=p_[0];
	double k1f=p_[1];
	double k1b=p_[2];
	double k2f0=p_[3];
	double k2f=p_[4];
	double k2b=p_[5];
	double k34Base=p_[6];
	double k5f0=p_[7];
	double k5f=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCagDef=p_[11];
	double dCalDef=p_[12];
	double KhDef=p_[13];
	double complexin_Kh=p_[14];
	double c_=p_[15];
	double fus=p_[16];
	double het=p_[17];
	double complexinMutEffect=p_[18];
	double Munc13Effect=p_[19];
	double Munc13Cag0=p_[20];
	double Munc13Cal0=p_[21];
	double Munc13_dCag=p_[22];
	double Munc13_dCal=p_[23];
	double a=p_[24];
	double rrp_ss_dr=p_[25];
	double s=p_[26];
	double complexinMutBoolean=p_[27];
	double BasuB=p_[28];
	double Munc13Boolean=p_[29];
	double Cag0Def=p_[30];
	double Cal0Def=p_[31];
	double RRP0=p_[32];
	double EPSC0=p_[33];
	double relSize=p_[34];
	double rrp_ss=p_[35];
	double b=p_[36];
	double Cag=y_[0];
	double Cal=y_[1];
	double Vdh=y_[2];
	double Vdl=y_[3];
	double Vph=y_[4];
	double Vpl=y_[5];
	double Np=y_[6];
	double Nu=y_[7];
	double kf=fus*(1 - complexinMutBoolean*complexinMutEffect + Munc13Boolean*Munc13Effect);
	double Kh=(KhDef+complexinMutBoolean*complexin_Kh);
	double Cag0=Cag0Def*(1+BasuB*Munc13Cag0);
	double Cal0=Cal0Def*(1+BasuB*Munc13Cal0);
	double dCag=dCagDef*(1+BasuB*Munc13_dCag);
	double dCal=dCalDef*(1+BasuB*Munc13_dCal);
	double Cag_Cag0=(Cag-Cag0);
	double CagPhysRatio=(2*Cag0/(CagPHYS+Cag0));
	double k1f_Ca=k1f0*CagPhysRatio + k1f*Cag_Cag0;
	double k2f_Ca=k2f0*CagPhysRatio + k2f*Cag_Cag0;
	double k5f_Ca=k5f0*CagPhysRatio + k5f*Cag_Cag0;
	double notKIB=(1-Munc13Boolean);
	double k3f=kf*(1-het*notKIB)*0.5*k34Base;
	double k4f=kf*(1+het*notKIB)*0.5*k34Base;
	double p3=kf*(1-het*notKIB)*0.5;
	double p4=kf*(1+het*notKIB)*0.5;
	double pl=p3*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ph=p4*pow(Cal,c_)/(pow(Cal,c_)+pow(Kh,c_));
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	memset(funcJacp_,0,sizeof(double)*numFunc*numParam); /* 296 */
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
/* column 13 (dF/dp_12) */
/* column 14 (dF/dp_13) */
/* column 15 (dF/dp_14) */
/* column 16 (dF/dp_15) */
	funcJacp_[15] = ((pow(Cal,c_)*log(Cal)*Vph*p4)/(pow(Kh,c_)+pow(Cal,c_))-(pow(Cal,c_)*(pow(Kh,c_)*log(Kh)+pow(Cal,c_)*log(Cal))*Vph*p4)/gsl_pow_2(pow(Kh,c_)+pow(Cal,c_))+(pow(Cal,c_)*log(Cal)*Vpl*p3)/(pow(Kh,c_)+pow(Cal,c_))-(pow(Cal,c_)*(pow(Kh,c_)*log(Kh)+pow(Cal,c_)*log(Cal))*Vpl*p3)/gsl_pow_2(pow(Kh,c_)+pow(Cal,c_)))/EPSC0; /* [0, 15] */
	funcJacp_[126] = ((pow(Cal,c_)*log(Cal)*Vph*p4)/(pow(Kh,c_)+pow(Cal,c_))-(pow(Cal,c_)*(pow(Kh,c_)*log(Kh)+pow(Cal,c_)*log(Cal))*Vph*p4)/gsl_pow_2(pow(Kh,c_)+pow(Cal,c_))+(pow(Cal,c_)*log(Cal)*Vpl*p3)/(pow(Kh,c_)+pow(Cal,c_))-(pow(Cal,c_)*(pow(Kh,c_)*log(Kh)+pow(Cal,c_)*log(Cal))*Vpl*p3)/gsl_pow_2(pow(Kh,c_)+pow(Cal,c_)))/(Vpl+Vph); /* [3, 15] */
/* column 17 (dF/dp_16) */
/* column 18 (dF/dp_17) */
/* column 19 (dF/dp_18) */
/* column 20 (dF/dp_19) */
/* column 21 (dF/dp_20) */
/* column 22 (dF/dp_21) */
/* column 23 (dF/dp_22) */
/* column 24 (dF/dp_23) */
/* column 25 (dF/dp_24) */
/* column 26 (dF/dp_25) */
/* column 27 (dF/dp_26) */
/* column 28 (dF/dp_27) */
/* column 29 (dF/dp_28) */
/* column 30 (dF/dp_29) */
/* column 31 (dF/dp_30) */
/* column 32 (dF/dp_31) */
/* column 33 (dF/dp_32) */
	funcJacp_[106] = -(Vpl+Vph)/gsl_pow_2(RRP0); /* [2, 32] */
/* column 34 (dF/dp_33) */
	funcJacp_[33] = -((pow(Cal,c_)*Vph*p4)/(pow(Kh,c_)+pow(Cal,c_))+(pow(Cal,c_)*Vpl*p3)/(pow(Kh,c_)+pow(Cal,c_)))/gsl_pow_2(EPSC0); /* [0, 33] */
/* column 35 (dF/dp_34) */
/* column 36 (dF/dp_35) */
/* column 37 (dF/dp_36) */
	return GSL_SUCCESS;
}
/* ode default parameters */
int vesicularFusogenicity_default(double t, void *par)
{
	double *p_=par;
	if (!p_) return 37;
	double CagPHYS=0.1;
	memset(p_,0,sizeof(double)*numParam);
	p_[_k1f0] = 2.66639324242845;
	p_[_k1f] = 10;
	p_[_k1b] = 0.0228024441141283;
	p_[_k2f0] = 1.76189896320201;
	p_[_k2f] = 10;
	p_[_k2b] = 0.0235433684871793;
	p_[_k34Base] = 0.00115306184101007;
	p_[_k5f0] = 0.275676914936715;
	p_[_k5f] = 10;
	p_[_taug] = 0.026076632109932;
	p_[_taul] = 0.184987762730133;
	p_[_dCagDef] = 0.411478738768377;
	p_[_dCalDef] = 0.262767167737283;
	p_[_KhDef] = 1;
	p_[_complexin_Kh] = 0.283163779240949;
	p_[_c_] = 3.2209271338053;
	p_[_fus] = 0.089593189981798;
	p_[_het] = 0.163331067297283;
	p_[_complexinMutEffect] = 0.135511795618326;
	p_[_Munc13Effect] = 4.24585736089191;
	p_[_Munc13Cag0] = 2.56726027074958;
	p_[_Munc13Cal0] = 1.42707303472271;
	p_[_Munc13_dCag] = 0.370013355453805;
	p_[_Munc13_dCal] = 3.4265557328453;
	p_[_a] = 0.00311926448137607;
	p_[_rrp_ss_dr] = 2879.41193204352;
	p_[_s] = 1.32895446307771;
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
	double CagPHYS=0.1;
	double k1f0=p_[0];
	double k1f=p_[1];
	double k1b=p_[2];
	double k2f0=p_[3];
	double k2f=p_[4];
	double k2b=p_[5];
	double k34Base=p_[6];
	double k5f0=p_[7];
	double k5f=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCagDef=p_[11];
	double dCalDef=p_[12];
	double KhDef=p_[13];
	double complexin_Kh=p_[14];
	double c_=p_[15];
	double fus=p_[16];
	double het=p_[17];
	double complexinMutEffect=p_[18];
	double Munc13Effect=p_[19];
	double Munc13Cag0=p_[20];
	double Munc13Cal0=p_[21];
	double Munc13_dCag=p_[22];
	double Munc13_dCal=p_[23];
	double a=p_[24];
	double rrp_ss_dr=p_[25];
	double s=p_[26];
	double complexinMutBoolean=p_[27];
	double BasuB=p_[28];
	double Munc13Boolean=p_[29];
	double Cag0Def=p_[30];
	double Cal0Def=p_[31];
	double RRP0=p_[32];
	double EPSC0=p_[33];
	double relSize=p_[34];
	double rrp_ss=p_[35];
	double b=p_[36];
	/* the initial value of y may depend on the parameters. */
	memset(y_,0,sizeof(double)*numStateVar);
	y_[_Cag] = 0.1;
	y_[_Cal] = 0.1;
	y_[_Nu] = (1+a)*rrp_ss+b*rrp_ss_dr;
	return GSL_SUCCESS;
}
