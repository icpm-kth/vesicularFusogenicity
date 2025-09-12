#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_math.h>

/* string.h for memset() */
enum stateVariable { _Cag,_Cal,_Vdh,_Vdl,_Vph,_Vpl,_Np,_Nu, numStateVar }; /* state variable indexes  */
enum param { _k1f0,_k1f,_k1b,_k2f0,_k2f,_k2b,_k34Base,_k5f0,_k5f,_taug,_taul,_dCagDef,_dCalDef,_KhDef,_complexin_Kh,_c0,_fus,_het,_complexinMutEffect,_Munc13Effect,_Munc13Cag0,_Munc13Cal0,_Munc13_dCag,_Munc13_dCal,_a,_rrp_ss_dr,_complexinMutBoolean,_BasuB,_Munc13Boolean,_Cag0Def,_Cal0Def,_RRP0,_EPSC0,_relSize,_rrp_ss,_b, numParam }; /* parameter indexes  */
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
	double c0=p_[15];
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
	double complexinMutBoolean=p_[26];
	double BasuB=p_[27];
	double Munc13Boolean=p_[28];
	double Cag0Def=p_[29];
	double Cal0Def=p_[30];
	double RRP0=p_[31];
	double EPSC0=p_[32];
	double relSize=p_[33];
	double rrp_ss=p_[34];
	double b=p_[35];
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
	double c1=(1+c0);
	double CaStep=pow(Cal, c1)/(pow(Cal, c1)+pow(Kh, c1));
	double pl=p3*CaStep;
	double ph=p4*CaStep;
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
	double c0=p_[15];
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
	double complexinMutBoolean=p_[26];
	double BasuB=p_[27];
	double Munc13Boolean=p_[28];
	double Cag0Def=p_[29];
	double Cal0Def=p_[30];
	double RRP0=p_[31];
	double EPSC0=p_[32];
	double relSize=p_[33];
	double rrp_ss=p_[34];
	double b=p_[35];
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
	double c1=(1+c0);
	double CaStep=pow(Cal, c1)/(pow(Cal, c1)+pow(Kh, c1));
	double pl=p3*CaStep;
	double ph=p4*CaStep;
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
	double c0=p_[15];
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
	double complexinMutBoolean=p_[26];
	double BasuB=p_[27];
	double Munc13Boolean=p_[28];
	double Cag0Def=p_[29];
	double Cal0Def=p_[30];
	double RRP0=p_[31];
	double EPSC0=p_[32];
	double relSize=p_[33];
	double rrp_ss=p_[34];
	double b=p_[35];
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
	double c1=(1+c0);
	double CaStep=pow(Cal, c1)/(pow(Cal, c1)+pow(Kh, c1));
	double pl=p3*CaStep;
	double ph=p4*CaStep;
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
	jac_[0] = (taug*(0-(1/(taug*taug)))); /* [0, 0] */
	jac_[16] = ((k1f*Np)-(k2f*Vdh)); /* [2, 0] */
	jac_[24] = ((k1f*Np)-(k2f*Vdl)); /* [3, 0] */
	jac_[32] = (k2f*Vdh); /* [4, 0] */
	jac_[40] = (k2f*Vdl); /* [5, 0] */
	jac_[48] = (((-1*(k1f*Np))+(k5f*Nu))-(k1f*Np)); /* [6, 0] */
	jac_[56] = (0-(k5f*Nu)); /* [7, 0] */
/* column 2 (df/dy_1) */
	jac_[9] = (taul*(0-(1/(taul*taul)))); /* [1, 1] */
/* column 3 (df/dy_2) */
	jac_[18] = ((0-k1b)-((k2f0*((2*(Cag0Def*(1+(BasuB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))+(k2f*(Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))))); /* [2, 2] */
	jac_[34] = ((k2f0*((2*(Cag0Def*(1+(BasuB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))+(k2f*(Cag-(Cag0Def*(1+(BasuB*Munc13Cag0)))))); /* [4, 2] */
	jac_[50] = (-1*(0-k1b)); /* [6, 2] */
/* column 4 (df/dy_3) */
	jac_[27] = ((0-k1b)-((k2f0*((2*(Cag0Def*(1+(BasuB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))+(k2f*(Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))))); /* [3, 3] */
	jac_[43] = ((k2f0*((2*(Cag0Def*(1+(BasuB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))+(k2f*(Cag-(Cag0Def*(1+(BasuB*Munc13Cag0)))))); /* [5, 3] */
	jac_[51] = (0-(0-k1b)); /* [6, 3] */
/* column 5 (df/dy_4) */
	jac_[20] = (0-(0-k2b)); /* [2, 4] */
	jac_[36] = ((0-k2b)-(0.5*(fus*(k34Base*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1+(het*(1-Munc13Boolean)))))))); /* [4, 4] */
	jac_[60] = (0.5*(fus*(k34Base*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1+(het*(1-Munc13Boolean))))))); /* [7, 4] */
/* column 6 (df/dy_5) */
	jac_[29] = (0-(0-k2b)); /* [3, 5] */
	jac_[45] = ((0-k2b)-(0.5*(fus*(k34Base*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1-(het*(1-Munc13Boolean)))))))); /* [5, 5] */
	jac_[61] = (0.5*(fus*(k34Base*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1-(het*(1-Munc13Boolean))))))); /* [7, 5] */
/* column 7 (df/dy_6) */
	jac_[22] = ((k1f0*((2*(Cag0Def*(1+(BasuB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))+(k1f*(Cag-(Cag0Def*(1+(BasuB*Munc13Cag0)))))); /* [2, 6] */
	jac_[30] = ((k1f0*((2*(Cag0Def*(1+(BasuB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))+(k1f*(Cag-(Cag0Def*(1+(BasuB*Munc13Cag0)))))); /* [3, 6] */
	jac_[54] = (((k1f0*((2*(Cag0Def*(1+(BasuB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))+(k1f*(Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))))*-2); /* [6, 6] */
/* column 8 (df/dy_7) */
	jac_[55] = ((k5f0*((2*(Cag0Def*(1+(BasuB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))+(k5f*(Cag-(Cag0Def*(1+(BasuB*Munc13Cag0)))))); /* [6, 7] */
	jac_[63] = (0-((k5f0*((2*(Cag0Def*(1+(BasuB*Munc13Cag0))))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))+(k5f*(Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))))); /* [7, 7] */
	return GSL_SUCCESS;
}
/* ode parameter Jacobian df(t,y;p)/dp */
int vesicularFusogenicity_jacp(double t, const double y_[], double *jacp_, double *dfdt_, void *par)
{
	double *p_=par;
	if (!y_ || !jacp_) return 8*36;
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
	double c0=p_[15];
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
	double complexinMutBoolean=p_[26];
	double BasuB=p_[27];
	double Munc13Boolean=p_[28];
	double Cag0Def=p_[29];
	double Cal0Def=p_[30];
	double RRP0=p_[31];
	double EPSC0=p_[32];
	double relSize=p_[33];
	double rrp_ss=p_[34];
	double b=p_[35];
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
	double c1=(1+c0);
	double CaStep=pow(Cal, c1)/(pow(Cal, c1)+pow(Kh, c1));
	double pl=p3*CaStep;
	double ph=p4*CaStep;
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	memset(jacp_,0,sizeof(double)*numStateVar*numParam); /* 288 */
/* column 1 (df/dp_0) */
	jacp_[72] = ((2*((Cag0Def*(1+(BasuB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))*Np); /* [2, 0] */
	jacp_[108] = ((2*((Cag0Def*(1+(BasuB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))*Np); /* [3, 0] */
	jacp_[216] = (((2*((Cag0Def*(1+(BasuB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))*Np)*-2); /* [6, 0] */
/* column 2 (df/dp_1) */
	jacp_[73] = ((Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))*Np); /* [2, 1] */
	jacp_[109] = ((Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))*Np); /* [3, 1] */
	jacp_[217] = (((Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))*Np)*-2); /* [6, 1] */
/* column 3 (df/dp_2) */
	jacp_[74] = (0-Vdh); /* [2, 2] */
	jacp_[110] = (0-Vdl); /* [3, 2] */
	jacp_[218] = ((-1*(0-Vdh))-(0-Vdl)); /* [6, 2] */
/* column 4 (df/dp_3) */
	jacp_[75] = (0-((2*((Cag0Def*(1+(BasuB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))*Vdh)); /* [2, 3] */
	jacp_[111] = (0-((2*((Cag0Def*(1+(BasuB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))*Vdl)); /* [3, 3] */
	jacp_[147] = ((2*((Cag0Def*(1+(BasuB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))*Vdh); /* [4, 3] */
	jacp_[183] = ((2*((Cag0Def*(1+(BasuB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))*Vdl); /* [5, 3] */
/* column 5 (df/dp_4) */
	jacp_[76] = (0-((Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))*Vdh)); /* [2, 4] */
	jacp_[112] = (0-((Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))*Vdl)); /* [3, 4] */
	jacp_[148] = ((Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))*Vdh); /* [4, 4] */
	jacp_[184] = ((Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))*Vdl); /* [5, 4] */
/* column 6 (df/dp_5) */
	jacp_[77] = (0-(0-Vph)); /* [2, 5] */
	jacp_[113] = (0-(0-Vpl)); /* [3, 5] */
	jacp_[149] = (0-Vph); /* [4, 5] */
	jacp_[185] = (0-Vpl); /* [5, 5] */
/* column 7 (df/dp_6) */
	jacp_[150] = (0-((0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1+(het*(1-Munc13Boolean))))))*Vph)); /* [4, 6] */
	jacp_[186] = (0-((0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1-(het*(1-Munc13Boolean))))))*Vpl)); /* [5, 6] */
	jacp_[258] = (0.5*(fus*(((((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1+(het*(1-Munc13Boolean))))*Vph)+((((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1-(het*(1-Munc13Boolean))))*Vpl)))); /* [7, 6] */
/* column 8 (df/dp_7) */
	jacp_[223] = ((2*((Cag0Def*(1+(BasuB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))*Nu); /* [6, 7] */
	jacp_[259] = (0-((2*((Cag0Def*(1+(BasuB*Munc13Cag0)))/(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))))*Nu)); /* [7, 7] */
/* column 9 (df/dp_8) */
	jacp_[224] = ((Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))*Nu); /* [6, 8] */
	jacp_[260] = (0-((Cag-(Cag0Def*(1+(BasuB*Munc13Cag0))))*Nu)); /* [7, 8] */
/* column 10 (df/dp_9) */
	jacp_[9] = (((Cag0Def*(0-(1+(BasuB*Munc13Cag0))))/(taug*taug))-((0-Cag)/(taug*taug))); /* [0, 9] */
/* column 11 (df/dp_10) */
	jacp_[46] = (((Cal0Def*(0-(1+(BasuB*Munc13Cal0))))/(taul*taul))-((0-Cal)/(taul*taul))); /* [1, 10] */
/* column 12 (df/dp_11) */
/* column 13 (df/dp_12) */
/* column 14 (df/dp_13) */
/* column 15 (df/dp_14) */
/* column 16 (df/dp_15) */
/* column 17 (df/dp_16) */
	jacp_[160] = (0-((((((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1+(het*(1-Munc13Boolean))))*0.5)*k34Base)*Vph)); /* [4, 16] */
	jacp_[196] = (0-((((((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1-(het*(1-Munc13Boolean))))*0.5)*k34Base)*Vpl)); /* [5, 16] */
	jacp_[268] = (((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(0.5*((((1+(het*(1-Munc13Boolean)))*k34Base)*Vph)+(((1-(het*(1-Munc13Boolean)))*k34Base)*Vpl)))); /* [7, 16] */
/* column 18 (df/dp_17) */
	jacp_[161] = (0-((((fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1-Munc13Boolean)))*0.5)*k34Base)*Vph)); /* [4, 17] */
	jacp_[197] = (0-((((fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(0-(1-Munc13Boolean))))*0.5)*k34Base)*Vpl)); /* [5, 17] */
	jacp_[269] = (fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(((((1-Munc13Boolean)*0.5)*k34Base)*Vph)+((((0-(1-Munc13Boolean))*0.5)*k34Base)*Vpl)))); /* [7, 17] */
/* column 19 (df/dp_18) */
	jacp_[162] = (0-((((fus*((0-complexinMutBoolean)*(1+(het*(1-Munc13Boolean)))))*0.5)*k34Base)*Vph)); /* [4, 18] */
	jacp_[198] = (0-((((fus*((0-complexinMutBoolean)*(1-(het*(1-Munc13Boolean)))))*0.5)*k34Base)*Vpl)); /* [5, 18] */
	jacp_[270] = (fus*((0-complexinMutBoolean)*(((((1+(het*(1-Munc13Boolean)))*0.5)*k34Base)*Vph)+((((1-(het*(1-Munc13Boolean)))*0.5)*k34Base)*Vpl)))); /* [7, 18] */
/* column 20 (df/dp_19) */
	jacp_[163] = (0-((((fus*(Munc13Boolean*(1+(het*(1-Munc13Boolean)))))*0.5)*k34Base)*Vph)); /* [4, 19] */
	jacp_[199] = (0-((((fus*(Munc13Boolean*(1-(het*(1-Munc13Boolean)))))*0.5)*k34Base)*Vpl)); /* [5, 19] */
	jacp_[271] = (fus*(Munc13Boolean*(((((1+(het*(1-Munc13Boolean)))*0.5)*k34Base)*Vph)+((((1-(het*(1-Munc13Boolean)))*0.5)*k34Base)*Vpl)))); /* [7, 19] */
/* column 21 (df/dp_20) */
	jacp_[20] = ((Cag0Def*BasuB)/taug); /* [0, 20] */
	jacp_[92] = ((((k1f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(Cag0Def*BasuB))))*Np)-(((k2f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(Cag0Def*BasuB))))*Vdh)); /* [2, 20] */
	jacp_[128] = ((((k1f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(Cag0Def*BasuB))))*Np)-(((k2f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(Cag0Def*BasuB))))*Vdl)); /* [3, 20] */
	jacp_[164] = (((k2f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(Cag0Def*BasuB))))*Vdh); /* [4, 20] */
	jacp_[200] = (((k2f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(Cag0Def*BasuB))))*Vdl); /* [5, 20] */
	jacp_[236] = (((-1*(((k1f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(Cag0Def*BasuB))))*Np))+(((k5f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k5f*(0-(Cag0Def*BasuB))))*Nu))-(((k1f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(Cag0Def*BasuB))))*Np)); /* [6, 20] */
	jacp_[272] = (0-(((k5f0*((2*(Cag0Def*(BasuB*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k5f*(0-(Cag0Def*BasuB))))*Nu)); /* [7, 20] */
/* column 22 (df/dp_21) */
	jacp_[57] = ((Cal0Def*BasuB)/taul); /* [1, 21] */
/* column 23 (df/dp_22) */
/* column 24 (df/dp_23) */
/* column 25 (df/dp_24) */
/* column 26 (df/dp_25) */
/* column 27 (df/dp_26) */
	jacp_[170] = (0-((((fus*((0-complexinMutEffect)*(1+(het*(1-Munc13Boolean)))))*0.5)*k34Base)*Vph)); /* [4, 26] */
	jacp_[206] = (0-((((fus*((0-complexinMutEffect)*(1-(het*(1-Munc13Boolean)))))*0.5)*k34Base)*Vpl)); /* [5, 26] */
	jacp_[278] = (fus*((0-complexinMutEffect)*(((((1+(het*(1-Munc13Boolean)))*0.5)*k34Base)*Vph)+((((1-(het*(1-Munc13Boolean)))*0.5)*k34Base)*Vpl)))); /* [7, 26] */
/* column 28 (df/dp_27) */
	jacp_[27] = ((Cag0Def*Munc13Cag0)/taug); /* [0, 27] */
	jacp_[63] = ((Cal0Def*Munc13Cal0)/taul); /* [1, 27] */
	jacp_[99] = ((((k1f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(Cag0Def*Munc13Cag0))))*Np)-(((k2f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(Cag0Def*Munc13Cag0))))*Vdh)); /* [2, 27] */
	jacp_[135] = ((((k1f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(Cag0Def*Munc13Cag0))))*Np)-(((k2f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(Cag0Def*Munc13Cag0))))*Vdl)); /* [3, 27] */
	jacp_[171] = (((k2f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(Cag0Def*Munc13Cag0))))*Vdh); /* [4, 27] */
	jacp_[207] = (((k2f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(Cag0Def*Munc13Cag0))))*Vdl); /* [5, 27] */
	jacp_[243] = (((-1*(((k1f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(Cag0Def*Munc13Cag0))))*Np))+(((k5f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k5f*(0-(Cag0Def*Munc13Cag0))))*Nu))-(((k1f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(Cag0Def*Munc13Cag0))))*Np)); /* [6, 27] */
	jacp_[279] = (0-(((k5f0*((2*(Cag0Def*(Munc13Cag0*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-((1+(BasuB*Munc13Cag0))*Cag0Def)))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k5f*(0-(Cag0Def*Munc13Cag0))))*Nu)); /* [7, 27] */
/* column 29 (df/dp_28) */
	jacp_[172] = (0-((((fus*((Munc13Effect*(1+(het*(1-Munc13Boolean))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(het*-1))))*0.5)*k34Base)*Vph)); /* [4, 28] */
	jacp_[208] = (0-((((fus*((Munc13Effect*(1-(het*(1-Munc13Boolean))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(0-(het*-1)))))*0.5)*k34Base)*Vpl)); /* [5, 28] */
	jacp_[280] = (fus*(0.5*(((((Munc13Effect*(1+(het*(1-Munc13Boolean))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(het*-1)))*k34Base)*Vph)+((((Munc13Effect*(1-(het*(1-Munc13Boolean))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(0-(het*-1))))*k34Base)*Vpl)))); /* [7, 28] */
/* column 30 (df/dp_29) */
	jacp_[29] = ((1+(BasuB*Munc13Cag0))/taug); /* [0, 29] */
	jacp_[101] = ((((k1f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(1+(BasuB*Munc13Cag0)))))*Np)-(((k2f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(1+(BasuB*Munc13Cag0)))))*Vdh)); /* [2, 29] */
	jacp_[137] = ((((k1f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(1+(BasuB*Munc13Cag0)))))*Np)-(((k2f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(1+(BasuB*Munc13Cag0)))))*Vdl)); /* [3, 29] */
	jacp_[173] = (((k2f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(1+(BasuB*Munc13Cag0)))))*Vdh); /* [4, 29] */
	jacp_[209] = (((k2f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k2f*(0-(1+(BasuB*Munc13Cag0)))))*Vdl); /* [5, 29] */
	jacp_[245] = (((-1*(((k1f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(1+(BasuB*Munc13Cag0)))))*Np))+(((k5f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k5f*(0-(1+(BasuB*Munc13Cag0)))))*Nu))-(((k1f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k1f*(0-(1+(BasuB*Munc13Cag0)))))*Np)); /* [6, 29] */
	jacp_[281] = (0-(((k5f0*((2*((1+(BasuB*Munc13Cag0))*((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))-(Cag0Def*(1+(BasuB*Munc13Cag0))))))/((CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0))))*(CagPHYS+(Cag0Def*(1+(BasuB*Munc13Cag0)))))))+(k5f*(0-(1+(BasuB*Munc13Cag0)))))*Nu)); /* [7, 29] */
/* column 31 (df/dp_30) */
	jacp_[66] = ((1+(BasuB*Munc13Cal0))/taul); /* [1, 30] */
/* column 32 (df/dp_31) */
/* column 33 (df/dp_32) */
/* column 34 (df/dp_33) */
/* column 35 (df/dp_34) */
/* column 36 (df/dp_35) */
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
	double c0=p_[15];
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
	double complexinMutBoolean=p_[26];
	double BasuB=p_[27];
	double Munc13Boolean=p_[28];
	double Cag0Def=p_[29];
	double Cal0Def=p_[30];
	double RRP0=p_[31];
	double EPSC0=p_[32];
	double relSize=p_[33];
	double rrp_ss=p_[34];
	double b=p_[35];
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
	double c1=(1+c0);
	double CaStep=pow(Cal, c1)/(pow(Cal, c1)+pow(Kh, c1));
	double pl=p3*CaStep;
	double ph=p4*CaStep;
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
	double c0=p_[15];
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
	double complexinMutBoolean=p_[26];
	double BasuB=p_[27];
	double Munc13Boolean=p_[28];
	double Cag0Def=p_[29];
	double Cal0Def=p_[30];
	double RRP0=p_[31];
	double EPSC0=p_[32];
	double relSize=p_[33];
	double rrp_ss=p_[34];
	double b=p_[35];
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
	double c1=(1+c0);
	double CaStep=pow(Cal, c1)/(pow(Cal, c1)+pow(Kh, c1));
	double pl=p3*CaStep;
	double ph=p4*CaStep;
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
	funcJac_[0] = (0/EPSC0); /* [0, 0] */
	funcJac_[24] = (0/(Vph+Vpl)); /* [3, 0] */
/* column 2 (dF/dy_1) */
	funcJac_[1] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((1+c0)*(1*((((1+(het*(1-Munc13Boolean)))*((1*(((1/Cal)*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))-(pow(Cal,(1+c0))*(1/Cal))))/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vph)+(((1-(het*(1-Munc13Boolean)))*((1*(((1/Cal)*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))-(pow(Cal,(1+c0))*(1/Cal))))/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vpl))))))))/EPSC0); /* [0, 1] */
	funcJac_[25] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((1+c0)*(1*((((1+(het*(1-Munc13Boolean)))*((1*(((1/Cal)*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))-(pow(Cal,(1+c0))*(1/Cal))))/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vph)+(((1-(het*(1-Munc13Boolean)))*((1*(((1/Cal)*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))-(pow(Cal,(1+c0))*(1/Cal))))/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vpl))))))))/(Vph+Vpl)); /* [3, 1] */
/* column 3 (dF/dy_2) */
	funcJac_[2] = (0/EPSC0); /* [0, 2] */
	funcJac_[26] = (0/(Vph+Vpl)); /* [3, 2] */
	funcJac_[34] = 1; /* [4, 2] */
/* column 4 (dF/dy_3) */
	funcJac_[3] = (0/EPSC0); /* [0, 3] */
	funcJac_[27] = (0/(Vph+Vpl)); /* [3, 3] */
	funcJac_[35] = 1; /* [4, 3] */
/* column 5 (dF/dy_4) */
	funcJac_[4] = ((pow(Cal,(1+c0))*(0.5*(fus*((((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1+(het*(1-Munc13Boolean))))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))))/EPSC0); /* [0, 4] */
	funcJac_[12] = 1; /* [1, 4] */
	funcJac_[20] = (1/RRP0); /* [2, 4] */
	funcJac_[28] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1*((((1+(het*(1-Munc13Boolean)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*(Vph+Vpl))-(1*((((1+(het*(1-Munc13Boolean)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vph)+(((1-(het*(1-Munc13Boolean)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vpl)))))))))/((Vph+Vpl)*(Vph+Vpl))); /* [3, 4] */
	funcJac_[36] = 1; /* [4, 4] */
/* column 6 (dF/dy_5) */
	funcJac_[5] = ((pow(Cal,(1+c0))*(0.5*(fus*((((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1-(het*(1-Munc13Boolean))))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))))/EPSC0); /* [0, 5] */
	funcJac_[13] = 1; /* [1, 5] */
	funcJac_[21] = (1/RRP0); /* [2, 5] */
	funcJac_[29] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1*((((1-(het*(1-Munc13Boolean)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*(Vph+Vpl))-(1*((((1+(het*(1-Munc13Boolean)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vph)+(((1-(het*(1-Munc13Boolean)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vpl)))))))))/((Vph+Vpl)*(Vph+Vpl))); /* [3, 5] */
	funcJac_[37] = 1; /* [4, 5] */
/* column 7 (dF/dy_6) */
	funcJac_[6] = (0/EPSC0); /* [0, 6] */
	funcJac_[30] = (0/(Vph+Vpl)); /* [3, 6] */
	funcJac_[38] = 1; /* [4, 6] */
/* column 8 (dF/dy_7) */
	funcJac_[7] = (0/EPSC0); /* [0, 7] */
	funcJac_[31] = (0/(Vph+Vpl)); /* [3, 7] */
	funcJac_[39] = 1; /* [4, 7] */
	return GSL_SUCCESS;
}
/* Function parameter Jacobian dF(t,y;p)/dp */
int vesicularFusogenicity_funcJacp(double t, const double y_[], double *funcJacp_, void *par)
{
	double *p_=par;
	if (!y_ || !funcJacp_) return 288;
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
	double c0=p_[15];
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
	double complexinMutBoolean=p_[26];
	double BasuB=p_[27];
	double Munc13Boolean=p_[28];
	double Cag0Def=p_[29];
	double Cal0Def=p_[30];
	double RRP0=p_[31];
	double EPSC0=p_[32];
	double relSize=p_[33];
	double rrp_ss=p_[34];
	double b=p_[35];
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
	double c1=(1+c0);
	double CaStep=pow(Cal, c1)/(pow(Cal, c1)+pow(Kh, c1));
	double pl=p3*CaStep;
	double ph=p4*CaStep;
	double ReactionFlux1=Cag0/taug-Cag/taug;
	double ReactionFlux2=Cal0/taul-Cal/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	memset(funcJacp_,0,sizeof(double)*numFunc*numParam); /* 288 */
/* column 1 (dF/dp_0) */
	funcJacp_[0] = (0/EPSC0); /* [0, 0] */
	funcJacp_[108] = (0/(Vph+Vpl)); /* [3, 0] */
/* column 2 (dF/dp_1) */
	funcJacp_[1] = (0/EPSC0); /* [0, 1] */
	funcJacp_[109] = (0/(Vph+Vpl)); /* [3, 1] */
/* column 3 (dF/dp_2) */
	funcJacp_[2] = (0/EPSC0); /* [0, 2] */
	funcJacp_[110] = (0/(Vph+Vpl)); /* [3, 2] */
/* column 4 (dF/dp_3) */
	funcJacp_[3] = (0/EPSC0); /* [0, 3] */
	funcJacp_[111] = (0/(Vph+Vpl)); /* [3, 3] */
/* column 5 (dF/dp_4) */
	funcJacp_[4] = (0/EPSC0); /* [0, 4] */
	funcJacp_[112] = (0/(Vph+Vpl)); /* [3, 4] */
/* column 6 (dF/dp_5) */
	funcJacp_[5] = (0/EPSC0); /* [0, 5] */
	funcJacp_[113] = (0/(Vph+Vpl)); /* [3, 5] */
/* column 7 (dF/dp_6) */
	funcJacp_[6] = (0/EPSC0); /* [0, 6] */
	funcJacp_[114] = (0/(Vph+Vpl)); /* [3, 6] */
/* column 8 (dF/dp_7) */
	funcJacp_[7] = (0/EPSC0); /* [0, 7] */
	funcJacp_[115] = (0/(Vph+Vpl)); /* [3, 7] */
/* column 9 (dF/dp_8) */
	funcJacp_[8] = (0/EPSC0); /* [0, 8] */
	funcJacp_[116] = (0/(Vph+Vpl)); /* [3, 8] */
/* column 10 (dF/dp_9) */
	funcJacp_[9] = (0/EPSC0); /* [0, 9] */
	funcJacp_[117] = (0/(Vph+Vpl)); /* [3, 9] */
/* column 11 (dF/dp_10) */
	funcJacp_[10] = (0/EPSC0); /* [0, 10] */
	funcJacp_[118] = (0/(Vph+Vpl)); /* [3, 10] */
/* column 12 (dF/dp_11) */
	funcJacp_[11] = (0/EPSC0); /* [0, 11] */
	funcJacp_[119] = (0/(Vph+Vpl)); /* [3, 11] */
/* column 13 (dF/dp_12) */
	funcJacp_[12] = (0/EPSC0); /* [0, 12] */
	funcJacp_[120] = (0/(Vph+Vpl)); /* [3, 12] */
/* column 14 (dF/dp_13) */
	funcJacp_[13] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((0-(pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))*((1+c0)/(KhDef+(complexinMutBoolean*complexin_Kh)))))*(1*((((1+(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vph)+(((1-(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vpl))))))))/EPSC0); /* [0, 13] */
	funcJacp_[121] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((0-(pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))*((1+c0)/(KhDef+(complexinMutBoolean*complexin_Kh)))))*(1*((((1+(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vph)+(((1-(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vpl))))))))/(Vph+Vpl)); /* [3, 13] */
/* column 15 (dF/dp_14) */
	funcJacp_[14] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((0-(pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))*(((1+c0)/(KhDef+(complexinMutBoolean*complexin_Kh)))*complexinMutBoolean)))*(1*((((1+(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vph)+(((1-(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vpl))))))))/EPSC0); /* [0, 14] */
	funcJacp_[122] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((0-(pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))*(((1+c0)/(KhDef+(complexinMutBoolean*complexin_Kh)))*complexinMutBoolean)))*(1*((((1+(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vph)+(((1-(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vpl))))))))/(Vph+Vpl)); /* [3, 14] */
/* column 16 (dF/dp_15) */
	funcJacp_[15] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(((Cal*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))-((pow(Cal,(1+c0))*Cal)+(pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))*(KhDef+(complexinMutBoolean*complexin_Kh)))))*(1*((((1+(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vph)+(((1-(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vpl))))))))/EPSC0); /* [0, 15] */
	funcJacp_[123] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(((Cal*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))-((pow(Cal,(1+c0))*Cal)+(pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))*(KhDef+(complexinMutBoolean*complexin_Kh)))))*(1*((((1+(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vph)+(((1-(het*(1-Munc13Boolean)))*(1/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))))*Vpl))))))))/(Vph+Vpl)); /* [3, 15] */
/* column 17 (dF/dp_16) */
	funcJacp_[16] = ((pow(Cal,(1+c0))*(0.5*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))*(((1+(het*(1-Munc13Boolean)))*Vph)+((1-(het*(1-Munc13Boolean)))*Vpl))))))/EPSC0); /* [0, 16] */
	funcJacp_[124] = ((pow(Cal,(1+c0))*(0.5*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))))*(((1+(het*(1-Munc13Boolean)))*Vph)+((1-(het*(1-Munc13Boolean)))*Vpl))))))/(Vph+Vpl)); /* [3, 16] */
/* column 18 (dF/dp_17) */
	funcJacp_[17] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1*((((1-Munc13Boolean)*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vph)+(((0-(1-Munc13Boolean))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vpl)))))))/EPSC0); /* [0, 17] */
	funcJacp_[125] = ((pow(Cal,(1+c0))*(0.5*(fus*(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1*((((1-Munc13Boolean)*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vph)+(((0-(1-Munc13Boolean))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vpl)))))))/(Vph+Vpl)); /* [3, 17] */
/* column 19 (dF/dp_18) */
	funcJacp_[18] = ((pow(Cal,(1+c0))*(0.5*(fus*(((0-complexinMutBoolean)*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*(((1+(het*(1-Munc13Boolean)))*Vph)+((1-(het*(1-Munc13Boolean)))*Vpl))))))/EPSC0); /* [0, 18] */
	funcJacp_[126] = ((pow(Cal,(1+c0))*(0.5*(fus*(((0-complexinMutBoolean)*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*(((1+(het*(1-Munc13Boolean)))*Vph)+((1-(het*(1-Munc13Boolean)))*Vpl))))))/(Vph+Vpl)); /* [3, 18] */
/* column 20 (dF/dp_19) */
	funcJacp_[19] = ((pow(Cal,(1+c0))*(0.5*(fus*((Munc13Boolean*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*(((1+(het*(1-Munc13Boolean)))*Vph)+((1-(het*(1-Munc13Boolean)))*Vpl))))))/EPSC0); /* [0, 19] */
	funcJacp_[127] = ((pow(Cal,(1+c0))*(0.5*(fus*((Munc13Boolean*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*(((1+(het*(1-Munc13Boolean)))*Vph)+((1-(het*(1-Munc13Boolean)))*Vpl))))))/(Vph+Vpl)); /* [3, 19] */
/* column 21 (dF/dp_20) */
	funcJacp_[20] = (0/EPSC0); /* [0, 20] */
	funcJacp_[128] = (0/(Vph+Vpl)); /* [3, 20] */
/* column 22 (dF/dp_21) */
	funcJacp_[21] = (0/EPSC0); /* [0, 21] */
	funcJacp_[129] = (0/(Vph+Vpl)); /* [3, 21] */
/* column 23 (dF/dp_22) */
	funcJacp_[22] = (0/EPSC0); /* [0, 22] */
	funcJacp_[130] = (0/(Vph+Vpl)); /* [3, 22] */
/* column 24 (dF/dp_23) */
	funcJacp_[23] = (0/EPSC0); /* [0, 23] */
	funcJacp_[131] = (0/(Vph+Vpl)); /* [3, 23] */
/* column 25 (dF/dp_24) */
	funcJacp_[24] = (0/EPSC0); /* [0, 24] */
	funcJacp_[132] = (0/(Vph+Vpl)); /* [3, 24] */
/* column 26 (dF/dp_25) */
	funcJacp_[25] = (0/EPSC0); /* [0, 25] */
	funcJacp_[133] = (0/(Vph+Vpl)); /* [3, 25] */
/* column 27 (dF/dp_26) */
	funcJacp_[26] = ((pow(Cal,(1+c0))*(0.5*(fus*((((0-complexinMutEffect)*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((0-(pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))*(((1+c0)/(KhDef+(complexinMutBoolean*complexin_Kh)))*complexin_Kh)))/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))))*(((1+(het*(1-Munc13Boolean)))*Vph)+((1-(het*(1-Munc13Boolean)))*Vpl))))))/EPSC0); /* [0, 26] */
	funcJacp_[134] = ((pow(Cal,(1+c0))*(0.5*(fus*((((0-complexinMutEffect)*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*((0-(pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0))*(((1+c0)/(KhDef+(complexinMutBoolean*complexin_Kh)))*complexin_Kh)))/((pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))*(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))))*(((1+(het*(1-Munc13Boolean)))*Vph)+((1-(het*(1-Munc13Boolean)))*Vpl))))))/(Vph+Vpl)); /* [3, 26] */
/* column 28 (dF/dp_27) */
	funcJacp_[27] = (0/EPSC0); /* [0, 27] */
	funcJacp_[135] = (0/(Vph+Vpl)); /* [3, 27] */
/* column 29 (dF/dp_28) */
	funcJacp_[28] = ((pow(Cal,(1+c0))*(0.5*(fus*(1*(((((Munc13Effect*(1+(het*(1-Munc13Boolean))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(het*-1)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vph)+((((Munc13Effect*(1-(het*(1-Munc13Boolean))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(0-(het*-1))))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vpl))))))/EPSC0); /* [0, 28] */
	funcJacp_[136] = ((pow(Cal,(1+c0))*(0.5*(fus*(1*(((((Munc13Effect*(1+(het*(1-Munc13Boolean))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(het*-1)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vph)+((((Munc13Effect*(1-(het*(1-Munc13Boolean))))+(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(0-(het*-1))))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vpl))))))/(Vph+Vpl)); /* [3, 28] */
/* column 30 (dF/dp_29) */
	funcJacp_[29] = (0/EPSC0); /* [0, 29] */
	funcJacp_[137] = (0/(Vph+Vpl)); /* [3, 29] */
/* column 31 (dF/dp_30) */
	funcJacp_[30] = (0/EPSC0); /* [0, 30] */
	funcJacp_[138] = (0/(Vph+Vpl)); /* [3, 30] */
/* column 32 (dF/dp_31) */
	funcJacp_[31] = (0/EPSC0); /* [0, 31] */
	funcJacp_[103] = ((0-(Vph+Vpl))/(RRP0*RRP0)); /* [2, 31] */
	funcJacp_[139] = (0/(Vph+Vpl)); /* [3, 31] */
/* column 33 (dF/dp_32) */
	funcJacp_[32] = ((pow(Cal,(1+c0))*(0.5*(fus*(0-(((1-(complexinMutBoolean*complexinMutEffect))+(Munc13Boolean*Munc13Effect))*(1*((((1+(het*(1-Munc13Boolean)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vph)+(((1-(het*(1-Munc13Boolean)))*(1/(pow(Cal,(1+c0))+pow((KhDef+(complexinMutBoolean*complexin_Kh)),(1+c0)))))*Vpl))))))))/(EPSC0*EPSC0)); /* [0, 32] */
	funcJacp_[140] = (0/(Vph+Vpl)); /* [3, 32] */
/* column 34 (dF/dp_33) */
	funcJacp_[33] = (0/EPSC0); /* [0, 33] */
	funcJacp_[141] = (0/(Vph+Vpl)); /* [3, 33] */
/* column 35 (dF/dp_34) */
	funcJacp_[34] = (0/EPSC0); /* [0, 34] */
	funcJacp_[142] = (0/(Vph+Vpl)); /* [3, 34] */
/* column 36 (dF/dp_35) */
	funcJacp_[35] = (0/EPSC0); /* [0, 35] */
	funcJacp_[143] = (0/(Vph+Vpl)); /* [3, 35] */
	return GSL_SUCCESS;
}
/* ode default parameters */
int vesicularFusogenicity_default(double t, void *par)
{
	double *p_=par;
	if (!p_) return 36;
	double CagPHYS=0.1;
	memset(p_,0,sizeof(double)*numParam);
	p_[_k1f0] = 3.24143718547476;
	p_[_k1f] = 0.756835174439569;
	p_[_k1b] = 0.0970303868788589;
	p_[_k2f0] = 128.043196666457;
	p_[_k2f] = 35.8288230374605;
	p_[_k2b] = 0.0103983381160367;
	p_[_k34Base] = 0.000705958318493687;
	p_[_k5f0] = 0.204596887229907;
	p_[_k5f] = 0.220481600586298;
	p_[_taug] = 0.111780546095941;
	p_[_taul] = 0.316141594950638;
	p_[_dCagDef] = 0.339892418110536;
	p_[_dCalDef] = 1.01314485426158;
	p_[_KhDef] = 0.256824708585432;
	p_[_complexin_Kh] = 0.774047476287722;
	p_[_c0] = 0.807858076198045;
	p_[_fus] = 0.110726321444106;
	p_[_het] = 0.27331702571138;
	p_[_complexinMutEffect] = 0.346741925861919;
	p_[_Munc13Effect] = 3.2660729065558;
	p_[_Munc13Cag0] = 0.594427587620915;
	p_[_Munc13Cal0] = 0.0350888693176462;
	p_[_Munc13_dCag] = 1.91464641101583;
	p_[_Munc13_dCal] = 0.965023212693016;
	p_[_a] = 0.0239511441740879;
	p_[_rrp_ss_dr] = 917.233284514943;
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
	double c0=p_[15];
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
	double complexinMutBoolean=p_[26];
	double BasuB=p_[27];
	double Munc13Boolean=p_[28];
	double Cag0Def=p_[29];
	double Cal0Def=p_[30];
	double RRP0=p_[31];
	double EPSC0=p_[32];
	double relSize=p_[33];
	double rrp_ss=p_[34];
	double b=p_[35];
	/* the initial value of y may depend on the parameters. */
	memset(y_,0,sizeof(double)*numStateVar);
	y_[_Cag] = 0.1;
	y_[_Cal] = 0.1;
	y_[_Nu] = (1+a)*rrp_ss+b*rrp_ss_dr;
	return GSL_SUCCESS;
}
