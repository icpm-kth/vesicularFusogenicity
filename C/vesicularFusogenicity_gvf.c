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
	jac_[0] = -1/taug; /* [0, 0] */
	jac_[8] = 0; /* [1, 0] */
	jac_[16] = (Np*k1f)/((BasuB*BasuE+1)*Cag0Def)-(Vdh*k2f)/((BasuB*BasuE+1)*Cag0Def); /* [2, 0] */
	jac_[24] = (Np*k1f)/((BasuB*BasuE+1)*Cag0Def)-(Vdl*k2f)/((BasuB*BasuE+1)*Cag0Def); /* [3, 0] */
	jac_[32] = (Vdh*k2f)/((BasuB*BasuE+1)*Cag0Def); /* [4, 0] */
	jac_[40] = (Vdl*k2f)/((BasuB*BasuE+1)*Cag0Def); /* [5, 0] */
	jac_[48] = (Nu*k5f)/((BasuB*BasuE+1)*Cag0Def)-(2*Np*k1f)/((BasuB*BasuE+1)*Cag0Def); /* [6, 0] */
	jac_[56] = -(Nu*k5f)/((BasuB*BasuE+1)*Cag0Def); /* [7, 0] */
/* column 2 (df/dy_1) */
	jac_[1] = 0; /* [0, 1] */
	jac_[9] = -1/taul; /* [1, 1] */
	jac_[17] = 0; /* [2, 1] */
	jac_[25] = 0; /* [3, 1] */
	jac_[33] = 0; /* [4, 1] */
	jac_[41] = 0; /* [5, 1] */
	jac_[49] = 0; /* [6, 1] */
	jac_[57] = 0; /* [7, 1] */
/* column 3 (df/dy_2) */
	jac_[2] = 0; /* [0, 2] */
	jac_[10] = 0; /* [1, 2] */
	jac_[18] = (-(Cag*k2f)/((BasuB*BasuE+1)*Cag0Def))-k1b; /* [2, 2] */
	jac_[26] = 0; /* [3, 2] */
	jac_[34] = (Cag*k2f)/((BasuB*BasuE+1)*Cag0Def); /* [4, 2] */
	jac_[42] = 0; /* [5, 2] */
	jac_[50] = k1b; /* [6, 2] */
	jac_[58] = 0; /* [7, 2] */
/* column 4 (df/dy_3) */
	jac_[3] = 0; /* [0, 3] */
	jac_[11] = 0; /* [1, 3] */
	jac_[19] = 0; /* [2, 3] */
	jac_[27] = (-(Cag*k2f)/((BasuB*BasuE+1)*Cag0Def))-k1b; /* [3, 3] */
	jac_[35] = 0; /* [4, 3] */
	jac_[43] = (Cag*k2f)/((BasuB*BasuE+1)*Cag0Def); /* [5, 3] */
	jac_[51] = k1b; /* [6, 3] */
	jac_[59] = 0; /* [7, 3] */
/* column 5 (df/dy_4) */
	jac_[4] = 0; /* [0, 4] */
	jac_[12] = 0; /* [1, 4] */
	jac_[20] = k2b; /* [2, 4] */
	jac_[28] = 0; /* [3, 4] */
	jac_[36] = (-k4f)-k2b; /* [4, 4] */
	jac_[44] = 0; /* [5, 4] */
	jac_[52] = 0; /* [6, 4] */
	jac_[60] = k4f; /* [7, 4] */
/* column 6 (df/dy_5) */
	jac_[5] = 0; /* [0, 5] */
	jac_[13] = 0; /* [1, 5] */
	jac_[21] = 0; /* [2, 5] */
	jac_[29] = k2b; /* [3, 5] */
	jac_[37] = 0; /* [4, 5] */
	jac_[45] = (-k3f)-k2b; /* [5, 5] */
	jac_[53] = 0; /* [6, 5] */
	jac_[61] = k3f; /* [7, 5] */
/* column 7 (df/dy_6) */
	jac_[6] = 0; /* [0, 6] */
	jac_[14] = 0; /* [1, 6] */
	jac_[22] = (Cag*k1f)/((BasuB*BasuE+1)*Cag0Def); /* [2, 6] */
	jac_[30] = (Cag*k1f)/((BasuB*BasuE+1)*Cag0Def); /* [3, 6] */
	jac_[38] = 0; /* [4, 6] */
	jac_[46] = 0; /* [5, 6] */
	jac_[54] = -(2*Cag*k1f)/((BasuB*BasuE+1)*Cag0Def); /* [6, 6] */
	jac_[62] = 0; /* [7, 6] */
/* column 8 (df/dy_7) */
	jac_[7] = 0; /* [0, 7] */
	jac_[15] = 0; /* [1, 7] */
	jac_[23] = 0; /* [2, 7] */
	jac_[31] = 0; /* [3, 7] */
	jac_[39] = 0; /* [4, 7] */
	jac_[47] = 0; /* [5, 7] */
	jac_[55] = (Cag*k5f)/((BasuB*BasuE+1)*Cag0Def); /* [6, 7] */
	jac_[63] = -(Cag*k5f)/((BasuB*BasuE+1)*Cag0Def); /* [7, 7] */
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
	jacp_[0] = 0; /* [0, 0] */
	jacp_[24] = 0; /* [1, 0] */
	jacp_[48] = (Cag*Np)/((BasuB*BasuE+1)*Cag0Def); /* [2, 0] */
	jacp_[72] = (Cag*Np)/((BasuB*BasuE+1)*Cag0Def); /* [3, 0] */
	jacp_[96] = 0; /* [4, 0] */
	jacp_[120] = 0; /* [5, 0] */
	jacp_[144] = -(2*Cag*Np)/((BasuB*BasuE+1)*Cag0Def); /* [6, 0] */
	jacp_[168] = 0; /* [7, 0] */
/* column 2 (df/dp_1) */
	jacp_[1] = 0; /* [0, 1] */
	jacp_[25] = 0; /* [1, 1] */
	jacp_[49] = -Vdh; /* [2, 1] */
	jacp_[73] = -Vdl; /* [3, 1] */
	jacp_[97] = 0; /* [4, 1] */
	jacp_[121] = 0; /* [5, 1] */
	jacp_[145] = Vdl+Vdh; /* [6, 1] */
	jacp_[169] = 0; /* [7, 1] */
/* column 3 (df/dp_2) */
	jacp_[2] = 0; /* [0, 2] */
	jacp_[26] = 0; /* [1, 2] */
	jacp_[50] = -(Cag*Vdh)/((BasuB*BasuE+1)*Cag0Def); /* [2, 2] */
	jacp_[74] = -(Cag*Vdl)/((BasuB*BasuE+1)*Cag0Def); /* [3, 2] */
	jacp_[98] = (Cag*Vdh)/((BasuB*BasuE+1)*Cag0Def); /* [4, 2] */
	jacp_[122] = (Cag*Vdl)/((BasuB*BasuE+1)*Cag0Def); /* [5, 2] */
	jacp_[146] = 0; /* [6, 2] */
	jacp_[170] = 0; /* [7, 2] */
/* column 4 (df/dp_3) */
	jacp_[3] = 0; /* [0, 3] */
	jacp_[27] = 0; /* [1, 3] */
	jacp_[51] = Vph; /* [2, 3] */
	jacp_[75] = Vpl; /* [3, 3] */
	jacp_[99] = -Vph; /* [4, 3] */
	jacp_[123] = -Vpl; /* [5, 3] */
	jacp_[147] = 0; /* [6, 3] */
	jacp_[171] = 0; /* [7, 3] */
/* column 5 (df/dp_4) */
	jacp_[4] = 0; /* [0, 4] */
	jacp_[28] = 0; /* [1, 4] */
	jacp_[52] = 0; /* [2, 4] */
	jacp_[76] = 0; /* [3, 4] */
	jacp_[100] = 0; /* [4, 4] */
	jacp_[124] = -Vpl; /* [5, 4] */
	jacp_[148] = 0; /* [6, 4] */
	jacp_[172] = Vpl; /* [7, 4] */
/* column 6 (df/dp_5) */
	jacp_[5] = 0; /* [0, 5] */
	jacp_[29] = 0; /* [1, 5] */
	jacp_[53] = 0; /* [2, 5] */
	jacp_[77] = 0; /* [3, 5] */
	jacp_[101] = -Vph; /* [4, 5] */
	jacp_[125] = 0; /* [5, 5] */
	jacp_[149] = 0; /* [6, 5] */
	jacp_[173] = Vph; /* [7, 5] */
/* column 7 (df/dp_6) */
	jacp_[6] = 0; /* [0, 6] */
	jacp_[30] = 0; /* [1, 6] */
	jacp_[54] = 0; /* [2, 6] */
	jacp_[78] = 0; /* [3, 6] */
	jacp_[102] = 0; /* [4, 6] */
	jacp_[126] = 0; /* [5, 6] */
	jacp_[150] = (Cag*Nu)/((BasuB*BasuE+1)*Cag0Def); /* [6, 6] */
	jacp_[174] = -(Cag*Nu)/((BasuB*BasuE+1)*Cag0Def); /* [7, 6] */
/* column 8 (df/dp_7) */
	jacp_[7] = Cag/gsl_pow_2(taug)-((BasuB*BasuE+1)*Cag0Def)/gsl_pow_2(taug); /* [0, 7] */
	jacp_[31] = 0; /* [1, 7] */
	jacp_[55] = 0; /* [2, 7] */
	jacp_[79] = 0; /* [3, 7] */
	jacp_[103] = 0; /* [4, 7] */
	jacp_[127] = 0; /* [5, 7] */
	jacp_[151] = 0; /* [6, 7] */
	jacp_[175] = 0; /* [7, 7] */
/* column 9 (df/dp_8) */
	jacp_[8] = 0; /* [0, 8] */
	jacp_[32] = Cal/gsl_pow_2(taul)-((BasuB*BasuE+1)*Cal0Def)/gsl_pow_2(taul); /* [1, 8] */
	jacp_[56] = 0; /* [2, 8] */
	jacp_[80] = 0; /* [3, 8] */
	jacp_[104] = 0; /* [4, 8] */
	jacp_[128] = 0; /* [5, 8] */
	jacp_[152] = 0; /* [6, 8] */
	jacp_[176] = 0; /* [7, 8] */
/* column 10 (df/dp_9) */
	jacp_[9] = 0; /* [0, 9] */
	jacp_[33] = 0; /* [1, 9] */
	jacp_[57] = 0; /* [2, 9] */
	jacp_[81] = 0; /* [3, 9] */
	jacp_[105] = 0; /* [4, 9] */
	jacp_[129] = 0; /* [5, 9] */
	jacp_[153] = 0; /* [6, 9] */
	jacp_[177] = 0; /* [7, 9] */
/* column 11 (df/dp_10) */
	jacp_[10] = 0; /* [0, 10] */
	jacp_[34] = 0; /* [1, 10] */
	jacp_[58] = 0; /* [2, 10] */
	jacp_[82] = 0; /* [3, 10] */
	jacp_[106] = 0; /* [4, 10] */
	jacp_[130] = 0; /* [5, 10] */
	jacp_[154] = 0; /* [6, 10] */
	jacp_[178] = 0; /* [7, 10] */
/* column 12 (df/dp_11) */
	jacp_[11] = 0; /* [0, 11] */
	jacp_[35] = 0; /* [1, 11] */
	jacp_[59] = 0; /* [2, 11] */
	jacp_[83] = 0; /* [3, 11] */
	jacp_[107] = 0; /* [4, 11] */
	jacp_[131] = 0; /* [5, 11] */
	jacp_[155] = 0; /* [6, 11] */
	jacp_[179] = 0; /* [7, 11] */
/* column 13 (df/dp_12) */
	jacp_[12] = 0; /* [0, 12] */
	jacp_[36] = 0; /* [1, 12] */
	jacp_[60] = 0; /* [2, 12] */
	jacp_[84] = 0; /* [3, 12] */
	jacp_[108] = 0; /* [4, 12] */
	jacp_[132] = 0; /* [5, 12] */
	jacp_[156] = 0; /* [6, 12] */
	jacp_[180] = 0; /* [7, 12] */
/* column 14 (df/dp_13) */
	jacp_[13] = 0; /* [0, 13] */
	jacp_[37] = 0; /* [1, 13] */
	jacp_[61] = 0; /* [2, 13] */
	jacp_[85] = 0; /* [3, 13] */
	jacp_[109] = 0; /* [4, 13] */
	jacp_[133] = 0; /* [5, 13] */
	jacp_[157] = 0; /* [6, 13] */
	jacp_[181] = 0; /* [7, 13] */
/* column 15 (df/dp_14) */
	jacp_[14] = 0; /* [0, 14] */
	jacp_[38] = 0; /* [1, 14] */
	jacp_[62] = 0; /* [2, 14] */
	jacp_[86] = 0; /* [3, 14] */
	jacp_[110] = 0; /* [4, 14] */
	jacp_[134] = 0; /* [5, 14] */
	jacp_[158] = 0; /* [6, 14] */
	jacp_[182] = 0; /* [7, 14] */
/* column 16 (df/dp_15) */
	jacp_[15] = 0; /* [0, 15] */
	jacp_[39] = 0; /* [1, 15] */
	jacp_[63] = 0; /* [2, 15] */
	jacp_[87] = 0; /* [3, 15] */
	jacp_[111] = 0; /* [4, 15] */
	jacp_[135] = 0; /* [5, 15] */
	jacp_[159] = 0; /* [6, 15] */
	jacp_[183] = 0; /* [7, 15] */
/* column 17 (df/dp_16) */
	jacp_[16] = 0; /* [0, 16] */
	jacp_[40] = 0; /* [1, 16] */
	jacp_[64] = 0; /* [2, 16] */
	jacp_[88] = 0; /* [3, 16] */
	jacp_[112] = 0; /* [4, 16] */
	jacp_[136] = 0; /* [5, 16] */
	jacp_[160] = 0; /* [6, 16] */
	jacp_[184] = 0; /* [7, 16] */
/* column 18 (df/dp_17) */
	jacp_[17] = 0; /* [0, 17] */
	jacp_[41] = 0; /* [1, 17] */
	jacp_[65] = 0; /* [2, 17] */
	jacp_[89] = 0; /* [3, 17] */
	jacp_[113] = 0; /* [4, 17] */
	jacp_[137] = 0; /* [5, 17] */
	jacp_[161] = 0; /* [6, 17] */
	jacp_[185] = 0; /* [7, 17] */
/* column 19 (df/dp_18) */
	jacp_[18] = (BasuB*Cag0Def)/taug; /* [0, 18] */
	jacp_[42] = (BasuB*Cal0Def)/taul; /* [1, 18] */
	jacp_[66] = (BasuB*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def)-(BasuB*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [2, 18] */
	jacp_[90] = (BasuB*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def)-(BasuB*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [3, 18] */
	jacp_[114] = -(BasuB*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [4, 18] */
	jacp_[138] = -(BasuB*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [5, 18] */
	jacp_[162] = (2*BasuB*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def)-(BasuB*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [6, 18] */
	jacp_[186] = (BasuB*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [7, 18] */
/* column 20 (df/dp_19) */
	jacp_[19] = 0; /* [0, 19] */
	jacp_[43] = 0; /* [1, 19] */
	jacp_[67] = 0; /* [2, 19] */
	jacp_[91] = 0; /* [3, 19] */
	jacp_[115] = 0; /* [4, 19] */
	jacp_[139] = 0; /* [5, 19] */
	jacp_[163] = 0; /* [6, 19] */
	jacp_[187] = 0; /* [7, 19] */
/* column 21 (df/dp_20) */
	jacp_[20] = (BasuE*Cag0Def)/taug; /* [0, 20] */
	jacp_[44] = (BasuE*Cal0Def)/taul; /* [1, 20] */
	jacp_[68] = (BasuE*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def)-(BasuE*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [2, 20] */
	jacp_[92] = (BasuE*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def)-(BasuE*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [3, 20] */
	jacp_[116] = -(BasuE*Cag*Vdh*k2f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [4, 20] */
	jacp_[140] = -(BasuE*Cag*Vdl*k2f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [5, 20] */
	jacp_[164] = (2*BasuE*Cag*Np*k1f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def)-(BasuE*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [6, 20] */
	jacp_[188] = (BasuE*Cag*Nu*k5f)/(gsl_pow_2(BasuB*BasuE+1)*Cag0Def); /* [7, 20] */
/* column 22 (df/dp_21) */
	jacp_[21] = 0; /* [0, 21] */
	jacp_[45] = 0; /* [1, 21] */
	jacp_[69] = 0; /* [2, 21] */
	jacp_[93] = 0; /* [3, 21] */
	jacp_[117] = 0; /* [4, 21] */
	jacp_[141] = 0; /* [5, 21] */
	jacp_[165] = 0; /* [6, 21] */
	jacp_[189] = 0; /* [7, 21] */
/* column 23 (df/dp_22) */
	jacp_[22] = (BasuB*BasuE+1)/taug; /* [0, 22] */
	jacp_[46] = 0; /* [1, 22] */
	jacp_[70] = (Cag*Vdh*k2f)/((BasuB*BasuE+1)*gsl_pow_2(Cag0Def))-(Cag*Np*k1f)/((BasuB*BasuE+1)*gsl_pow_2(Cag0Def)); /* [2, 22] */
	jacp_[94] = (Cag*Vdl*k2f)/((BasuB*BasuE+1)*gsl_pow_2(Cag0Def))-(Cag*Np*k1f)/((BasuB*BasuE+1)*gsl_pow_2(Cag0Def)); /* [3, 22] */
	jacp_[118] = -(Cag*Vdh*k2f)/((BasuB*BasuE+1)*gsl_pow_2(Cag0Def)); /* [4, 22] */
	jacp_[142] = -(Cag*Vdl*k2f)/((BasuB*BasuE+1)*gsl_pow_2(Cag0Def)); /* [5, 22] */
	jacp_[166] = (2*Cag*Np*k1f)/((BasuB*BasuE+1)*gsl_pow_2(Cag0Def))-(Cag*Nu*k5f)/((BasuB*BasuE+1)*gsl_pow_2(Cag0Def)); /* [6, 22] */
	jacp_[190] = (Cag*Nu*k5f)/((BasuB*BasuE+1)*gsl_pow_2(Cag0Def)); /* [7, 22] */
/* column 24 (df/dp_23) */
	jacp_[23] = 0; /* [0, 23] */
	jacp_[47] = (BasuB*BasuE+1)/taul; /* [1, 23] */
	jacp_[71] = 0; /* [2, 23] */
	jacp_[95] = 0; /* [3, 23] */
	jacp_[119] = 0; /* [4, 23] */
	jacp_[143] = 0; /* [5, 23] */
	jacp_[167] = 0; /* [6, 23] */
	jacp_[191] = 0; /* [7, 23] */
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
	funcJac_[0] = 0; /* [0, 0] */
	funcJac_[8] = 0; /* [1, 0] */
	funcJac_[16] = 0; /* [2, 0] */
	funcJac_[24] = 0; /* [3, 0] */
	funcJac_[32] = 0; /* [4, 0] */
	funcJac_[40] = 0; /* [5, 0] */
	funcJac_[48] = 0; /* [6, 0] */
	funcJac_[56] = 0; /* [7, 0] */
/* column 2 (dF/dy_1) */
	funcJac_[1] = 0; /* [0, 1] */
	funcJac_[9] = 0; /* [1, 1] */
	funcJac_[17] = 0; /* [2, 1] */
	funcJac_[25] = 0; /* [3, 1] */
	funcJac_[33] = 0; /* [4, 1] */
	funcJac_[41] = 0; /* [5, 1] */
	funcJac_[49] = 0; /* [6, 1] */
	funcJac_[57] = 0; /* [7, 1] */
/* column 3 (dF/dy_2) */
	funcJac_[2] = 0; /* [0, 2] */
	funcJac_[10] = 0; /* [1, 2] */
	funcJac_[18] = 0; /* [2, 2] */
	funcJac_[26] = 1; /* [3, 2] */
	funcJac_[34] = 0; /* [4, 2] */
	funcJac_[42] = 0; /* [5, 2] */
	funcJac_[50] = 0; /* [6, 2] */
	funcJac_[58] = 0; /* [7, 2] */
/* column 4 (dF/dy_3) */
	funcJac_[3] = 0; /* [0, 3] */
	funcJac_[11] = 0; /* [1, 3] */
	funcJac_[19] = 0; /* [2, 3] */
	funcJac_[27] = 1; /* [3, 3] */
	funcJac_[35] = 0; /* [4, 3] */
	funcJac_[43] = 0; /* [5, 3] */
	funcJac_[51] = 0; /* [6, 3] */
	funcJac_[59] = 0; /* [7, 3] */
/* column 5 (dF/dy_4) */
	funcJac_[4] = ((1-cMutB*cMutE)*c_*p4)/(c_+pow(cMutB*cMutE_Kh+KhDef,c_)); /* [0, 4] */
	funcJac_[12] = 1; /* [1, 4] */
	funcJac_[20] = ((1-cMutB*cMutE)*c_*p4)/((Vpl+Vph)*(c_+pow(cMutB*cMutE_Kh+KhDef,c_)))-((Vpl*(1-cMutB*cMutE)*c_*(BasuKIB*p4+(1-BasuKIB)*p3Def))/(c_+pow(cMutB*cMutE_Kh+KhDef,c_))+(Vph*(1-cMutB*cMutE)*c_*p4)/(c_+pow(cMutB*cMutE_Kh+KhDef,c_)))/gsl_pow_2(Vpl+Vph); /* [2, 4] */
	funcJac_[28] = 1; /* [3, 4] */
	funcJac_[36] = 0; /* [4, 4] */
	funcJac_[44] = 0; /* [5, 4] */
	funcJac_[52] = 0; /* [6, 4] */
	funcJac_[60] = 0; /* [7, 4] */
/* column 6 (dF/dy_5) */
	funcJac_[5] = ((1-cMutB*cMutE)*c_*(BasuKIB*p4+(1-BasuKIB)*p3Def))/(c_+pow(cMutB*cMutE_Kh+KhDef,c_)); /* [0, 5] */
	funcJac_[13] = 1; /* [1, 5] */
	funcJac_[21] = ((1-cMutB*cMutE)*c_*(BasuKIB*p4+(1-BasuKIB)*p3Def))/((Vpl+Vph)*(c_+pow(cMutB*cMutE_Kh+KhDef,c_)))-((Vpl*(1-cMutB*cMutE)*c_*(BasuKIB*p4+(1-BasuKIB)*p3Def))/(c_+pow(cMutB*cMutE_Kh+KhDef,c_))+(Vph*(1-cMutB*cMutE)*c_*p4)/(c_+pow(cMutB*cMutE_Kh+KhDef,c_)))/gsl_pow_2(Vpl+Vph); /* [2, 5] */
	funcJac_[29] = 1; /* [3, 5] */
	funcJac_[37] = 0; /* [4, 5] */
	funcJac_[45] = 0; /* [5, 5] */
	funcJac_[53] = 0; /* [6, 5] */
	funcJac_[61] = 0; /* [7, 5] */
/* column 7 (dF/dy_6) */
	funcJac_[6] = 0; /* [0, 6] */
	funcJac_[14] = 0; /* [1, 6] */
	funcJac_[22] = 0; /* [2, 6] */
	funcJac_[30] = 1; /* [3, 6] */
	funcJac_[38] = 0; /* [4, 6] */
	funcJac_[46] = 0; /* [5, 6] */
	funcJac_[54] = 0; /* [6, 6] */
	funcJac_[62] = 0; /* [7, 6] */
/* column 8 (dF/dy_7) */
	funcJac_[7] = 0; /* [0, 7] */
	funcJac_[15] = 0; /* [1, 7] */
	funcJac_[23] = 0; /* [2, 7] */
	funcJac_[31] = 1; /* [3, 7] */
	funcJac_[39] = 0; /* [4, 7] */
	funcJac_[47] = 0; /* [5, 7] */
	funcJac_[55] = 0; /* [6, 7] */
	funcJac_[63] = 0; /* [7, 7] */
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
	funcJacp_[0] = 0; /* [0, 0] */
	funcJacp_[24] = 0; /* [1, 0] */
	funcJacp_[48] = 0; /* [2, 0] */
	funcJacp_[72] = 0; /* [3, 0] */
	funcJacp_[96] = 0; /* [4, 0] */
	funcJacp_[120] = 0; /* [5, 0] */
	funcJacp_[144] = 0; /* [6, 0] */
	funcJacp_[168] = 0; /* [7, 0] */
/* column 2 (dF/dp_1) */
	funcJacp_[1] = 0; /* [0, 1] */
	funcJacp_[25] = 0; /* [1, 1] */
	funcJacp_[49] = 0; /* [2, 1] */
	funcJacp_[73] = 0; /* [3, 1] */
	funcJacp_[97] = 0; /* [4, 1] */
	funcJacp_[121] = 0; /* [5, 1] */
	funcJacp_[145] = 0; /* [6, 1] */
	funcJacp_[169] = 0; /* [7, 1] */
/* column 3 (dF/dp_2) */
	funcJacp_[2] = 0; /* [0, 2] */
	funcJacp_[26] = 0; /* [1, 2] */
	funcJacp_[50] = 0; /* [2, 2] */
	funcJacp_[74] = 0; /* [3, 2] */
	funcJacp_[98] = 0; /* [4, 2] */
	funcJacp_[122] = 0; /* [5, 2] */
	funcJacp_[146] = 0; /* [6, 2] */
	funcJacp_[170] = 0; /* [7, 2] */
/* column 4 (dF/dp_3) */
	funcJacp_[3] = 0; /* [0, 3] */
	funcJacp_[27] = 0; /* [1, 3] */
	funcJacp_[51] = 0; /* [2, 3] */
	funcJacp_[75] = 0; /* [3, 3] */
	funcJacp_[99] = 0; /* [4, 3] */
	funcJacp_[123] = 0; /* [5, 3] */
	funcJacp_[147] = 0; /* [6, 3] */
	funcJacp_[171] = 0; /* [7, 3] */
/* column 5 (dF/dp_4) */
	funcJacp_[4] = 0; /* [0, 4] */
	funcJacp_[28] = 0; /* [1, 4] */
	funcJacp_[52] = 0; /* [2, 4] */
	funcJacp_[76] = 0; /* [3, 4] */
	funcJacp_[100] = 0; /* [4, 4] */
	funcJacp_[124] = 0; /* [5, 4] */
	funcJacp_[148] = 0; /* [6, 4] */
	funcJacp_[172] = 0; /* [7, 4] */
/* column 6 (dF/dp_5) */
	funcJacp_[5] = 0; /* [0, 5] */
	funcJacp_[29] = 0; /* [1, 5] */
	funcJacp_[53] = 0; /* [2, 5] */
	funcJacp_[77] = 0; /* [3, 5] */
	funcJacp_[101] = 0; /* [4, 5] */
	funcJacp_[125] = 0; /* [5, 5] */
	funcJacp_[149] = 0; /* [6, 5] */
	funcJacp_[173] = 0; /* [7, 5] */
/* column 7 (dF/dp_6) */
	funcJacp_[6] = 0; /* [0, 6] */
	funcJacp_[30] = 0; /* [1, 6] */
	funcJacp_[54] = 0; /* [2, 6] */
	funcJacp_[78] = 0; /* [3, 6] */
	funcJacp_[102] = 0; /* [4, 6] */
	funcJacp_[126] = 0; /* [5, 6] */
	funcJacp_[150] = 0; /* [6, 6] */
	funcJacp_[174] = 0; /* [7, 6] */
/* column 8 (dF/dp_7) */
	funcJacp_[7] = 0; /* [0, 7] */
	funcJacp_[31] = 0; /* [1, 7] */
	funcJacp_[55] = 0; /* [2, 7] */
	funcJacp_[79] = 0; /* [3, 7] */
	funcJacp_[103] = 0; /* [4, 7] */
	funcJacp_[127] = 0; /* [5, 7] */
	funcJacp_[151] = 0; /* [6, 7] */
	funcJacp_[175] = 0; /* [7, 7] */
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
