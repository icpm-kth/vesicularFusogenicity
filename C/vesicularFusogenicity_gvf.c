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
	if (!y_ || !f_) return 6;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double Cag0=p_[7];
	double Cal0=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCag=p_[11];
	double dCal=p_[12];
	double Kh=p_[13];
	double c=p_[14];
	double p3=p_[15];
	double p4=p_[16];
	double Ntot=p_[17];
	double kf=p_[18];
	double Cag=p_[19];
	double Cal=p_[20];
	double Vdh=y_[0];
	double Vdl=y_[1];
	double Vph=y_[2];
	double Vpl=y_[3];
	double Np=y_[4];
	double Nu=y_[5];
	double pl=kf*p3*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double ph=kf*p4*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double ReactionFlux1=-1/taug*Cag+Cag0/taug;
	double ReactionFlux2=-1/taul*Cal+Cal0/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	f_[0] = +ReactionFlux3-ReactionFlux4;
	f_[1] = +ReactionFlux7-ReactionFlux8;
	f_[2] = +ReactionFlux4-ReactionFlux5;
	f_[3] = +ReactionFlux8-ReactionFlux9;
	f_[4] = -ReactionFlux3+ReactionFlux6-ReactionFlux7;
	f_[5] = +ReactionFlux5-ReactionFlux6+ReactionFlux9;
	return GSL_SUCCESS;
}
/* Scheduled Event function,
   EventLabel specifies which of the possible transformations to apply,
   dose can specify a scalar intensity for this transformation. */
int vesicularFusogenicity_event(double t, double y_[], void *par, int EventLabel, double dose)
{
	double *p_=par;
	if (!y_ || !par || EventLabel<0) return 1;
	enum eventLabel { AP, numEvents }; /* event name indexes */
	enum stateVariable { var_Vdh,var_Vdl,var_Vph,var_Vpl,var_Np,var_Nu, numStateVar }; /* state variable indexes  */
	enum param { par_k1f,par_k1b,par_k2f,par_k2b,par_k3f,par_k4f,par_k5f,par_Cag0,par_Cal0,par_taug,par_taul,par_dCag,par_dCal,par_Kh,par_c,par_p3,par_p4,par_Ntot,par_kf,par_Cag,par_Cal, numParam }; /* parameter indexes  */
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double Cag0=p_[7];
	double Cal0=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCag=p_[11];
	double dCal=p_[12];
	double Kh=p_[13];
	double c=p_[14];
	double p3=p_[15];
	double p4=p_[16];
	double Ntot=p_[17];
	double kf=p_[18];
	double Cag=p_[19];
	double Cal=p_[20];
	double Vdh=y_[0];
	double Vdl=y_[1];
	double Vph=y_[2];
	double Vpl=y_[3];
	double Np=y_[4];
	double Nu=y_[5];
	double pl=kf*p3*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double ph=kf*p4*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double ReactionFlux1=-1/taug*Cag+Cag0/taug;
	double ReactionFlux2=-1/taul*Cal+Cal0/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	switch(EventLabel){
	case AP:
		y_[var_Vph] = Vph-ph*Vph; /* state variable transformation */
		y_[var_Vpl] = Vpl-pl*Vpl; /* state variable transformation */
		y_[var_Nu] = Nu+ph*Vph+pl*Vpl; /* state variable transformation */
		p_[par_Cag] = Cag+dCag; /* parameter transformation */
		p_[par_Cal] = Cal+dCal; /* parameter transformation */
	break;
	}
	return GSL_SUCCESS;
}

/* ode Jacobian df(t,y;p)/dy */
int vesicularFusogenicity_jac(double t, const double y_[], double *jac_, double *dfdt_, void *par)
{
	double *p_=par;
	if (!y_ || !jac_) return 6*6;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double Cag0=p_[7];
	double Cal0=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCag=p_[11];
	double dCal=p_[12];
	double Kh=p_[13];
	double c=p_[14];
	double p3=p_[15];
	double p4=p_[16];
	double Ntot=p_[17];
	double kf=p_[18];
	double Cag=p_[19];
	double Cal=p_[20];
	double Vdh=y_[0];
	double Vdl=y_[1];
	double Vph=y_[2];
	double Vpl=y_[3];
	double Np=y_[4];
	double Nu=y_[5];
	double pl=kf*p3*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double ph=kf*p4*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double ReactionFlux1=-1/taug*Cag+Cag0/taug;
	double ReactionFlux2=-1/taul*Cal+Cal0/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
/* column 1 (df/dy_0) */
	jac_[0] = (-(Cag*k2f)/Cag0)-k1b; /* [0, 0] */
	jac_[6] = 0; /* [1, 0] */
	jac_[12] = (Cag*k2f)/Cag0; /* [2, 0] */
	jac_[18] = 0; /* [3, 0] */
	jac_[24] = k1b; /* [4, 0] */
	jac_[30] = 0; /* [5, 0] */
/* column 2 (df/dy_1) */
	jac_[1] = 0; /* [0, 1] */
	jac_[7] = (-(Cag*k2f)/Cag0)-k1b; /* [1, 1] */
	jac_[13] = 0; /* [2, 1] */
	jac_[19] = (Cag*k2f)/Cag0; /* [3, 1] */
	jac_[25] = k1b; /* [4, 1] */
	jac_[31] = 0; /* [5, 1] */
/* column 3 (df/dy_2) */
	jac_[2] = k2b; /* [0, 2] */
	jac_[8] = 0; /* [1, 2] */
	jac_[14] = (-k4f)-k2b; /* [2, 2] */
	jac_[20] = 0; /* [3, 2] */
	jac_[26] = 0; /* [4, 2] */
	jac_[32] = k4f; /* [5, 2] */
/* column 4 (df/dy_3) */
	jac_[3] = 0; /* [0, 3] */
	jac_[9] = k2b; /* [1, 3] */
	jac_[15] = 0; /* [2, 3] */
	jac_[21] = (-k3f)-k2b; /* [3, 3] */
	jac_[27] = 0; /* [4, 3] */
	jac_[33] = k3f; /* [5, 3] */
/* column 5 (df/dy_4) */
	jac_[4] = (Cag*k1f)/Cag0; /* [0, 4] */
	jac_[10] = (Cag*k1f)/Cag0; /* [1, 4] */
	jac_[16] = 0; /* [2, 4] */
	jac_[22] = 0; /* [3, 4] */
	jac_[28] = -(2*Cag*k1f)/Cag0; /* [4, 4] */
	jac_[34] = 0; /* [5, 4] */
/* column 6 (df/dy_5) */
	jac_[5] = 0; /* [0, 5] */
	jac_[11] = 0; /* [1, 5] */
	jac_[17] = 0; /* [2, 5] */
	jac_[23] = 0; /* [3, 5] */
	jac_[29] = (Cag*k5f)/Cag0; /* [4, 5] */
	jac_[35] = -(Cag*k5f)/Cag0; /* [5, 5] */
	return GSL_SUCCESS;
}
/* ode parameter Jacobian df(t,y;p)/dp */
int vesicularFusogenicity_jacp(double t, const double y_[], double *jacp_, double *dfdt_, void *par)
{
	double *p_=par;
	if (!y_ || !jacp_) return 6*21;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double Cag0=p_[7];
	double Cal0=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCag=p_[11];
	double dCal=p_[12];
	double Kh=p_[13];
	double c=p_[14];
	double p3=p_[15];
	double p4=p_[16];
	double Ntot=p_[17];
	double kf=p_[18];
	double Cag=p_[19];
	double Cal=p_[20];
	double Vdh=y_[0];
	double Vdl=y_[1];
	double Vph=y_[2];
	double Vpl=y_[3];
	double Np=y_[4];
	double Nu=y_[5];
	double pl=kf*p3*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double ph=kf*p4*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double ReactionFlux1=-1/taug*Cag+Cag0/taug;
	double ReactionFlux2=-1/taul*Cal+Cal0/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
/* column 1 (df/dp_0) */
	jacp_[0] = (Cag*Np)/Cag0; /* [0, 0] */
	jacp_[21] = (Cag*Np)/Cag0; /* [1, 0] */
	jacp_[42] = 0; /* [2, 0] */
	jacp_[63] = 0; /* [3, 0] */
	jacp_[84] = -(2*Cag*Np)/Cag0; /* [4, 0] */
	jacp_[105] = 0; /* [5, 0] */
/* column 2 (df/dp_1) */
	jacp_[1] = -Vdh; /* [0, 1] */
	jacp_[22] = -Vdl; /* [1, 1] */
	jacp_[43] = 0; /* [2, 1] */
	jacp_[64] = 0; /* [3, 1] */
	jacp_[85] = Vdl+Vdh; /* [4, 1] */
	jacp_[106] = 0; /* [5, 1] */
/* column 3 (df/dp_2) */
	jacp_[2] = -(Cag*Vdh)/Cag0; /* [0, 2] */
	jacp_[23] = -(Cag*Vdl)/Cag0; /* [1, 2] */
	jacp_[44] = (Cag*Vdh)/Cag0; /* [2, 2] */
	jacp_[65] = (Cag*Vdl)/Cag0; /* [3, 2] */
	jacp_[86] = 0; /* [4, 2] */
	jacp_[107] = 0; /* [5, 2] */
/* column 4 (df/dp_3) */
	jacp_[3] = Vph; /* [0, 3] */
	jacp_[24] = Vpl; /* [1, 3] */
	jacp_[45] = -Vph; /* [2, 3] */
	jacp_[66] = -Vpl; /* [3, 3] */
	jacp_[87] = 0; /* [4, 3] */
	jacp_[108] = 0; /* [5, 3] */
/* column 5 (df/dp_4) */
	jacp_[4] = 0; /* [0, 4] */
	jacp_[25] = 0; /* [1, 4] */
	jacp_[46] = 0; /* [2, 4] */
	jacp_[67] = -Vpl; /* [3, 4] */
	jacp_[88] = 0; /* [4, 4] */
	jacp_[109] = Vpl; /* [5, 4] */
/* column 6 (df/dp_5) */
	jacp_[5] = 0; /* [0, 5] */
	jacp_[26] = 0; /* [1, 5] */
	jacp_[47] = -Vph; /* [2, 5] */
	jacp_[68] = 0; /* [3, 5] */
	jacp_[89] = 0; /* [4, 5] */
	jacp_[110] = Vph; /* [5, 5] */
/* column 7 (df/dp_6) */
	jacp_[6] = 0; /* [0, 6] */
	jacp_[27] = 0; /* [1, 6] */
	jacp_[48] = 0; /* [2, 6] */
	jacp_[69] = 0; /* [3, 6] */
	jacp_[90] = (Cag*Nu)/Cag0; /* [4, 6] */
	jacp_[111] = -(Cag*Nu)/Cag0; /* [5, 6] */
/* column 8 (df/dp_7) */
	jacp_[7] = (Cag*Vdh*k2f)/gsl_pow_2(Cag0)-(Cag*Np*k1f)/gsl_pow_2(Cag0); /* [0, 7] */
	jacp_[28] = (Cag*Vdl*k2f)/gsl_pow_2(Cag0)-(Cag*Np*k1f)/gsl_pow_2(Cag0); /* [1, 7] */
	jacp_[49] = -(Cag*Vdh*k2f)/gsl_pow_2(Cag0); /* [2, 7] */
	jacp_[70] = -(Cag*Vdl*k2f)/gsl_pow_2(Cag0); /* [3, 7] */
	jacp_[91] = (2*Cag*Np*k1f)/gsl_pow_2(Cag0)-(Cag*Nu*k5f)/gsl_pow_2(Cag0); /* [4, 7] */
	jacp_[112] = (Cag*Nu*k5f)/gsl_pow_2(Cag0); /* [5, 7] */
/* column 9 (df/dp_8) */
	jacp_[8] = 0; /* [0, 8] */
	jacp_[29] = 0; /* [1, 8] */
	jacp_[50] = 0; /* [2, 8] */
	jacp_[71] = 0; /* [3, 8] */
	jacp_[92] = 0; /* [4, 8] */
	jacp_[113] = 0; /* [5, 8] */
/* column 10 (df/dp_9) */
	jacp_[9] = 0; /* [0, 9] */
	jacp_[30] = 0; /* [1, 9] */
	jacp_[51] = 0; /* [2, 9] */
	jacp_[72] = 0; /* [3, 9] */
	jacp_[93] = 0; /* [4, 9] */
	jacp_[114] = 0; /* [5, 9] */
/* column 11 (df/dp_10) */
	jacp_[10] = 0; /* [0, 10] */
	jacp_[31] = 0; /* [1, 10] */
	jacp_[52] = 0; /* [2, 10] */
	jacp_[73] = 0; /* [3, 10] */
	jacp_[94] = 0; /* [4, 10] */
	jacp_[115] = 0; /* [5, 10] */
/* column 12 (df/dp_11) */
	jacp_[11] = 0; /* [0, 11] */
	jacp_[32] = 0; /* [1, 11] */
	jacp_[53] = 0; /* [2, 11] */
	jacp_[74] = 0; /* [3, 11] */
	jacp_[95] = 0; /* [4, 11] */
	jacp_[116] = 0; /* [5, 11] */
/* column 13 (df/dp_12) */
	jacp_[12] = 0; /* [0, 12] */
	jacp_[33] = 0; /* [1, 12] */
	jacp_[54] = 0; /* [2, 12] */
	jacp_[75] = 0; /* [3, 12] */
	jacp_[96] = 0; /* [4, 12] */
	jacp_[117] = 0; /* [5, 12] */
/* column 14 (df/dp_13) */
	jacp_[13] = 0; /* [0, 13] */
	jacp_[34] = 0; /* [1, 13] */
	jacp_[55] = 0; /* [2, 13] */
	jacp_[76] = 0; /* [3, 13] */
	jacp_[97] = 0; /* [4, 13] */
	jacp_[118] = 0; /* [5, 13] */
/* column 15 (df/dp_14) */
	jacp_[14] = 0; /* [0, 14] */
	jacp_[35] = 0; /* [1, 14] */
	jacp_[56] = 0; /* [2, 14] */
	jacp_[77] = 0; /* [3, 14] */
	jacp_[98] = 0; /* [4, 14] */
	jacp_[119] = 0; /* [5, 14] */
/* column 16 (df/dp_15) */
	jacp_[15] = 0; /* [0, 15] */
	jacp_[36] = 0; /* [1, 15] */
	jacp_[57] = 0; /* [2, 15] */
	jacp_[78] = 0; /* [3, 15] */
	jacp_[99] = 0; /* [4, 15] */
	jacp_[120] = 0; /* [5, 15] */
/* column 17 (df/dp_16) */
	jacp_[16] = 0; /* [0, 16] */
	jacp_[37] = 0; /* [1, 16] */
	jacp_[58] = 0; /* [2, 16] */
	jacp_[79] = 0; /* [3, 16] */
	jacp_[100] = 0; /* [4, 16] */
	jacp_[121] = 0; /* [5, 16] */
/* column 18 (df/dp_17) */
	jacp_[17] = 0; /* [0, 17] */
	jacp_[38] = 0; /* [1, 17] */
	jacp_[59] = 0; /* [2, 17] */
	jacp_[80] = 0; /* [3, 17] */
	jacp_[101] = 0; /* [4, 17] */
	jacp_[122] = 0; /* [5, 17] */
/* column 19 (df/dp_18) */
	jacp_[18] = 0; /* [0, 18] */
	jacp_[39] = 0; /* [1, 18] */
	jacp_[60] = 0; /* [2, 18] */
	jacp_[81] = 0; /* [3, 18] */
	jacp_[102] = 0; /* [4, 18] */
	jacp_[123] = 0; /* [5, 18] */
/* column 20 (df/dp_19) */
	jacp_[19] = (Np*k1f)/Cag0-(Vdh*k2f)/Cag0; /* [0, 19] */
	jacp_[40] = (Np*k1f)/Cag0-(Vdl*k2f)/Cag0; /* [1, 19] */
	jacp_[61] = (Vdh*k2f)/Cag0; /* [2, 19] */
	jacp_[82] = (Vdl*k2f)/Cag0; /* [3, 19] */
	jacp_[103] = (Nu*k5f)/Cag0-(2*Np*k1f)/Cag0; /* [4, 19] */
	jacp_[124] = -(Nu*k5f)/Cag0; /* [5, 19] */
/* column 21 (df/dp_20) */
	jacp_[20] = 0; /* [0, 20] */
	jacp_[41] = 0; /* [1, 20] */
	jacp_[62] = 0; /* [2, 20] */
	jacp_[83] = 0; /* [3, 20] */
	jacp_[104] = 0; /* [4, 20] */
	jacp_[125] = 0; /* [5, 20] */
	return GSL_SUCCESS;
}
/* ode Functions F(t,y;p) */
int vesicularFusogenicity_func(double t, const double y_[], double *func_, void *par)
{
	double *p_=par;
	if (!y_ || !func_) return 3;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double Cag0=p_[7];
	double Cal0=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCag=p_[11];
	double dCal=p_[12];
	double Kh=p_[13];
	double c=p_[14];
	double p3=p_[15];
	double p4=p_[16];
	double Ntot=p_[17];
	double kf=p_[18];
	double Cag=p_[19];
	double Cal=p_[20];
	double Vdh=y_[0];
	double Vdl=y_[1];
	double Vph=y_[2];
	double Vpl=y_[3];
	double Np=y_[4];
	double Nu=y_[5];
	double pl=kf*p3*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double ph=kf*p4*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double ReactionFlux1=-1/taug*Cag+Cag0/taug;
	double ReactionFlux2=-1/taul*Cal+Cal0/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
	func_[0] = ph*Vph+pl*Vpl; /* EPSC */
	func_[1] = Vph+Vpl; /* RRP */
	func_[2] = kf*(p4*ph*Vph+p3*pl*Vpl)/Vph+Vpl; /* PvR */
	return GSL_SUCCESS;
}
/* Function Jacobian dF(t,y;p)/dy */
int vesicularFusogenicity_funcJac(double t, const double y_[], double *funcJac_, void *par)
{
	double *p_=par;
	if (!y_ || !funcJac_) return 18;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double Cag0=p_[7];
	double Cal0=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCag=p_[11];
	double dCal=p_[12];
	double Kh=p_[13];
	double c=p_[14];
	double p3=p_[15];
	double p4=p_[16];
	double Ntot=p_[17];
	double kf=p_[18];
	double Cag=p_[19];
	double Cal=p_[20];
	double Vdh=y_[0];
	double Vdl=y_[1];
	double Vph=y_[2];
	double Vpl=y_[3];
	double Np=y_[4];
	double Nu=y_[5];
	double pl=kf*p3*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double ph=kf*p4*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double ReactionFlux1=-1/taug*Cag+Cag0/taug;
	double ReactionFlux2=-1/taul*Cal+Cal0/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
/* column 1 (dF/dy_0) */
	funcJac_[0] = 0; /* [0, 0] */
	funcJac_[6] = 0; /* [1, 0] */
	funcJac_[12] = 0; /* [2, 0] */
/* column 2 (dF/dy_1) */
	funcJac_[1] = 0; /* [0, 1] */
	funcJac_[7] = 0; /* [1, 1] */
	funcJac_[13] = 0; /* [2, 1] */
/* column 3 (dF/dy_2) */
	funcJac_[2] = (pow(Cal,c)*kf*p4)/(pow(Kh,c)+pow(Cal,c)); /* [0, 2] */
	funcJac_[8] = 1; /* [1, 2] */
	funcJac_[14] = (pow(Cal,c)*gsl_pow_2(kf)*gsl_pow_2(p4))/((pow(Kh,c)+pow(Cal,c))*Vph)-(kf*((pow(Cal,c)*Vph*kf*gsl_pow_2(p4))/(pow(Kh,c)+pow(Cal,c))+(pow(Cal,c)*Vpl*kf*gsl_pow_2(p3))/(pow(Kh,c)+pow(Cal,c))))/gsl_pow_2(Vph); /* [2, 2] */
/* column 4 (dF/dy_3) */
	funcJac_[3] = (pow(Cal,c)*kf*p3)/(pow(Kh,c)+pow(Cal,c)); /* [0, 3] */
	funcJac_[9] = 1; /* [1, 3] */
	funcJac_[15] = (pow(Cal,c)*gsl_pow_2(kf)*gsl_pow_2(p3))/((pow(Kh,c)+pow(Cal,c))*Vph)+1; /* [2, 3] */
/* column 5 (dF/dy_4) */
	funcJac_[4] = 0; /* [0, 4] */
	funcJac_[10] = 0; /* [1, 4] */
	funcJac_[16] = 0; /* [2, 4] */
/* column 6 (dF/dy_5) */
	funcJac_[5] = 0; /* [0, 5] */
	funcJac_[11] = 0; /* [1, 5] */
	funcJac_[17] = 0; /* [2, 5] */
	return GSL_SUCCESS;
}
/* Function parameter Jacobian dF(t,y;p)/dp */
int vesicularFusogenicity_funcJacp(double t, const double y_[], double *funcJacp_, void *par)
{
	double *p_=par;
	if (!y_ || !funcJacp_) return 63;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double Cag0=p_[7];
	double Cal0=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCag=p_[11];
	double dCal=p_[12];
	double Kh=p_[13];
	double c=p_[14];
	double p3=p_[15];
	double p4=p_[16];
	double Ntot=p_[17];
	double kf=p_[18];
	double Cag=p_[19];
	double Cal=p_[20];
	double Vdh=y_[0];
	double Vdl=y_[1];
	double Vph=y_[2];
	double Vpl=y_[3];
	double Np=y_[4];
	double Nu=y_[5];
	double pl=kf*p3*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double ph=kf*p4*pow(Cal,c)/(pow(Cal,c)+pow(Kh,c));
	double k1f_Ca=k1f*(Cag/Cag0);
	double k2f_Ca=k2f*(Cag/Cag0);
	double k5f_Ca=k5f*(Cag/Cag0);
	double ReactionFlux1=-1/taug*Cag+Cag0/taug;
	double ReactionFlux2=-1/taul*Cal+Cal0/taul;
	double ReactionFlux3=k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4=k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5=k4f*Vph;
	double ReactionFlux6=k5f_Ca*Nu;
	double ReactionFlux7=k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8=k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9=k3f*Vpl;
/* column 1 (dF/dp_0) */
	funcJacp_[0] = 0; /* [0, 0] */
	funcJacp_[21] = 0; /* [1, 0] */
	funcJacp_[42] = 0; /* [2, 0] */
/* column 2 (dF/dp_1) */
	funcJacp_[1] = 0; /* [0, 1] */
	funcJacp_[22] = 0; /* [1, 1] */
	funcJacp_[43] = 0; /* [2, 1] */
/* column 3 (dF/dp_2) */
	funcJacp_[2] = 0; /* [0, 2] */
	funcJacp_[23] = 0; /* [1, 2] */
	funcJacp_[44] = 0; /* [2, 2] */
/* column 4 (dF/dp_3) */
	funcJacp_[3] = 0; /* [0, 3] */
	funcJacp_[24] = 0; /* [1, 3] */
	funcJacp_[45] = 0; /* [2, 3] */
/* column 5 (dF/dp_4) */
	funcJacp_[4] = 0; /* [0, 4] */
	funcJacp_[25] = 0; /* [1, 4] */
	funcJacp_[46] = 0; /* [2, 4] */
/* column 6 (dF/dp_5) */
	funcJacp_[5] = 0; /* [0, 5] */
	funcJacp_[26] = 0; /* [1, 5] */
	funcJacp_[47] = 0; /* [2, 5] */
	return GSL_SUCCESS;
}
/* ode default parameters */
int vesicularFusogenicity_default(double t, void *par)
{
	double *p_=par;
	if (!p_) return 21;
	p_[0] = 0.15;
	p_[1] = 0.002;
	p_[2] = 0.05;
	p_[3] = 0.05;
	p_[4] = 7e-04;
	p_[5] = 0.001;
	p_[6] = 0.09;
	p_[7] = 0.1;
	p_[8] = 0.2;
	p_[9] = 0.1;
	p_[10] = 0.1;
	p_[11] = 0.5;
	p_[12] = 20;
	p_[13] = 42.5;
	p_[14] = 4;
	p_[15] = 0.1;
	p_[16] = 0.9;
	p_[17] = 8000;
	p_[18] = 1;
	p_[19] = 1;
	p_[20] = 1;
	return GSL_SUCCESS;
}
/* ode initial values */
int vesicularFusogenicity_init(double t, double *y_, void *par)
{
	double *p_=par;
	if (!y_) return 6;
	double k1f=p_[0];
	double k1b=p_[1];
	double k2f=p_[2];
	double k2b=p_[3];
	double k3f=p_[4];
	double k4f=p_[5];
	double k5f=p_[6];
	double Cag0=p_[7];
	double Cal0=p_[8];
	double taug=p_[9];
	double taul=p_[10];
	double dCag=p_[11];
	double dCal=p_[12];
	double Kh=p_[13];
	double c=p_[14];
	double p3=p_[15];
	double p4=p_[16];
	double Ntot=p_[17];
	double kf=p_[18];
	double Cag=p_[19];
	double Cal=p_[20];
	/* the initial value of y may depend on the parameters. */
	y_[0] = 0;
	y_[1] = 0;
	y_[2] = 0;
	y_[3] = 0;
	y_[4] = 0;
	y_[5] = Ntot;
	return GSL_SUCCESS;
}
