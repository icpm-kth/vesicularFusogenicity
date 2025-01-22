#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_math.h>

/* Enums will be used for indexing purposes.   */
enum stateVariable { _Cag, _Cal, _Vdh, _Vdl, _Vph, _Vpl, _Np, _Nu, numStateVar };
enum param { _k1f, _k1b, _k2f, _k2b, _k3f, _k4f, _k5f, _taug, _taul, _dCagDef, _dCalDef, _KhDef, _cMutE_Kh, _c_, _p3Def, _p4, _cMutE, _BasuEffectCag0, _BasuEffectCal0, _BasuEffectdCag, _BasuEffectdCal, _a, _rrp_ss_dr, _cMutB, _BasuB, _BasuKIB, _Cag0Def, _Cal0Def, _RRP0, _EPSC0, _relSize, _rrp_ss, _b, numParam };
enum func { _EPSC, _RRP, _RRP1, _PvR, _Ntot_rec, _k3f_lt_k4f, _p3_lt_p4, _p3_and_p4_are_probabilities, _cMutE_is_small, numFunc };
enum eventLabel { APCa, APV, Tsucr, Remember, numEvents };

/* The error codes indicate how many values a function returns.                             */
/* Each function expects the output buffer to be allocated with at least that many values   */

/* ODE vector field: y' = f(t,y;p)   */
int vesicularFusogenicity_vf(double t, const double y_[], double *f_, void *par){
	double *p_=par;
	if (!y_ || !f_) return 8;
/* 	constants   */
/* 	parameter values   */
	double k1f = p_[_k1f];                                              /* [  0] */
	double k1b = p_[_k1b];                                              /* [  1] */
	double k2f = p_[_k2f];                                              /* [  2] */
	double k2b = p_[_k2b];                                              /* [  3] */
	double k3f = p_[_k3f];                                              /* [  4] */
	double k4f = p_[_k4f];                                              /* [  5] */
	double k5f = p_[_k5f];                                              /* [  6] */
	double taug = p_[_taug];                                            /* [  7] */
	double taul = p_[_taul];                                            /* [  8] */
	double dCagDef = p_[_dCagDef];                                      /* [  9] */
	double dCalDef = p_[_dCalDef];                                      /* [ 10] */
	double KhDef = p_[_KhDef];                                          /* [ 11] */
	double cMutE_Kh = p_[_cMutE_Kh];                                    /* [ 12] */
	double c_ = p_[_c_];                                                /* [ 13] */
	double p3Def = p_[_p3Def];                                          /* [ 14] */
	double p4 = p_[_p4];                                                /* [ 15] */
	double cMutE = p_[_cMutE];                                          /* [ 16] */
	double BasuEffectCag0 = p_[_BasuEffectCag0];                        /* [ 17] */
	double BasuEffectCal0 = p_[_BasuEffectCal0];                        /* [ 18] */
	double BasuEffectdCag = p_[_BasuEffectdCag];                        /* [ 19] */
	double BasuEffectdCal = p_[_BasuEffectdCal];                        /* [ 20] */
	double a = p_[_a];                                                  /* [ 21] */
	double rrp_ss_dr = p_[_rrp_ss_dr];                                  /* [ 22] */
	double cMutB = p_[_cMutB];                                          /* [ 23] */
	double BasuB = p_[_BasuB];                                          /* [ 24] */
	double BasuKIB = p_[_BasuKIB];                                      /* [ 25] */
	double Cag0Def = p_[_Cag0Def];                                      /* [ 26] */
	double Cal0Def = p_[_Cal0Def];                                      /* [ 27] */
	double RRP0 = p_[_RRP0];                                            /* [ 28] */
	double EPSC0 = p_[_EPSC0];                                          /* [ 29] */
	double relSize = p_[_relSize];                                      /* [ 30] */
	double rrp_ss = p_[_rrp_ss];                                        /* [ 31] */
	double b = p_[_b];                                                  /* [ 32] */
/* 	state variables   */
	double Cag = y_[_Cag];                                              /* [  0] */
	double Cal = y_[_Cal];                                              /* [  1] */
	double Vdh = y_[_Vdh];                                              /* [  2] */
	double Vdl = y_[_Vdl];                                              /* [  3] */
	double Vph = y_[_Vph];                                              /* [  4] */
	double Vpl = y_[_Vpl];                                              /* [  5] */
	double Np = y_[_Np];                                                /* [  6] */
	double Nu = y_[_Nu];                                                /* [  7] */
/* 	expressions   */
	double kf = (1-cMutB*cMutE);
	double Kh = (KhDef+cMutB*cMutE_Kh);
	double Cag0 = Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0 = Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag = dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal = dCalDef*(1+BasuB*BasuEffectdCal);
	double p3 = p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca = k1f*(Cag/Cag0);
	double k2f_Ca = k2f*(Cag/Cag0);
	double k5f_Ca = k5f*(Cag/Cag0);
	double pl = kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph = kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1 = Cag0/taug-Cag/taug;
	double ReactionFlux2 = Cal0/taul-Cal/taul;
	double ReactionFlux3 = k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4 = k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5 = k4f*Vph;
	double ReactionFlux6 = k5f_Ca*Nu;
	double ReactionFlux7 = k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8 = k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9 = k3f*Vpl;
	memset(f_,0,sizeof(double)*8); 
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

/* ODE Jacobian: df(t,y;p)/dy   */
int vesicularFusogenicity_jac(double t, const double y_[], double *jac_, double *dfdt_, void *par){
	double *p_=par;
	if (!y_ || !jac_) return 64;
/* 	constants   */
/* 	parameter values   */
	double k1f = p_[_k1f];                                              /* [  0] */
	double k1b = p_[_k1b];                                              /* [  1] */
	double k2f = p_[_k2f];                                              /* [  2] */
	double k2b = p_[_k2b];                                              /* [  3] */
	double k3f = p_[_k3f];                                              /* [  4] */
	double k4f = p_[_k4f];                                              /* [  5] */
	double k5f = p_[_k5f];                                              /* [  6] */
	double taug = p_[_taug];                                            /* [  7] */
	double taul = p_[_taul];                                            /* [  8] */
	double dCagDef = p_[_dCagDef];                                      /* [  9] */
	double dCalDef = p_[_dCalDef];                                      /* [ 10] */
	double KhDef = p_[_KhDef];                                          /* [ 11] */
	double cMutE_Kh = p_[_cMutE_Kh];                                    /* [ 12] */
	double c_ = p_[_c_];                                                /* [ 13] */
	double p3Def = p_[_p3Def];                                          /* [ 14] */
	double p4 = p_[_p4];                                                /* [ 15] */
	double cMutE = p_[_cMutE];                                          /* [ 16] */
	double BasuEffectCag0 = p_[_BasuEffectCag0];                        /* [ 17] */
	double BasuEffectCal0 = p_[_BasuEffectCal0];                        /* [ 18] */
	double BasuEffectdCag = p_[_BasuEffectdCag];                        /* [ 19] */
	double BasuEffectdCal = p_[_BasuEffectdCal];                        /* [ 20] */
	double a = p_[_a];                                                  /* [ 21] */
	double rrp_ss_dr = p_[_rrp_ss_dr];                                  /* [ 22] */
	double cMutB = p_[_cMutB];                                          /* [ 23] */
	double BasuB = p_[_BasuB];                                          /* [ 24] */
	double BasuKIB = p_[_BasuKIB];                                      /* [ 25] */
	double Cag0Def = p_[_Cag0Def];                                      /* [ 26] */
	double Cal0Def = p_[_Cal0Def];                                      /* [ 27] */
	double RRP0 = p_[_RRP0];                                            /* [ 28] */
	double EPSC0 = p_[_EPSC0];                                          /* [ 29] */
	double relSize = p_[_relSize];                                      /* [ 30] */
	double rrp_ss = p_[_rrp_ss];                                        /* [ 31] */
	double b = p_[_b];                                                  /* [ 32] */
/* 	state variables   */
	double Cag = y_[_Cag];                                              /* [  0] */
	double Cal = y_[_Cal];                                              /* [  1] */
	double Vdh = y_[_Vdh];                                              /* [  2] */
	double Vdl = y_[_Vdl];                                              /* [  3] */
	double Vph = y_[_Vph];                                              /* [  4] */
	double Vpl = y_[_Vpl];                                              /* [  5] */
	double Np = y_[_Np];                                                /* [  6] */
	double Nu = y_[_Nu];                                                /* [  7] */
/* 	expressions   */
	double kf = (1-cMutB*cMutE);
	double Kh = (KhDef+cMutB*cMutE_Kh);
	double Cag0 = Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0 = Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag = dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal = dCalDef*(1+BasuB*BasuEffectdCal);
	double p3 = p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca = k1f*(Cag/Cag0);
	double k2f_Ca = k2f*(Cag/Cag0);
	double k5f_Ca = k5f*(Cag/Cag0);
	double pl = kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph = kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1 = Cag0/taug-Cag/taug;
	double ReactionFlux2 = Cal0/taul-Cal/taul;
	double ReactionFlux3 = k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4 = k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5 = k4f*Vph;
	double ReactionFlux6 = k5f_Ca*Nu;
	double ReactionFlux7 = k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8 = k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9 = k3f*Vpl;
	memset(jac_,0,sizeof(double)*64); 
	/*[ 0, 0]*/  jac_[0] = (-1)/taug; 
	/*[ 1, 1]*/  jac_[9] = (-1)/taul; 
	/*[ 2, 0]*/  jac_[16] = (Np*k1f)/(Cag0Def*(BasuB*BasuEffectCag0+1))-(Vdh*k2f)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 2, 2]*/  jac_[18] = -(k1b+(k2f*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1))); 
	/*[ 2, 4]*/  jac_[20] = k2b; 
	/*[ 2, 6]*/  jac_[22] = (k1f*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 3, 0]*/  jac_[24] = (Np*k1f)/(Cag0Def*(BasuB*BasuEffectCag0+1))-(Vdl*k2f)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 3, 3]*/  jac_[27] = -(k1b+(k2f*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1))); 
	/*[ 3, 5]*/  jac_[29] = k2b; 
	/*[ 3, 6]*/  jac_[30] = (k1f*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 4, 0]*/  jac_[32] = (Vdh*k2f)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 4, 2]*/  jac_[34] = (k2f*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 4, 4]*/  jac_[36] = -(k2b+k4f); 
	/*[ 5, 0]*/  jac_[40] = (Vdl*k2f)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 5, 3]*/  jac_[43] = (k2f*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 5, 5]*/  jac_[45] = -(k2b+k3f); 
	/*[ 6, 0]*/  jac_[48] = (Nu*k5f)/(Cag0Def*(BasuB*BasuEffectCag0+1))-(Np*k1f)/(Cag0Def*(BasuB*BasuEffectCag0+1))-(Np*k1f)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 6, 2]*/  jac_[50] = k1b; 
	/*[ 6, 3]*/  jac_[51] = k1b; 
	/*[ 6, 6]*/  jac_[54] = -(2*k1f*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 6, 7]*/  jac_[55] = (k5f*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 7, 0]*/  jac_[56] = -(Nu*k5f)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 7, 4]*/  jac_[60] = k4f; 
	/*[ 7, 5]*/  jac_[61] = k3f; 
	/*[ 7, 7]*/  jac_[63] = -(k5f*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	return GSL_SUCCESS;
}

/* ODE parameter Jacobian: df(t,y;p)/dp   */
int vesicularFusogenicity_jacp(double t, const double y_[], double *jacp_, double *dfdt_, void *par){
	double *p_=par;
	if (!y_ || !jacp_) return 264;
/* 	constants   */
/* 	parameter values   */
	double k1f = p_[_k1f];                                              /* [  0] */
	double k1b = p_[_k1b];                                              /* [  1] */
	double k2f = p_[_k2f];                                              /* [  2] */
	double k2b = p_[_k2b];                                              /* [  3] */
	double k3f = p_[_k3f];                                              /* [  4] */
	double k4f = p_[_k4f];                                              /* [  5] */
	double k5f = p_[_k5f];                                              /* [  6] */
	double taug = p_[_taug];                                            /* [  7] */
	double taul = p_[_taul];                                            /* [  8] */
	double dCagDef = p_[_dCagDef];                                      /* [  9] */
	double dCalDef = p_[_dCalDef];                                      /* [ 10] */
	double KhDef = p_[_KhDef];                                          /* [ 11] */
	double cMutE_Kh = p_[_cMutE_Kh];                                    /* [ 12] */
	double c_ = p_[_c_];                                                /* [ 13] */
	double p3Def = p_[_p3Def];                                          /* [ 14] */
	double p4 = p_[_p4];                                                /* [ 15] */
	double cMutE = p_[_cMutE];                                          /* [ 16] */
	double BasuEffectCag0 = p_[_BasuEffectCag0];                        /* [ 17] */
	double BasuEffectCal0 = p_[_BasuEffectCal0];                        /* [ 18] */
	double BasuEffectdCag = p_[_BasuEffectdCag];                        /* [ 19] */
	double BasuEffectdCal = p_[_BasuEffectdCal];                        /* [ 20] */
	double a = p_[_a];                                                  /* [ 21] */
	double rrp_ss_dr = p_[_rrp_ss_dr];                                  /* [ 22] */
	double cMutB = p_[_cMutB];                                          /* [ 23] */
	double BasuB = p_[_BasuB];                                          /* [ 24] */
	double BasuKIB = p_[_BasuKIB];                                      /* [ 25] */
	double Cag0Def = p_[_Cag0Def];                                      /* [ 26] */
	double Cal0Def = p_[_Cal0Def];                                      /* [ 27] */
	double RRP0 = p_[_RRP0];                                            /* [ 28] */
	double EPSC0 = p_[_EPSC0];                                          /* [ 29] */
	double relSize = p_[_relSize];                                      /* [ 30] */
	double rrp_ss = p_[_rrp_ss];                                        /* [ 31] */
	double b = p_[_b];                                                  /* [ 32] */
/* 	state variables   */
	double Cag = y_[_Cag];                                              /* [  0] */
	double Cal = y_[_Cal];                                              /* [  1] */
	double Vdh = y_[_Vdh];                                              /* [  2] */
	double Vdl = y_[_Vdl];                                              /* [  3] */
	double Vph = y_[_Vph];                                              /* [  4] */
	double Vpl = y_[_Vpl];                                              /* [  5] */
	double Np = y_[_Np];                                                /* [  6] */
	double Nu = y_[_Nu];                                                /* [  7] */
/* 	expressions   */
	double kf = (1-cMutB*cMutE);
	double Kh = (KhDef+cMutB*cMutE_Kh);
	double Cag0 = Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0 = Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag = dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal = dCalDef*(1+BasuB*BasuEffectdCal);
	double p3 = p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca = k1f*(Cag/Cag0);
	double k2f_Ca = k2f*(Cag/Cag0);
	double k5f_Ca = k5f*(Cag/Cag0);
	double pl = kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph = kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1 = Cag0/taug-Cag/taug;
	double ReactionFlux2 = Cal0/taul-Cal/taul;
	double ReactionFlux3 = k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4 = k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5 = k4f*Vph;
	double ReactionFlux6 = k5f_Ca*Nu;
	double ReactionFlux7 = k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8 = k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9 = k3f*Vpl;
	memset(jacp_,0,sizeof(double)*264); 
	/*[ 0, 7]*/  jacp_[7] = (-Cag0Def*(BasuB*BasuEffectCag0+1))/gsl_pow_2(taug)-(-Cag)/gsl_pow_2(taug); 
	/*[ 0,17]*/  jacp_[17] = (Cag0Def*BasuB)/taug; 
	/*[ 0,24]*/  jacp_[24] = (Cag0Def*BasuEffectCag0)/taug; 
	/*[ 0,26]*/  jacp_[26] = (BasuB*BasuEffectCag0+1)/taug; 
	/*[ 1, 8]*/  jacp_[41] = (-Cal0Def*(BasuB*BasuEffectCal0+1))/gsl_pow_2(taul)-(-Cal)/gsl_pow_2(taul); 
	/*[ 1,18]*/  jacp_[51] = (Cal0Def*BasuB)/taul; 
	/*[ 1,24]*/  jacp_[57] = (Cal0Def*BasuEffectCal0)/taul; 
	/*[ 1,27]*/  jacp_[60] = (BasuB*BasuEffectCal0+1)/taul; 
	/*[ 2, 0]*/  jacp_[66] = (Np*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 2, 1]*/  jacp_[67] = -Vdh; 
	/*[ 2, 2]*/  jacp_[68] = -(Vdh*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 2, 3]*/  jacp_[69] = Vph; 
	/*[ 2,17]*/  jacp_[83] = (-Np*k1f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(-Vdh*k2f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 2,24]*/  jacp_[90] = (-Np*k1f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(-Vdh*k2f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 2,26]*/  jacp_[92] = (-Np*k1f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(-Vdh*k2f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 3, 0]*/  jacp_[99] = (Np*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 3, 1]*/  jacp_[100] = -Vdl; 
	/*[ 3, 2]*/  jacp_[101] = -(Vdl*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 3, 3]*/  jacp_[102] = Vpl; 
	/*[ 3,17]*/  jacp_[116] = (-Np*k1f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(-Vdl*k2f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 3,24]*/  jacp_[123] = (-Np*k1f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(-Vdl*k2f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 3,26]*/  jacp_[125] = (-Np*k1f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(-Vdl*k2f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 4, 2]*/  jacp_[134] = (Vdh*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 4, 3]*/  jacp_[135] = -Vph; 
	/*[ 4, 5]*/  jacp_[137] = -Vph; 
	/*[ 4,17]*/  jacp_[149] = (-Vdh*k2f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 4,24]*/  jacp_[156] = (-Vdh*k2f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 4,26]*/  jacp_[158] = (-Vdh*k2f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 5, 2]*/  jacp_[167] = (Vdl*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 5, 3]*/  jacp_[168] = -Vpl; 
	/*[ 5, 4]*/  jacp_[169] = -Vpl; 
	/*[ 5,17]*/  jacp_[182] = (-Vdl*k2f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 5,24]*/  jacp_[189] = (-Vdl*k2f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 5,26]*/  jacp_[191] = (-Vdl*k2f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 6, 0]*/  jacp_[198] = -(2*Np*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 6, 1]*/  jacp_[199] = Vdh+Vdl; 
	/*[ 6, 6]*/  jacp_[204] = (Nu*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 6,17]*/  jacp_[215] = (Np*k1f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(Nu*k5f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(-Np*k1f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 6,24]*/  jacp_[222] = (Np*k1f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(Nu*k5f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(-Np*k1f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 6,26]*/  jacp_[224] = (Np*k1f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(Nu*k5f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1))-(-Np*k1f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 7, 4]*/  jacp_[235] = Vpl; 
	/*[ 7, 5]*/  jacp_[236] = Vph; 
	/*[ 7, 6]*/  jacp_[237] = -(Nu*Cag)/(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 7,17]*/  jacp_[248] = (Nu*k5f*Cag*Cag0Def*BasuB)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 7,24]*/  jacp_[255] = (Nu*k5f*Cag*Cag0Def*BasuEffectCag0)/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	/*[ 7,26]*/  jacp_[257] = (Nu*k5f*Cag*(BasuB*BasuEffectCag0+1))/gsl_pow_2(Cag0Def*(BasuB*BasuEffectCag0+1)); 
	return GSL_SUCCESS;
}

/* Output Function (Observables)   */
int vesicularFusogenicity_func(double t, const double y_[], double *func_, void *par){
	double *p_=par;
	if (!y_ || !func_) return 9;
/* 	constants   */
/* 	parameter values   */
	double k1f = p_[_k1f];                                              /* [  0] */
	double k1b = p_[_k1b];                                              /* [  1] */
	double k2f = p_[_k2f];                                              /* [  2] */
	double k2b = p_[_k2b];                                              /* [  3] */
	double k3f = p_[_k3f];                                              /* [  4] */
	double k4f = p_[_k4f];                                              /* [  5] */
	double k5f = p_[_k5f];                                              /* [  6] */
	double taug = p_[_taug];                                            /* [  7] */
	double taul = p_[_taul];                                            /* [  8] */
	double dCagDef = p_[_dCagDef];                                      /* [  9] */
	double dCalDef = p_[_dCalDef];                                      /* [ 10] */
	double KhDef = p_[_KhDef];                                          /* [ 11] */
	double cMutE_Kh = p_[_cMutE_Kh];                                    /* [ 12] */
	double c_ = p_[_c_];                                                /* [ 13] */
	double p3Def = p_[_p3Def];                                          /* [ 14] */
	double p4 = p_[_p4];                                                /* [ 15] */
	double cMutE = p_[_cMutE];                                          /* [ 16] */
	double BasuEffectCag0 = p_[_BasuEffectCag0];                        /* [ 17] */
	double BasuEffectCal0 = p_[_BasuEffectCal0];                        /* [ 18] */
	double BasuEffectdCag = p_[_BasuEffectdCag];                        /* [ 19] */
	double BasuEffectdCal = p_[_BasuEffectdCal];                        /* [ 20] */
	double a = p_[_a];                                                  /* [ 21] */
	double rrp_ss_dr = p_[_rrp_ss_dr];                                  /* [ 22] */
	double cMutB = p_[_cMutB];                                          /* [ 23] */
	double BasuB = p_[_BasuB];                                          /* [ 24] */
	double BasuKIB = p_[_BasuKIB];                                      /* [ 25] */
	double Cag0Def = p_[_Cag0Def];                                      /* [ 26] */
	double Cal0Def = p_[_Cal0Def];                                      /* [ 27] */
	double RRP0 = p_[_RRP0];                                            /* [ 28] */
	double EPSC0 = p_[_EPSC0];                                          /* [ 29] */
	double relSize = p_[_relSize];                                      /* [ 30] */
	double rrp_ss = p_[_rrp_ss];                                        /* [ 31] */
	double b = p_[_b];                                                  /* [ 32] */
/* 	state variables   */
	double Cag = y_[_Cag];                                              /* [  0] */
	double Cal = y_[_Cal];                                              /* [  1] */
	double Vdh = y_[_Vdh];                                              /* [  2] */
	double Vdl = y_[_Vdl];                                              /* [  3] */
	double Vph = y_[_Vph];                                              /* [  4] */
	double Vpl = y_[_Vpl];                                              /* [  5] */
	double Np = y_[_Np];                                                /* [  6] */
	double Nu = y_[_Nu];                                                /* [  7] */
/* 	expressions   */
	double kf = (1-cMutB*cMutE);
	double Kh = (KhDef+cMutB*cMutE_Kh);
	double Cag0 = Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0 = Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag = dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal = dCalDef*(1+BasuB*BasuEffectdCal);
	double p3 = p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca = k1f*(Cag/Cag0);
	double k2f_Ca = k2f*(Cag/Cag0);
	double k5f_Ca = k5f*(Cag/Cag0);
	double pl = kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph = kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1 = Cag0/taug-Cag/taug;
	double ReactionFlux2 = Cal0/taul-Cal/taul;
	double ReactionFlux3 = k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4 = k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5 = k4f*Vph;
	double ReactionFlux6 = k5f_Ca*Nu;
	double ReactionFlux7 = k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8 = k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9 = k3f*Vpl;
	func_[_EPSC] = (ph*Vph+pl*Vpl)/EPSC0;
	func_[_RRP] = Vph+Vpl;
	func_[_RRP1] = (Vph+Vpl)/RRP0;
	func_[_PvR] = (ph*Vph+pl*Vpl)/(Vph+Vpl);
	func_[_Ntot_rec] = Vph+Vpl+Vdh+Vdl+Nu+Np;
	func_[_k3f_lt_k4f] = k3f<k4f;
	func_[_p3_lt_p4] = p3<=p4;
	func_[_p3_and_p4_are_probabilities] = (p3<=1.0)*(p4<=1.0)*(p3>=0.0)*(p4>=0.0);
	func_[_cMutE_is_small] = cMutE<0.9;
	return GSL_SUCCESS;
}

int vesicularFusogenicity_default(double t, double *p_){
	if (!p_) return numParam;
/* 	constants   */
	memset(p_,0,sizeof(double)*33); 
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
	p_[_p3Def] = 0.0219988510904925;
	p_[_p4] = 0.0359997927043357;
	p_[_cMutE] = 0.500034534976978;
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

int vesicularFusogenicity_init(double t, double *y_, void *par){
	double *p_=par;
	if (!y_ || !y_) return 8;
/* 	constants   */
/* 	parameter values   */
	double k1f = p_[_k1f];                                              /* [  0] */
	double k1b = p_[_k1b];                                              /* [  1] */
	double k2f = p_[_k2f];                                              /* [  2] */
	double k2b = p_[_k2b];                                              /* [  3] */
	double k3f = p_[_k3f];                                              /* [  4] */
	double k4f = p_[_k4f];                                              /* [  5] */
	double k5f = p_[_k5f];                                              /* [  6] */
	double taug = p_[_taug];                                            /* [  7] */
	double taul = p_[_taul];                                            /* [  8] */
	double dCagDef = p_[_dCagDef];                                      /* [  9] */
	double dCalDef = p_[_dCalDef];                                      /* [ 10] */
	double KhDef = p_[_KhDef];                                          /* [ 11] */
	double cMutE_Kh = p_[_cMutE_Kh];                                    /* [ 12] */
	double c_ = p_[_c_];                                                /* [ 13] */
	double p3Def = p_[_p3Def];                                          /* [ 14] */
	double p4 = p_[_p4];                                                /* [ 15] */
	double cMutE = p_[_cMutE];                                          /* [ 16] */
	double BasuEffectCag0 = p_[_BasuEffectCag0];                        /* [ 17] */
	double BasuEffectCal0 = p_[_BasuEffectCal0];                        /* [ 18] */
	double BasuEffectdCag = p_[_BasuEffectdCag];                        /* [ 19] */
	double BasuEffectdCal = p_[_BasuEffectdCal];                        /* [ 20] */
	double a = p_[_a];                                                  /* [ 21] */
	double rrp_ss_dr = p_[_rrp_ss_dr];                                  /* [ 22] */
	double cMutB = p_[_cMutB];                                          /* [ 23] */
	double BasuB = p_[_BasuB];                                          /* [ 24] */
	double BasuKIB = p_[_BasuKIB];                                      /* [ 25] */
	double Cag0Def = p_[_Cag0Def];                                      /* [ 26] */
	double Cal0Def = p_[_Cal0Def];                                      /* [ 27] */
	double RRP0 = p_[_RRP0];                                            /* [ 28] */
	double EPSC0 = p_[_EPSC0];                                          /* [ 29] */
	double relSize = p_[_relSize];                                      /* [ 30] */
	double rrp_ss = p_[_rrp_ss];                                        /* [ 31] */
	double b = p_[_b];                                                  /* [ 32] */
	memset(y_,0,sizeof(double)*8); 
	y_[_Cag] = 0.1;
	y_[_Cal] = 0.1;
	y_[_Nu] = (1+a)*rrp_ss+b*rrp_ss_dr;
	return GSL_SUCCESS;
}

int vesicularFusogenicity_event(double t, double *y_, double *p_, int EventLabel, double dose){
	if (!y_ || EventLabel<0) return numEvents;
/* 	constants   */
/* 	parameter values   */
	double k1f = p_[_k1f];                                              /* [  0] */
	double k1b = p_[_k1b];                                              /* [  1] */
	double k2f = p_[_k2f];                                              /* [  2] */
	double k2b = p_[_k2b];                                              /* [  3] */
	double k3f = p_[_k3f];                                              /* [  4] */
	double k4f = p_[_k4f];                                              /* [  5] */
	double k5f = p_[_k5f];                                              /* [  6] */
	double taug = p_[_taug];                                            /* [  7] */
	double taul = p_[_taul];                                            /* [  8] */
	double dCagDef = p_[_dCagDef];                                      /* [  9] */
	double dCalDef = p_[_dCalDef];                                      /* [ 10] */
	double KhDef = p_[_KhDef];                                          /* [ 11] */
	double cMutE_Kh = p_[_cMutE_Kh];                                    /* [ 12] */
	double c_ = p_[_c_];                                                /* [ 13] */
	double p3Def = p_[_p3Def];                                          /* [ 14] */
	double p4 = p_[_p4];                                                /* [ 15] */
	double cMutE = p_[_cMutE];                                          /* [ 16] */
	double BasuEffectCag0 = p_[_BasuEffectCag0];                        /* [ 17] */
	double BasuEffectCal0 = p_[_BasuEffectCal0];                        /* [ 18] */
	double BasuEffectdCag = p_[_BasuEffectdCag];                        /* [ 19] */
	double BasuEffectdCal = p_[_BasuEffectdCal];                        /* [ 20] */
	double a = p_[_a];                                                  /* [ 21] */
	double rrp_ss_dr = p_[_rrp_ss_dr];                                  /* [ 22] */
	double cMutB = p_[_cMutB];                                          /* [ 23] */
	double BasuB = p_[_BasuB];                                          /* [ 24] */
	double BasuKIB = p_[_BasuKIB];                                      /* [ 25] */
	double Cag0Def = p_[_Cag0Def];                                      /* [ 26] */
	double Cal0Def = p_[_Cal0Def];                                      /* [ 27] */
	double RRP0 = p_[_RRP0];                                            /* [ 28] */
	double EPSC0 = p_[_EPSC0];                                          /* [ 29] */
	double relSize = p_[_relSize];                                      /* [ 30] */
	double rrp_ss = p_[_rrp_ss];                                        /* [ 31] */
	double b = p_[_b];                                                  /* [ 32] */
/* 	state variables   */
	double Cag = y_[_Cag];                                              /* [  0] */
	double Cal = y_[_Cal];                                              /* [  1] */
	double Vdh = y_[_Vdh];                                              /* [  2] */
	double Vdl = y_[_Vdl];                                              /* [  3] */
	double Vph = y_[_Vph];                                              /* [  4] */
	double Vpl = y_[_Vpl];                                              /* [  5] */
	double Np = y_[_Np];                                                /* [  6] */
	double Nu = y_[_Nu];                                                /* [  7] */
/* 	expressions   */
	double kf = (1-cMutB*cMutE);
	double Kh = (KhDef+cMutB*cMutE_Kh);
	double Cag0 = Cag0Def*(1+BasuB*BasuEffectCag0);
	double Cal0 = Cal0Def*(1+BasuB*BasuEffectCal0);
	double dCag = dCagDef*(1+BasuB*BasuEffectdCag);
	double dCal = dCalDef*(1+BasuB*BasuEffectdCal);
	double p3 = p3Def*(1-BasuKIB) + p4*BasuKIB;
	double k1f_Ca = k1f*(Cag/Cag0);
	double k2f_Ca = k2f*(Cag/Cag0);
	double k5f_Ca = k5f*(Cag/Cag0);
	double pl = kf*p3*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ph = kf*p4*pow(Cal, c_)/(pow(Cal, c_)+pow(Kh, c_));
	double ReactionFlux1 = Cag0/taug-Cag/taug;
	double ReactionFlux2 = Cal0/taul-Cal/taul;
	double ReactionFlux3 = k1f_Ca*Np-k1b*Vdh;
	double ReactionFlux4 = k2f_Ca*Vdh-k2b*Vph;
	double ReactionFlux5 = k4f*Vph;
	double ReactionFlux6 = k5f_Ca*Nu;
	double ReactionFlux7 = k1f_Ca*Np-k1b*Vdl;
	double ReactionFlux8 = k2f_Ca*Vdl-k2b*Vpl;
	double ReactionFlux9 = k3f*Vpl;
	switch(EventLabel){
	case APCa:
		y_[_Cag] = Cag+dCag;
		y_[_Cal] = Cal+dCal;
	break;
	case APV:
		y_[_Vph] = Vph-ph*Vph;
		y_[_Vpl] = Vpl-pl*Vpl;
		y_[_Nu] = Nu+ph*Vph+pl*Vpl;
	break;
	case Tsucr:
		y_[_Vph] = 0;
		y_[_Vpl] = 0;
		y_[_Nu] = Nu+Vph+Vpl;
	break;
	case Remember:
		p_[_RRP0] = Vph+Vpl;
		p_[_EPSC0] = ph*Vph+pl*Vpl;
	break;
	}
	return GSL_SUCCESS;
}
