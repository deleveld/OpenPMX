/*
 * This file is part of OpenPMX (https://github.com/deleveld/openpmx).
 * Copyright (c) 2022 Douglas Eleveld.
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef OPENPMX_H
#define OPENPMX_H

#include <stdbool.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/*---------------------------------------------------------------------*/
/// This defines the version number and the various maximum size of
/// theta, omega, and sigma.
///
/// Also the maximum number of fields in a record, the number of state
/// variables etc.
///
/// If these are too low they can be adjusted here and the library must
/// be recompiled.

#define OPENPMX_VERSION_MAJOR			0
#define OPENPMX_VERSION_MINOR			1
#define OPENPMX_VERSION_RELEASE			8

#define OPENPMX_THETA_MAX				64
#define OPENPMX_OMEGABLOCKSIZE_MAX		64
#define OPENPMX_OMEGABLOCK_MAX			10
#define OPENPMX_OMEGA_MAX				16
#define OPENPMX_SIGMA_MAX				8

#define OPENPMX_FIELDS_MAX				64
#define OPENPMX_FIELDNAME_MAX			64

/*---------------------------------------------------------------------*/
/* data structures and information about user code */
/*---------------------------------------------------------------------*/
typedef struct RECORD RECORD;
typedef struct IMODEL IMODEL;
typedef struct PREDICTVARS PREDICTVARS;

typedef	struct {
	int size;
	struct {
		char name[OPENPMX_FIELDNAME_MAX];
		int offset;
	} field[OPENPMX_FIELDS_MAX];
} STRUCTINFO;

/*---------------------------------------------------------------------*/
/* dataset */
/*---------------------------------------------------------------------*/
typedef struct {
	RECORD* writeable;
	const RECORD* records;
	const int nrecords;
	const bool _offset1;
	const STRUCTINFO recordfields;
} DATACONFIG;

/*---------------------------------------------------------------------*/
/* advan */
/*---------------------------------------------------------------------*/
typedef	struct {
	double theta[OPENPMX_THETA_MAX];
	const int ntheta;
	const double* const eta;
	const int nomega;
	double sigma[OPENPMX_SIGMA_MAX];
	const int nsigma;
	const int nstate;
} POPPARAM;

/* info about the record being processed */
typedef struct {
	const double statetime;
	const double* const state;
	const RECORD* const record;
	const POPPARAM* const popparam;
} PREDICTSTATE;

/* info about the state of the advancer, only available in the init */
typedef struct ADVAN ADVAN;
typedef struct {
	ADVAN* const advan;
	const PREDICTSTATE current;
} ADVANSTATE;

/* changes to advancer within the IMODEL_INIT function */
void pmx_advan_amtlag(const ADVANSTATE* advanstate, const int cmt, const double t);
void pmx_advan_bioavail(const ADVANSTATE* advanstate, const int cmt, const double f);
bool pmx_advan_inittime(const ADVANSTATE* advanstate, const double t);
void pmx_advan_state_init(const ADVANSTATE* advanstate, const int cmt, const double v);
void pmx_advan_eigen_sysmat(const ADVANSTATE* advanstate, const double* sysmat);

typedef struct {
	const double Y;
	const double loglik;
} PREDRES;

double loglik_llq(const double llq, const double pred, const double sigmaSD);

typedef struct ADVANFUNCS ADVANFUNCS;
typedef struct ADVANCONFIG ADVANCONFIG;
typedef struct ADVANCONFIG {

	/* init function */
	void (*init)(IMODEL* const imodel, 
				 ADVANSTATE* advanstate);
				 
	/* predict function */
	PREDRES (*predict)(const IMODEL* const imodel,
					   const PREDICTSTATE* const predictstate,
					   const double* const err,
					   PREDICTVARS* predparams);

	const STRUCTINFO imodelfields;
	const STRUCTINFO predictfields;
	ADVANFUNCS* (*method)(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
	
	/* differential equation callback */
	void (*diffeqn)(double DADT[],
					const IMODEL* const imodel,
					const RECORD* const record,
					const double* state,
					const POPPARAM* const popparam,
					const double T);

	/* usually set by user in control file */
	const bool firstonly;
	const bool predictall;
	const int nstate;

	union {
		/* for diffeqn solvers */
		struct {
			const double hstart;
			const double abstol;
			const double reltol;
			const char* steptype;
		} diffeqn;
	} args;
} ADVANCONFIG;

/* basic analytic advan methods */
ADVANFUNCS* pmx_advan_pred(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_onecomp(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_onecomp_depot(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_twocomp(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_threecomp(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);

/* eigensystem analytic advan methods */
ADVANFUNCS* pmx_advan_eigen(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_eigen_threecomp(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_eigen_threecomp_effect(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_eigen_twocomp(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_eigen_onecomp_depot(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_eigen_twocomp_depot(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);

/* differential equation advan methods */
ADVANFUNCS* pmx_advan_diffeqn_libgsl(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);
ADVANFUNCS* pmx_advan_diffeqn_test(const DATACONFIG* const dataconfig, const ADVANCONFIG* const advanconfig);

/*---------------------------------------------------------------------*/
/* TCI dose controller */
/*---------------------------------------------------------------------*/
typedef struct {
	const double k10, k12, k13, k21, k31, ke0;	/* in minutes */
	const double vc;
	const double max_rate;
	const bool target_effect;
	const int cmt;
} TCICONFIG;

bool pmx_advan_tci_started(const ADVANSTATE* advanstate);
void pmx_advan_tci_init(const ADVANSTATE* advanstate, const TCICONFIG* const tciconfig);
double pmx_advan_tci_target(const ADVANSTATE* advanstate, const double target);
double pmx_advan_tci_plasma_conc(const ADVANSTATE* advanstate);
double pmx_advan_tci_effect_conc(const ADVANSTATE* advanstate);
double pmx_advan_tci_peak_time(const ADVANSTATE* advanstate);

/*---------------------------------------------------------------------*/
/* OPENPMX */
/*---------------------------------------------------------------------*/
typedef struct {
	/* options and config */
	const char* filename;
	int nthread;

	/* the problem structure to analyse */
	const DATACONFIG data;
	const ADVANCONFIG advan;

	/* the population paramaters and results of last run */
	struct {
		double lower, value, upper;
		enum {
			THETA_INVALID = 0,
			ESTIMATE,
			FIXED,
		} type;
	} theta[OPENPMX_THETA_MAX];
	struct {
		enum {
			OMEGA_INVALID = 0,
			OMEGA_DIAG,
			OMEGA_BLOCK,
			OMEGA_SAME,
		} type;
		int ndim;
		double values[OPENPMX_OMEGABLOCKSIZE_MAX];
	} omega[OPENPMX_OMEGABLOCK_MAX];
	double sigma[OPENPMX_SIGMA_MAX];

	/* output */
	struct {
		double objfn;
		enum {
			OBJFN_INVALID = 0,
			OBJFN_EVALUATE,
			OBJFN_CURRENT,
			OBJFN_FINAL,
		} type;
		int nparam;
		int neval;
		double nsig;
	} result;

	/* opaque pointer, internal use */
	struct PMXSTATE* state;
} OPENPMX;

OPENPMX pmx_copy(const OPENPMX* const openpmx);
void pmx_release_state(OPENPMX* openpmx);

/*---------------------------------------------------------------------*/
/* prediction */
/*---------------------------------------------------------------------*/
void pmx_predict(OPENPMX* openpmx);
void pmx_predict_pred(OPENPMX* openpmx);

/*---------------------------------------------------------------------*/
/* simulation */
/*---------------------------------------------------------------------*/
typedef struct {
	unsigned long seed;
	int nsim;
} SIMCONFIG;

void pmx_resample(OPENPMX* pmx, const SIMCONFIG* const simconfig);
void pmx_simulate(OPENPMX* pmx, const SIMCONFIG* const simconfig);

/*---------------------------------------------------------------------*/
/* evaluation */
/*---------------------------------------------------------------------*/
typedef struct {
	double gradient_step;
	double step_initial;
	double step_refine;
	double step_final;
	int maxeval;

	/* experimental */
	bool laplace;
	bool eigensample;
} STAGE1CONFIG;

void pmx_evaluate(OPENPMX* pmx, STAGE1CONFIG* const evalconfig);

/*---------------------------------------------------------------------*/
/* estimation */
/*---------------------------------------------------------------------*/
typedef struct {
	STAGE1CONFIG stage1;

	double step_initial;
	double step_refine;
	int maxeval;
	double nsig;
	double dobjfn;

	bool details;
	bool verbose;
} ESTIMCONFIG;

void pmx_estimate(OPENPMX* pmx, ESTIMCONFIG* const estimconfig);

/*---------------------------------------------------------------------*/
/* tables */
/*---------------------------------------------------------------------*/
typedef struct {
	const char* name;
	bool firstonly;
} TABLECONFIG;

void pmx_table(OPENPMX* pmx, const char* fields, TABLECONFIG* const tableconfig);

/*---------------------------------------------------------------------*/
/* reload */
/*---------------------------------------------------------------------*/
typedef struct {
	const char* filename;
	bool force;
	bool optional;
	bool silent;
} RELOADCONFIG;

void pmx_reload_popparam(OPENPMX* dest, RELOADCONFIG* const args);

/*---------------------------------------------------------------------*/
/* parameter for profile and covariance */
/*---------------------------------------------------------------------*/
typedef struct {
	enum {
		PARAM_INVALID = 0,
		PARAM_THETA,
		PARAM_OMEGA,
		PARAM_SIGMA,
	} type;
	int index;
	double lower;
	double value; 
	double upper;
} PARAM;

/*---------------------------------------------------------------------*/
/* profile */
/*---------------------------------------------------------------------*/
typedef struct {
	PARAM param;		/* input: bracketing values, output: final value */
	double dobjfn;		/* input: targeted profile */
	double tol;
	int maxeval;		/* input: maximum root-finding evaluations */
	int nextra;			/* extra samples between limits */
	ESTIMCONFIG estimate;
} PROFILECONFIG;

OPENPMX pmx_profile(const OPENPMX* const source, PROFILECONFIG* const args);
OPENPMX pmx_profile_add(const OPENPMX* const source, PROFILECONFIG* const args);

void pmx_profile_clean(const OPENPMX* const openpmx, const PARAM* const param);

/*---------------------------------------------------------------------*/
/* covariance */
/*---------------------------------------------------------------------*/
typedef struct {
	enum {
		COVARIANCE_SANDWICH,
		COVARIANCE_S_MATRIX,
		COVARIANCE_R_MATRIX,
	} type;
	double dobjfn;
	double step_size;
	bool details;
	STAGE1CONFIG stage1;

	/* output of limits */
	PARAM* limit;
	int nlimit;			/* input: number limit entries; output: written limit entries */
} COVARIANCECONFIG;

void pmx_covariance(OPENPMX* const pmx, COVARIANCECONFIG* const args);

/*---------------------------------------------------------------------*/
/* visual predictive check */
/*---------------------------------------------------------------------*/
#define OPENPMX_VPC_PROB_MAX 8

typedef struct {
	const char* name;
	int nbins;				/* equal-count bins per stratum, default 10 */
	const char* xfield;		/* binning variable, default "TIME" */
	const char* stratfield;	/* optional stratification field */
	enum {
		VPC_PREDCORRECT = 0,	/* pcVPC (default) */
		VPC_NOCORRECTION,
	} correction;
	double lbound;			/* pcVPC lower bound, default 0 */
	double prob[OPENPMX_VPC_PROB_MAX];	/* default 0.05, 0.5, 0.95 */
	int nprob;
	double ci;				/* simulation interval, default 0.95 */

	/* filter on data type, only use observations where this field equals dvty */
	struct {
		const char* field;
		double value;
	} dvty;
} VPCCONFIG;

void pmx_vpc(OPENPMX* pmx, VPCCONFIG* const vpcconfig);

void pmx_vpc_clean(const OPENPMX* const openpmx, const char* name);

/*---------------------------------------------------------------------*/
/* NPDE */
/*---------------------------------------------------------------------*/
void pmx_npde(OPENPMX* pmx);


#ifdef __cplusplus
}
#endif

/* OPENPMX_H */
#endif
