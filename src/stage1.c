/* 
 * This file is part of OpenPMX (https://github.com/deleveld/openpmx).
 * Copyright (c) 2024 Douglas Eleveld.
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

/// This file does the inner (stage 1, conditional, posthoc) estimation.

/// All of the functions in this file only touch individual data so they
/// can be called in parallel, i.e. individual can be processed in seperate
/// threads.

#include <string.h>
#include <assert.h>
#include <float.h>
#include <math.h>

#include "stage1.h"
#include "ievaluate.h"
#include "nonzero.h"
#include "linalg.h"
#include "print.h"
#include "advan/advan.h"
#include "utils/c22.h"
#include "utils/various.h"

#include <gsl/gsl_linalg.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_eigen.h>

/*--------------------------------------------------------------------*/
/* different optimizers */
#define OPTIMIZER_INNER_BOBYQA

/*--------------------------------------------------------------------*/

typedef struct {
	double* const testeta;
	const NONZERO* const nonzero;
	int* const ineval;
	const STAGE1CONFIG* const stage1;
	const IEVALUATE_ARGS ievaluate_args;
	double* const eval_msec;
	const int nobs;
} STAGE1_PARAMS;

static double stage1_evaluate_individual_iobjfn(const long int nreta,
												const double* reta,
												void* const data)
{
	let stage1_params = (const STAGE1_PARAMS * const) data;
	let ievaluate_args = &stage1_params->ievaluate_args;

	/* reta and nreta are the variable in the reduced eta/omega matricies */
	/* have to un-reduce the eta values because user code needs the full eta */
	/* the user code can see the testeta because ievaluate_args->popparam->eta
	 * points to the same place */
	assert(nreta == stage1_params->nonzero->n);
	unreduce_eta(stage1_params->testeta, reta, stage1_params->nonzero);

	/* functions for Bae and Yim objective function Term 1 and Term 2 */
	struct timespec t3;
	clock_gettime(CLOCK_MONOTONIC, &t3);
	let objfn_term1_term2 = individual_fasteval(ievaluate_args);
	timespec_duration(&t3, stage1_params->eval_msec);
	*(stage1_params->ineval) += 1;

	/* functions for Bae and Yim objective function Term 3 */
	var term3 = sample_min2ll(nreta, reta, stage1_params->nonzero);

	let iobjfn = objfn_term1_term2 + term3;
	return iobjfn;
}

#ifdef OPTIMIZER_INNER_BOBYQA
#include "bobyqa/bobyqa.h"
#endif

static bool stage1_bobyqa_error(const int retcode, const char* phase, FILE* stream)
{
	if (retcode == BOBYQA_SUCCESS)
		return false;
 
	static const struct {
		int code;
		const char* msg;
	} errors[] = {
		{ BOBYQA_BAD_NPT,              "NPT is not in the required interval"             },
		{ BOBYQA_TOO_CLOSE,            "insufficient space between the bounds"           },
		{ BOBYQA_ROUNDING_ERRORS,      "too much cancellation in a denominator"          },
		{ BOBYQA_TOO_MANY_EVALUATIONS, "maximum number of function evaluations exceeded" },
		{ BOBYQA_STEP_FAILED,          "a trust region step has failed to reduce Q"      },
	};
 
	const char* errmsg = "unknown";
	forarray(i, errors) {
		if (errors[i].code == retcode) {
			errmsg = errors[i].msg;
			break;
		}
	}
 
	warning(stream, "%s BOBYQA error %i: %s\n", phase, retcode, errmsg);
	return true;
}

/* NOTE: this function must be thread safe and only touch individual data */
static bool estimate_individual_posthoc_eta(double reta[static OPENPMX_OMEGA_MAX],
											const STAGE1_PARAMS* const stage1_params,
											const SCATTEROPTIONS* const scatteroptions)
{
	var nonzero = stage1_params->nonzero;
	let ievaluate_args = &stage1_params->ievaluate_args;
	let popparam = &ievaluate_args->popparam;
	let stage1 = stage1_params->stage1;

	/* detect special first case which could probably need more iterations */
	bool all_eta_zero = true;

	/* extract previous reduced eta as start point */
	assert(stage1_params->testeta == popparam->eta);
	reduce_eta(reta, popparam->eta, nonzero);
	double lower[OPENPMX_OMEGA_MAX];
	double upper[OPENPMX_OMEGA_MAX];
	let nreta = nonzero->n;
	forcount(i, nreta) {
		lower[i] = -100;	// -DBL_MAX;
		upper[i] = 100;		// DBL_MAX;
		if (reta[i] != 0.)
			all_eta_zero = false;
	}

	/* extra initial optimization when starting from 0 */
	let n = nreta;
	assert(n < OPENPMX_OMEGA_MAX);
	let neval = stage1->maxeval;
	
#ifdef OPTIMIZER_INNER_BOBYQA
	var rhobeg = stage1->step_initial;
	var rhoend = stage1->step_refine;
	int retcode;
	let iprint = 0;
	let npt = 2*n+1;				/* recommended */
//	let npt_min = n+2;				/* minimum */
//	let npt_max = (n+1)*(n+2)/2;	/* maximum */

/// If all of the eta values are zero then an initial estimation run is done
/// with step sizes from step_initial to step_refine. 
	let wsize = (npt+5)*(npt+n)+3*n*(n+5)/2 + 10; 	/* a little bit extra room to be sure */
	var w = mallocvar(double, wsize);
	let is_eval = scatteroptions ? scatteroptions->stage1_evaluate : false;
	if (all_eta_zero || is_eval) {
		retcode = bobyqa(n, npt,
						 stage1_evaluate_individual_iobjfn,
						 (void*)stage1_params,
						 reta, lower, upper,
						 rhobeg, rhoend,
						 iprint, neval, w);
		if (retcode != BOBYQA_SUCCESS) {
			let recordinfo = &stage1_params->ievaluate_args.advanfuncs->recordinfo;
			let id = RECORDINFO_ID(recordinfo, stage1_params->ievaluate_args.record);
			char temp[256];
			snprintf(temp, sizeof(temp), "ID %f (initial)", id);
			stage1_bobyqa_error(retcode, temp, 0);
		}
	}

/// After this a refinement estimation run is done with step sizes from
/// step_refine to step_final. 
	/* regular refinement optimization */
	/* we dont need to realloc because the previous memory in w is enough */
	rhobeg = stage1->step_refine;
	rhoend = stage1->step_final;
	retcode = bobyqa(n, npt,
					 stage1_evaluate_individual_iobjfn, (void*)stage1_params,
					 reta, lower, upper,
					 rhobeg, rhoend,
					 iprint, neval, w);
	if (retcode != BOBYQA_SUCCESS) {
		let recordinfo = &stage1_params->ievaluate_args.advanfuncs->recordinfo;
		let id = RECORDINFO_ID(recordinfo, stage1_params->ievaluate_args.record);
			char temp[256];
			snprintf(temp, sizeof(temp), "ID %f (refine)", id);
			stage1_bobyqa_error(retcode, temp, 0);
	}
	free(w);
#endif

	/* final results, i.e. the etas of the reduced matrix, get expanded */
	assert(stage1_params->testeta == popparam->eta);
	unreduce_eta(stage1_params->testeta, reta, nonzero);
	
	return all_eta_zero;
}

static void write_icov_from_reduced(double* icov, 
									const NONZERO* const nonzero,
									const gsl_matrix* const reducedicov,
									const int nomega)
{
	let nreta = reducedicov->size1;
	let rowcol = nonzero->rowcol;
	forcount(i, nreta) {
		forcount(j, nreta) {
			let row = rowcol[i];
			let col = rowcol[j];
			let v = gsl_matrix_get(reducedicov, i, j);
			icov[row * nomega + col] = v;
		}
	}
}

/// After minimization the individual covariance matrix is calculated
/// using the derivative of predictions with respect to eta i.e.
/// the jacobian. This is the third term in the objective function.
/// The approach does take into account the changes in V for different
/// eta values, so it properly handles eta-sigma interaction.
static gsl_matrix* jacobian_alloc(const int nreta,
								  const double reta[static nreta],
								  const STAGE1_PARAMS* const params,
								  double* icov,
								  const int nobs)
{
	double* testeta = params->testeta;
	let nonzero = params->nonzero;
	let ievaluate_args = &params->ievaluate_args;
	let nrecord = ievaluate_args->nrecord;
	let popparam = &ievaluate_args->popparam;
	let gradient_step = params->stage1->gradient_step;
	double* eval_msec = params->eval_msec;

	assert(nreta > 0);
	assert(nrecord > 0);
	var f_plus_h = mallocvar(double, nrecord);
	var f_minus_h = mallocvar(double, nrecord);
	var yhatvar_plus_h = mallocvar(double, nrecord);
	var yhatvar_minus_h = mallocvar(double, nrecord);
	var logp_plus_h = mallocvar(double, nrecord);
	var logp_minus_h = mallocvar(double, nrecord);
	let nomega = popparam->nomega;
	assert(gradient_step != 0.);
	var J = gsl_matrix_alloc(nobs, nreta);

	let advanfuncs = ievaluate_args->advanfuncs;
	let record = ievaluate_args->record;
	let recordinfo = &advanfuncs->recordinfo;

	double xx[OPENPMX_OMEGA_MAX] = { };
	forcount(j, nreta) {
		memcpy(xx, reta, nreta * sizeof(double));
		let v = reta[j];

		/* use the omega diagonal for step size */
		var step = gradient_step;
		let i = nonzero->rowcol[j];
		let omega_var = icov[i * nomega + i];
		if (omega_var != 0.)
			step = sqrt(omega_var);
		step = fmax(step, gradient_step);
		/* TODO: this still needs to be verified that it is optimal compared
		 * to just using gradient_step, or even along the eigenvectors
		 * of icov. In that case we can get the objective function at the
		 * critical points basically for free. */

		/* step eta forward */
		let above = v + step;
		xx[j] = above;
		unreduce_eta(testeta, xx, nonzero);
		struct timespec t3;
		clock_gettime(CLOCK_MONOTONIC, &t3);
		individual_evaluate(ievaluate_args,
							0,				/* dont save imodel */
							0,				/* dont save predictvars */
							0,				/* dont save state */
							f_plus_h,		/* we need output */
							yhatvar_plus_h,
							logp_plus_h,
							0, 0, 0);		/* dont need to calculate objfn */
		timespec_duration(&t3, eval_msec);
		*(params->ineval) += 1;

		/* step eta backward */
		let below = v - step;
		xx[j] = below;
		unreduce_eta(testeta, xx, nonzero);
		clock_gettime(CLOCK_MONOTONIC, &t3);
		individual_evaluate(ievaluate_args,
							0,				/* dont save imodel */
							0,				/* dont save predictvars */
							0,				/* dont save state */
							f_minus_h,		/* we need output */
							yhatvar_minus_h,
							logp_minus_h,
							0, 0, 0);		/* dont need to calculate objfn */
		timespec_duration(&t3, eval_msec);
		*(params->ineval) += 1;

		/* calculate derivatives per observation, scaling by yhatvar */
		var iobs = 0;
		const RECORD* ptr = record;
		forcount(k, nrecord) {
			if (RECORDINFO_EVID(recordinfo, ptr) == 0) {
				var deriv = 0.;
				/* TODO: this can be better handling NAN, now if observation
				 * doesnt work, its assumed to be a logp observation */
				if (yhatvar_plus_h[k] != 0. && yhatvar_minus_h[k] != 0.) {
					let dv = RECORDINFO_DV(recordinfo, ptr);
					let upper = (f_plus_h[k] - dv) / sqrt(yhatvar_plus_h[k]);
					let lower = (f_minus_h[k] - dv) / sqrt(yhatvar_minus_h[k]);
					deriv = (upper - lower) / (above - below);
				} else {
					let upper = logp_plus_h[k];
					let lower = logp_minus_h[k];
					deriv = 0.5 * (upper - lower) / (above - below);
				}
				gsl_matrix_set(J, iobs, j, deriv);
				++iobs;
			}
			ptr = RECORDINFO_INDEX(recordinfo, ptr, 1);
		}
		assert(iobs == nobs);
	}
	free(f_plus_h);
	free(f_minus_h);
	free(yhatvar_plus_h);
	free(yhatvar_minus_h);
	free(logp_plus_h);
	free(logp_minus_h);

	return J;
}

static double stage1_focei_icov(const int nreta,
								const double reta[static nreta],
								const STAGE1_PARAMS* const params,
								gsl_matrix* const reducedicov,
								double* icov,
								const int nobs)
{
	let nonzero = params->nonzero;

	/* for now accumulate the inverse in reducedicov */
	let omegainverse = gsl_matrix_const_view_array(nonzero->inversedata, nreta, nreta);
	gsl_matrix_memcpy(reducedicov, &omegainverse.matrix);

	/* we made J such that tJ*J is tGi*invVi*Gi in Term 5 from Bae and Yim */
	/* multiply and accumulate omega inverse, all in one command */
	let J = jacobian_alloc(nreta, reta, params, icov, nobs);
	gsl_blas_dgemm(CblasTrans, CblasNoTrans, 1., J, J, 1., reducedicov);
	gsl_matrix_free(J);

	/* we have added the contribution of the population omega inverse with
	   the contribution from each individual to get the individual covariance,
	   well, the inverse of it. Now we have to invert to get the actual
	   individual covariance matrix */
	var saved_reducedicov = gsl_matrix_alloc(nreta, nreta);
	gsl_matrix_memcpy(saved_reducedicov, reducedicov);
	if (gsl_linalg_cholesky_decomp1(reducedicov) != GSL_SUCCESS) {
		forcount(i, nreta) {
			let val = gsl_matrix_get(saved_reducedicov, i, i);
			gsl_matrix_set(saved_reducedicov, i, i, val + 1e-6); 
		}
		gsl_matrix_memcpy(reducedicov, saved_reducedicov);
		gsl_linalg_cholesky_decomp1(reducedicov);
	}
	gsl_matrix_free(saved_reducedicov);
	let lndet = matrix_lndet_from_cholesky(reducedicov);
	gsl_linalg_cholesky_invert(reducedicov);

	return lndet;
}

/* Replace symmetric R (n x n) by the inverse of its nearest-PD version:
 * eigenvalues below eps * lambda_max are clamped up to that floor.
 * Returns ln det of the clamped matrix, or NAN if the eigensolver fails.
 * Drop-in replacement for the cholesky + lndet + invert block. */
static double matrix_eigen_clamp_invert(gsl_matrix* const R,
										const double eps,
										int* const nclamp)
{
	let n = R->size1;
	var work = gsl_eigen_symmv_alloc(n);
	var eval = gsl_vector_alloc(n);
	var evec = gsl_matrix_alloc(n, n);
	var W = gsl_matrix_alloc(n, n);
	let status = gsl_eigen_symmv(R, eval, evec, work);
	double lndet = NAN;
	if (status == GSL_SUCCESS) {
		double lmax = 0.;
		forcount(k, n)
			lmax = fmax(lmax, fabs(gsl_vector_get(eval, k)));
		let floor = eps * lmax;
		int nc = 0;
		lndet = 0.;
		gsl_matrix_memcpy(W, evec);
		forcount(k, n) {
			let ev = gsl_vector_get(eval, k);
			if (ev < floor)
				nc++;
			let l = fmax(fabs(ev), floor);	/* reflect, don't floor */
			lndet += log(l);
			var col = gsl_matrix_column(W, k);
			gsl_vector_scale(&col.vector, 1. / l);
		}
		gsl_blas_dgemm(CblasNoTrans, CblasTrans, 1., W, evec, 0., R);
		if (nclamp)
			*nclamp = nc;
	}
	gsl_matrix_free(W);
	gsl_matrix_free(evec);
	gsl_vector_free(eval);
	gsl_eigen_symmv_free(work);
	return lndet;
}

/* calculate individual variance covariance matrix */
static double stage1_laplace_icov(const int nreta,
								  const double reta[static nreta],
								  const STAGE1_PARAMS* const params,
								  gsl_matrix* const R,
								  double* icov,
								  const double f0)
{
	var testeta = params->testeta;
	let nonzero = params->nonzero;
	let ievaluate_args = &params->ievaluate_args;
	let nrecord = ievaluate_args->nrecord;
	let popparam = &ievaluate_args->popparam;
	let gradient_step = params->stage1->gradient_step;
	var eval_msec = params->eval_msec;

	assert(nreta > 0);
	assert(nrecord > 0);
	let nomega = popparam->nomega;
	assert(gradient_step != 0.);

	/* step size per parameter */
	double hstep[OPENPMX_OMEGA_MAX];
	forcount(j, nreta) {
		var step = gradient_step;
		let i = nonzero->rowcol[j];
		let omega_var = icov[i * nomega + i];
		if (omega_var != 0.)
			step = sqrt(omega_var);
//		hstep[j] = fmax(step, gradient_step);
		hstep[j] = fmax(0.2 * step, gradient_step);
	}

	/* do diagonal first */
	double xx[OPENPMX_OMEGA_MAX] = { };
	double obs_lndet;
	double obs_min2ll;
	double obs_logp;
	double eta_min2ll;
	struct timespec t3;
	forcount(j, nreta) {
		memcpy(xx, reta, nreta * sizeof(double));
		let v = reta[j];

		/* step eta forward */
		let above = v + hstep[j];
		xx[j] = above;
		unreduce_eta(testeta, xx, nonzero);
		clock_gettime(CLOCK_MONOTONIC, &t3);
		individual_evaluate(ievaluate_args,
							0,				/* dont save imodel */
							0,				/* dont save predictvars */
							0,				/* dont save state */
							0, 0, 0,		/* no output */
							&obs_lndet,	/* do need objfn */
							&obs_min2ll,
							&obs_logp);
		eta_min2ll = sample_min2ll(nreta, xx, nonzero);
		timespec_duration(&t3, eval_msec);
		*(params->ineval) += 1;
		let fplus = obs_lndet + obs_min2ll + obs_logp + eta_min2ll;

		/* step eta backward */
		let below = v - hstep[j];
		xx[j] = below;
		unreduce_eta(testeta, xx, nonzero);
		clock_gettime(CLOCK_MONOTONIC, &t3);
		individual_evaluate(ievaluate_args,
							0,				/* dont save imodel */
							0,				/* dont save predictvars */
							0,				/* dont save state */
							0, 0, 0,		/* no output */
							&obs_lndet,	/* do need objfn */
							&obs_min2ll,
							&obs_logp);
		eta_min2ll = sample_min2ll(nreta, xx, nonzero);
		timespec_duration(&t3, eval_msec);
		*(params->ineval) += 1;
		let fminus = obs_lndet + obs_min2ll + obs_logp + eta_min2ll;

		/* second derivative */
		let h = hstep[j];
		let hpp = (fplus - 2. * f0 + fminus) / (h * h);
		gsl_matrix_set(R, j, j, 0.5 * hpp);
	}

	forcount(i, nreta) {
		forcount(j, i) {
			let hi = hstep[i];
			let hj = hstep[j];

			/* both positive */
			memcpy(xx, reta, nreta * sizeof(double));
			xx[i] += hi;
			xx[j] += hj;
			unreduce_eta(testeta, xx, nonzero);
			clock_gettime(CLOCK_MONOTONIC, &t3);
			individual_evaluate(ievaluate_args,
								0,				/* dont save imodel */
								0,				/* dont save predictvars */
								0,				/* dont save state */
								0, 0, 0,		/* no output */
								&obs_lndet,	/* do need objfn */
								&obs_min2ll,
								&obs_logp);
			eta_min2ll = sample_min2ll(nreta, xx, nonzero);
			timespec_duration(&t3, eval_msec);
			*(params->ineval) += 1;
			let fpp = obs_lndet + obs_min2ll + obs_logp + eta_min2ll;

			/* one positive, one negative */
			memcpy(xx, reta, nreta * sizeof(double));
			xx[i] += hi;
			xx[j] -= hj;
			unreduce_eta(testeta, xx, nonzero);
			clock_gettime(CLOCK_MONOTONIC, &t3);
			individual_evaluate(ievaluate_args,
								0,				/* dont save imodel */
								0,				/* dont save predictvars */
								0,				/* dont save state */
								0, 0, 0,		/* no output */
								&obs_lndet,	/* do need objfn */
								&obs_min2ll,
								&obs_logp);
			eta_min2ll = sample_min2ll(nreta, xx, nonzero);
			timespec_duration(&t3, eval_msec);
			*(params->ineval) += 1;
			let fpm = obs_lndet + obs_min2ll + obs_logp + eta_min2ll;

			/* one negative, one positive */
			memcpy(xx, reta, nreta * sizeof(double));
			xx[i] -= hi;
			xx[j] += hj;
			unreduce_eta(testeta, xx, nonzero);
			clock_gettime(CLOCK_MONOTONIC, &t3);
			individual_evaluate(ievaluate_args,
								0,				/* dont save imodel */
								0,				/* dont save predictvars */
								0,				/* dont save state */
								0, 0, 0,		/* no output */
								&obs_lndet,	/* do need objfn */
								&obs_min2ll,
								&obs_logp);
			eta_min2ll = sample_min2ll(nreta, xx, nonzero);
			timespec_duration(&t3, eval_msec);
			*(params->ineval) += 1;
			let fmp = obs_lndet + obs_min2ll + obs_logp + eta_min2ll;

			/* both negative */
			memcpy(xx, reta, nreta * sizeof(double));
			xx[i] -= hi;
			xx[j] -= hj;
			unreduce_eta(testeta, xx, nonzero);
			clock_gettime(CLOCK_MONOTONIC, &t3);
			individual_evaluate(ievaluate_args,
								0,				/* dont save imodel */
								0,				/* dont save predictvars */
								0,				/* dont save state */
								0, 0, 0,		/* no output */
								&obs_lndet,	/* do need objfn */
								&obs_min2ll,
								&obs_logp);
			eta_min2ll = sample_min2ll(nreta, xx, nonzero);
			timespec_duration(&t3, eval_msec);
			*(params->ineval) += 1;
			let fmm = obs_lndet + obs_min2ll + obs_logp + eta_min2ll;

			/* set off-diagonal of symmetric R matrix based on samples */
			let hij = (fpp - fpm - fmp + fmm) / (4. * hi * hj);
			gsl_matrix_set(R, i, j, 0.5 * hij);
			gsl_matrix_set(R, j, i, 0.5 * hij);
		}
	}

	/* we have added the contribution of the population omega inverse with
	   the contribution from each individual to get the individual covariance,
	   well, the inverse of it. Now we have to invert to get the actual
	   individual covariance matrix */
	int nclamp;
	let lndet = matrix_eigen_clamp_invert(R, 1e-8, &nclamp);
	return lndet;
}

/* Here we refine the log-determinant of the individual covariance by
 * evaluating the objective at the ±1-SD points along each eigenvector
 * and estimating a new directional variance from the observed curvature.
 * The covariance matrix itself is left unchanged; only the scalar
 * icov_lndet that enters the objective is updated. */
static double stage1_icov_resample(const gsl_matrix * const reducedicov,
								   const int nreta,
								   const double reta[static nreta],
								   const double base_iobjfn,
								   const STAGE1_PARAMS* const stage1_params)
{
	/* eigenvalue decomposition of the current covariance */
	var ework = gsl_matrix_alloc(nreta, nreta);
	var eval  = gsl_vector_alloc(nreta);
	var evec  = gsl_matrix_alloc(nreta, nreta);
	var w     = gsl_eigen_symmv_alloc(nreta);
	gsl_matrix_memcpy(ework, reducedicov);
	gsl_eigen_symmv(ework, eval, evec, w);

	double testreta[OPENPMX_OMEGA_MAX] = { };
	let stage1 = stage1_params->stage1;
	const double tau_floor = 1e-12;		/* prevent non-positive or tiny curvatures */
	var sumlogvar = 0.;					/* will become log|covariance| */
	forcount(i, nreta) {
		/* step size = 1 SD under the current Gaussian approximation */
		var stepsize = sqrt(gsl_vector_get(eval, i));
		if (stepsize < stage1->gradient_step)
			stepsize = stage1->gradient_step;
		let s2 = stepsize * stepsize;

		/* + direction */
		forcount(j, nreta) {
			let v = gsl_matrix_get(evec, j, i);	/* eigenvectors are columns */
			testreta[j] = reta[j] + stepsize * v;
		}
		let f_plus  = stage1_evaluate_individual_iobjfn(nreta, testreta, (void*)stage1_params);
		let delta_plus = f_plus - base_iobjfn;

		/* - direction */
		forcount(j, nreta) {
			let v = gsl_matrix_get(evec, j, i);
			testreta[j] = reta[j] - stepsize * v;
		}
		let f_minus = stage1_evaluate_individual_iobjfn(nreta, testreta, (void*)stage1_params);
		let delta_minus = f_minus - base_iobjfn;

		/* directional information consistent with the ½-Hessian convention
		 * used elsewhere (R ≈ ½ ∇²f  ⇒  τ = Δ / s²) */
		double tau_plus  = delta_plus  / s2;
		double tau_minus = delta_minus / s2;

		tau_plus  = fmax(tau_plus,  tau_floor);
		tau_minus = fmax(tau_minus, tau_floor);

		/* average the two one-sided curvatures */
		let tau_new = 0.5 * (tau_plus + tau_minus);
		let var_new = 1.0 / tau_new;

		sumlogvar += log(var_new);
	}

	/* icov_lndet is the log-determinant of the *information* matrix,
	 * i.e. –log|covariance| */
	let icov_lndet = -sumlogvar;

	gsl_eigen_symmv_free(w);
	gsl_vector_free(eval);
	gsl_matrix_free(evec);
	gsl_matrix_free(ework);

	return icov_lndet;
}

/* NOTE: this function must be thread safe on the level of an individual */
/* idata_iwres_free(), idata_cwres_free(), and idata_npde_free() should
 * be called before scatter_threads() on this function */
void stage1_thread(INDIVID* const individ,
				   const ADVANFUNCS* const advanfuncs,
				   const POPMODEL* const popmodel,
				   const NONZERO* const nonzero,
				   const OPTIONS* const options,
				   const SCATTEROPTIONS* const scatteroptions)
{
	/* this function optimizes the full individual eta vector and the
	 * icov_lndet term which are both necessary for the objective function.
	 * In addition, the full (not reduced) individual covariance matrix
	 * is updated */
	let nomega = popmodel->nomega;
	let nreta = nonzero->n;
	double* icov = individ->icov;

	struct timespec t1;
	clock_gettime(CLOCK_MONOTONIC, &t1);

	/* reset result to nothing */
	individ->obs_min2ll = 0.;
	individ->obs_lndet = 0.;
	individ->eta_min2ll = 0.;
	individ->icov_lndet = 0.;
	individ->iobjfn = DBL_MAX;
	individ->obs_logp = 0.;

	/* do the evaluation in a test eta and copy back at the end */
	/* this has to be done because we may unreduce the eta and there we
		assume that it is OPENPMX_OMEGA_MAX wide, whereas in the INDIVID
		it is only nomega wide. We just have to copy back and forth. */
	int stage1_ineval = 0;
	double testeta[OPENPMX_OMEGA_MAX] = { };
	forcount(i, OPENPMX_OMEGA_MAX)
		testeta[i] = NAN;
	let stage1_params = (const STAGE1_PARAMS) {
		.testeta = testeta,
		.nonzero = nonzero,
		.ineval = &stage1_ineval,
		.stage1 = &options->estimate.stage1,
		.ievaluate_args = ievaluate_args_init(individ->record,
											  individ->nrecord,
											  advanfuncs,
											  popmodel->theta,
											  popmodel->ntheta,
											  testeta,
											  popmodel->nomega,
											  popmodel->sigma,
											  popmodel->nsigma,
											  scatteroptions->logstream),
		.nobs = individ->nobs,
		.eval_msec = &individ->eval_msec,
	};
	double reta[OPENPMX_OMEGA_MAX] = { };

	/* if no etas or observations, we cant do anything */
	/* we dont have anything to popmodel we just set all etas are zero
	 * because we know that is the minimum 
	 * so it might be interesting to make that possible as well */
	var ieta = individ->eta;
	bool all_eta_zero = true;
	if (nreta == 0 || individ->nobs == 0) {
		memset(ieta, 0, nomega * sizeof(double));
		memset(icov, 0, nomega * nomega * sizeof(double));
		memset(testeta, 0, nomega * sizeof(double)); /* we evaluate at zero eta */

	/* we have etas so we can minimize, start with the current value */
	} else {
		/* start with current value TODO: make this same across runs via besteta */ 
		memcpy(testeta, ieta, nomega * sizeof(double));
		
/// The inner (Stage 1) optimization only optimizes the first, second, 
/// and third terms in the objective function. The fourth term is not
/// dependant on the individual and the fifth term is calculated at the
/// minimum of the first three terms.

		/* optimize the individual eta, the result is written into stage1_params.testeta
		 * (which points to testeta right now) and is also written in reta as well and
		 * write the result back into the individual */
		all_eta_zero = estimate_individual_posthoc_eta(reta, &stage1_params, scatteroptions);
		memcpy(ieta, testeta, nomega * sizeof(double));

		/* eta likelihood for part of the objective function */
		/* functions for Bae and Yim objective function Term 3 */
		individ->eta_min2ll = sample_min2ll(nreta, reta, nonzero);
	}

	/* get all the results at the final eta results, fill in the individual yhat and yhatvar */
	/* TODO: maybe dont fill in the values if we will sample the ICOV later?
	   but we do need yhatvar for the calculation of the covariance second term */
	struct timespec t3;
	clock_gettime(CLOCK_MONOTONIC, &t3);
	individual_evaluate(&stage1_params.ievaluate_args,
						individ->imodel,
						individ->predictvars,
						individ->istate,
						individ->yhat,
						individ->yhatvar,
						0, 						/* dont need logp */
						&individ->obs_lndet,
						&individ->obs_min2ll,
						&individ->obs_logp);
	timespec_duration(&t3, &individ->eval_msec);
	++stage1_ineval;

	/* we cant do covariance matrix if we have no etas or observations */
	if (nreta == 0 || individ->nobs == 0) 
		return;

	/* compute inverse covariance of best fit */
	/* fill in the total individual covariance matrix */
	/* This needs the individual YHATVAR to be calculated whcih we
	 * did in the evaluate above */
	var reducedicov = gsl_matrix_alloc(nreta, nreta);
	let f0 = individ->obs_lndet +
			 individ->obs_min2ll +
			 individ->obs_logp +
			 individ->eta_min2ll;

	/* on first run, do it more than once to stabilize step sizes */
	let niter = (all_eta_zero || scatteroptions->stage1_evaluate) ? 4 : 1;
	forcount(i, niter) {

		/* regular icov calcualtion via first derivatives. This adds the
		 * contribution of the population omega inverse with the
		 * contribution from each individual to get the inverse individual
		 * covariance and then inverts that and writes icov back */
		let last_icov_lndet = individ->icov_lndet;
		if (options->estimate.stage1.laplace) {
			individ->icov_lndet = stage1_laplace_icov(nreta,
													  reta,
													  &stage1_params,
													  reducedicov,
													  icov,
													  f0);
		/* regular FOCEI with Jacobian outer-product */
		} else {
			individ->icov_lndet = stage1_focei_icov(nreta,
													reta,
													&stage1_params,
													reducedicov,
													icov,
													individ->nobs);
		} 

		/* if icov does not change, we can stop now */
		if (i > 0 && fabs(last_icov_lndet - individ->icov_lndet) < 0.01)
			break;
	}

	/* Here we refine the covariance matrix by taking samples at the
	 * inflection points (1 SD from center) and doing a weighted covariance
	 * matrix estimation. */
	if (options->estimate.stage1.eigensample) {
		let icov_resample_lndet = stage1_icov_resample(reducedicov,
													   nreta,
													   reta,
													   f0,
													   &stage1_params);
		if (gsl_finite(icov_resample_lndet))
			individ->icov_lndet = icov_resample_lndet;
		else
			warning(0, "icov resample lndet is not finite, ignoring\n");
	}
	

	/* finally write the icov from the reduced */
	write_icov_from_reduced(icov, nonzero, reducedicov, nomega);
	gsl_matrix_free(reducedicov);

	individ->ineval += stage1_ineval;
	timespec_duration(&t1, &individ->stage1_msec);
}

/* call after stage1_thread, uses individ->eta, DV, yhat and yhatvar */
/* idata_cwres_alloc() must be called before scatter_threads() to this function */
void stage1_cwres_thread(INDIVID* const individ,
						 const ADVANFUNCS* const advanfuncs,
						 const POPMODEL* const popmodel,
						 const NONZERO* const nonzero,
						 const OPTIONS* const options,
						 const SCATTEROPTIONS* const scatteroptions)
{
	let nomega = popmodel->nomega;
	let nreta = nonzero->n;
	let nrecord = individ->nrecord;
	let recordinfo = &advanfuncs->recordinfo;
	let h = options->estimate.stage1.gradient_step;
	double* cwres = individ->cwres;
	assert(cwres);

	forcount(k, nrecord)
		cwres[k] = NAN;
	if (nreta == 0 || individ->nobs == 0)
		return;

	double testeta[OPENPMX_OMEGA_MAX];
	forcount(i, OPENPMX_OMEGA_MAX)
		testeta[i] = NAN;
	memcpy(testeta, individ->eta, nomega * sizeof(double));
	let args = ievaluate_args_init(individ->record,
								   individ->nrecord,
								   advanfuncs,
								   popmodel->theta,
								   popmodel->ntheta,
								   testeta,
								   popmodel->nomega,
								   popmodel->sigma,
								   popmodel->nsigma,
								   scatteroptions ? scatteroptions->logstream : 0);
	double reta[OPENPMX_OMEGA_MAX] = { };
	reduce_eta(reta, testeta, nonzero);

	/* continuous observations: evid 0 and yhatvar > 0 */
	var idx = mallocvar(int, nrecord);
	var dv = mallocvar(double, nrecord);
	int m = 0;
	const RECORD* ptr = individ->record;
	forcount(k, nrecord) {
		if (RECORDINFO_EVID(recordinfo, ptr) == 0 && individ->yhatvar[k] > 0.) {
			dv[m] = RECORDINFO_DV(recordinfo, ptr);
			idx[m++] = k;
		}
		ptr = RECORDINFO_INDEX(recordinfo, ptr, 1);
	}
	if (m == 0) {
		free(idx);
		free(dv);
		return;
	}

	/* G = df/deta at eta-hat */
	var G = gsl_matrix_alloc(m, nreta);
	var fp = mallocvar(double, nrecord);
	var fm = mallocvar(double, nrecord);
	double xx[OPENPMX_OMEGA_MAX] = { };
	forcount(j, nreta) {
		memcpy(xx, reta, nreta * sizeof(double));
		xx[j] = reta[j] + h;
		unreduce_eta(testeta, xx, nonzero);
		individual_evaluate(&args, 0, 0, 0, fp, 0, 0, 0, 0, 0);
		xx[j] = reta[j] - h;
		unreduce_eta(testeta, xx, nonzero);
		individual_evaluate(&args, 0, 0, 0, fm, 0, 0, 0, 0, 0);
		forcount(r, m)
			gsl_matrix_set(G, r, j, (fp[idx[r]] - fm[idx[r]]) / (2. * h));
	}

	/* reduced omega, row-major nomega x nomega (see note below) */
	var Om = gsl_matrix_alloc(nreta, nreta);
	forcount(a, nreta) {
		forcount(b, nreta) {
			let r = nonzero->rowcol[a];
			let c = nonzero->rowcol[b];
			gsl_matrix_set(Om, a, b, popmodel->omega[r][c]);
		}
	}
	/* C = G Om G' + diag(yhatvar), z = y - (f - G eta) */
	var GO = gsl_matrix_alloc(m, nreta);
	var C = gsl_matrix_alloc(m, m);
	gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1., G, Om, 0., GO);
	gsl_blas_dgemm(CblasNoTrans, CblasTrans, 1., GO, G, 0., C);
	var z = gsl_vector_alloc(m);
	forcount(r, m) {
		let k = idx[r];
		gsl_matrix_set(C, r, r, gsl_matrix_get(C, r, r) + individ->yhatvar[k]);
		var Geta = 0.;
		forcount(j, nreta)
			Geta += gsl_matrix_get(G, r, j) * reta[j];
		gsl_vector_set(z, r, dv[r] - (individ->yhat[k] - Geta));
	}

	/* whiten with the Cholesky factor */
	if (gsl_linalg_cholesky_decomp1(C) == GSL_SUCCESS) {
		gsl_blas_dtrsv(CblasLower, CblasNoTrans, CblasNonUnit, C, z);
		forcount(r, m)
			cwres[idx[r]] = gsl_vector_get(z, r);
	}

	gsl_vector_free(z);
	gsl_matrix_free(C);
	gsl_matrix_free(GO);
	gsl_matrix_free(Om);
	gsl_matrix_free(G);
	free(fp);
	free(fm);
	free(dv);
	free(idx);
}

/* call after stage1_thread, uses DV, yhat and yhatvar */
/* idata_iwres_alloc() must be called before this function */
void stage1_iwres(INDIVID* const individ,
				  const ADVANFUNCS* const advanfuncs)
{
	let nrecord = individ->nrecord;
	let recordinfo = &advanfuncs->recordinfo;
	var iwres = individ->iwres;

	forcount(k, nrecord)
		iwres[k] = NAN;
	if (individ->nobs == 0)
		return;

	var ptr = individ->record;
	forcount(k, nrecord) {
		if (RECORDINFO_EVID(recordinfo, ptr) == 0 && individ->yhatvar[k] > 0.) {
			let dv = RECORDINFO_DV(recordinfo, ptr);
			iwres[k] = (dv - individ->yhat[k]) / sqrt(individ->yhatvar[k]);
		}
		ptr = RECORDINFO_INDEX(recordinfo, ptr, 1);
	}
}


