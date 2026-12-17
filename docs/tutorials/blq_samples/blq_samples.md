# Samples below the limit of quantification (BLQ)

Concentrations below the lower limit of quantification (LLQ) of the assay are
not measured values. They are *censored*: all we know is that the
concentration was below the LLQ. Dropping them throws away information and,
because they are the lowest concentrations, biases the estimates. OpenPMX can
use them in the likelihood with `loglik_llq()`.

This tutorial takes the final model from the covariate analysis and covariance
step, makes some of the samples BLQ, and compares the estimates from three
analyses:

1. the full data (the most informative case),
2. the BLQ samples ignored,
3. the BLQ samples used in the likelihood.

> [!NOTE]
> **Reference**
>
> Schnider T, Minto C, Gambus P, et al. The influence of method of administration and covariates on the pharmacokinetics of propofol in adult volunteers. *Anesthesiology* 1998; 88:1170–82.
>
> Beal SL. Ways to fit a PK model with some data below the quantification limit. *Journal of Pharmacokinetics and Pharmacodynamics* 2001; 28:481–504.

---

## Study overview

| Step | Description | Control Stream | Figure |
|:---:|:---|:---|:---|
| 1 | Estimate the final model | `age_v2_remove_etaq2.gr` | |
| 2 | Simulate 100 datasets | `simulate100.gr` | |
| 3 | Re-estimate the full data | `reestimate.gr` | `fulldata.png` |
| 4 | Ignore the BLQ samples | `reestimate.gr` | `ignore_blq.png` |
| 5 | Use the BLQ samples | `reestimate_blq.gr` | `use_blq.png` |

---

## Step 1 – Full data

We first look at estimation accuracy with complete data. The final model 
from the covariance step (`docs\tutorials\covariancecovariance.md`)
(age on V2 and eta q2 fixed to 0) is estimated from `data.csv`. 

```c
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3)
	const double SIZE = WT/70.;
	V1 = THETA(1) * SIZE * exp(ETA(1));
	V2 = THETA(2) * SIZE * exp(ETA(2) + THETA(7)*(AGE-35.)); 
	V3 = THETA(3) * SIZE * exp(ETA(3));
	CL = THETA(4) * pow(SIZE, 0.75) * exp(ETA(4));
	const double sizeV2 = V2/THETA(2);
	Q2 = THETA(5) * pow(sizeV2, 0.75) * exp(ETA(5));
	const double sizeV3 = V3/THETA(3);
	Q3 = THETA(6) * pow(sizeV3, 0.75) * exp(ETA(6));
$PREDICT()
	const double IPRED = A(1)/V1;
	Y = IPRED * (1. + ERR(1));
$THETA
	{   1,   2,   10,  ESTIMATE     },
	{   5,   20,   50,  ESTIMATE     },
	{   20,   100,   1000,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   1,   5,  ESTIMATE     },
	{   -0.1,   0,   0.1,  ESTIMATE     },
$OMEGA(0.1, 0.1, 0.1, 0.1, 0, 0.1)
$SIGMA(0.1)
$MAIN
	estimate();
```

The simulation reloads the final estimates (thus theta, omega, and sigma
paramaters dont need to be repeated) and then calls `simulate();` 100 times.
Each simulation is written with `table();` to a new file, `simulate100.gr.table.1.txt` and so on.

```c
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3)
	const double SIZE = WT/70.;
	V1 = THETA(1) * SIZE * exp(ETA(1));
	V2 = THETA(2) * SIZE * exp(ETA(2) + THETA(7)*(AGE-35.)); 
	V3 = THETA(3) * SIZE * exp(ETA(3));
	CL = THETA(4) * pow(SIZE, 0.75) * exp(ETA(4));
	const double sizeV2 = V2/THETA(2);
	Q2 = THETA(5) * pow(sizeV2, 0.75) * exp(ETA(5));
	const double sizeV3 = V3/THETA(3);
	Q3 = THETA(6) * pow(sizeV3, 0.75) * exp(ETA(6));
$PREDICT()
	const double IPRED = A(1)/V1;
	Y = IPRED * (1. + ERR(1));
$MAIN
	reload(.filename="age_v2_remove_etaq2.gr.ext", .force=true, .silent=true);
	for (int i=0; i<100; i++) {
		simulate();
		table("ID,TIME,DV,AMT,RATE,EVID,AGE,WT,HT,M1F2,A1V2");
	}
```

The next step if re-estimation which also starts by reloading the final estimates, so the
theta, omega, and sigma parameters do not need to be repeated. Each estimation starts at the
true values, these will adjusted to fit the the particular dataset.

```c
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3)
	const double SIZE = WT/70.;
	V1 = THETA(1) * SIZE * exp(ETA(1));
	V2 = THETA(2) * SIZE * exp(ETA(2) + THETA(7)*(AGE-35.)); 
	V3 = THETA(3) * SIZE * exp(ETA(3));
	CL = THETA(4) * pow(SIZE, 0.75) * exp(ETA(4));
	const double sizeV2 = V2/THETA(2);
	Q2 = THETA(5) * pow(sizeV2, 0.75) * exp(ETA(5));
	const double sizeV3 = V3/THETA(3);
	Q3 = THETA(6) * pow(sizeV3, 0.75) * exp(ETA(6));
$PREDICT()
	const double IPRED = A(1)/V1;
	Y = IPRED * (1. + ERR(1));
$MAIN
	reload(.filename="age_v2_remove_etaq2.gr.ext", .force=true, .silent=true);
	estimate();
```

The values used for simulation are the "truth", shown as dashed vertical lines.
Each curve is the density of the 100 estimates, scaled to a maximum of 1.

![Estimates from the full data](fulldata.png)

The estimates are centred close to the true values. The width of each curve is
the uncertainty we have with this study design even when nothing is censored,
so it is the benchmark for the next two analyses.

---

## Step 2 – Making samples BLQ

For each simulated dataset the LLQ is set to the 15% quantile of the observed
concentrations, so `BLQVAL` differs slightly between datasets. Observations
below it get `DV = BLQVAL` and `BLQ = 1`. Two files are written:

| File | Contents |
|:---|:---|
| `*.blq.txt` | All records, BLQ samples flagged |
| `*.ignore_blq.txt` | BLQ records removed |

---

## Step 3 – Ignoring the BLQ samples

The unmodified model is estimated from the `*.ignore_blq.txt` files. This ignores
the BLQ samples.

![Estimates ignoring BLQ samples](ignore_blq.png)

Several parameters are now biasd:

| Parameter | Meaning | Truth | Typical estimate |
|:---|:---|---:|---:|
| `THETA(3)` | V3 | 254 | about 330 |
| `THETA(6)` | Q3 | 0.88 | about 1.02 |
| `THETA(4)` | CL | 1.96 | about 1.82 |
| `THETA(8)` | Residual error | 0.231 | about 0.227 |

The low concentrations mostly occur where the slow peripheral compartment
plays a strong role in the concentrtion observation. At those times only 
the samples that happen to be high remain, so concentrations appear to 
decline more slowly than they really do. The model explains this with a 
larger V3 and Q3 and a lower clearance.

The estimates of `OMEGA(3,3)` are also much more spread out. `THETA(1)`,
`THETA(2)` and their variances are hardly affected, because they are determined
by early samples that are well above the LLQ.

---

## Step 4 – Using the BLQ samples

For a BLQ record the likelihood is the probability that the observation falls
below the LLQ, given the prediction and the residual standard deviation:

$$
L_{\mathrm{BLQ}} = \Phi\left(\frac{\mathrm{LLQ} - \mathrm{IPRED}}{W}\right)
$$

where $\Phi$ is the standard normal cumulative distribution function. This is
known as the M3 method (Beal, 2001). `loglik_llq()` returns the logarithm of
this probability. Assign it to `loglik` for BLQ records, and predict `Y` as
usual for all others:

```c
$PREDICT()
	const double IPRED = A(1)/V1;
	if (BLQ == 0) {
		Y = IPRED * (1. + ERR(1));
	} else {
		const double W = IPRED * sqrt(SIGMA(1));
		loglik = loglik_llq(BLQVAL, IPRED, W);
	}
```

The standard deviation of the observation `W` needs to be available to `loglik_llq()` and 
is calculated from the estimate of sigma. With a purely proportional 
error, `W` is zero when `IPRED` is zero, so this model assumes that no 
BLQ samples are taken before the first dose.

```c
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3)
	const double SIZE = WT/70.;
	V1 = THETA(1) * SIZE * exp(ETA(1));
	V2 = THETA(2) * SIZE * exp(ETA(2) + THETA(7)*(AGE-35.)); 
	V3 = THETA(3) * SIZE * exp(ETA(3));
	CL = THETA(4) * pow(SIZE, 0.75) * exp(ETA(4));
	const double sizeV2 = V2/THETA(2);
	Q2 = THETA(5) * pow(sizeV2, 0.75) * exp(ETA(5));
	const double sizeV3 = V3/THETA(3);
	Q3 = THETA(6) * pow(sizeV3, 0.75) * exp(ETA(6));
$PREDICT()
	const double IPRED = A(1)/V1;
	if (BLQ == 0) {
		Y = IPRED * (1. + ERR(1));
	} else {
		const double W = IPRED * sqrt(SIGMA(1));
		loglik = loglik_llq(BLQVAL, IPRED, W);
	}
$MAIN
	reload(.filename="age_v2_remove_etaq2.gr.ext", .force=true, .silent=true);
	estimate();
```

The model taking BLQ samples into account is estimated from the `*.blq.txt` files.

![Estimates using BLQ samples](use_blq.png)

The bias in `THETA(3)`, `THETA(4)`, `THETA(6)` and `THETA(8)` is largely
removed, and these curves are again centred near the truth.

The curves for `THETA(3)` and `THETA(6)` remain wider than with the full data.
A BLQ sample provides less information than a measured one, no method can recover that
information. `OMEGA(3,3)` improves, but still has more estimates close to zero
than with the full data.

---

## Summary

| Analysis | Bias | Precision |
|:---|:---|:---|
| Full data | Little | Best |
| BLQ ignored | Clear for V3, Q3 and CL | Reduced |
| BLQ in likelihood | Little for `THETA` | Good for V1, reduced for V3 and Q3 |

---

## Practical reminders

1. Do not simply delete BLQ samples; flag them and keep them in the dataset.
2. Set `DV` or a separate column to the LLQ, and pass that value to `loglik_llq()`.
3. The current estimates of variance are available as \`SIGMA(..)\` and thus the
	standard deviation as \`sqrt(SIGMA(..))\`.
4. Using BLQ samples removes bias, but does not restore the lost precision.
5. Check variance parameters carefully; those for poorly observed compartments may collapse towards zero.
