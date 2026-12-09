
# 🔍 Covariate analysis

This tutorial walks through covariate detection and model development using the
Schnider propofol dataset. At each step, we show the control-stream changes,
the objective-function values, and the diagnostic plots that guide the next
decision.

We assume OpenPMX is installed and the working directory is
`docs/tutorial/covariate_analysis`.

> [!NOTE]
> **Reference**
> Schnider T, Minto C, Gambus P, et al. The influence of method of administration and covariates on the pharmacokinetics of propofol in adult volunteers. *Anesthesiology* 1998; 88:1170–82.

---

## 🗺️ Model overview

| Step | Model Description | Control Stream |
|:---:|:---|:---|
| 1 | Base allometric model | `base_model.gr` |
| 2 | Compartmental allometry | `compartmental_allometry.gr` |
| 3 | Age effect on V2 | `age_v2.gr` |
| 4 | Sex effect on CL | `sex_cl.gr` |

---

## 📏 How changes are judged (AIC + Akaike weights)

Every model change is accepted or rejected using Akaike’s Information Criterion
and the multi-model inference framework of Burnham & Anderson.

> [!NOTE]
> **Reference**
> Burnham KP, Anderson DR. Multimodel inference: understanding AIC and BIC in model selection. Sociological methods & research. 2004 Nov;33(2):261-304.

**OBJFN**

OpenPMX reports an objective function that is (up to a constant)
minus twice the log-likelihood (FOCEI approximation). Lower is better.

**AIC**

$$
\mathrm{AIC} = \mathrm{OBJFN} + 2k
$$

where $k$ is the number of estimated parameters. Lower AIC is preferred.

**Relative likelihood and Akaike weights**

For any two models, the relative likelihood of model $i$ is

$$
\mathcal{L}(g_i\mid\mathrm{data}) = \exp\bigl(-\tfrac12\Delta_i\bigr),
\qquad
\Delta_i = \mathrm{AIC}_i - \mathrm{AIC}_{\min}.
$$

These values are normalised to Akaike weights that sum to one:

$$
w_i = \frac{\mathcal{L}(g_i\mid\mathrm{data})}{\sum_j \mathcal{L}(g_j\mid\mathrm{data})}.
$$

For a pairwise comparison, the weight of the inferior model is
$w = r/(1+r)$, where $r = \exp(-\frac12\Delta)$.

**Weight of evidence**

Burnham & Anderson's rule-of-thumb bands are rough benchmarks for reading $\Delta_i = \text{AIC}_i - \text{AIC}_{\min}$ (also used with $\text{AIC}_{c}$ or $\text{QAIC}_{c}$).

| ΔAIC | Support Level | Practical Interpretation |
|:---:|:---|:---|
| 0–2 | Substantial support | Serious contenders alongside the top model |
| 4–7 | Considerably less support | Still worth noting, rarely the main story |
| > 10 | Essentially no support | Safe to set aside relative to the top model |

**Pairwise model comparison acceptance rule**

A candidate is accepted only when its Akaike weight exceeds 0.95
(equivalently, the weight of the competing model is < 0.05).
This corresponds to an evidence ratio of 19 : 1 and
$\Delta\mathrm{AIC} \approx 5.89$.
The same threshold is used for both inclusion and reduction.

For a change that adds $\mathrm{df}$ parameters and decreases the OBJFN by $D$:

$$
\Delta\mathrm{AIC} = -D + 2\cdot\mathrm{df}.
$$

> [!IMPORTANT]
> AIC differences and Akaike weights are asymptotic approximations. They rely
> on the FOCEI approximation and, for variance components, may involve
> boundary parameters. Covariates are also screened by plots, so the formal
> threshold is only a guide. Pharmacological plausibility, effect size, and
> parameter stability remain essential.

---

## Step 1 – Base allometric model

The base model comes from a priori evidence. For propofol, we used
a three-compartment model with standard allometric scaling. There are ETAs on every
structural parameter, plus a proportional residual error.

```console
Base allometric model
$DATA(data.csv)
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3)
	const double SIZE = WT/70.;
	V1 = THETA(1) * SIZE * exp(ETA(1));
	V2 = THETA(2) * SIZE * exp(ETA(2)); 
	V3 = THETA(3) * SIZE * exp(ETA(3));
	CL = THETA(4) * pow(SIZE, 0.75) * exp(ETA(4));
	Q2 = THETA(5) * pow(SIZE, 0.75) * exp(ETA(5));
	Q3 = THETA(6) * pow(SIZE, 0.75) * exp(ETA(6));
$PREDICT(IPRED)
	IPRED = A(1)/V1;
	Y = IPRED * (1. + ERR(1));
$THETA
	{   1,   2,   10,  ESTIMATE     },
	{   5,   20,   50,  ESTIMATE     },
	{   20,   100,   1000,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   1,   5,  ESTIMATE     },
$OMEGA(0.1, 0.1, 0.1, 0.1, 0.1, 0.1)
$SIGMA(0.1)
$MAIN
	estimate();
```

Test the base model:

```bash
../../../openpmx base_model.gr
```

Estimation results:

```console
time 1.796 neval 723 objfn -3050.192295 nsig 3.1 nparam 13
```

This gives you the base a priori model that other models are compared against.

---

## Step 2 – Compartmental allometry

In standard allometry, compartment volumes (central and peripheral) scale linearly with body weight (exponent 1), while clearances
and intercompartmental distribution flows scale with body weight to the power of 0.75.

In compartmental allometry, between-subject variability in estimated peripheral volumes is treated as evidence of differences
in size for those peripheral compartments. The individualized peripheral compartment size is then used to individualize estimates of
intercompartmental clearances.

> [!NOTE]
> **Reference**
> Eleveld DJ, Proost JH, Cortínez LI, Absalom AR, Struys MM. A general purpose pharmacokinetic model for propofol. Anesthesia & analgesia. 2014 Jun 1;118(6):1221-37.

Compartmental allometry is applied to the peripheral compartments like this:

```console
	const double sizeV2 = V2/THETA(2);
	Q2 = THETA(5) * pow(sizeV2, 0.75) * exp(ETA(5));
	const double sizeV3 = V3/THETA(3);
	Q3 = THETA(6) * pow(sizeV3, 0.75) * exp(ETA(6));
```

Test the modified model:

```bash
../../../openpmx compartmental_allometry.gr
```

Estimation results:

```console
time 2.267 neval 941 objfn -3076.524609 nsig 3.1 nparam 13
```

Compared to the previous model `base_model.gr`:

| ΔOBJFN | ΔAIC | Prev. Weight | Decision |
|---:|---:|---:|:---:|
| −26.332 | -26.332 | 1.915e-06 | ✅ accepted |

With ths model comparison, there is essentially no support for the previous
model compared to the model with compartmental allometry. Based on this
strong evidence for compartmental allometry, we add it to the model.

---

## Step 3 – Age effect on V2

Looking at the previous model `compartmental_allometry.gr`, we can see a
clear relationship between ETA(2) and AGE.

![AGE vs ETA.2.](figure_compartmental_allometry_eta2_age.png)

We can test adding this relationship to `age_v2.gr`:

```console
	V2 = THETA(2) * SIZE * exp(ETA(2) + THETA(7)*(AGE-35.)); 
```

and add an extra theta:

```console
$THETA
	{   1,   2,   10,  ESTIMATE     },
	{   5,   20,   50,  ESTIMATE     },
	{   20,   100,   1000,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   1,   5,  ESTIMATE     },
	{   -0.1,   0,   0.1,  ESTIMATE     },
```

Test the modified model:

```bash
../../../openpmx age_v2.gr
```

Estimation results:

```console
time 1.244 neval 439 objfn -3101.148234 nsig 3.2 nparam 14
```

Compared to the previous model `compartmental_allometry.gr`:

| ΔOBJFN | ΔAIC | Prev. Weight | Decision |
|---:|---:|---:|:---:|
| −24.624 | -22.624 | 1.223e-05 | ✅ accepted |

With ths model comparison, there is essentially no support for the previous
model compared to the model with an Age effect on V2. Based on this
strong evidence for this covariate relationship, we add it to the model.

### Diagnostic check

To make sure the covariate relationship is captured properly, we can check
the relationship between ETA(2) and AGE in the updated model. If the covariate
adjustment works as expected, that earlier trend should disappear.

![AGE vs ETA.2.](figure_age_v2_eta2_age.png)

That's indeed what we see with the updated `age_v2.gr` model.

---

## Step 4 – Sex effect on clearance

Looking at the previous model `age_v2.gr`, we can see a
clear relationship between ETA(4) and CL.

![M1F2 vs ETA.4.](figure_sex_cl_eta4_sex.png)

We can add this relationship to `sex_cl.gr`:

```console
	CL = THETA(4) * pow(SIZE, 0.75) * exp(ETA(4) + THETA(8)*(M1F2-1.));
```

and add an extra theta:

```console
$THETA
	{   1,   2,   10,  ESTIMATE     },
	{   5,   20,   50,  ESTIMATE     },
	{   20,   100,   1000,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   1,   5,  ESTIMATE     },
	{   -0.1,   0,   0.1,  ESTIMATE     },
	{   -1,   0,   1,  ESTIMATE     },
```

Test the modified model:

```bash
../../../openpmx sex_cl.gr
```

Estimation results:

```console
time 1.649 neval 634 objfn -3106.164724 nsig 3.1 nparam 15
```

Compared to the previous model `age_v2.gr`:

| ΔOBJFN | ΔAIC | Prev. Weight | Decision |
|---:|---:|---:|:---:|
| −5.016 | -3.016 | 0.1812 | ❌ rejected |

We find some, but not strong, evidence that sex affects CL, so we leave this covariate
relationship out of the model.

---

## 📊 Summary

| Step | Candidate Change | ΔOBJFN | ΔAIC | Decision |
|:---:|:---|---:|---:|:---:|
| 2 | Compartmental allometry | −26.332 | -26.332 | ✅ accepted |
| 3 | Age effect on V2 | −24.624 | -22.624 | ✅ accepted |
| 4 | Sex effect on CL | −5.016 | -3.016 | ❌ rejected |

---

## 💡 Practical reminders

1. Start from a stable base model that already includes allometric scaling and a full set of ETAs.
2. Add only one covariate (or structural refinement) at a time.
3. Check ETA-versus-covariate plots after every run.
4. Center continuous covariates (e.g., AGE–35).
5. Go with the lower-AIC model, as long as the competing model’s Akaike weight drops below 0.05.
6. Always keep biological plausibility and effect size in mind too.

By cycling through estimation, visual checks, and one well-motivated
change at a time—judged by AIC and normalized Akaike weights—the covariate relationships come into view.
