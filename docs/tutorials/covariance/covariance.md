# Covariance step

After a model has been estimated, the natural next question is: how certain are we of the parameter values?
Point estimates alone do not answer that. The covariance step supplies approximate lower and upper limits
for every estimated parameter, so you can see at a glance which values are tightly constrained by the data
and which are only weakly supported.

You request the covariance step with a single call in the `$MAIN` section:

```c
$MAIN
	estimate();
	covariance();
```

OpenPMX then computes an approximate covariance matrix of the parameter
estimates and translates it into limits that correspond to a fixed change in the objective function.

---

## How the limits are obtained

By default the covariance matrix is formed with the **sandwich estimator**

$$
R^{-1}\, S\, R^{-1}
$$

where

- $R$ is the curvature (Hessian) of the objective function at the final estimate, and
- $S$ is the cross-product of the individual subject gradients.

The sandwich form is more robust than either matrix alone when the model
is imperfectly specified. If the model is believed to be correct, you may
prefer the pure Hessian-based ($R$) or gradient-based ($S$) estimator; both options are available.

Once the covariance matrix has been constructed, OpenPMX constructs, for
each parameter, the interval of values that would raise the objective function
by a prescribed amount $\Delta\mathrm{OFV}$. The default is

$$
\Delta\mathrm{OFV} = 6.63
$$

which, for a single parameter under the usual asymptotic $\chi^2_1$ approximation, corresponds roughly to a 99 % confidence level. For the more conventional 95 % level you can request

```c
covariance(.dobjfn=3.84);
```

The resulting table is written to a `.cov.limits` file. Each row reports
the parameter type and index, the lower limit, the point estimate, the
upper limit, and the $\Delta\mathrm{OFV}$ that was used.

### Problem solving

A covariance matrix must be positive-definite (all eigenvalues positive)
because the diagonal elements represent variances. The $S$ matrix is positive
semi-definite by construction; with very few individuals it can be rank-deficient
or numerically ill-conditioned. The $R$ matrix (Hessian) can become
non-positive-definite when the objective-function surface is noisy, flat, or
when the optimiser has not fully converged.

To select the $S$ matrix use:
```c
covariance(.type=COVARIANCE_S_MATRIX);
```

To select the $R$ matrix use:
```c
covariance(.type=COVARIANCE_R_MATRIX);
```

### Condition number

Even when both $S$ and $R$ are positive-definite they may still be nearly
rank-deficient. This is diagnosed by the **condition number** of the estimated
correlation matrix (the covariance matrix scaled to a unit diagonal): the ratio
of its largest to its smallest eigenvalue.

| Condition number | Interpretation |
|:----------------:|:---------------|
| < 100            | Excellent; parameters are well separated and the matrix is numerically stable |
| 100 – 1000      | Acceptable for most purposes |
| 1S000 – 10000   | Caution; some parameters (or linear combinations of them) are poorly determined |
| > 10000         | Serious numerical problems; the covariance matrix is effectively singular |

A large condition number usually means that the data contain little or no
information about one or more directions in parameter space. Typical causes
include:

- an unused or over-parameterised THETA,
- two (or more) collinear parameters that only the sum (or another linear
  combination) is identifiable,
- a variance component (OMEGA) that is estimated near zero and is therefore
  weakly supported by the data,
- highly correlated random effects or residual structures.

When the condition number exceeds roughly 10 000 the reported standard errors
and confidence limits become unreliable. In that situation OpenPMX also
prints the near-null subspace of the $S$ and/or $R$ matrices (see the
`.cov` file). The directions listed there identify exactly which parameters
(or combinations of parameters) are responsible for the singularity.

Practical remedies are:

1. Remove or fix a parameter that is confined to the near-null space. For a
   collinear pair, remove or fix only one of the two.
2. Re-parameterise collinear effects so that only identifiable combinations remain.
3. Simplify the random-effects structure (e.g. fix a poorly determined OMEGA to zero).
4. Obtain richer data if the scientific question genuinely requires the
   problematic parameter.

> [!TIP]
> The covariance-determined parameter limits are approximate. They assume that the objective function
> behaves locally like a smooth, symmetric quadratic. When a parameter is poorly
> determined, or when the likelihood surface is asymmetric, the approximation
> can be optimistic. Formal model comparison (likelihood-ratio or similar tests)
> does not rely on that assumption and should be preferred for deciding whether
> a term belongs in the model.

---

## Example data and models

The illustrations use the Schnider propofol data set and two models taken from the covariate-analysis tutorial (`/docs/tutorials/covariate_analysis`).

> [!NOTE]
> **Reference**
>
> Schnider T, Minto C, Gambus P, et al. The influence of method of administration and covariates on the pharmacokinetics of propofol in adult volunteers. *Anesthesiology* 1998; 88:1170–82.

---

## Model from covariate analysis (age on V2)

We begin with the last model retained in the covariate analysis. The only change is the addition of `covariance();` immediately after `estimate();`.

<details>
<summary><code>age_v2.gr</code></summary>

```c
$DATA(data.csv)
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
	{   -0.1,   0,   0.1,  ESTIMATE     },
$OMEGA(0.1, 0.1, 0.1, 0.1, 0.1, 0.1)
$SIGMA(0.1)
$MAIN
	estimate();
	covariance();
```

</details>

Run the model and the estimation results are:

```console
time 1.556 neval 542 objfn -3101.150576 nsig 3.2 nparam 14
```

The covariance step calculates the condition number of the correlation matrix.
For this model it is 175.918. This number indicates
a well-defined parameter estimation.

The parameter limits appear in `age_v2.gr.cov.limits`:

```console
         TYPE        INDEX                    LOWER                    VALUE                    UPPER                   DOBJFN
        theta            1         4.04006566360008       5.4483629558702118       6.8566602481403436       6.6348966010212109
        theta            2       24.663354513010624       29.184636108554013       33.705917704097395       6.6348966010212109
        theta            3       196.89458286698991        259.6306647515047       322.36674663601951       6.6348966010212109
        theta            4       1.8033821619315085       1.9525067681535704       2.1016313743756325       6.6348966010212109
        theta            5       1.2945291570287425       1.6880129219832043       2.0814966869376659       6.6348966010212109
        theta            6      0.77333378003493458      0.87548279702150633      0.97763181400807808       6.6348966010212109
        theta            7    -0.026018082290940631    -0.016876904282740052   -0.0077357262745394728       6.6348966010212109
        sigma            1      0.04296656749323665     0.052413211169310303     0.063936797034371953       6.6348966010212109
        omega            1     0.011926839715105013     0.057412281761591404      0.27636575788788831       6.6348966010212109
        omega            2    0.0033876422602844031     0.015049418455648151     0.066856231694957358       6.6348966010212109
        omega            3     0.009274545500483837     0.030272294173461937     0.098809348067440059       6.6348966010212109
        omega            4     0.010040522511031665     0.019849496577648743     0.039241236096347859       6.6348966010212109
        omega            5   0.00059377104226266189     0.020144407977352428       0.6834236496472843       6.6348966010212109
        omega            6    0.0043470865814086244     0.018674441817664676     0.080222643526998649       6.6348966010212109
```

### Reading the table

Several patterns are worth noticing:

- **Structural parameters (THETA(1)–THETA(6))** are all comfortably away from zero and have relatively narrow relative intervals. Clearance (THETA(4)) is especially well determined.
- **Age effect on V2 (THETA(7))** is negative and its interval does not include zero, consistent with the earlier decision to retain the covariate.
- **Residual variance (SIGMA)** is tightly estimated.
- **Inter-individual variances (OMEGA)** show a wide range of precision.
- **OMEGA(5) is particularly poorly determined.**
  Its upper limit is more than an order of magnitude larger than the point estimate.

The covariance step therefore confirms that the structural parameters and the retained age effect are supported, while also highlighting which variance terms remain uncertain.

Wide intervals are common for variance components when the data contain limited information about that random effect.

---

## Explore a borderline covariate: sex on CL

During the covariate analysis a model that added sex as a covariate on
clearance was examined. The objective-function improvement was modest
and the formal test did not retain the term. Running the same model with
the covariance step lets us see what the approximate limits alone would
have suggested.

<details>
<summary><code>sex_cl.gr</code></summary>

```c
$DATA(data.csv)
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3)
	const double SIZE = WT/70.;
	V1 = THETA(1) * SIZE * exp(ETA(1));
	V2 = THETA(2) * SIZE * exp(ETA(2) + THETA(7)*(AGE-35.)); 
	V3 = THETA(3) * SIZE * exp(ETA(3));
	CL = THETA(4) * pow(SIZE, 0.75) * exp(ETA(4) + THETA(8)*(M1F2-1.));
	const double sizeV2 = V2/THETA(2);
	Q2 = THETA(5) * pow(sizeV2, 0.75) * exp(ETA(5));
	const double sizeV3 = V3/THETA(3);
	Q3 = THETA(6) * pow(sizeV3, 0.75) * exp(ETA(6));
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
	{   -0.1,   0,   0.1,  ESTIMATE     },
	{   -1,   0,   1,  ESTIMATE     },
$OMEGA(0.1, 0.1, 0.1, 0.1, 0.1, 0.1)
$SIGMA(0.1)
$MAIN
	estimate();
	covariance();
```

</details>

Run the model and the estimation results are:

```console
time 1.823 neval 598 objfn -3106.164234 nsig 3.1 nparam 15
```

The parameter limits are written to `sex_cl.gr.cov.limits`:

```console
         TYPE        INDEX                    LOWER                    VALUE                    UPPER                   DOBJFN
        theta            1       4.1605655317787278       5.4441742127522179       6.7277828937257089       6.6348966010212109
        theta            2       24.724708922929214       29.120509453104031       33.516309983278845       6.6348966010212109
        theta            3       198.75233592635104       260.53026288963645       322.30818985292183       6.6348966010212109
        theta            4        1.640992650859888        1.839772930519221        2.038553210178554       6.6348966010212109
        theta            5        1.276447517825418       1.6822068630187765       2.0879662082121349       6.6348966010212109
        theta            6        0.771331596651323      0.87467680175931661      0.97802200686731022       6.6348966010212109
        theta            7    -0.025990112476614202    -0.016670421415580103   -0.0073507303545460034       6.6348966010212109
        theta            8     -0.01280857459636664      0.12841081251290531      0.26963019962217727       6.6348966010212109
        sigma            1     0.042911813649507621     0.052400662431268077     0.063987727148121024       6.6348966010212109
        omega            1      0.01284248261437488     0.058051618046296688      0.26240957134105936       6.6348966010212109
        omega            2    0.0034374701172416576     0.015458803273361058     0.069520487595173597       6.6348966010212109
        omega            3    0.0084184202816516059     0.029516376876926022      0.10348930972709874       6.6348966010212109
        omega            4    0.0068801072486987178     0.015893404824505394     0.036714590017966273       6.6348966010212109
        omega            5   0.00059285435132745018     0.020762621383066289      0.72713718931356908       6.6348966010212109
        omega            6    0.0045617320902851602     0.018254038294808331     0.073044603995474772       6.6348966010212109
```

The interval for THETA(8) does not cross zero. A naive reading of the limits
alone might therefore suggest a statistically supported sex effect.
However, it should be noted that:

1. The lower limit lies very close to zero relative to the magnitude of
   the point estimate. The relationship, if real, is weak.
2. Adding the term lowers the objective function by 5.014. This passes
   the 5 % likelihood-ratio criterion (3.84) but not the 1 % criterion (6.63),
   and ΔAIC is -3.014. The covariate analysis judged this evidence too weak
   and did not retain the term.

This example illustrates the general principle that covariance-derived limits
are a useful diagnostic for precision, but they are not a substitute for
formal model comparison when the scientific question is whether a parameter
(or a covariate) should be present at all.

---

## Explore model simplification: remove OMEGA(5) from age on V2 model

If an inter-individual variance component is poorly determined then its
estimate may not be informed by the data. Often such variance components
can be removed from the model. This reduces model complexity which may
be beneficial.

A variance component is removed from the model by setting its variance to 0.
Then it will not be estimated from the data. The modified `$OMEGA` block is:

```console
$OMEGA(0.1, 0.1, 0.1, 0.1, 0, 0.1)
```

Run the model and the estimation results are:

```console
time 1.240 neval 541 objfn -3101.258252 nsig 3.0 nparam 13
```

Fixing OMEGA(5) to zero raises the objective function by only 0.108, and ΔAIC
(without OMEGA(5) minus with OMEGA(5)) is -2.108. The Akaike weight of the model that
includes OMEGA(5) is 0.258.

Burnham & Anderson's rule-of-thumb bands are rough benchmarks for
reading $\Delta_i = \text{AIC}_i - \text{AIC}_{\min}$.

| ΔAIC | Support Level | Practical Interpretation |
|:---:|:---|:---|
| 0–2 | Substantial support | Serious contenders alongside the top model |
| 4–7 | Considerably less support | Still worth noting, rarely the main story |
| > 10 | Essentially no support | Safe to set aside relative to the top model |

The models with and without OMEGA(5) are practically indistinguishable. The model
without OMEGA(5) is preferred because it is simpler.

Examining this model further the parameter limits are written to `age_v2_remove_etaq2.gr.cov.limits`:

```console
         TYPE        INDEX                    LOWER                    VALUE                    UPPER                   DOBJFN
        theta            1       4.2007812827138284       5.4820659167541619       6.7633505507944953       6.6348966010212109
        theta            2       24.629710393130726       29.029980540809603       33.430250688488478       6.6348966010212109
        theta            3       205.07480967646862       254.77586866957583       304.47692766268295       6.6348966010212109
        theta            4       1.8118547348985914       1.9578120857995227       2.1037694367004538       6.6348966010212109
        theta            5       1.4364354500674876       1.7216901008678698       2.0069447516682519       6.6348966010212109
        theta            6      0.77935711469131319       0.8814318826964731      0.98350665070163301       6.6348966010212109
        theta            7    -0.025357654179641601    -0.018145386121382709    -0.010933118063123831       6.6348966010212109
        sigma            1     0.044855265316896605     0.053479011574969385     0.063760734862008922       6.6348966010212109
        omega            1     0.014863448048413278     0.057287907455280611      0.22080370112742109       6.6348966010212109
        omega            2    0.0035091566666373068     0.017219097032642468     0.084492466648312656       6.6348966010212109
        omega            3    0.0083373466936209409      0.02882677964567874     0.099669985581422316       6.6348966010212109
        omega            4    0.0098316806052584707     0.019358102570703157     0.038115165675483467       6.6348966010212109
        omega            6    0.0060118672723730327      0.02200893328428297     0.080572827437159489       6.6348966010212109
```

We can see that the remaining parameters are estimated to a good precision.

---

## Explore parameter identifiability: unused THETA

If we inadvertently include a THETA value in a model that is not determined
by the data this may not be immediately evident at model estimation. Let us
explore adding an unused THETA to the age on V2 model and perform estimation
and calculation of the covariance matrix. The only change is appending to the `$THETA`
block:

```console
	{   -0.1,   0,   0.1,  ESTIMATE     },
```

Run the model and the estimation results are:

```console
time 2.675 neval 990 objfn -3101.150338 nsig 3.2 nparam 15
```

Note that the objective function is essentially unchanged, with a difference of only 0.000.
This does not immediately identify the extra THETA as undetermined. However, examining the
covariance limits:

```console
         TYPE        INDEX                    LOWER                    VALUE                    UPPER                   DOBJFN
        theta            1       4.0355876171470095         5.44100387462613       6.8464201321052505       6.6348966010212109
        theta            2       24.648324677855101       29.165853837166555       33.683382996478009       6.6348966010212109
        theta            3       197.19851483870804       259.28385830641548       321.36920177412298       6.6348966010212109
        theta            4       1.8033764924612137       1.9525411194732225       2.1017057464852313       6.6348966010212109
        theta            5        1.302462086433642       1.6895788726829244       2.0766956589322065       6.6348966010212109
        theta            6      0.77377396658119302      0.87566755847247668      0.97756115036376034       6.6348966010212109
        theta            7    -0.025934362398920718    -0.016941038025437061   -0.0079477136519534031       6.6348966010212109
        theta            8     -0.10000000000000001     0.016766701600486433      0.10000000000000001       6.6348966010212109
        sigma            1     0.043024776360512058     0.052444400994623108     0.063926310101849682       6.6348966010212109
        omega            1     0.011990134363516765     0.056939948875358776      0.27040212224757176       6.6348966010212109
        omega            2    0.0032960940411054626     0.014858907524313328     0.066984476189898556       6.6348966010212109
        omega            3    0.0091453510891482195     0.029986020803018033     0.098318963901338471       6.6348966010212109
        omega            4      0.01005485534741085     0.019916796130514676      0.03945146443172156       6.6348966010212109
        omega            5   0.00061270739341132943      0.01964769928984024      0.63004313565518477       6.6348966010212109
        omega            6    0.0045009417119306495     0.018966758480301448     0.079925035753413337       6.6348966010212109
```

We can see that the confidence limits of `THETA(8)` match its upper and lower bounds.
This indicates that the parameter is not identifiable from this data.

Similarly, the condition number of the correlation matrix is 7.09901e+16.
A condition number exceeding 10 000 indicates numerical issues in identifying a full-rank covariance.

It is also possible to identify non-informative parameters by looking at the `.cov` output file.
For this model, that run contains the text:

```console
S near-null subspace: 1 of 15 eigenvalue(s) in [0, 1e-07 x largest |eigenvalue|]
    PARAMETER NULLSPACE_CONTRIB
     THETA(8)            1
   OMEGA(5,5)  1.09485e-29
   OMEGA(1,1)  7.47914e-30
   OMEGA(3,3)  6.46141e-30
   OMEGA(6,6)  5.76957e-30
   OMEGA(2,2)  5.10149e-30
     THETA(1)  5.70711e-31
     THETA(2)  4.18397e-31
     THETA(5)  2.14878e-31
   OMEGA(4,4)  1.90764e-31
     THETA(3)  1.04953e-31
     THETA(7)  3.01579e-32
     THETA(4)  2.47318e-32
     SIGMA(1)  1.67062e-32
     THETA(6)  1.57992e-33
R near-null subspace: 1 of 15 eigenvalue(s) in [0, 1e-05 x largest |eigenvalue|]
    PARAMETER NULLSPACE_CONTRIB
     THETA(8)            1
   OMEGA(6,6)  1.04855e-20
   OMEGA(2,2)   7.2797e-21
   OMEGA(3,3)  3.77498e-21
   OMEGA(5,5)  2.81445e-21
     THETA(2)  2.18818e-21
     THETA(5)  5.49937e-22
   OMEGA(4,4)  3.54602e-22
   OMEGA(1,1)  3.38384e-22
     THETA(1)  1.22462e-22
     THETA(3)  1.18224e-22
     THETA(7)  1.84523e-23
     THETA(4)  1.27384e-23
     SIGMA(1)  8.60341e-24
     THETA(6)  5.32755e-24
```

The listing shows every parameter. A NULLSPACE_CONTRIB near 1 marks a parameter
that is not identified. This indicates that THETA(8) does not play a role in either the $S$ or $R$ matrices for the
covariance matrix estimation.

---

## Explore parameter identifiability: collinear THETA values

THETA values can also have identifiability issues if the parameters are
collinear. For this example we modify the age on V2 model by splitting
THETA(7) into two values, THETA(7) and THETA(8). The data are informative
for the sum THETA(7)+THETA(8) but not for each value separately.

We demonstrate this by modifying the age covariate line to be determined by both THETA(7) and THETA(8):

```console
	V2 = THETA(2) * SIZE * exp(ETA(2) + (THETA(7)+THETA(8))*(AGE-35.)); 
```

And also appending a THETA(8) line:

```console
	{   -0.1,   0,   0.1,  ESTIMATE     },
```

Run the model and the estimation results are:

```console
time 2.192 neval 732 objfn -3101.147124 nsig 2.8 nparam 15
```

Note that the objective function is essentially unchanged, with a difference of only 0.003.
This does not immediately identify THETA(7) and THETA(8) as collinear. However, examining the
covariance limits:

```console
         TYPE        INDEX                    LOWER                    VALUE                    UPPER                   DOBJFN
        theta            1       3.9471990382236837       5.4451387808097129       6.9430785233957426       6.6348966010212109
        theta            2       22.635422518349422       29.159167056235038       35.682911594120654       6.6348966010212109
        theta            3       180.13410991351267       260.19508406917197       340.25605822483129       6.6348966010212109
        theta            4       1.8070775926999256       1.9515052077295965       2.0959328227592673       6.6348966010212109
        theta            5       0.9054187906569392       1.6847157600625362       2.4640127294681333       6.6348966010212109
        theta            6      0.76199627878998577       0.8751864675118971      0.98837665623380855       6.6348966010212109
        theta            7    -0.099999999915837731    0.0015635581966903372     0.099999999954970248       6.6348966010212109
        theta            8    -0.099999999984602919    -0.018346205021382053     0.099999976313532468       6.6348966010212109
        sigma            1     0.042651680072328432     0.052379067898340834     0.064324939820576271       6.6348966010212109
        omega            1    0.0063773041307446238     0.058140882453628084      0.53006131481013496       6.6348966010212109
        omega            2     3.92499431613825e-05     0.014902410706348778       5.6581443684535566       6.6348966010212109
        omega            3     0.009124859962001193     0.030065165330065514     0.099060606966940662       6.6348966010212109
        omega            4     0.010163993205829605     0.019920651632227435     0.039042958157917772       6.6348966010212109
        omega            5   9.2585712140409124e-05     0.020714796684236085       4.6346546540408973       6.6348966010212109
        omega            6    0.0041020625733705829      0.01878246339039601     0.086000865345574981       6.6348966010212109
```

We can see that the confidence limits of both `THETA(7)` and `THETA(8)` match their upper and lower bounds.
This indicates that both parameters are not identifiable from this data.

Similarly, the condition number of the correlation matrix is 3.13457e+10.
A condition number exceeding 10 000 indicates numerical issues in identifying a full-rank covariance.

It is also possible to identify non-informative parameters by looking at the `.cov` output file.
For this model, that run contains the text:

```console
S near-null subspace: 1 of 15 eigenvalue(s) in [0, 1e-07 x largest |eigenvalue|]
    PARAMETER NULLSPACE_CONTRIB
     THETA(8)     0.500007
     THETA(7)     0.499993
   OMEGA(1,1)  1.00699e-08
   OMEGA(6,6)  9.33577e-09
   OMEGA(3,3)  6.51224e-09
     THETA(2)  1.31482e-09
   OMEGA(4,4)  7.97216e-10
   OMEGA(2,2)  5.39435e-10
   OMEGA(5,5)  5.04394e-10
     THETA(4)  2.26273e-10
     THETA(3)  1.71682e-10
     THETA(6)  1.48028e-10
     THETA(1)  1.25658e-10
     THETA(5)  6.17569e-11
     SIGMA(1)  1.80379e-12
```

THETA(7) and THETA(8) each have a NULLSPACE_CONTRIB of about 0.5. Each affects
the fit, but their difference does not, so only their sum is identified.

---

## Practical guidance

| Purpose                                   | Preferred tool / action                          |
|-------------------------------------------|--------------------------------------------------|
| How precisely is a parameter known?       | Covariance limits (`.cov.limits`)                |
| Does a covariate belong in the model?     | Explicit model comparison (ΔOFV / LRT / AIC)     |
| Are variance components identifiable?     | Inspect width of intervals compared to value     |
| Sensitivity to model misspecification     | Prefer sandwich estimator (default)              |
| Is the covariance matrix numerically stable? | Condition number (and near-null subspace)     |
| Unused or over-parameterised THETA        | Near-null space listing + limits hitting bounds  |
| Collinear parameters                      | Near-null space + simultaneous wide limits       |
| Decide whether to simplify the model      | Combine ΔOFV / AIC with condition-number diagnostics |

**Interpreting the diagnostics together**

- A low condition number and narrow limits that do not include zero (or a boundary) give high confidence that a parameter is both present and well estimated.
- Wide limits that still exclude zero suggest a real but imprecise effect; richer data or a different parameterisation may help.
- Limits that hit the declared lower/upper bounds, or a condition number >> 10 000, almost always signal non-identifiability. In that case the parameter (or a linear combination of parameters) should be removed or re-parameterised before any scientific conclusion is drawn.
- When the covariance step and a formal likelihood-ratio (or AIC) test give conflicting answers, the formal test is more reliable because it does not rely on the local quadratic approximation.

**Workflow recommendation**

1. Estimate the model and request `covariance();`.
2. Inspect the condition number. If it is large, examine the near-null subspace and the `.cov.limits` file for parameters whose intervals collapse to their bounds.
3. For parameters that appear identifiable, use the width of the limits as a measure of precision.
4. For questions of model structure (should this covariate / random effect be present?), always perform an explicit model comparison; treat the covariance limits only as supporting diagnostics.

> [!NOTE]
> **Take-away**
>
> Use the covariance step to quantify the precision of your estimates and to
> diagnose numerical or identifiability problems (via the condition number and
> near-null subspace).  
> Use explicit model comparison to decide which terms belong in the model.  
> When the two disagree, the explicit comparison should have the stronger
> influence on decision-making.

