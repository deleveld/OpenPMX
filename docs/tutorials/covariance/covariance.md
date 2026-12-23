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

When the condition number exceeds roughly 10000 the reported standard errors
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
time 1.315 neval 439 objfn -3101.148234 nsig 3.2 nparam 14
```

The covariance step calculates the condition number of the correlation matrix.
For this model it is 162.364. This number indicates
a well-defined parameter estimation.

The parameter limits appear in `age_v2.gr.cov.limits`:

```console
         TYPE        INDEX                    LOWER                    VALUE                    UPPER                   DOBJFN
        theta            1       4.0547899895488086       5.4440433485784503       6.8332967076080928       6.6348966010212109
        theta            2        24.66665602766383       29.158576374198756       33.650496720733678       6.6348966010212109
        theta            3        197.9691688838642        259.4199536725435       320.87073846122274       6.6348966010212109
        theta            4       1.8031191552879553       1.9518471697055542       2.1005751841231532       6.6348966010212109
        theta            5       1.3088500902612477       1.6883833012131984       2.0679165121651488       6.6348966010212109
        theta            6       0.7731615365824076      0.87484841242808209      0.97653528827375657       6.6348966010212109
        theta            7    -0.025732577114024699    -0.016876702632351734   -0.0080208281506787826       6.6348966010212109
        sigma            1     0.043042349401685852     0.052416928787694883     0.063833281912503204       6.6348966010212109
        omega            1     0.012940712582199568     0.057745994169872437      0.25768286108554855       6.6348966010212109
        omega            2    0.0035672394920357726     0.015246015474111673     0.065159905399063023       6.6348966010212109
        omega            3    0.0090904601137136842     0.029906862969323253     0.098391109083309627       6.6348966010212109
        omega            4    0.0099484595401126644     0.019716502249870246     0.039075442725752509       6.6348966010212109
        omega            5   0.00075427255452701865      0.02028891230238811      0.54574432006494289       6.6348966010212109
        omega            6    0.0044681361630486034     0.018896429265351757     0.079915881242260636       6.6348966010212109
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
time 1.916 neval 634 objfn -3106.164724 nsig 3.1 nparam 15
```

The parameter limits are written to `sex_cl.gr.cov.limits`:

```console
         TYPE        INDEX                    LOWER                    VALUE                    UPPER                   DOBJFN
        theta            1       4.1207711898630262       5.4408261629924235       6.7608811361218217       6.6348966010212109
        theta            2        24.70649376506184        29.17402574272322       33.641557720384597       6.6348966010212109
        theta            3        197.9590763312986       259.93281989326624       321.90656345523382       6.6348966010212109
        theta            4       1.6451026735585481       1.8410535036129168       2.0370043336672854       6.6348966010212109
        theta            5       1.3044659875929434       1.6865222063564678       2.0685784251199921       6.6348966010212109
        theta            6      0.77182662099974264      0.87442404601029444      0.97702147102084635       6.6348966010212109
        theta            7    -0.025751992285630118    -0.016785385831374275   -0.0078187793771184455       6.6348966010212109
        theta            8    -0.009311438084903978      0.12798843823385075      0.26528831455260549       6.6348966010212109
        sigma            1     0.042992109546035558     0.052498544825094424     0.064107047499058989       6.6348966010212109
        omega            1     0.012874542236770989     0.057253368728688372      0.25460697324220205       6.6348966010212109
        omega            2    0.0037653553208040281     0.015920051422433162     0.067310523363515284       6.6348966010212109
        omega            3    0.0089356774972981622     0.029917395182757985      0.10016593982850693       6.6348966010212109
        omega            4    0.0068208723557867494      0.01582430920110527     0.036712131327269429       6.6348966010212109
        omega            5   0.00053850399927400617      0.01983086960571364      0.73028870695297032       6.6348966010212109
        omega            6     0.004379046043247764     0.017964168892789432     0.073694444137271858       6.6348966010212109
```

The interval for THETA(8) does not cross zero. A naive reading of the limits
alone might therefore suggest a statistically supported sex effect.
However, it should be noted that:

1. The lower limit lies very close to zero relative to the magnitude of
   the point estimate. The relationship, if real, is weak.
2. Adding the term lowers the objective function by 5.016. This passes
   the 5 % likelihood-ratio criterion (3.84) but not the 1 % criterion (6.63),
   and ΔAIC is -3.016. The covariate analysis judged this evidence too weak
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
time 1.169 neval 512 objfn -3101.257768 nsig 3.3 nparam 13
```

Fixing OMEGA(5) to zero raises the objective function by only 0.110, and ΔAIC
(without OMEGA(5) minus with OMEGA(5)) is -2.110. The Akaike weight of the model that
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
        theta            1       4.2054463614979483       5.4786617343559998       6.7518771072140513       6.6348966010212109
        theta            2       24.556528311474267       28.959508008074263       33.362487704674258       6.6348966010212109
        theta            3       205.12167950551057       254.75851197442395       304.39534444333731       6.6348966010212109
        theta            4       1.8117016250743425       1.9576075462062985       2.1035134673382543       6.6348966010212109
        theta            5       1.4316788030957799       1.7178739296014911       2.0040690561072023       6.6348966010212109
        theta            6      0.77963731333088104      0.88179311741912847      0.98394892150737601       6.6348966010212109
        theta            7    -0.025320190827055916    -0.018070867628058956    -0.010821544429061997       6.6348966010212109
        sigma            1     0.044831375755274801      0.05344890956458799     0.063722914711297457       6.6348966010212109
        omega            1      0.01517225454666645     0.057823276797134962      0.22037142398805226       6.6348966010212109
        omega            2    0.0035938982977353436      0.01741574371418262     0.084395301143946569       6.6348966010212109
        omega            3    0.0085007878214053804     0.029137669845614476     0.099873543707819548       6.6348966010212109
        omega            4    0.0098577685680527796     0.019416131405090367     0.038242545068615165       6.6348966010212109
        omega            6    0.0060407018439847648     0.022077253775693598     0.080686838527170082       6.6348966010212109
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
time 1.986 neval 611 objfn -3101.150553 nsig 3.1 nparam 15
```

Note that the objective function is essentially unchanged, with a difference of only 0.002.
This does not immediately identify the extra THETA as undetermined. However, examining the
covariance limits:

```console
         TYPE        INDEX                    LOWER                    VALUE                    UPPER                   DOBJFN
        theta            1       4.0357151123882504       5.4416341273041571       6.8475531422200646       6.6348966010212109
        theta            2       24.650677169054731       29.170341566441394       33.690005963828057       6.6348966010212109
        theta            3       196.95099780927609       259.50845564149358       322.06591347371108       6.6348966010212109
        theta            4       1.8029923194852502       1.9520671994333603       2.1011420793814706       6.6348966010212109
        theta            5        1.302432010885259       1.6903756717059712       2.0783193325266831       6.6348966010212109
        theta            6       0.7737125205088099      0.87553138430997568      0.97735024811114146       6.6348966010212109
        theta            7     -0.02596871468715066    -0.016922854356617112   -0.0078769940260835641       6.6348966010212109
        theta            8     -0.10000000000000001    -0.012449510901144697      0.10000000000000001       6.6348966010212109
        sigma            1     0.043017458756919751     0.052452670759026543     0.063957350091310761       6.6348966010212109
        omega            1     0.011931866138581571     0.056930742106837004      0.27163474339986848       6.6348966010212109
        omega            2    0.0033464672706150994     0.014974473372300633      0.06700643832578862       6.6348966010212109
        omega            3    0.0092319737849794158     0.030103374937721309     0.098160285519381774       6.6348966010212109
        omega            4     0.010018998525804004     0.019834209754771744     0.039264989967119829       6.6348966010212109
        omega            5    0.0005660319461400252     0.019444379245782045      0.66795502768366577       6.6348966010212109
        omega            6    0.0043811938885681611      0.01878994228997001     0.080585781008607457       6.6348966010212109
```

We can see that the confidence limits of `THETA(8)` match its upper and lower bounds.
This indicates that the parameter is not identifiable from this data.

Similarly, the condition number of the correlation matrix is 1.32762e+16.
A condition number exceeding 10000 indicates numerical issues in identifying a full-rank covariance.

It is also possible to identify non-informative parameters by looking at the `.cov` output file.
For this model, that run contains the text:

```console
S near-null subspace: 1 of 15 eigenvalue(s) in [0, 1e-07 x largest |eigenvalue|]
    PARAMETER NULLSPACE_CONTRIB
     THETA(8)            1
   OMEGA(3,3)  4.12382e-29
   OMEGA(1,1)  5.80309e-30
   OMEGA(4,4)  5.51049e-30
   OMEGA(2,2)  2.23799e-30
   OMEGA(6,6)  1.56117e-30
   OMEGA(5,5)   1.1057e-30
     THETA(1)  8.45809e-31
     THETA(5)  1.63921e-31
     THETA(7)  6.51318e-32
     THETA(6)  1.47267e-32
     THETA(2)  1.18057e-32
     THETA(3)  6.67438e-33
     SIGMA(1)  2.54738e-33
     THETA(4)  5.11101e-35
R near-null subspace: 1 of 15 eigenvalue(s) in [0, 1e-05 x largest |eigenvalue|]
    PARAMETER NULLSPACE_CONTRIB
     THETA(8)            1
   OMEGA(2,2)  2.49005e-21
   OMEGA(1,1)  2.24048e-21
     THETA(1)  1.56155e-21
     THETA(2)  8.94256e-22
   OMEGA(3,3)  7.10483e-22
   OMEGA(5,5)  5.36129e-22
     THETA(3)    3.704e-22
   OMEGA(4,4)  2.39251e-22
   OMEGA(6,6)   1.2557e-22
     THETA(6)  3.45995e-23
     SIGMA(1)  2.61567e-23
     THETA(4)  1.34282e-23
     THETA(5)  1.06836e-23
     THETA(7)  2.54021e-24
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
time 2.154 neval 753 objfn -3101.147716 nsig 3.7 nparam 15
```

Note that the objective function is essentially unchanged, with a difference of only 0.001.
This does not immediately identify THETA(7) and THETA(8) as collinear. However, examining the
covariance limits:

```console
         TYPE        INDEX                    LOWER                    VALUE                    UPPER                   DOBJFN
        theta            1       3.6790395864511867       5.4491238191725477       7.2192080518939088       6.6348966010212109
        theta            2       18.342389021436851       29.158603057343054       39.974817093249257       6.6348966010212109
        theta            3       150.80172296901583       260.02232292922986       369.24292288944383       6.6348966010212109
        theta            4       1.8064884535324524       1.9520518325710201       2.0976152116095879       6.6348966010212109
        theta            5      0.40119002557576988       1.6844556259726962       2.9677212263696222       6.6348966010212109
        theta            6      0.73717159513321207      0.87522106505210528       1.0132705349709985       6.6348966010212109
        theta            7     -0.10000000000000001     0.002956401558773164      0.10000000000000001       6.6348966010212109
        theta            8     -0.10000000000000001    -0.019743900517143267      0.10000000000000001       6.6348966010212109
        sigma            1     0.041873488593165156     0.052402370435477949     0.065578687601999169       6.6348966010212109
        omega            1    0.0023224474101693204     0.057830864141232424       1.4400364170475897       6.6348966010212109
        omega            2    1.439107331192361e-07     0.015036910161934728       1571.1730620589303       6.6348966010212109
        omega            3    0.0088430706510642214     0.030320128596429897      0.10395825549504248       6.6348966010212109
        omega            4    0.0096792006253649931     0.019851269949546051     0.040713374364516816       6.6348966010212109
        omega            5   5.7370223919020214e-06     0.020757721874690244       75.105688629557832       6.6348966010212109
        omega            6    0.0031304567006254654     0.018913340759406656      0.11426909645802208       6.6348966010212109
```

We can see that the confidence limits of both `THETA(7)` and `THETA(8)` match their upper and lower bounds.
This indicates that both parameters are not identifiable from this data.

Similarly, the condition number of the correlation matrix is 1.89391e+11.
A condition number exceeding 10000 indicates numerical issues in identifying a full-rank covariance.

It is also possible to identify non-informative parameters by looking at the `.cov` output file.
For this model, that run contains the text:

```console
S near-null subspace: 1 of 15 eigenvalue(s) in [0, 1e-07 x largest |eigenvalue|]
    PARAMETER NULLSPACE_CONTRIB
     THETA(7)     0.500007
     THETA(8)     0.499993
   OMEGA(6,6)  2.03716e-09
   OMEGA(1,1)  1.99298e-09
   OMEGA(2,2)  1.61955e-09
   OMEGA(3,3)  1.26712e-09
     THETA(1)  1.04401e-09
     THETA(2)   5.4222e-10
   OMEGA(4,4)  5.31675e-10
     THETA(3)  2.21729e-10
     THETA(4)  1.49707e-10
     THETA(5)  3.42839e-11
   OMEGA(5,5)  3.11331e-11
     SIGMA(1)  1.72636e-11
     THETA(6)  2.21955e-12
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
- Limits that hit the declared lower/upper bounds, or a condition number >> 10000, almost always signal non-identifiability. In that case the parameter (or a linear combination of parameters) should be removed or re-parameterised before any scientific conclusion is drawn.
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

