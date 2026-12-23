# Eigensystems

This tutorial covers the eigensystem advancers in OpenPMX.

An advancer advances compartment amounts from one observation time to the next.
Two classical options exist. Analytic solutions are fast and exact but exist
only for a fixed set of topologies. Numerical ODE solvers handle arbitrary
models at the cost of speed and the need to manage tolerances and step sizes.

Eigensystem advancers occupy the middle ground. A detailed description of the method is given in
[this post](https://jaj42.github.io/blog/posts/202603_eigen/). Any linear compartment model
can be written:

```text
dA/dt = S * A + R
```

where `A` is the vector of compartment amounts, `R` contains infusion rates,
and `S` is the system matrix. The user supplies `S`, the "system matrix". OpenPMX computes its
eigendecomposition once and then advances each modal coordinate with a simple
exponential. There is no step-size control and no tolerance parameter; the
solution is analytic for the linear system (apart from ordinary floating-point
rounding). The approach is the direct analogue of NONMEM’s ADVAN5.

The examples below first demonstrate numerical agreement with a classical
analytic ADVAN and with an ODE solver. They then show how the same mechanism
supports arbitrary linear topologies that have no hand-derived closed form.

Eigensystem methods apply only to linear systems. Models that contain
non-linear kinetics (Michaelis-Menten elimination, saturable binding, etc.)
must still use an ODE solver.

## Analytic one-compartment with depot

The running example is a one-compartment model with first-order absorption
from a depot. Drug enters the depot, transfers to the central compartment at
rate `KA`, and is cleared from the central compartment with clearance `CL`
and volume `V`. All three parameters are log-normally distributed across
individuals.

![One-compartment model with depot](eigensolver_onecomp_depot.png)

The same simulated data set is used for every run. The structural model and
the residual-error model remain identical; only the advancer changes. Any
differences in run time or objective-function value can therefore be
attributed to the advancer itself.

### Analytic advan

`$ADVAN(onecomp_depot)` implements the analytic closed-form solution. It is
the fastest and most accurate option for this topology and serves as the
reference.

Complete control file:

```text
$ADVAN(onecomp_depot)
$IMODEL(V, CL, KA)
	CL = exp(THETA(1) + ETA(1));
	V  = exp(THETA(2) + ETA(2));
	KA = exp(THETA(3) + ETA(3));
$PREDICT(IPRED)
	IPRED = A(2)/V;
	Y = IPRED * (1 + ERR(1));
$THETA
	{   -1,   2,   4,  ESTIMATE     },	/* true CL=log(4) */
	{   2,    4,   6,  ESTIMATE     },	/* true V =log(70) */
	{   -0.5,  -0.1,   0.5,  ESTIMATE     },	/* true KA=log(1) */
$OMEGA(0.2, 0.2, 0.2)
$SIGMA(0.1)
$MAIN
	estimate();
```

Result line (run time, number of objective-function evaluations, final
objective-function value):

```text
time 0.584 neval 339 objfn -1999.988368 nsig 4.5 nparam 7
```

### ODE advan

The identical model can be expressed as a system of ordinary differential
equations and handed to the GSL-based ODE solver. Two states are declared with
`.nstate`. The differential equations themselves appear in `$DIFFEQN`.

```text
$ADVAN(diffeqn_libgsl)
	.nstate=2,
$DIFFEQN
	DADT(1)=-KA*A(1);
	DADT(2)=KA*A(1)-CL/V*A(2);
```

The numerical results match the analytic solution, but the run is slower.
The solver advances each interval by a sequence of adaptive steps, evaluating
the right-hand side many times. The cost scales with the number of
individuals, the number of observation times, and the number of trial
parameter vectors examined during estimation. For a two-state model the
overhead is noticeable; for larger systems it becomes dominant.

```text
time 3.811 neval 347 objfn -1999.986771 nsig 3.0 nparam 7
```

### Eigensystem advan

The same linear system can also be advanced by eigendecomposition. The control
file requests `$ADVAN(eigen)`, supplies `.nstate`, and defines the system
matrix inside `$IMODEL` with the `SYSMAT()` macro. No `$DIFFEQN` block is
required.

The matrix is written in row-major order. Row `i` describes the net rate of
change of compartment `i`; column `j` indicates the source compartment.
Diagonal entries are therefore the total fractional loss rates (negative);
off-diagonal entries are the first-order transfer rates (positive). For the
present model the matrix is

|                | from depot | from central |
|----------------|------------|--------------|
| **into depot** | `-KA`      | `0`          |
| **into central** | `KA`     | `-KE`        |

where `KE = CL/V`. Reading each row recovers the original differential
equations. As with all of the OpenPMX advancers, the infusion rates are
not part of the matrix; the advancer adds them separately.

```text
$ADVAN(eigen)
	.nstate=2,
$IMODEL(V, CL, KA)
	CL = exp(THETA(1) + ETA(1));
	V  = exp(THETA(2) + ETA(2));
	KA = exp(THETA(3) + ETA(3));
	/* define the eigensystem with the SYSMAT() macro */
	double KE = CL/V;
	SYSMAT(-KA,	0,
			KA,	-KE);
$PREDICT(IPRED)
	IPRED = A(2)/V;
	Y = IPRED * (1 + ERR(1));
```

Results again match the analytic reference. The run is faster than the ODE
solver because the expensive decomposition is performed only when the matrix
itself changes. When the matrix is constant for an individual the subsequent
advances reduce to inexpensive scalar exponentials and matrix-vector products.
Time-varying covariates that alter the matrix force a fresh decomposition and
increase computational cost.

```text
time 1.474 neval 343 objfn -1999.977369 nsig 3.0 nparam 7
```

>[!NOTE]
>For this particular topology a specialised eigensystem advancer already
>exists: `$ADVAN(eigen_onecomp_depot)`. Similar specialised forms are
>available for two- and three-compartment mammillary models
>(`eigen_twocomp`, `eigen_twocomp_depot`, `eigen_threecomp`,
>`eigen_threecomp_effect`). They construct the system matrix internally, so
>the user never writes `SYSMAT()`.

## Any topology

The general `$ADVAN(eigen)` is not restricted to the classic mammillary
structures. Any linear compartmental network can be expressed by writing the
corresponding system matrix to the `SYSMAT()` matrix. Consider a drug that is absorbed from a depot,
partly converted to a metabolite, and eliminated from both parent and
metabolite compartments:

![Depot, parent and metabolite model](eigensolver_metabolite.png)

With three states the matrix is simply

```c
/* KE = total parent loss, KF = parent → metabolite, KM = metabolite loss */
SYSMAT(-KA,   0,   0,
        KA, -KE,   0,
         0,  KF, -KM);
```

No Laplace transforms or hand-derived analytic expressions are required.
Adding a compartment consists of inserting one extra row and one extra column.
The current implementation supports up to 32 states. The fragment above is
illustrative only; a complete control file would also declare the necessary
parameters and a `$PREDICT` block that selects the appropriate compartment.

## Troubleshooting

OpenPMX aborts if the supplied matrix possesses eigenvalues with positive
real part or non-zero imaginary part. A positive real part implies unbounded
growth and almost always indicates a sign error in the matrix. Complex
eigenvalues imply oscillatory modes, which appear when material can cycle
around a closed loop of compartments.

Identical (or nearly identical) rate constants on the diagonal of a pure chain
produce a matrix that is defective or nearly defective. The numerical
eigendecomposition then becomes unreliable. The same difficulty arises in
transit-compartment models that reuse a single rate constant for every step.
Two practical remedies exist:

* Perturb the repeated rates by a few percent so that the eigenvalues become
  distinct
* Fall back to an ODE solver or to a specialised analytic solution when one
  is available.

### Example: five serial absorption compartments

A model with five sequential absorption compartments feeding a central
compartment is used to illustrate both the ODE and the eigensystem routes.
All five transfer rates are nominally equal to `KA`.

#### ODE advancer

![Five serial absorption compartments](eigensolver_serial5.png)

We know that an ODE solver has no problems with this as defined:

```text
$ADVAN(diffeqn_libgsl)
	.nstate=6,
$DIFFEQN
	DADT(1) = -KA*A(1);
	DADT(2) =  KA*A(1) - KA*A(2);
	DADT(3) =  KA*A(2) - KA*A(3);
	DADT(4) =  KA*A(3) - KA*A(4);
	DADT(5) =  KA*A(4) - KA*A(5);
	DADT(6) =  KA*A(5) - CL/V*A(6);
$IMODEL(V, CL, KA)
	CL = exp(THETA(1) + ETA(1));
	V  = exp(THETA(2) + ETA(2));
	KA = exp(THETA(3) + ETA(3));
$PREDICT(IPRED)
	IPRED = A(6)/V;
	Y = IPRED * (1 + ERR(1));
```

Estimation yields a poorer fit than the simple one-compartment model. This
is expected because this is not the true model structure. Notably, this estimation
requires substantially more computation time, as expected for a six-state
system advanced by adaptive stepping.

```text
time 3.719 neval 119 objfn -1738.819978 nsig 3.1 nparam 7
```

#### Eigensystem advancer

A direct transcription of the same equations into an eigensystem matrix is:

```text
$ADVAN(eigen)
	.nstate=6,
$DIFFEQN
	DADT(1) = -KA*A(1);
	DADT(2) =  KA*A(1) - KA*A(2);
	DADT(3) =  KA*A(2) - KA*A(3);
	DADT(4) =  KA*A(3) - KA*A(4);
	DADT(5) =  KA*A(4) - KA*A(5);
	DADT(6) =  KA*A(5) - CL/V*A(6);
$IMODEL(V, CL, KA)
	CL = exp(THETA(1) + ETA(1));
	V  = exp(THETA(2) + ETA(2));
	KA = exp(THETA(3) + ETA(3));
	/* define the eigensystem with the SYSMAT() macro */
		double KE = CL/V;
		SYSMAT(
			-KA,   0,   0,   0,   0,   0,
			 KA, -KA,   0,   0,   0,   0,
			  0,  KA, -KA,   0,   0,   0,
			  0,   0,  KA, -KA,   0,   0,
			  0,   0,   0,  KA, -KA,   0,
			  0,   0,   0,   0,  KA, -KE
		);
$PREDICT(IPRED)
	IPRED = A(6)/V;
	Y = IPRED * (1 + ERR(1));
```

But this fails because the five identical diagonal entries produce complex eigenvalues.

#### Eigensystem advancer (fixed)

Separating the five rates by a few percent restores a well-conditioned real
spectrum:

```text
$IMODEL(V, CL, KA)
	CL = exp(THETA(1) + ETA(1));
	V  = exp(THETA(2) + ETA(2));
	KA = exp(THETA(3) + ETA(3));
	/* define the eigensystem with the SYSMAT() macro */
	double KE = CL/V;
	/* deliberately separated rates to make sure there are
	   real negative eigenvalues */
	double k1 = KA * 0.98;
	double k2 = KA * 0.99;
	double k3 = KA;
	double k4 = KA * 1.01;
	double k5 = KA * 1.02;
	SYSMAT(
		-k1,   0,   0,   0,   0,   0,
		 k1, -k2,   0,   0,   0,   0,
		  0,  k2, -k3,   0,   0,   0,
		  0,   0,  k3, -k4,   0,   0,
		  0,   0,   0,  k4, -k5,   0,
		  0,   0,   0,   0,  k5, -KE
	);
$PREDICT(IPRED)
	IPRED = A(6)/V;
	Y = IPRED * (1 + ERR(1));
```

The resulting estimates are close to those obtained with the ODE solver and
are obtained at lower computational cost.

```text
time 3.021 neval 115 objfn -1736.686970 nsig 3.1 nparam 7
```

## Summary

- Eigensystem advancers supply exact solutions for any linear compartmental
  model and require the system matrix to be defined.
- On the one-compartment example they reproduce the analytic and ODE results
  and lie between the two in speed.
- Prefer a specialised `eigen_*` advancer when the topology matches; otherwise
  use the general `$ADVAN(eigen)` together with an explicit `SYSMAT()`.
- When an analytic ADVAN exists for the structure it remains the fastest
  choice
- Non-linear kinetics require an ODE solver

