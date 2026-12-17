# Target-Controlled-Infusion (TCI) simulation

This tutorial walks through simulations of Target-Controlled-Infusion (TCI). 

TCI is a way of giving an intravenous drug in a manner that the predicted concentration stays
at some target level defined by the user. A controller (usually an infusion pump in the clinic, or
a simulation here) keeps recalculating the infusion rate from a
pharmacokinetic model and the patient's covariates. The target can be the
plasma concentration, represented by a central compartment, or the effect-site
concentration, represented by a compartment where the drug exerts its effects.
With a plasma target, infusion given is such that the central
concentration rises to the target and remains there. With an effect-site
target, the central compartment is allowed to overshoot so the slower effect-site reaches the
target more quickly. After this the central compartment will also stabilise to the target concentration.

A purpose of the TCI simulation in OpenPMX is to extend the functionality of
[PKPD Tools for Excel](https://pkpdtools.com/excel/).

> [!NOTE]
> We assume OpenPMX is installed and the working directory is
> `docs/tutorial/tci_simulation`.

---

## Simulation overview

| Step | Description | Control Stream |
|:---:|:---|:---|
| 2 | Bolus | `bolus_simulation.gr` |
| 3 | TCI, plasma target | `tci_simulation.gr` |
| 4 | TCI, effect-site target | `tci_simulation_effect.gr` |
| 5 | TCI with the Eleveld model | `tci_simulation_eleveld.gr` |

---

## Step 1 – Dataset construction

We first need to construct a dataset. Columns ID, TIME, and DV are
required. We will use R for this:

```r
	time <- seq(from=0, to=30, by=10./60.)
	data <- data.frame(id=rep(1, length(time)),
					   time=time)
	data$DV <- 0
	write.csv(data, file="data.csv", quote=FALSE, row.names=FALSE)
```

The top few lines of the resulting dataset are:

```csv
id,time,DV
1,0,0
1,0.166666666666667,0
1,0.333333333333333,0
1,0.5,0
1,0.666666666666667,0
1,0.833333333333333,0
1,1,0
1,1.16666666666667,0
1,1.33333333333333,0
```

---

## Step 2 – Bolus simulation

Here we will use an arbitrary three compartment model and simulate
a bolus into the first compartment. 

<details>
<summary><code>bolus_simulation.gr</code></summary>

```c
Bolus simulation into a three-compartment model
$DATA(data.csv)
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3)
	V1 = 6.; /* volume and clearance of a arbitrary model */
	V2 = 20.; 
	V3 = 200.;
	CL = 2.;
	Q2 = 1.;
	Q3 = 0.5;
	A_0(1, 100); /* Initialise first compartment with 100, simulating a bolus */
$PREDICT(IPRED)
	(void)_err; /* we dont use residual error, do this to avoid warning */
	IPRED = A(1)/V1;
$MAIN
	predict();
	table("ID TIME IPRED");
```

</details>

The central compartment concentration drops rapidly after the bolus.

![bolus_simulation.png](bolus_simulation.png)

---

## Step 3 – TCI simulation, plasma target

Here we will use a plasma targeted TCI controller with the same settings as the
individual. The central compartment concentration (IPRED) should rapidly stabilize at
the target.

<details>
<summary><code>tci_simulation.gr</code></summary>

```c
TCI simulation (plasma target) into a three-compartment model
$DATA(data.csv)
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3, TOTAMT, TARGET)
	V1 = 6.; /* volume and clearance of a arbitrary model */
	V2 = 20.; 
	V3 = 200.;
	CL = 2.;
	Q2 = 1.;
	Q3 = 0.5;
	TCIINIT(.k10 = CL / V1, /* init the plasma TCI controller */
			.k12 = Q2 / V1,
			.k21 = Q2 / V2,
			.k13 = Q3 / V1,
			.k31 = Q3 / V3,
			.ke0 = 0.2,
			.vc = V1);
	TARGET = 4.;
	TOTAMT = TCITARGET(TARGET); /* set the target, get the total amount */
$PREDICT(IPRED)
	(void)_err; 
	IPRED = A(1)/V1;
$MAIN
	predict();
	table("ID TIME IPRED TOTAMT TARGET");
```

</details>

The central compartment concentration (IPRED) rapidly stabilizes at
the target.

![tci_simulation.png](tci_simulation.png)

---

## Step 4 – TCI simulation, effect-site target

Here we will use an effect-site TCI controller with the same settings as the
individual. We set the TCI controller to effect-site targeting with the
`.target_effect = true` setting. 

The central compartment concentration (IPRED) should overshoot the
target but stabilize rapidly after this.

<details>
<summary><code>tci_simulation_effect.gr</code></summary>

```c
TCI simulation (effect-site target) into a three-compartment model
$DATA(data.csv)
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3, TOTAMT, TARGET)
	V1 = 6.; /* volume and clearance of a arbitrary model */
	V2 = 20.; 
	V3 = 200.;
	CL = 2.;
	Q2 = 1.;
	Q3 = 0.5;
	TCIINIT(.k10 = CL / V1, /* init the TCI controller */
			.k12 = Q2 / V1,
			.k21 = Q2 / V2,
			.k13 = Q3 / V1,
			.k31 = Q3 / V3,
			.ke0 = 0.2,
			.vc = V1,
			.target_effect = true); /* *** effect-site targeting *** */
	TARGET = 4.;
	TOTAMT = TCITARGET(4.); /* set the target, get the total amount */
$PREDICT(IPRED)
	(void)_err; 
	IPRED = A(1)/V1;
$MAIN
	predict();
	table("ID TIME IPRED TOTAMT TARGET");
```

</details>

The central compartment overshoots the target but stabilizes rapidly afterwards.

![tci_simulation_effect.png](tci_simulation_effect.png)

---

## Step 5 – Simulation of TCI with the Eleveld propofol model

Here we will use an effect-site TCI controller based on the Eleveld model
to the individual. We can see that the achieved plasma concentration is
not the same as the target due to mismatch between the TCI controller and
the individual.

We use an eigensystem advance that incorporates an effect-site to show the predicted
effect site concentration. The individual's KE0 is set to 0.2 1/min.

The central compartment concentration (IPRED) should overshoot the
target and somewhat stabilize after this to a slightly incorrect concentration.
The effect-site should rapidly approach the intended target with some offset.

<details>
<summary><code>tci_simulation_eleveld.gr</code></summary>

```c
TCI simulation using the Eleveld propofol model
$DATA(data.csv)
$ADVAN(eigen_threecomp_effect) 
$IMODEL(V1, V2, V3, CL, Q2, Q3, KE0, TOTAMT, TARGET)
	V1 = 6.; /* volume and clearance of an arbitrary model */
	V2 = 20.; 
	V3 = 200.;
	CL = 2.;
	Q2 = 1.;
	Q3 = 0.5;
	KE0 = 0.2;
	PROPOFOL_ELEVELD_COVARIATES config = {
		.age = 35.,
		.weight = 70.,
		.height = 170.,
		.female = false,
		.opiates = true
	};
	PROPOFOL_ELEVELD model = pmx_model_propofol_eleveld(&config);
	TCIINIT(.k10 = model.k10, 
			.k12 = model.k12,
			.k21 = model.k21,
			.k13 = model.k13,
			.k31 = model.k31,
			.ke0 = model.KE0,
			.vc = model.V1,
			.target_effect = true);
	TARGET = model.E50;
	TOTAMT = TCITARGET(TARGET);
$PREDICT(IPRED, EFFC)
	(void)_err; 
	IPRED = A(1)/V1;
	EFFC=A(4);
$MAIN
	predict();
	table("ID TIME IPRED TOTAMT TARGET EFFC");
```

</details>

The central compartment overshoots the target and (nearly) stabilizes to the target concentration.
The effect-site rapidly approaches the intended target with some offset.

![tci_simulation_eleveld.png](tci_simulation_eleveld.png)


---

## Summary

| Simulation | Plasma concentration | Effect-site |
|:---|:---|:---|
| Plasma target | Reaches and holds the target | Not shown |
| Effect-site target | Overshoots, then stabilizes | Targeted |
| Eleveld controller | Overshoots, (nearly) stabilizes | Approaches target with offset |
