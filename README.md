Hi everybody out there doing pharmacometrics,

I have been writing some free model estimation software as a side project. It wont be a big professional thing like
[NONMEM](https://www.iconplc.com/solutions/technologies/nonmem),
[nlmixr2](https://nlmixr2.org/), or [Monolix](https://lixoft.com/products/monolix/).
This has been brewing for a number of years and might be
starting to get ready for broader use. I'd like feedback on what people like/dislike with the control, data, and table
file structures. It somewhat resembles NONMEM due to practical reasons but it is written in C instead of FORTRAN.

I made some examples but I dont really know if its practical right now or if further development is needed. People can let
me know what are some essential features that might be needed. Suggestions are welcome but I cant promise that I will (or
that I'm smart enough to) implement them.

It allows multi-threaded estimation, and doesnt share code with any other projects except for the open-source BOBYQA algorithm
and needing linking to [GSL](https://www.gnu.org/software/gsl/). Right now it only compiles with [gcc](https://gcc.gnu.org/).

Douglas Eleveld

---

# OpenPMX

OpenPMX is a collection of numerical routines for estimation and simulation of mixed-effect pharmacokinetic and pharmacodynamic models.

If you just want to use the latest stable version then you should look at the [Releases](https://github.com/deleveld/OpenPMX/releases).
This repository contains the work-in-progress (WIP) development version and could concievably be broken. 

A free-to-use install of a stable release is available at [OpenPMX online free](https://openpmx.com).

### Features
- First-order conditional estimation with iteration (FOCEI) results similar to industry standard [NONMEM](https://www.iconplc.com/solutions/technologies/nonmem)
- Code and simulate/estimate models using text files and C allows scripting and integration with other tools
- System advancers for:
	* Analytic advancers for common comparmental models
	* Ordinary-Differential-Equation (ODE) advancers for complex models
	* Eigensystem solver advancers for linear models of any topology
- Utilize multi-core CPUs via [OpenMP](https://www.openmp.org/) or [pthreads](https://man7.org/linux/man-pages/man7/pthreads.7.html)
- Estimation speed comparable with NONMEM
- VPC, NPDE, CWRES, and IWRES calculation and graphics
- Limited project scope and complexity, focused on simulation and estimation
- Few dependencies: [gcc](https://gcc.gnu.org/), [GSL](https://www.gnu.org/software/gsl/), graphics uses [R](https://www.r-project.org/)
 
### New features 0.1.8
- Added several tutorials:
	* Walk-through of converting a NONMEM control file to OpenPMX in  `docs/tutorials/nonmem_to_openpmx`
	* Examples of Eigensystem advancers is `docs/tutorials/eigensolver`
	* Hamdling Below-Limit-of-Quantification (BLQ) samples in `docs/tutorials/blq_samples`
	* Likelihood profiles in `docs/tutorials/profile`
	* Covariance step in `docs/tutorials/covariance`
	* Covariate analysis in `docs/tutorials/covariate_analysis`
	* Simulating Target-Controlled-Infusion (TCI) dosing in `docs/tutorials/tci_simulation`
- The OpenPMX binary is run under [firejail](https://firejail.wordpress.com/) if it is installed. This improves safety and is especially important for the server target.
- NPDE calculation via `npde();` and plotting added to graphics.R
- VPC calculation via `vpc();` and plotting added to graphics.R
- NPDE and VPC share previous simulation results
- Simulation with multiple repeats shows progress
- Calculation of CWRES and IWRES after estimation
- If a likelihood profile is missing the upper and lower bounds then they are inferred from parameter limits

### New features 0.1.7
- Added an initial LAPLACE method the stage1.c, still testing to see if any performance is gained. Based on code submitted by Erik Olofsen (e.olofsen@weggetjes.nl).
- Documentation of the FOCEI method derived from code and documentation submitted by Erik Olofsen (e.olofsen@weggetjes.nl)
- Speed optimized advance functions for two- and three-compartment models and eigensystem solver.
- Covariance matrix of estimation via `covariance()` to determine parameter limits
	- For a given change in objective function value, the upper and lower bounds of the estimated `THETA()`, `SIGMA()`, and `OMEGA()` diagonal values are calculated
	- The default uses the Sandwitch matrix (R<sup>-1</sup>*S*R<sup>-1</sup>)
	- The near-null space of S and R are examined to determine non-idenifiable parameters
- Likelihood profiles via `profile()` to determine parameter limits. Uses bracketing to find the paramater value for a 
  delta objective function to a desired accuracy.  
- Use BLQ estimates in model estimation using the `loglik_llq()` function within the `$PRED()` record
- Simulate Target-Controlled-Infusion (TCI) dosing on any model
- Reload population models via `reload()` from previous (even incomplete) estimations

### Presentations

- [PAGE meeing 2026](https://www.page-meeting.org/2026-dubrovnik-croatia/) as a Software Demonstration. The [abstract](https://www.page-meeting.org/?abstract=12029) and [poster](https://www.page-meeting.org/wp-content/uploads/pdf_abstracts/2026/2b14a953362545e2be8705f012440673.pdf) are available.

### License

OpenPMX is free software, you can redistribute it and/or modify it under the terms of the GNU General Public License.
Unlike the licenses of proprietary pharmacometric software the license of OpenPMX does not restrict scientific cooperation. It allows you to share your programs freely with others.
The GNU General Public License does not permit this software to be redistributed in proprietary programs.

This library is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.

# Install

### First, prepare for install:

* Ubuntu:
	1. Install [GSL](https://www.gnu.org/software/gsl/) with `sudo apt-get install libgsl-dev`
* Windows MSYS2:
	1. Install [MSYS2](https://www.msys2.org/)
	2. Install [gcc](https://gcc.gnu.org), I used `pacman -S mingw-w64-x86_64-gcc`
	3. Install [GSL](https://www.gnu.org/software/gsl/), I used `pacman -S mingw-w64-x86_64-gsl`
* Windows WSL:
	1. Install compiler and linker with `sudo apt-get install build-essential`
	2. Install [GSL](https://www.gnu.org/software/gsl/), with `sudo apt-get install libgsl-dev`

### Second, run install script:

Run `./install` or `./install openmp` or `./install singlethread`

After install there will be a shell script `openpmx` with the installed paths.

# Examples
Some examples are available.

### Propofol
In the directory `examples/schnider` are the Schnider PK data reported in Schnider TW, Minto CF, Gambus PL,
Andresen C, Goodale DB, Shafer SL, Youngs EJ. The influence of method of
administration and covariates on the pharmacokinetics of propofol in adult
volunteers. Anesthesiology 1998;88:1170-82. 

In this example a 3-compartment allometric model is estimated. The covariance limits are also calculated.
- `../../openpmx schnider.gr`

The same example, but using the differential equation solver.
- `../../openpmx schnider_diffeqn.gr`

The same example, but using the eigensystem solver.
- `../../openpmx schnider_eigen.gr`

The same example, but using the eigensystem solver specialized to a three compartment model.
- `../../openpmx schnider_eigen_threecomp.gr`

The basic example, but with different population paramaters structure that is loaded before starting estimation.
- `../../openpmx schnider_reload.gr`

### Theophylline
In directory `examples/theo` these are the Theophylline data from the NONMEM distribution.
- `../../openpmx theo.gr`

### Warfarin
In directory `examples/warfarin` contains data obtained from [here](http://clinpharmacol.fmhs.auckland.ac.nz/docs/warfarin.csv) and [here](https://www.google.com/url?sa=t&source=web&rct=j&opi=89978449&url=https://holford.fmhs.auckland.ac.nz/docs/pkpd-workshop-nonmem7.pdf).
The PK-PD analysis example is:
- `../../openpmx warfarin.gr`

### Target-controlled-infusion (TCI) dosing
In directory `examples/tci` contains an example simulation of TCI infusion
simulations. 

The `./tcisimulation` script reproduces Figure 5 of Eleveld DJ, Colin P, Absalom AR, Struys MM. Pharmacokinetic–pharmacodynamic model for propofol for broad application in anaesthesia and sedation. British journal of anaesthesia. 2018 May 1;120(5):942-59.
but over a population from the [NHANES](https://wwwn.cdc.gov/nchs/nhanes/) data. The script requires R and Ghostscript.

# Contributors
- Your name (yourname@email.com) Very important thing elegantly coded.
- Jona Joachim (jona@joachim.cc) Contributed the code in `src/advan/ministan` which is 
a modernized version of [Stanpump](https://opentci.org/code/stanpump). 
This is used in code for a TCI dosing controller. See the functions `pmx_advan_tci_*` and 
`examples/tci`.
- Erik Olofsen (e.olofsen@weggetjes.nl) contributed documentation for the control file.
- Jona Joachim (jona@joachim.cc) Contributed the eigensystem advancer `$ADVAN(eigen)`
	which uses eigendecomposition to obtain exact, analytical solutions for any linear
	compartmental model. It can replace both the analytical ADVANs and
	the ODE solver, and is exact (no step size error) and general (any number of compartments, any topology).
	See the [blogpost](https://jaj42.github.io/blog/posts/202603_eigen/).
- Douglas Eleveld (deleveld@dds.nl) Initial codebase. 

# Wish-list / TODO
- Make example showing how estimation of categorical variables is possible.
- Suggestions?
- Version to version regression tests.

# Philosophy
- Do one thing and do it well.
- Fewer dependencies are better.
- Default settings should work well. 
- Reproducibility is good.

